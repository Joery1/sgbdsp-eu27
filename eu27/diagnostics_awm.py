"""Diagnostics of the single-level planner for the second review round. Same arguments as model_eu.py.
Per scenario: duals (EUR per unit relaxation) of the summer reliability rows (Eq. 4) by fragment, of the food floor, the
industry-CO2 row and the power-CO2 row; and the over-abstraction removed by efficient irrigation alone (plan's y fixed,
IRR adoption and fragment savings set to zero). Writes results/diag/diag_<tag>.csv and diag_frag_<tag>.csv."""
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.optimize import linprog
import model_eu as M

IRR = M.tech['name'] == 'IRR'

def basin_exc(y, t, u, sc):
    WG = (M.MwG@y+M.MwG_zc@t+M.MwG_c).reshape(M.C, M.NG)
    lhs = np.einsum('fqg,fg->fq', M.acoef, WG[M.fc])
    if M.NU:
        lhs[M.TF] -= M.s_fq*u[:, None]
    alt = sc['desal'][M.fc][:, None]*M.w_desal+sc['reuse'][M.fc][:, None]*M.w_reuse
    return float((np.maximum(lhs[..., None]-M.cap_e-alt[..., None], 0)*M.PR).sum())

def one(sc):
    A, b, bnd = M.base_constraints(sc)
    tags = dict(M.ROWTAG)
    r = linprog(-M.C_UP, A_ub=A, b_ub=b, bounds=bnd, method='highs')
    if r.status != 0:
        return None
    mu = -r.ineqlin.marginals*1e3                                     # bn EUR per unit -> EUR per unit (Mm3 or Mt) x 1e-6
    z = r.x; y, t = z[M.iy:M.iy+M.nE], z[M.iz:M.iz+M.K]
    u = z[M.iU:M.iU+M.NU] if M.NU else None
    t0 = np.where(IRR, 0.0, t); u0 = np.zeros(M.NU) if M.NU else None
    row = dict(scenario=sc['scenario'], water=sc['transfer'], exc=basin_exc(y, t, u, sc), exc_noirr=basin_exc(y, t0, u0, sc),
               irr=float(-(M.tech['dw']*t)[IRR].sum()))
    for k in ('food', 'co2', 'power'):
        if k in tags:
            row[f'dual_{k}'] = float(mu[tags[k][0]])                   # EUR per Mt for CO2 rows (x1e-6 -> EUR/t), see below
    frag = []
    for k, v in tags.items():
        if k.startswith('chance_'):
            s0, n, fr = v
            d = mu[s0:s0+n]
            row[f'chance_bind_{k[7:]}'] = int((d > 1e-6).sum()); row[f'chance_dualsum_{k[7:]}'] = float(d.sum())
            frag += [dict(scenario=sc['scenario'], water=sc['transfer'], frag=M.frags[f], dual_EUR_per_m3=float(dv))
                     for f, dv in zip(fr, d) if dv > 1e-6]
    return row, frag

if __name__ == '__main__':
    tag = '_'.join(a.replace('=', '') for a in sys.argv[1:] if not a.startswith('JOBS'))
    with ProcessPoolExecutor(int(M.JOBS)) as ex:
        res = [x for x in ex.map(one, M.scenarios()) if x]
    out = M.OUT/'diag'; out.mkdir(exist_ok=True)
    d = pd.DataFrame([r for r, _ in res]); f = pd.DataFrame([x for _, fr in res for x in fr])
    d.to_csv(out/f'diag_{tag}.csv', index=False); f.to_csv(out/f'diag_frag_{tag}.csv', index=False)
    pd.set_option('display.width', 220)
    print(d.drop(columns=['scenario']).groupby('water').mean().round(3).to_string())
