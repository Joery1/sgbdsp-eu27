"""Cost-effectiveness of basin-quarterly planning, by country (response to the EM&A decision; post-processing only).

Re-solves the plans of one model scale (same arguments as crosseval_scale.py) and writes, for every scenario, solution
and EU country: efficient-irrigation saving (Mm3), direct irrigation cost at the model's 0.4 EUR/m3, value added
(bn EUR) and expected exceedance under the sub-basin-quarterly rule (Mm3). Output:
results/crosseval/costeff_<tag>.csv. Summarised by summarise_costeff.py.

  python costeff_scale.py YEAR=2030 EFLOW=1 DELTA=0.05 CAPBOUND=1 DESIGN=2 CO2CAP=1 BASIN=1 CO2CAP_POWER=0 PRDRY=0
"""
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import model_eu as M
from crosseval_scale import basin_exceedance, natq_exceedance

IRR = M.tech['name'] == 'IRR'
COST = M.OPTIONS['IRR']['cost_per_m3']*M.SCALE.get('IRR_COST', 1.0)*1e3   # EUR per m3 saved

def single_only(sc):
    """single-level plan alone, for scenarios in which a follower objective or the hierarchical compromise fails"""
    A, b, bnd = M.base_constraints(sc)
    c, sgn = M.OBJ['U']
    return M.solve(sgn*c, A, b, bnd)

def one(sc):
    r = M.run(sc)
    if r is None:
        r = dict(z=None, single=single_only(sc))
    out, frag = [], []
    for model, z in [('bi-level', r['z']), ('single', r['single'])]:
        if z is None:
            continue
        if M.NU:
            u = z[M.iU:M.iU+M.NU]
            frag += [dict(scenario=sc['scenario'], water=sc['transfer'], model=model, frag=M.frags[f], u=u[j], u_max=M.u_max[j])
                     for j, f in enumerate(M.TF)]
        y, t = z[M.iy:M.iy+M.nE], z[M.iz:M.iz+M.K]
        x = M.LEE@y+M.G@t+M.cst
        va_c = M.agg@(M.vE*x)+M.onehot@(M.tech['dv']*t)
        irr_c = M.onehot@np.where(IRR, -M.tech['dw']*t, 0.0)
        if M.NU:   # targeted irrigation: own-scale exceedance from the deficit variables (equals the ex post rule at the optimum)
            sb = z[M.iSB:M.iSB+M.NSB].reshape(M.NF, M.NQ, M.H)
            exb_c = np.bincount(M.fc, (sb*M.PR).sum((1, 2)), minlength=M.C)+M.PR@z[M.iS:M.iS+M.H*M.C].reshape(M.H, M.C)
            exq_c = np.full(M.C, np.nan)
        else:
            _, exb_c = basin_exceedance(y, t, sc)
            _, exq_c = natq_exceedance(y, t, sc)
        for i, c in enumerate(M.EU):
            out.append(dict(scenario=sc['scenario'], water=sc['transfer'], model=model, country=c,
                            irrigation=irr_c[i], irr_cost=irr_c[i]*COST, VA=va_c[i], exc_basin=exb_c[i], exc_natq=exq_c[i]))
    return out, frag

if __name__ == '__main__':
    tag = '_'.join(a.replace('=', '') for a in sys.argv[1:] if not a.startswith('JOBS'))
    rows, frag = [], []
    with ProcessPoolExecutor(int(M.JOBS)) as ex:
        for r_, f_ in ex.map(one, M.scenarios()):
            rows += r_; frag += f_
    df = pd.DataFrame(rows)
    df.to_csv(M.OUT/'crosseval'/f'costeff_{tag}.csv', index=False)
    if frag:
        pd.DataFrame(frag).to_csv(M.OUT/'crosseval'/f'costeff_frag_{tag}.csv', index=False)
    tot = df.groupby(['model', 'scenario', 'water'])[['irrigation', 'VA', 'exc_basin']].sum().groupby('model').mean()
    print('cost EUR/m3:', COST); print(tot.round(1))
