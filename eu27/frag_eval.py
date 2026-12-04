"""Fragment-level evaluation of the single-level and bi-level plans for the figures: expected over-abstraction by
fragment and quarter under the sub-basin-quarter rule (with the targeted savings u_f when TARGET is set), expected
national-annual over-abstraction by country, and efficient-irrigation saving by fragment (fixed-share spread or u_f).
Same arguments as model_eu.py. Writes results/frag_eval/frag_<tag>.csv (fragment x quarter, means over scenarios)
and results/frag_eval/nat_<tag>.csv (country)."""
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import model_eu as M
from crosseval_scale import national_exceedance

IRR = M.tech['name'] == 'IRR'

def frag_withdrawal(y, t, u):
    WG = (M.MwG@y+M.MwG_zc@t+M.MwG_c).reshape(M.C, M.NG)
    lhs = np.einsum('fqg,fg->fq', M.acoef, WG[M.fc])
    if M.NU:
        lhs[M.TF] -= M.s_fq*u[:, None]
    return lhs

def one(sc):
    r = M.run(sc)
    if r is None or r['z'] is None:
        return None
    out = {}
    for model, z in (('bi-level', r['z']), ('single', r['single'])):
        y, t = z[M.iy:M.iy+M.nE], z[M.iz:M.iz+M.K]
        u = z[M.iU:M.iU+M.NU] if M.NU else None
        lhs = frag_withdrawal(y, t, u)
        alt = sc['desal'][M.fc][:, None]*M.w_desal+sc['reuse'][M.fc][:, None]*M.w_reuse
        exb = (np.maximum(lhs[..., None]-M.cap_e-alt[..., None], 0)*M.PR).sum(-1)          # NF x NQ expected
        exn = M.PR@national_exceedance(y, t, sc['alt'])                                     # C
        # irrigation saving by fragment: targeted u_f, else national saving spread with agricultural shares
        sav_c = M.onehot@np.where(IRR, -M.tech['dw']*t, 0.0)
        a_f = M.acoef[:, :, 0].sum(1)
        irr_f = a_f*sav_c[M.fc]
        if M.NU:
            tgt = np.isin(M.fc, M.TGT_C)
            irr_f[tgt] = 0.0; irr_f[M.TF] = u
        out[model] = (exb, exn, irr_f)
    return out

if __name__ == '__main__':
    tag = '_'.join(a.replace('=', '') for a in sys.argv[1:] if not a.startswith('JOBS'))
    with ProcessPoolExecutor(int(M.JOBS)) as ex:
        res = [r for r in ex.map(one, M.scenarios()) if r]
    (M.OUT/'frag_eval').mkdir(exist_ok=True)
    rows, nat = [], []
    for model in ('bi-level', 'single'):
        exb = np.mean([r[model][0] for r in res], axis=0)
        exn = np.mean([r[model][1] for r in res], axis=0)
        irr = np.mean([r[model][2] for r in res], axis=0)
        for f in range(M.NF):
            for q in range(M.NQ):
                rows.append(dict(model=model, frag=M.frags[f], country=M.EU[M.fc[f]], quarter=q+1, exc=exb[f, q],
                                 irr=irr[f] if q == 0 else 0.0))
        nat += [dict(model=model, country=c, exc_national=exn[i]) for i, c in enumerate(M.EU)]
    pd.DataFrame(rows).to_csv(M.OUT/'frag_eval'/f'frag_{tag}.csv', index=False)
    pd.DataFrame(nat).to_csv(M.OUT/'frag_eval'/f'nat_{tag}.csv', index=False)
    d = pd.DataFrame(rows)
    print(d.groupby('model')[['exc', 'irr']].sum().div(1e3).round(3), '\nscenarios:', len(res))
