"""Basin-targeted efficient irrigation (TARGET runs) against the fixed-share spread (central BQ) and the national-annual
plan, both solutions, 12-scenario means. Writes results/table_targeting.csv and results/table_targeting_by_country.csv."""
from pathlib import Path
import pandas as pd

RES = Path(__file__).resolve().parent/'results'/'crosseval'
P = 'costeff_YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_{b}_CO2CAP_POWER{p}_PRDRY0{t}.csv'
RUNS = {'NA plan': ('BASIN0', ''), 'BQ, fixed-share spread': ('BASIN1', ''), 'BQ, targeted ES': ('BASIN1', '_TARGET1'),
        'BQ, targeted all': ('BASIN1', '_TARGET2'),
        'BQ, targeted river-basin groups': ('!', 'PRDRY0_BASIN1_CO2CAP_POWER{p}_TARGET2_TGTGROUP1'),
        'BQ, targeted all, 50% fragment cap': ('!', 'PRDRY0_BASIN1_CO2CAP_POWER{p}_TARGET2_FRAGMULT1.6667'),
        'BQ, targeted ES, 50% cap': ('BASIN1', '_TARGET1_FRAGMULT1.6667'),
        'BQ, fixed-share spread, 50% cap': ('BASIN1', '_IRR_CAP1.6667')}
Q = 'costeff_YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_{s}.csv'
rows, byc = [], []
for p, pol in (('0', 'Ref'), ('0.8138', 'Power CO2 cap')):
    for m in ('single', 'bi-level'):
        ref = None
        for name, (b, t) in RUNS.items():
            f_ = RES/(Q.format(s=t.format(p=p)) if b == '!' else P.format(b=b, p=p, t=t))
            if not f_.exists():
                continue
            d = pd.read_csv(f_); d = d[d.model == m]
            gv = d.groupby(['scenario', 'water']).VA.sum()
            c = d.groupby('country')[['irrigation', 'irr_cost', 'VA', 'exc_basin']].mean(); s = c.sum()
            if ref is None:
                ref, refv = s, gv
            dv = (refv-gv); ru = dv.index.get_level_values('water').isin(['reuse', 'both'])
            av = (ref.exc_basin-s.exc_basin)/1e3; di = (s.irrigation-ref.irrigation)/1e3
            rows.append(dict(policy=pol, solution=m, plan=name, irrigation=s.irrigation/1e3, irr_cost=s.irr_cost/1e3,
                             exceedance=s.exc_basin/1e3, VA=s.VA, avoided_vs_NA=av, VA_forgone_vs_NA=ref.VA-s.VA,
                             hit_rate=av/di if di > 1e-6 else float('nan'),
                             direct_EUR_per_m3=(s.irr_cost-ref.irr_cost)/1e3/av if av > 1e-6 else float('nan'),
                             VA_EUR_per_m3=(ref.VA-s.VA)/av if av > 1e-6 else float('nan'),
                             VA_forgone_reuse=dv[ru].mean(), VA_forgone_noreuse=dv[~ru].mean()))
            byc.append(c.assign(policy=pol, solution=m, plan=name).reset_index())
T = pd.DataFrame(rows); T.to_csv(RES.parent/'table_targeting.csv', index=False)
B = pd.concat(byc); B.to_csv(RES.parent/'table_targeting_by_country.csv', index=False)
pd.set_option('display.width', 250)
print(T.round(3).to_string(index=False))
w = B.pivot_table(index=['policy', 'solution', 'country'], columns='plan', values=['irrigation', 'exc_basin']).round(0)
w = w[(w.abs() > 1).any(axis=1)]
print(w.to_string())
