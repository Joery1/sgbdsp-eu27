"""Spain water-baseline bridge test (NATR): plans of the three resolutions evaluated under all three rules, central
(NATR=0) and the two alternative Spanish baselines. Ref policy, 12-scenario means, bn m3. Writes results/table_natr_bridge.csv."""
from pathlib import Path
import pandas as pd

R = Path(__file__).resolve().parent/'results'/'crosseval'
P = 'crosseval_YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_BASIN{b}_CO2CAP_POWER0_PRDRY0{x}.csv'
PLAN = {'NA': ('0', ''), 'NQ': ('0', '_NATQ1'), 'BQ': ('1', '')}
rows = []
for n, lab in ((0, 'central (Eurostat national R)'), (1, 'national R = EEA sea-outlet sum'), (2, 'basin WEI+ rescaled to Eurostat R')):
    for plan, (b, x) in PLAN.items():
        f = (R/P.format(b=b, x=x)) if not n else \
            R/f'crosseval_YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_CO2CAP_POWER0_PRDRY0_BASIN{b}{x}_NATR{n}.csv'
        d = pd.read_csv(f)
        for m in ('single', 'bi-level'):
            g = d[d.model == m].mean(numeric_only=True)
            rows.append(dict(baseline=lab, solution=m, plan=plan, eval_NA=g.eval_national/1e3, eval_NQ=g.eval_natq/1e3,
                             eval_BQ=g.eval_basin/1e3, ES_BQ=g.basin_ES/1e3, irrigation=g.irrigation/1e3, VA=g.GDP))
T = pd.DataFrame(rows); T.to_csv(R.parent/'table_natr_bridge.csv', index=False)
pd.set_option('display.width', 250); print(T.round(3).to_string(index=False))
print('--- plan gap under the BQ rule (NA plan - BQ plan) and share recovered by NQ')
for (lab, m), g in T.groupby(['baseline', 'solution'], sort=False):
    g = g.set_index('plan'); na, nq, bq = g.loc['NA', 'eval_BQ'], g.loc['NQ', 'eval_BQ'], g.loc['BQ', 'eval_BQ']
    es = g.loc['NA', 'ES_BQ']-g.loc['BQ', 'ES_BQ']
    print(f'{lab:36s} {m:8s} gap {na-bq:.2f} ({100*(na-bq)/bq:.0f}%), Spain {es:.2f}; NQ recovers {100*(na-nq)/(na-bq):.0f}%;'
          f' detection NA/BQ own rule {g.loc["NA","eval_NA"]:.2f}/{g.loc["BQ","eval_BQ"]:.2f}')
