"""Helper tables for the applied EU27 paper, read by figures_awm.py and manuscript/build_si_awm.py.

results/penalties_country.csv            agricultural value added, withdrawal and shortage penalty by country (2030 reference)
results/natr_spain_fragments.csv         Spanish fragments over their summer limit under two national water baselines (NATR 0, 2)
results/table_targeting_fragments_P*.csv fragments used by the basin-targeted plan (BQ-T), Ref and Fit-for-55 power policy

The first two depend only on the data; the third reads costeff_scale.py output (costeff_frag_*), so run it after run_awm.sh.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE/'results'
BASE = ['x', 'YEAR=2030', 'EFLOW=1', 'DELTA=0.05', 'CAPBOUND=1', 'DESIGN=2', 'CO2CAP=1', 'BASIN=1', 'CO2CAP_POWER=0', 'PRDRY=0']


def load_model(extra=()):
    sys.argv = BASE+list(extra)
    sys.modules.pop('model_eu', None)
    import model_eu
    return model_eu


# shortage penalty: agricultural value added per m3 of agricultural withdrawal, by country
M = load_model()
xb = M.LEE@M.y0+M.cst
agva = (M.agg*(M.vE*M.food_nodes))@xb
agw = (M.agg*(M.oE*M.food_nodes))@xb
pd.DataFrame({'country': M.EU, 'agri_VA_bnEUR': agva, 'agri_withdrawal_Mm3': agw, 'penalty_EUR_m3': M.pen*1e3}) \
  .to_csv(RES/'penalties_country.csv', index=False)
print('EU-weighted penalty (EUR/m3):', round(float(agva.sum()/agw.sum())*1e3, 3))

# Spanish fragments above their summer (Q3) limit under the outlet-sum (NATR=0) and basin-scaled (NATR=2) baselines
rows = []
for natr in (0, 2):
    M = load_model([f'NATR={natr}'])
    for f in np.where(M.fc == M.EU.index('ES'))[0]:
        rows.append(dict(natr=natr, frag=M.frags[f], over_q3=bool(M.base_fq[f, 2] > M.cap_e[f, 2, 1]), wei_q3=float(M.WEIb[f, 2])))
d = pd.DataFrame(rows)
d.to_csv(RES/'natr_spain_fragments.csv', index=False)
print('Spanish fragments over the Q3 limit:', d.groupby('natr').over_q3.sum().to_dict())

# fragments used by the basin-targeted plan (single-level planner, means over the 12 scenarios)
fq = pd.read_csv(RES/'basins'/'fragment_quarter_coefficients.csv').groupby('frag') \
       .agg(name=('SUB_BASIN', 'first'), country=('country', 'first'), lon=('lon', 'first'), lat=('lat', 'first'))
for p in ('0', '0.8138'):
    f = pd.read_csv(RES/'crosseval'/f'costeff_frag_YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_BASIN1_CO2CAP_POWER{p}_PRDRY0_TARGET2.csv')
    g = f[f.model == 'single'].groupby('frag')[['u', 'u_max']].mean().join(fq)
    g = g[g.u > 1].sort_values('u', ascending=False)
    g['share_of_cap'] = g.u/g.u_max
    g.to_csv(RES/f'table_targeting_fragments_P{p}.csv')
    print(f'policy {p}: {len(g)} fragments, {g.u.sum():.0f} Mm3')
