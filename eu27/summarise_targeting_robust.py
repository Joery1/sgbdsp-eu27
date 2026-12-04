"""Robustness of the targeting result (single-level and bi-level): fixed-share spread (T0) vs basin-targeted (T2), Ref policy,
means over the scenarios feasible in both runs. Writes results/table_targeting_robustness.csv."""
from pathlib import Path
import pandas as pd

RES = Path(__file__).resolve().parent/'results'/'crosseval'
P = 'costeff_YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_BASIN1_CO2CAP_POWER0_{v}{t}.csv'
VAR = {'central': 'PRDRY0', 'return flow 0.5': 'PRDRY0_RHO_IRR0.5', 'return flow 0.25': 'PRDRY0_RHO_IRR0.25',
       'theta 0.2': 'PRDRY0_THETA0.2', 'theta 0.6': 'PRDRY0_THETA0.6', 'irrigation cost x2': 'PRDRY0_IRR_COST2',
       'penalty x0.1': 'PRDRY0_PEN_SCALE0.1', 'penalty x10': 'PRDRY0_PEN_SCALE10', 'drier regime': 'PRDRY1'}
rows = []
for name, v in VAR.items():
    a, b = pd.read_csv(RES/P.format(v=v, t='')), pd.read_csv(RES/P.format(v=v, t='_TARGET2'))
    for m in ('single', 'bi-level'):
        key = ['scenario', 'water']
        tot = lambda d: d[d.model == m].groupby(key)[['irrigation', 'irr_cost', 'VA', 'exc_basin']].sum()
        ta, tb = tot(a), tot(b)
        common = ta.index.intersection(tb.index)
        ta, tb = ta.loc[common].mean(), tb.loc[common].mean()
        rows.append(dict(variant=name, solution=m, n=len(common), irr_spread=ta.irrigation/1e3, irr_target=tb.irrigation/1e3,
                         irr_cut_pct=100*(1-tb.irrigation/ta.irrigation) if ta.irrigation > 1e-6 else float('nan'),
                         cost_saved_bnEUR=(ta.irr_cost-tb.irr_cost)/1e3,
                         exc_spread=ta.exc_basin/1e3, exc_target=tb.exc_basin/1e3, dVA_bnEUR=tb.VA-ta.VA))
T = pd.DataFrame(rows); T.to_csv(RES.parent/'table_targeting_robustness.csv', index=False)
pd.set_option('display.width', 250); print(T.round(3).to_string(index=False))
