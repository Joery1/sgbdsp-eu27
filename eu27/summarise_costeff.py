"""Summarise costeff_scale.py output: EU cost-effectiveness of NQ and BQ plans against the NA plan, and the
country allocation of efficient irrigation. Averages over the 12 scenarios, bi-level solution unless stated.
Writes results/table_cost_effectiveness.csv and results/table_irrigation_by_country.csv."""
from pathlib import Path
import pandas as pd

RES = Path(__file__).resolve().parent/'results'
P = 'YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_'
PLAN = {'NA': 'BASIN0_CO2CAP_POWER{p}_PRDRY0', 'NQ': 'BASIN0_CO2CAP_POWER{p}_PRDRY0_NATQ1', 'BQ': 'BASIN1_CO2CAP_POWER{p}_PRDRY0'}
COLS = ['irrigation', 'irr_cost', 'VA', 'exc_basin']

def load(pol, plan):
    d = pd.read_csv(RES/'crosseval'/f'costeff_{P}{PLAN[plan].format(p=pol)}.csv')
    return d.assign(plan=plan)

eu, by_c = [], []
for pol, pname in (('0', 'Ref'), ('0.8138', 'Power CO2 cap')):
    d = pd.concat([load(pol, p) for p in PLAN])
    for m in ('bi-level', 'single'):
        dm = d[d.model == m]
        c = dm.groupby(['plan', 'country'])[COLS].mean()                    # mean over scenarios, Mm3 / MEUR / bn EUR
        t = c.groupby('plan').sum()
        for plan in ('NQ', 'BQ'):
            d_exc = (t.loc['NA', 'exc_basin']-t.loc[plan, 'exc_basin'])/1e3                    # bn m3 avoided
            d_irr = (t.loc[plan, 'irrigation']-t.loc['NA', 'irrigation'])/1e3                  # bn m3 saved
            d_cost = (t.loc[plan, 'irr_cost']-t.loc['NA', 'irr_cost'])/1e3                     # bn EUR (cost in MEUR)
            d_va = t.loc['NA', 'VA']-t.loc[plan, 'VA']                                         # bn EUR forgone
            eu.append(dict(policy=pname, solution=m, plan=plan, exc_NA=t.loc['NA', 'exc_basin']/1e3,
                           exc_plan=t.loc[plan, 'exc_basin']/1e3, avoided=d_exc, extra_irrigation=d_irr,
                           hit_rate=d_exc/d_irr, extra_direct_cost=d_cost, direct_EUR_per_m3=d_cost/d_exc,
                           VA_forgone=d_va, VA_forgone_pct=100*d_va/t.loc['NA', 'VA'], VA_EUR_per_m3=d_va/d_exc))
        if m == 'bi-level':
            w = c.unstack('plan')
            row = pd.DataFrame({'policy': pname,
                                'irr_NA': w['irrigation']['NA'], 'irr_NQ': w['irrigation']['NQ'], 'irr_BQ': w['irrigation']['BQ'],
                                'cost_BQ_MEUR': w['irr_cost']['BQ'],
                                'exc_NA': w['exc_basin']['NA'], 'exc_BQ': w['exc_basin']['BQ'],
                                'avoided': w['exc_basin']['NA']-w['exc_basin']['BQ'],
                                'VA_forgone_MEUR': 1e3*(w['VA']['NA']-w['VA']['BQ'])})
            by_c.append(row)
E = pd.DataFrame(eu)
C = pd.concat(by_c).reset_index()
C = C[(C[['irr_NA', 'irr_NQ', 'irr_BQ', 'exc_NA', 'exc_BQ']].abs() > 1).any(axis=1) | (C.VA_forgone_MEUR.abs() > 50)]
E.to_csv(RES/'table_cost_effectiveness.csv', index=False)
C.to_csv(RES/'table_irrigation_by_country.csv', index=False)
pd.set_option('display.width', 250)
print('--- EU, against the NA plan, evaluated under the BQ rule (bn m3, bn EUR, EUR/m3)')
print(E.round(3).to_string(index=False))
print('--- by country, bi-level (Mm3, MEUR)')
print(C.round(1).sort_values(['policy', 'irr_BQ'], ascending=[True, False]).to_string(index=False))
