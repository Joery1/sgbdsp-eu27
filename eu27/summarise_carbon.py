"""Carbon-policy controls, single-level and bi-level solutions, fixed-share spread (T0) and basin-targeted (T2):
power-CO2 cap sweep, zero-carbon pumping, carbon price instead of the cap. 12-scenario means; shadow price of the
cap from co2_shadow.py (single-level). Writes results/table_carbon_controls.csv."""
from pathlib import Path
import pandas as pd

R = Path(__file__).resolve().parent/'results'
CASES = [('no cap', '0', ''), ('cap 0.95', '0.95', ''), ('cap 0.90', '0.9', ''), ('cap 0.85', '0.85', ''),
         ('cap 0.8138 (Fit-for-55)', '0.8138', ''), ('cap 0.8138 + zero-carbon pumping', '0.8138', '_IRRGREEN1'),
         ('carbon price 100 EUR/t', '0', '_CO2PRICE100'), ('carbon price 300 EUR/t', '0', '_CO2PRICE300')]
rows = []
for name, c, x in CASES:
    for t in ('0', '2'):
        if name in ('no cap', 'cap 0.8138 (Fit-for-55)'):          # central runs (earlier argument order)
            tag = f"YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_BASIN1_CO2CAP_POWER{c}_PRDRY0" + ('_TARGET2' if t == '2' else '')
            stag = f"YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_BASIN1_CO2CAP_POWER{c}_PRDRY0_TARGET{t}"
        else:                                                        # run_carbon.sh argument order
            tag = stag = f"YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_BASIN1_PRDRY0_CO2CAP_POWER{c}_TARGET{t}{x}"
        d = pd.read_csv(R/'crosseval'/f'costeff_{tag}.csv')
        sh = R/f'co2_shadow_{stag}.csv'
        shadow = pd.read_csv(sh).shadow_EUR_per_t.mean() if sh.exists() else float('nan')
        for m in ('single', 'bi-level'):
            g = d[d.model == m].groupby(['scenario', 'water'])[['irrigation', 'VA', 'exc_basin']].sum().mean()
            rows.append(dict(case=name, targeting='targeted' if t == '2' else 'spread', solution=m,
                             irrigation=g.irrigation/1e3, exceedance=g.exc_basin/1e3, VA=g.VA,
                             shadow_EUR_per_t=shadow if m == 'single' else float('nan')))
T = pd.DataFrame(rows); T.to_csv(R/'table_carbon_controls.csv', index=False)
pd.set_option('display.width', 250)
print(T.round(3).to_string(index=False))
