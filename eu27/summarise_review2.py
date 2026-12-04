"""Second-review summary (single-level planner, Reference policy unless stated): plan designs with value added forgone
split by water-reuse availability; sensitivity of the targeting result (no reliability rows, uniform penalty, river-basin
group targeting, demand band 2%); irrigation-only effect, reliability duals and CO2 duals from diagnostics_awm.py.
Writes results/table_review2_designs.csv, table_review2_sensitivity.csv, table_review2_diag.csv."""
from pathlib import Path
import pandas as pd

R = Path(__file__).resolve().parent/'results'
X = R/'crosseval'
A = 'costeff_YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_'
F = {  # name -> file stem after the common prefix
    'NA': 'BASIN0_CO2CAP_POWER0_PRDRY0', 'BQ-U': 'BASIN1_CO2CAP_POWER0_PRDRY0', 'BQ-T': 'BASIN1_CO2CAP_POWER0_PRDRY0_TARGET2',
    'BQ-T50 (all countries)': 'PRDRY0_BASIN1_CO2CAP_POWER0_TARGET2_FRAGMULT1.6667',
    'BQ-T50ES (old)': 'BASIN1_CO2CAP_POWER0_PRDRY0_TARGET1_FRAGMULT1.6667',
    'BQ-U50': 'BASIN1_CO2CAP_POWER0_PRDRY0_IRR_CAP1.6667', 'BQ-T, 50% national and fragment': 'PRDRY0_BASIN1_CO2CAP_POWER0_TARGET2_IRR_CAP1.6667',
    'NA cap': 'BASIN0_CO2CAP_POWER0.8138_PRDRY0', 'BQ-U cap': 'BASIN1_CO2CAP_POWER0.8138_PRDRY0',
    'BQ-T cap': 'BASIN1_CO2CAP_POWER0.8138_PRDRY0_TARGET2', 'BQ-T50 cap': 'PRDRY0_BASIN1_CO2CAP_POWER0.8138_TARGET2_FRAGMULT1.6667',
}
def load(stem, prefix=A):
    d = pd.read_csv(X/f'{prefix}{stem}.csv'); d = d[d.model == 'single']
    return d.groupby(['scenario', 'water'])[['irrigation', 'irr_cost', 'VA', 'exc_basin']].sum()
def summ(d, ref):
    reuse = d.index.get_level_values('water').isin(['reuse', 'both'])
    out = dict(n=len(d), irrigation=d.irrigation.mean()/1e3, cost=d.irr_cost.mean()/1e3, exceedance=d.exc_basin.mean()/1e3)
    if ref is not None:
        dv = (ref.VA-d.VA).dropna()
        reuse = dv.index.get_level_values('water').isin(['reuse', 'both'])
        out |= dict(avoided=(ref.exc_basin-d.exc_basin).mean()/1e3, VA_forgone=dv.mean(),
                    VA_forgone_reuse=dv[reuse].mean(), VA_forgone_noreuse=dv[~reuse].mean())
    return out
rows = []
for name, stem in F.items():
    d = load(stem); ref = load(F['NA cap'] if name.endswith(' cap') else F['NA'])
    rows.append(dict(design=name, **summ(d, None if name in ('NA', 'NA cap') else ref)))
D = pd.DataFrame(rows); D.to_csv(R/'table_review2_designs.csv', index=False)
# per-scenario targeting cut
u, t = load(F['BQ-U']), load(F['BQ-T'])
cut = 100*(1-t.irrigation/u.irrigation)
# sensitivities (spread vs targeted, VA forgone vs matching NA)
S = {'no reliability rows': ('PRDRY0_BASIN0_CO2CAP_POWER0_CHANCE0', 'PRDRY0_BASIN1_CO2CAP_POWER0_CHANCE0', 'PRDRY0_BASIN1_CO2CAP_POWER0_CHANCE0_TARGET2', A),
     'uniform penalty': ('PRDRY0_BASIN0_CO2CAP_POWER0_PEN_UNIFORM1', 'PRDRY0_BASIN1_CO2CAP_POWER0_PEN_UNIFORM1', 'PRDRY0_BASIN1_CO2CAP_POWER0_PEN_UNIFORM1_TARGET2', A),
     'river-basin-group targeting': ('BASIN0_CO2CAP_POWER0_PRDRY0', 'BASIN1_CO2CAP_POWER0_PRDRY0', 'PRDRY0_BASIN1_CO2CAP_POWER0_TARGET2_TGTGROUP1', A),
     'demand band 2%': ('PRDRY0_BASIN0_CO2CAP_POWER0', 'PRDRY0_BASIN1_CO2CAP_POWER0', 'PRDRY0_BASIN1_CO2CAP_POWER0_TARGET2',
                        'costeff_YEAR2030_EFLOW1_DELTA0.02_CAPBOUND1_DESIGN2_CO2CAP1_')}
rows = []
for name, (na_, u_, t_, pre) in S.items():
    na, uu, tt = load(na_, pre), load(u_, pre), load(t_, pre)
    for lab, d in (('spread', uu), ('targeted', tt)):
        rows.append(dict(sensitivity=name, design=lab, **summ(d, na)))
Sx = pd.DataFrame(rows); Sx.to_csv(R/'table_review2_sensitivity.csv', index=False)
# diagnostics
G = R/'diag'
DG = {'BQ-U': 'diag_YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_PRDRY0_BASIN1_CO2CAP_POWER0',
      'BQ-T': 'diag_YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_PRDRY0_BASIN1_CO2CAP_POWER0_TARGET2',
      'BQ-T50': 'diag_YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_PRDRY0_BASIN1_CO2CAP_POWER0_TARGET2_FRAGMULT1.6667',
      'BQ-U cap': 'diag_YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_PRDRY0_BASIN1_CO2CAP_POWER0.8138',
      'BQ-T cap': 'diag_YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_PRDRY0_BASIN1_CO2CAP_POWER0.8138_TARGET2'}
rows = []
for name, stem in DG.items():
    d = pd.read_csv(G/f'{stem}.csv')
    rows.append(dict(design=name, irr=d.irr.mean()/1e3, irr_only_avoided=(d.exc_noirr-d.exc).mean()/1e3,
                     irr_only_hit=((d.exc_noirr-d.exc).mean())/d.irr.mean(), dual_co2_EUR_t=d.dual_co2.mean(),
                     dual_power_EUR_t=d.dual_power.mean() if 'dual_power' in d else float('nan'),
                     chance_dual_ES_noreuse=d[d.water.isin(['none', 'desal'])].chance_dualsum_ES.mean(),
                     chance_dual_ES_reuse=d[d.water.isin(['reuse', 'both'])].chance_dualsum_ES.mean()))
DGt = pd.DataFrame(rows); DGt.to_csv(R/'table_review2_diag.csv', index=False)
pd.set_option('display.width', 250)
print(D.round(3).to_string(index=False)); print('cut per scenario:', cut.round(1).to_dict())
print(Sx.round(3).to_string(index=False)); print(DGt.round(3).to_string(index=False))
