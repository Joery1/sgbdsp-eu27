"""Numbers quoted in the AWM (single-level) manuscript, recomputed from the result files. Prints key = value lines and
writes results/facts_awm.csv."""
from pathlib import Path
import pandas as pd

R = Path(__file__).resolve().parent/'results'
P = 'YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_'
F = {}
def put(k, v): F[k] = v

# detection (own rule, single-level) at theta 0.2/0.4/0.6
for th, x in ((0.2, '_THETA0.2'), (0.4, ''), (0.6, '_THETA0.6')):
    s = lambda tag: (lambda d: d[(d.model == 'single') & d.feasible].exp_shortage.mean()/1e3)(pd.read_csv(R/f'scenario_results_{P}{tag}{x}.csv'))
    na, nq, bq = s('BASIN0_CO2CAP_POWER0_PRDRY0'), s('BASIN0_CO2CAP_POWER0_PRDRY0_NATQ1'), s('BASIN1_CO2CAP_POWER0_PRDRY0')
    put(f'det_theta{th}_NA', na); put(f'det_theta{th}_NQ', nq); put(f'det_theta{th}_BQ', bq)
    put(f'det_theta{th}_missed_NA_pct', 100*(1-na/bq)); put(f'det_theta{th}_missed_NQ_pct', 100*(1-nq/bq))
# cross evaluation, single, both policies; fixed-plan decomposition
x = pd.read_csv(R/'table_natq_crosseval.csv', keep_default_na=False)
for pol, tag in (('Ref', 'ref'), ('Power CO2 cap', 'cap')):
    for plan in ('NA', 'NQ', 'BQ'):
        r = x[(x.policy == pol) & (x.solution == 'single') & (x.plan == plan)].iloc[0]
        for k in ('eval_NA', 'eval_NQ', 'eval_BQ', 'ES_BQ', 'irrigation', 'VA'):
            put(f'cx_{tag}_{plan}_{k}', r[k])
        put(f'cx_{tag}_{plan}_seasonal_pp', 100*(r.eval_NQ-r.eval_NA)/r.eval_BQ); put(f'cx_{tag}_{plan}_spatial_pp', 100*(r.eval_BQ-r.eval_NQ)/r.eval_BQ)
    g = lambda p: F[f'cx_{tag}_{p}_eval_BQ']
    put(f'cx_{tag}_gap', g('NA')-g('BQ')); put(f'cx_{tag}_gap_pct', 100*(g('NA')-g('BQ'))/g('BQ'))
    put(f'cx_{tag}_NQ_recovers_pct', 100*(g('NA')-g('NQ'))/(g('NA')-g('BQ')))
    put(f'cx_{tag}_ES_gap', F[f'cx_{tag}_NA_ES_BQ']-F[f'cx_{tag}_BQ_ES_BQ'])
# baseline exceedance (no plan) under BQ rule
b = pd.read_csv(R/'analysis_BASIN1.txt', sep='\t', header=None) if False else None
# country exceedance of single BQ plan (Ref)
c = pd.read_csv(R/'crosseval'/f'costeff_{P}BASIN1_CO2CAP_POWER0_PRDRY0.csv')
c = c[c.model == 'single'].groupby('country').exc_basin.mean()/1e3
for k in ('ES', 'PT', 'IT', 'GR', 'CY', 'NL'): put(f'exc_single_BQ_{k}', c[k])
put('exc_single_BQ_ES_share_pct', 100*c['ES']/c.sum())
pd.Series(F).to_csv(R/'facts_awm.csv', header=['value'])
for k, v in F.items(): print(f'{k} = {v:.3f}')
