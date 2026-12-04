"""Shadow price of the power-sector CO2 cap in the single-level (leader) problem, and the embodied power CO2 of the
efficient irrigation adopted. Same arguments as model_eu.py (needs CO2CAP_POWER > 0). The cap is the last row of
base_constraints when CAPBOUND=1. Prints and writes results/co2_shadow_<tag>.csv."""
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.optimize import linprog
import model_eu as M

assert M.CO2CAP_POWER and M.CAPBOUND
IRR = M.tech['name'] == 'IRR'

def one(sc):
    A, b, bnd = M.base_constraints(sc)
    r = linprog(-M.C_UP, A_ub=A, b_ub=b, bounds=bnd, method='highs')
    if r.status != 0:
        return None
    t = r.x[M.iz:M.iz+M.K]
    return dict(scenario=sc['scenario'], water=sc['transfer'],
                shadow_EUR_per_t=-r.ineqlin.marginals[-1]*1e3,                  # bn EUR per Mt -> EUR per t
                cap_slack_Mt=float(r.ineqlin.residual[-1]),
                irr_saved=float(-(M.tech['dw']*t)[IRR].sum()),
                irr_power_CO2_Mt=float((M.g_pow_z*t)[IRR].sum()),
                power_CO2_Mt=float(M.g_pow@r.x[M.iy:M.iy+M.nE]+M.g_pow_z@t+M.gP@M.cst))

if __name__ == '__main__':
    tag = '_'.join(a.replace('=', '') for a in sys.argv[1:] if not a.startswith('JOBS'))
    with ProcessPoolExecutor(int(M.JOBS)) as ex:
        rows = [r for r in ex.map(one, M.scenarios()) if r]
    df = pd.DataFrame(rows); df.to_csv(M.OUT/f'co2_shadow_{tag}.csv', index=False)
    print(df.drop(columns=['scenario', 'water']).mean().round(3).to_string())
