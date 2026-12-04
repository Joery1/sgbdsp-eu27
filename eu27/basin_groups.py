"""River-basin groups for the RBD-level targeting test (TGTGROUP=1): each basin-country fragment is assigned to the main
river named in its EEA sub-basin label ('Ebro main - Medium - Gallego' -> Ebro; 'Jucar coastal: 1' -> Jucar), with
Spanish tributary sub-basins mapped to their main river. An approximation of River Basin Districts. Writes
results/basins/fragment_river_groups.csv."""
from pathlib import Path
import pandas as pd

R = Path(__file__).resolve().parent/'results'/'basins'
fq = pd.read_csv(R/'fragment_quarter_coefficients.csv')
n = fq.groupby('frag').agg(name=('SUB_BASIN', 'first'), country=('country', 'first'))
g = n.name.str.strip().str.replace(r'\s+(main|coastal).*$', '', regex=True).str.replace(r':.*$', '', regex=True)
TRIB = {'Segre': 'Ebro', 'Jalon': 'Ebro', 'Pisuerga': 'Duero', 'Esla': 'Duero', 'Henares': 'Tajo', 'Minho and Lima': 'Mino'}
g = g.replace(TRIB)
out = n.assign(group=n.country+'|'+g).reset_index()[['frag', 'country', 'name', 'group']]
out.to_csv(R/'fragment_river_groups.csv', index=False)
print(out.group.nunique(), 'groups;', out[out.country == 'ES'].group.value_counts().to_dict())
