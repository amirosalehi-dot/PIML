"""Optional separate track. Requires pandas and openpyxl."""
from pathlib import Path
import pandas as pd
p=Path(__file__).parent
d=pd.read_excel(p/'experiment_polymer_data.xlsx')
cols=['Tg_K','Tm_K','Td_K']
print('Rows, columns', d.shape,'Distinct strings',d.PSMILES.nunique())
print('Complete triples',len(d.dropna(subset=cols)))
print('Distinct Tg strings', d.dropna(subset=['Tg_K']).PSMILES.nunique())
d.count().rename('nonmissing').to_csv(p/'column_counts.csv')
d[cols].describe().to_csv(p/'thermal_stats.csv')
