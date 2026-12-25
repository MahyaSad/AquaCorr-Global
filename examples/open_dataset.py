"""
Open the matchup table and select data for an analysis.

    python examples/open_dataset.py aquacorr_matchups.parquet

Download the file first from https://doi.org/10.5281/zenodo.21927415
"""
import sys

import pandas as pd

columns = ['site_id', 'source', 'lat', 'lon', 'date_satellite', 'sensor', 'passed_qc', 'coord_centroid', 'chla_value', 'chla_srcflag', 'rrs_483', 'rrs_561', 'rrs_655', 'rrs_865']
t = pd.read_parquet(sys.argv[1], columns=columns)
print(f'{len(t):,} matchups at {t.site_id.nunique():,} sites')

# chlorophyll-a for Landsat 8 that passed the quality checks, without lake center positions
x = t[(t.sensor == 'L8') & t.passed_qc.astype(bool) & (t.coord_centroid == 0) & t.chla_value.notna()].copy()
print(f'{len(x):,} Landsat 8 matchups with chlorophyll-a')

# decode the information of the source databases
flag = x.chla_srcflag.to_numpy()
x['method_class'] = flag & 0b11              # 0 unknown, 1 extraction, 2 in vivo, 3 curated
x['aquamatch_tier'] = (flag >> 2) & 0b11     # 0 not applicable, 1 restrictive, 2 narrowed, 3 inclusive
x['recommended'] = (flag >> 9) & 1
print(x.groupby('method_class').chla_value.describe().round(2))
