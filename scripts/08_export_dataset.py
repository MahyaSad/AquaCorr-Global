"""
Step 8. Write the files of the Zenodo release.

    python scripts/08_export_dataset.py

work/release/aquacorr_matchups.parquet     GeoParquet (EPSG:4326), sorted by site_id, row groups of 128,000 rows, ZSTD
work/release/aquacorr_matchups.csv.gz      the same table as compressed CSV
work/release/aquacorr_rrs_spectra.zarr     harmonized bands, water quality and flags as site x observation arrays
work/release/aquacorr_metadata.json        counts, bit layout of the source flags and checksums

In the Zarr archive the second axis is a running number of the observations at a site, sorted by date. time_ns holds the date (nanoseconds
since 1970-01-01, -1 = empty).
"""
import hashlib
import json

import geopandas as gpd
import numpy as np
import pandas as pd
import zarr

from common import BANDS, PARAMS, config, folder

FLAGS = ['flag_negative_rrs', 'flag_high_cv', 'flag_insufficient_pixels', 'flag_high_sza', 'flag_acolite', 'passed_qc']
SITES = 2000      # sites in one Zarr chunk
SRCFLAG = {'bits 0-1': 'method_class', 'bits 2-3': 'quality_tier', 'bits 4-5': 'fraction', 'bits 6-7': 'depth_type', 'bit 8': 'outlier', 'bit 9': 'recommended'}


def harmonized(t, band):
    """One column for a band, whatever the wavelength of the sensor is."""
    out = pd.Series(np.nan, index=t.index)
    for sensor, b in BANDS.items():
        x = t.sensor == sensor
        if band in b and x.any():
            out[x] = t.loc[x, f'rrs_{b[band]}']
    return out


def write_zarr(t, path):
    t = t.sort_values(['site_id', 'date_satellite', 'sensor', 'scene_id'], ignore_index=True)
    sites, row = np.unique(t.site_id.astype(str), return_inverse=True)
    col = t.groupby(row).cumcount().values
    shape, chunks = (len(sites), col.max() + 1), (min(SITES, len(sites)), int(col.max() + 1))
    data = {f'rrs_{b}': harmonized(t, b).astype('f4') for b in ('coastal', 'blue', 'green', 'red', 'nir', 'swir1', 'swir2')}
    data |= {p.lower(): t[f'{p.lower()}_value'].astype('f4') for p in PARAMS}
    data |= {f: t[f].astype('i1') for f in [*FLAGS, 'coord_centroid']}
    data |= {f: t[f].astype('i4') for f in t.columns if f.endswith('_srcflag')}
    data['sensor'] = t.sensor.map({s: i for i, s in enumerate(BANDS, 1)}).astype('i1')
    data['time_ns'] = pd.Series(pd.to_datetime(t.date_satellite).values.astype('datetime64[ns]').astype('i8'))
    root = zarr.open_group(str(path), mode='w', zarr_format=2)
    root.attrs.update(title='AquaCorr-Global: site x observation arrays', sensor='0 empty, ' + ', '.join(f'{i} {s}' for i, s in enumerate(BANDS, 1)), srcflag=SRCFLAG,
                      rrs_units='sr-1', time_ns='nanoseconds since 1970-01-01, -1 = empty')

    def add(name, values, dims, fill, size, chunk):
        a = root.create_array(name, shape=size, chunks=chunk, dtype=values.dtype, fill_value=fill)
        a.attrs['_ARRAY_DIMENSIONS'] = dims
        return a
    add('site', sites.astype('U'), ['site'], '', (len(sites),), (len(sites),))[:] = sites.astype('U')
    order = np.arange(shape[1], dtype='i4')
    add('obs', order, ['obs'], 0, (shape[1],), (shape[1],))[:] = order
    for name, v in data.items():
        v = v.values
        fill = float('nan') if v.dtype.kind == 'f' else -1 if name == 'time_ns' else 0
        a = add(name, v, ['site', 'obs'], fill, shape, chunks)
        for s in range(0, shape[0], SITES):      # one chunk after the other, so the full array is never in memory
            x = (row >= s) & (row < s + SITES)
            block = np.full((min(SITES, shape[0] - s), shape[1]), fill, dtype=v.dtype)
            block[row[x] - s, col[x]] = v[x]
            a[s:s + SITES] = block
    zarr.consolidate_metadata(str(path))
    print(f'Zarr: {shape[0]:,} sites x {shape[1]:,} observations')


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        while x := f.read(1 << 22):
            h.update(x)
    return h.hexdigest()


def main():
    c = config()
    out = folder(c, 'release')
    t = pd.read_parquet(folder(c, 'matchups') / 'matchups_flagged.parquet').sort_values(['site_id', 'date_satellite'], ignore_index=True)
    g = gpd.GeoDataFrame(t, geometry=gpd.points_from_xy(t.lon, t.lat), crs='EPSG:4326')
    g.to_parquet(out / 'aquacorr_matchups.parquet', compression='zstd', row_group_size=128_000, index=False)
    t.to_csv(out / 'aquacorr_matchups.csv.gz', index=False)
    write_zarr(t, out / 'aquacorr_rrs_spectra.zarr')
    meta = {'title': 'AquaCorr-Global', 'license': 'CC-BY-4.0', 'matchups': len(t), 'sites': int(t.site_id.nunique()), 'passed_qc': int(t.passed_qc.sum()),
            'first_day': t.date_satellite.min(), 'last_day': t.date_satellite.max(), 'matchups_by_sensor': t.sensor.value_counts().sort_index().to_dict(),
            'matchups_by_source': t.source.value_counts().to_dict(), 'values_by_parameter': {p: int(t[f'{p.lower()}_value'].notna().sum()) for p in PARAMS},
            'atmospheric_correction': 'ACOLITE, generic distribution, commit 99f332c (2025-05-08), Dark Spectrum Fitting', 'rrs_units': 'sr-1', 'srcflag_bits': SRCFLAG,
            'md5': {f: md5(out / f) for f in ('aquacorr_matchups.parquet', 'aquacorr_matchups.csv.gz')}}
    (out / 'aquacorr_metadata.json').write_text(json.dumps(meta, indent=2))
    print(f'{len(t):,} matchups saved in {out}')


if __name__ == '__main__':
    main()
