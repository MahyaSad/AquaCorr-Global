"""
Runs the steps that need no account (1, 6, 7 and 8) on small made-up files and checks the results.

    python tests/test_pipeline.py
"""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import netCDF4
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'scripts'))
from common import BANDS      # noqa: E402

FULL = {'L8': 'L8_OLI', 'S2A': 'S2A_MSI'}


def scene(folder, sensor, day, time, lat0, lon0, tile, value, step, uneven=False):
    """A corrected scene of 120 x 120 pixels. value: surface reflectance of each band."""
    y, m, d = day.split('-')
    f = folder / f'{y}_{m}' / f'{FULL[sensor]}_{y}_{m}_{d}_{time.replace(":", "_")}_{tile}_L2R.nc'
    f.parent.mkdir(parents=True, exist_ok=True)
    with netCDF4.Dataset(f, 'w') as n:
        n.createDimension('y', 120)
        n.createDimension('x', 120)
        n.setncatts({'sza': 35., 'vza': 3., 'raa': 100., 'isodate': f'{day}T{time}.123Z'})
        la, lo = np.meshgrid(lat0 - np.arange(120) * step, lon0 + np.arange(120) * step, indexing='ij')
        for k, v in {'lat': la, 'lon': lo, **{f'rhos_{nm}': np.full((120, 120), value * (1 + i / 10)) for i, nm in enumerate(BANDS[sensor].values())}}.items():
            if uneven and k.startswith('rhos'):
                v[:, ::2] *= 3
            n.createVariable(k, 'f8' if k in ('lat', 'lon') else 'f4', ('y', 'x'), zlib=True)[:] = v


def make_input(p):
    am = ['MonitoringLocationIdentifier', 'lat', 'lon', 'ActivityStartDate', 'harmonized_value', 'tier', 'depth_flag', 'harmonized_discrete_depth_value']
    pd.DataFrame([['A', 40.99001, -89.99, '2015-06-01', 10, 0, 1, .5], ['A', 40.99001, -89.99, '2015-06-01', 30, 1, 1, 5],      # the restrictive value counts
                  ['B', 40.98, -89.98, '2015-06-01', 4, 1, 1, 1], ['B2', 40.980004, -89.98, '2015-06-01', 6, 1, 1, 2],          # same rounded place: mean
                  ['OUT', 41.05, -89.99, '2015-06-01', 5, 1, 0, None], ['FAR', 60, -89.99, '2015-06-01', 5, 1, 0, None]], columns=am).to_csv(p / 'chla.csv', index=False)
    pd.DataFrame([['B', 40.98, -89.98, '2015-06-01', 1.5, 2, 0, None]], columns=am).to_csv(p / 'sdd.csv', index=False)
    cl = ['MonitoringLocationIdentifierCor', 'lat', 'lon', 'ActivityStartDate', 'CuratedResultMeasureValue', 'CuratedConstituent', 'ResultAnalyticalMethod.MethodName', 'CuratedSampleFraction', 'OutlierFlag']
    pd.DataFrame([['R', 40.97, -89.97, '2015-06-01', 12, 'Chlorophyll', 'EPA 445.0 fluorometric', 'Total', 'not_flagged'],
                  ['V', 40.96, -89.96, '2015-06-01', 9, 'Chlorophyll', 'YSI sonde', 'Unknown', 'potential outlier']], columns=cl).to_csv(p / 'cl_chla.csv', index=False)
    pd.DataFrame([['R', 40.97, -89.97, '2015-06-01', 20, 'Total suspended solids (Total)', 'SM 2540 D', 'Total', 'not_flagged'],
                  ['R', 40.97, -89.97, '2015-06-01', 8, 'Turbidity (Total)', 'EPA 180.1', 'Total', 'not_flagged']], columns=cl).to_csv(p / 'cl_tss.csv', index=False)
    pd.DataFrame([['R', 40.97, -89.97, '2015-06-01', 3, 'TOC', 'SM 5310', 'Total', 'not_flagged']], columns=cl).to_csv(p / 'cl_toc.csv', index=False)
    pd.DataFrame({'SiteID': ['B', '8348'], 'lat': [40.98, 40.95], 'long': [-89.98, -89.95], 'date_unity': ['2015-06-01 16:20:00+00:00', '2015-06-01 16:20:00+00:00'], 'chl_a': [8, None], 'doc': [None, None],
                  'secchi': [None, 2.5], 'tss': [None, None]}).to_csv(p / 'aquasat.csv', index=False)
    pd.DataFrame({'latitude': [40.945] * 2, 'longitude': [-89.945] * 2, 'datetime': ['2015-06-01 10:00:00', '2015-06-01 12:00:00'], 'chlorophyll_a_mg_m3': [1, 3]}).to_csv(p / 'seabass.csv', index=False)
    pd.DataFrame({'site_id': ['GLORIA_1'], 'lat': [-10.], 'lon': [100.], 'date': ['2019-07-04 03:00:00'], 'parameter': ['aCDOM440'], 'value': [.4]}).to_csv(p / 'gloria.csv', index=False)
    pd.DataFrame({'site_id': ['Q'], 'lat': [-10.0005], 'lon': [100.0005], 'date': ['2019-07-04'], 'parameter': ['DOC'], 'value': [7.]}).to_csv(p / 'caravan.csv', index=False)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        make_input(p)
        work = p / 'work'
        scene(work / 'L2R', 'L8', '2015-06-01', '16:40:01', 41., -90., '024031', .0314159, .0005)
        scene(work / 'L2R', 'S2A', '2019-07-04', '03:25:41', -9.995, 99.995, 'T47LQL', .01, .0001, uneven=True)
        (p / 'config.yml').write_text(yaml.safe_dump({'work': str(work), 'acolite': '', 'insitu': {
            'aquamatch': {'Chla': str(p / 'chla.csv'), 'SDD': str(p / 'sdd.csv')}, 'chemlotus': {'Chla': str(p / 'cl_chla.csv'), 'TSS_Turbidity': str(p / 'cl_tss.csv'), 'TOC': str(p / 'cl_toc.csv')},
            'aquasat_v1': str(p / 'aquasat.csv'), 'seabass': str(p / 'seabass.csv'), 'gloria': str(p / 'gloria.csv'), 'caravan_qual': str(p / 'caravan.csv')}}))
        for s in ('01_harmonize_insitu', '06_build_matchups', '07_add_source_flags', '08_export_dataset'):
            r = subprocess.run([sys.executable, str(ROOT / 'scripts' / f'{s}.py')], env={**os.environ, 'AQUACORR_CONFIG': str(p / 'config.yml')}, capture_output=True, text=True)
            print(r.stdout, r.stderr[-2000:])
            assert r.returncode == 0, s

        i = pd.read_parquet(work / 'insitu/insitu.parquet').set_index(['site_id', 'parameter'])
        assert i.value['A', 'Chla'] == 10 and i.quality_tier['A', 'Chla'] == 'C' and i.n_samples['A', 'Chla'] == 2 and i.n_depths['A', 'Chla'] == 2
        assert i.value['B', 'Chla'] == 6 and i.source['B', 'Chla'] == 'AquaMatch,AquaSat_v1' and i.n_stations['B', 'Chla'] == 3      # mean of 4, 6 and 8, all tier D
        assert 'FAR' not in i.index.get_level_values(0)

        import geopandas as gpd
        t = gpd.read_parquet(work / 'release/aquacorr_matchups.parquet').set_index('site_id')
        assert t.crs.to_epsg() == 4326 and 'OUT' not in t.index      # a site outside the scene is not matched with the nearest border pixel
        a = t.loc['A']
        assert a.sensor == 'L8' and a.overpass_utc == '16:40:01' and a.passed_qc and a.window_valid_pixels == 9
        assert abs(a.rrs_443 - .01) < 1e-6 and abs(a.rrs_561 - .012) < 1e-6      # surface reflectance divided by pi
        assert t.flag_high_cv['Q'] and not t.passed_qc['Q'] and t.sensor['Q'] == 'S2A' and t.doc_value['Q'] == 7
        f = t.chla_srcflag
        assert f['A'] == 1 << 2 | 1 << 6 | 1 << 9 and f['B'] == 2 << 2 | 1 << 6 and f['R'] == 1 | 2 << 4 | 1 << 9 and f['V'] == 2 | 3 << 4 | 1 << 8 and f['SB_0'] == 3
        assert t.turbidity_value['R'] == 8 and t.turbidity_srcflag['R'] == 2 | 2 << 4 and t.tss_srcflag['R'] == 1 | 2 << 4 | 1 << 9
        assert t.coord_centroid['AQSAT_8348'] == 1 and t.coord_centroid.sum() == 1

        import xarray as xr
        z = xr.open_zarr(work / 'release/aquacorr_rrs_spectra.zarr')
        k = list(z.site.values).index('A')
        assert abs(float(z.rrs_green[k, 0]) - .012) < 1e-6 and float(z.chla[k, 0]) == 10 and int(z.time_ns[k, 0]) == pd.Timestamp('2015-06-01').value
        assert len(pd.read_csv(work / 'release/aquacorr_matchups.csv.gz')) == len(t)
    print('ALL TESTS PASSED')


if __name__ == '__main__':
    main()
