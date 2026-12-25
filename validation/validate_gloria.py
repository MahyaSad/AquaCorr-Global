"""
Comparison of ACOLITE and of the land-optimized surface reflectance products with the GLORIA field spectra (Section 3.3 of the paper).

    python validation/validate_gloria.py points      writes gloria_points.csv for land_reflectance_at_gloria.js
    python validation/validate_gloria.py             after both CSV files of the Earth Engine script are in the folder "gloria_land"

The same samples are used for both products:
  1. Image and field spectrum are from the same day. Of several spectra at one place, the one nearest in time to the image counts.
  2. The quality flag of the land product reports clear water at the point (Landsat QA_PIXEL, Sentinel-2 scene classification).
  3. Reflectance is divided by pi. The field spectrum is averaged with a Gaussian of the width of each band.
  4. Both products have a value in the blue, green and red band at the point. No difficult sample is removed.

Output in work/validation: pairs.csv, statistics.csv and scatter.png
"""
import re
import sys
from pathlib import Path

import netCDF4
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'scripts'))
from common import BANDS, RESOLUTION, VISIBLE, config, folder, nearest_pixel, scene_files      # noqa: E402

# width (nm) of the blue, green and red band
WIDTH = {'L5': (66, 81, 67), 'L7': (71, 80, 59), 'L8': (60, 57, 37), 'L9': (60, 57, 37), 'S2A': (66, 36, 31), 'S2B': (66, 36, 31)}
SENSOR = {'LT05': 'L5', 'LE07': 'L7', 'LC08': 'L8', 'LC09': 'L9'}
GROUPS = {'All sensors': list(BANDS), 'Landsat 5': ['L5'], 'Landsat 7': ['L7'], 'Landsat 8': ['L8'], 'Landsat 9': ['L9'], 'Sentinel-2': ['S2A', 'S2B']}


def field_data(c):
    """Place, time and spectrum of the GLORIA samples."""
    meta = pd.read_csv(c['validation']['gloria_metadata'], low_memory=False)
    rrs = pd.read_csv(c['validation']['gloria_rrs'], low_memory=False)
    g = meta.merge(rrs, on='GLORIA_ID', suffixes=('', '_rrs')).dropna(subset=['Latitude', 'Longitude', 'Date_Time_UTC']).drop_duplicates('GLORIA_ID').copy()
    g['field_time'] = pd.to_datetime(g.Date_Time_UTC, format='mixed')
    g['day'] = g.field_time.dt.strftime('%Y%m%d')
    g['lat5'], g['lon5'] = (g.Latitude * 1e5).round().astype(int), (g.Longitude * 1e5).round().astype(int)
    return g


def scene_key(image_id):
    """(sensor, day, path and row or tile) of an Earth Engine image name."""
    if m := re.search(r'(L[TEC]0[5789])_(\d{6})_(\d{8})', image_id):
        return SENSOR[m[1]], m[3], m[2]
    m = re.match(r'(\d{8})T\d{6}_\w+_(T\w{5})$', image_id)
    return ('S2', m[1], m[2]) if m else None


def make_pairs(c):
    land = pd.concat([pd.read_csv(f, dtype={'day': str}) for f in sorted(Path(c['validation']['land_reflectance']).glob('*.csv'))], ignore_index=True)
    land = land[(land.clear == 1) & (land.water == 1)].dropna(subset=VISIBLE)
    files = {}
    for sensor, day, f in scene_files([folder(c, 'L2R')]):
        files[sensor[:2] if sensor[0] == 'S' else sensor, day.replace('-', ''), f.stem.split('_')[-2]] = sensor, f
    rows = []
    for image, q in land.groupby('image_id'):
        if scene_key(image) not in files:
            continue
        sensor, f = files[scene_key(image)]
        with netCDF4.Dataset(f) as d:
            for r in q.itertuples():
                p = nearest_pixel(d['lat'], d['lon'], r.lat, r.lon, max_m=RESOLUTION[sensor] * 1.5)
                if p:
                    v = [float(np.ma.filled(d[f'rhos_{BANDS[sensor][b]}'][p], np.nan)) / np.pi for b in VISIBLE]
                    rows.append([image, sensor, r.day, r.time, round(r.lat * 1e5), round(r.lon * 1e5), *v, *(getattr(r, b) / np.pi for b in VISIBLE)])
    names = [f'{s}_{b}' for s in ('acolite', 'land') for b in VISIBLE]
    p = pd.DataFrame(rows, columns=['image', 'sensor', 'day', 'image_time', 'lat5', 'lon5', *names]).dropna()
    g = field_data(c)
    p = p.merge(g[['GLORIA_ID', 'field_time', 'day', 'lat5', 'lon5']], on=['day', 'lat5', 'lon5'])
    p['hours'] = (pd.to_datetime(p.image_time) - p.field_time).dt.total_seconds().abs() / 3600
    p = p[p.hours <= 24].sort_values('hours').drop_duplicates(['image', 'day', 'lat5', 'lon5'])
    # overlapping scenes of the same sensor and day are one sample
    p = p.groupby(['GLORIA_ID', 'sensor'], as_index=False).agg({**{n: 'mean' for n in names}, 'hours': 'min', 'image': 'first', 'lat5': 'first', 'lon5': 'first'})
    cols = [x for x in g if re.fullmatch(r'Rrs_\d+', x)]
    wl, spectra = np.array([int(x[4:]) for x in cols], float), g.set_index('GLORIA_ID')[cols]
    for k, b in enumerate(VISIBLE):
        p[f'gloria_{b}'] = [band_mean(spectra.loc[i].values.astype(float), wl, BANDS[s][b], WIDTH[s][k]) for i, s in zip(p.GLORIA_ID, p.sensor)]
    return p.dropna()


def band_mean(spectrum, wl, center, width):
    """The field spectrum seen by one satellite band, if at least 95% of the band is covered."""
    s = width / 2.3548
    w = np.exp(-.5 * ((wl - center) / s) ** 2) / (np.sqrt(2 * np.pi) * s)
    ok = np.isfinite(spectrum)
    return (spectrum[ok] * w[ok]).sum() / w[ok].sum() if w[ok].sum() >= .95 else np.nan


def score(p, product, band):
    """R2, median absolute percentage error, median difference and RMSE."""
    x, y = p[f'{product}_{band}'].values, p[f'gloria_{band}'].values
    return np.corrcoef(x, y)[0, 1] ** 2, 100 * np.median(np.abs(x - y) / y), np.median(x - y), np.sqrt(np.mean((x - y) ** 2))


def angle(p, product):
    """Median angle (degrees) between the satellite and the field spectrum in the three bands."""
    a, b = (p[[f'{s}_{x}' for x in VISIBLE]].values for s in (product, 'gloria'))
    cos = (a * b).sum(1) / np.linalg.norm(a, axis=1) / np.linalg.norm(b, axis=1)
    return np.median(np.degrees(np.arccos(np.clip(cos, -1, 1))))


def statistics(p):
    rows = []
    for name, sensors in GROUPS.items():
        q = p[p.sensor.isin(sensors)]
        if len(q) < 10:
            continue
        for product in ('acolite', 'land'):
            a = angle(q, product)
            for b in VISIBLE:
                r2, error, bias, rmse = score(q, product, b)
                rows.append(dict(group=name, product=product, band=b, samples=len(q), images=q.image.nunique(), R2=round(r2, 3), error_percent=round(error, 1),
                                 median_difference=round(bias, 5), RMSE=round(rmse, 5), spectral_angle=round(a, 1)))
    return pd.DataFrame(rows)


def scatter(p, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 5), sharex='col', sharey='col', layout='constrained')
    for row, (product, title) in zip(axes, (('acolite', 'ACOLITE'), ('land', 'Land-optimized products'))):
        for ax, b in zip(row, VISIBLE):
            x, y = p[f'gloria_{b}'], p[f'{product}_{b}']
            top = max(x.quantile(.995), p[f'acolite_{b}'].quantile(.995), p[f'land_{b}'].quantile(.995))
            ax.plot([0, top], [0, top], color='0.6', lw=.8, zorder=1)
            for sensors, color, marker, label in ((GROUPS['Sentinel-2'], '#009E73', 'D', 'Sentinel-2'), (['L8', 'L9'], '#0072B2', 'o', 'Landsat 8, 9'), (['L7'], '#E69F00', '^', 'Landsat 7'), (['L5'], '#7B3294', 's', 'Landsat 5')):
                k = p.sensor.isin(sensors)
                ax.scatter(x[k], y[k], s=5, color=color, marker=marker, alpha=.6, lw=0, label=label, zorder=2)
            r2, error, *_ = score(p, product, b)
            ax.set(xlim=(0, top), ylim=(min(0, p[f'acolite_{b}'].min(), p[f'land_{b}'].min()), top))
            ax.set_title(f'{title}, {b}\nR² = {r2:.2f}, error = {error:.0f}%', fontsize=8, loc='left')
            ax.tick_params(labelsize=7)
    fig.supxlabel('GLORIA field Rrs (sr$^{-1}$)', fontsize=8)
    fig.supylabel('Satellite Rrs (sr$^{-1}$)', fontsize=8)
    h, names = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, names, loc='outside lower center', ncols=4, fontsize=7, frameon=False, markerscale=2)
    fig.savefig(path, dpi=300)
    plt.close(fig)


def main():
    c = config()
    out = folder(c, 'validation')
    if sys.argv[1:] == ['points']:
        g = field_data(c).drop_duplicates(['day', 'lat5', 'lon5'])
        g = g[g.day >= '19840301']
        g.assign(lat=g.lat5 / 1e5, lon=g.lon5 / 1e5)[['day', 'lat', 'lon']].to_csv(out / 'gloria_points.csv', index=False)
        return print(f'{len(g):,} places and days saved in {out / "gloria_points.csv"}')
    p = make_pairs(c)
    p.to_csv(out / 'pairs.csv', index=False)
    s = statistics(p)
    s.to_csv(out / 'statistics.csv', index=False)
    print(s.to_string(index=False))
    scatter(p, out / 'scatter.png')


if __name__ == '__main__':
    main()
