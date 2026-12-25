"""
Step 6. Pair the corrected scenes with the in situ data of the same calendar day.

    python scripts/06_build_matchups.py                  all scenes
    python scripts/06_build_matchups.py --part 3/20      one part of the scenes, for a cluster
    python scripts/06_build_matchups.py --merge          join all parts, after the last one is finished

For each site and scene the table gives the pixel at the site and the statistics of the 3 x 3 pixels around it. ACOLITE surface
reflectance is divided by pi, so all rrs_ columns are remote sensing reflectance in sr-1. Every matchup is kept, and five flags
describe its quality:

    flag_negative_rrs         a visible band is negative at the site
    flag_high_cv              the coefficient of variation of the 3 x 3 pixels is above 25% in a visible band
    flag_insufficient_pixels  fewer than 5 of the 9 pixels are valid
    flag_high_sza             solar zenith angle above 70 degrees (such scenes are not used, so this flag is always false)
    flag_acolite              no valid value in any visible band
    passed_qc                 true when none of the five flags is set

Output: work/matchups/matchups.parquet, one row per site, day, sensor and scene
"""
import argparse
import re

import netCDF4
import numpy as np
import pandas as pd

from common import BANDS, PARAMS, RESOLUTION, VISIBLE, config, folder, nearest_pixel, scene_files

CV_MAX, MIN_PIXELS, SZA_MAX = .25, 5, 70
MARGIN = .05      # degrees around the scene in which sites are tried


def reflectance(d, sensor, row, col):
    """Center pixel, window statistics and flags at one position."""
    r0, c0, shape = max(row - 1, 0), max(col - 1, 0), d['lat'].shape
    w = np.s_[r0:min(row + 2, shape[0]), c0:min(col + 2, shape[1])]
    out, center, cv, valid = {}, [], [], None
    for band, nm in BANDS[sensor].items():
        x = np.ma.filled(d[f'rhos_{nm}'][w].astype('f8'), np.nan) / np.pi
        x[~np.isfinite(x)] = np.nan
        ok = np.isfinite(x)
        valid = ok if valid is None else valid & ok
        v = x[ok]
        mean = v.mean() if v.size else np.nan
        s = v.std() if v.size else np.nan
        q = s / mean if v.size and mean != 0 else np.nan
        out |= {f'rrs_{nm}': x[row - r0, col - c0], f'rrs_{nm}_median': np.median(v) if v.size else np.nan, f'rrs_{nm}_mean': mean, f'rrs_{nm}_std': s, f'rrs_{nm}_cv': q}
        if band in VISIBLE:
            center.append(x[row - r0, col - c0])
            cv.append(q)
    out['window_valid_pixels'] = int(valid.sum())
    center, cv = np.array(center), np.array(cv)
    flags = {'flag_negative_rrs': bool((center < 0).any()), 'flag_high_cv': bool((cv > CV_MAX).any()), 'flag_insufficient_pixels': out['window_valid_pixels'] < MIN_PIXELS,
             'flag_high_sza': False, 'flag_acolite': bool(np.isnan(center).all())}
    return out | flags | {'passed_qc': not any(flags.values())}


def water_quality(records):
    """The seven parameters of one site and day. Same-day samples at one location are already averaged in step 1."""
    out = {}
    for p in PARAMS:
        x, c = records[records.parameter == p], p.lower()
        if len(x) == 0:
            out |= {f'{c}_value': np.nan, f'{c}_n_same_day': 0, f'{c}_std_same_day': np.nan, f'{c}_selection': 'not_measured'}
        elif len(x) == 1:
            r = x.iloc[0]
            out |= {f'{c}_value': r.value, f'{c}_n_same_day': int(r.n_used), f'{c}_std_same_day': r.sd if r.n_used > 1 else 0., f'{c}_selection': 'daily_mean' if r.n_used > 1 else 'single'}
        else:      # one site name with several positions on the same day
            out |= {f'{c}_value': x.value.median(), f'{c}_n_same_day': int(x.n_used.sum()), f'{c}_std_same_day': x.value.std(), f'{c}_selection': 'daily_median'}
    return out


def match_scene(sensor, day, path, insitu):
    rows = []
    with netCDF4.Dataset(path) as d:
        if float(d.sza) > SZA_MAX:
            return rows
        la, lo = (np.ma.filled(d[v][:], np.nan) for v in ('lat', 'lon'))
        near = insitu[insitu.latitude.between(np.nanmin(la) - MARGIN, np.nanmax(la) + MARGIN) & insitu.longitude.between(np.nanmin(lo) - MARGIN, np.nanmax(lo) + MARGIN)]
        time = re.search(r'T(\d\d:\d\d:\d\d)', str(d.isodate))
        for site, records in near.groupby('site_id', sort=True):
            r = records.iloc[0]
            pixel = nearest_pixel(la, lo, r.latitude, r.longitude, max_m=RESOLUTION[sensor])      # the site must lie inside the scene
            if pixel is None:
                continue
            rows.append({'site_id': site, 'source': r.source, 'quality_tier': records.quality_tier.min(), 'lat': r.latitude, 'lon': r.longitude, 'date_insitu': day, 'date_satellite': day,
                         'sensor': sensor, 'scene_id': path.stem, 'resolution_m': RESOLUTION[sensor], 'sza': float(d.sza), 'vza': float(d.vza), 'raa': float(d.raa),
                         'overpass_utc': time[1] if time else None, **reflectance(d, sensor, *pixel), **water_quality(records)})
    return rows


def join(out):
    parts = sorted(out.glob('part_*.parquet'))
    t = pd.concat([pd.read_parquet(f) for f in parts], ignore_index=True)
    n = len(t)
    t = t.drop_duplicates(['site_id', 'date_insitu', 'sensor', 'scene_id']).sort_values(['site_id', 'date_satellite', 'sensor', 'scene_id'], ignore_index=True)
    t.insert(0, 'matchup_id', range(len(t)))
    t.to_parquet(out / 'matchups.parquet', index=False)
    print(f'{len(parts)} parts, {len(t):,} matchups ({n - len(t):,} repeated rows left out) at {t.site_id.nunique():,} sites, {t.passed_qc.mean():.0%} passed the quality checks')
    print(t.sensor.value_counts().sort_index().to_string())


def main():
    a = argparse.ArgumentParser()
    a.add_argument('--part', default='1/1')
    a.add_argument('--merge', action='store_true')
    a = a.parse_args()
    c = config()
    out = folder(c, 'matchups')
    if a.merge:
        return join(out)
    k, n = map(int, a.part.split('/'))
    insitu = pd.read_parquet(folder(c, 'insitu') / 'insitu.parquet')
    insitu['day'] = insitu.date.dt.strftime('%Y-%m-%d')
    days = {day: x for day, x in insitu.groupby('day')}
    scenes = [s for s in scene_files([folder(c, 'L2R')]) if s[1] in days][k - 1::n]
    rows, bad = [], 0
    for i, (sensor, day, path) in enumerate(scenes, 1):
        try:
            rows += match_scene(sensor, day, path, days[day])
        except (OSError, KeyError, AttributeError) as e:
            bad += 1
            print(f'  {path.name} could not be read: {e}')
        if i % 500 == 0:
            print(f'{i:,} of {len(scenes):,} scenes, {len(rows):,} matchups', flush=True)
    if rows:
        pd.DataFrame(rows).to_parquet(out / f'part_{k:04d}_of_{n:04d}.parquet', index=False)
    print(f'{len(scenes):,} scenes ({bad} not readable), {len(rows):,} matchups')
    if n == 1 and rows:
        join(out)


if __name__ == '__main__':
    main()
