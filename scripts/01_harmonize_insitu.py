"""
Step 1. Merge the six in situ sources into one table.

    python scripts/01_harmonize_insitu.py

Records are merged when they share the parameter, the calendar date, and the coordinates rounded to 0.0001 degrees (about
11 m). Each key gives one daily value: the mean of the records of the highest quality tier that is present.

Quality tiers: A GLORIA; B SeaBASS; C AquaMatch restrictive, ChemLotUS; D AquaMatch narrowed, AquaSat v1;
E AquaMatch inclusive, Caravan-Qual.

Input:  the source files named in config.yml (see docs/input_data.md)
Output: insitu.parquet, one row per place, date and parameter
        site_dates.csv, the places and dates for the scene search (step 2)
"""

import numpy as np
import pandas as pd

from common import PARAMS, UNITS, config, dates, folder

SOURCES = ['AquaMatch', 'ChemLotUS', 'AquaSat_v1', 'SeaBASS', 'GLORIA', 'Caravan_Qual']
LIMITS = {'Chla': (.001, 5000), 'TSS': (.01, 50000), 'SDD': (.01, 50), 'aCDOM440': (.001, 100),
          'Turbidity': (.01, 50000), 'DOC': (.01, 500), 'TOC': (.01, 1000)}
US_BOX = dict(lat=(22, 52), lon=(-130, -60))
TIER = {'ChemLotUS': 'C', 'AquaSat_v1': 'D', 'SeaBASS': 'B', 'GLORIA': 'A', 'Caravan_Qual': 'E'}
AQUAMATCH_TIER = {0: 'C', 1: 'D', 2: 'E', 3: 'E'}      # restrictive, narrowed, inclusive, inclusive (Secchi, gap-filled)
number = lambda s: pd.to_numeric(s, errors='coerce')


def frame(source, site, lat, lon, date, value, param, tier=None, depth=None):
    """The common columns. Values outside the physical limits are left out."""
    d = pd.DataFrame({'site_id': site.astype(str), 'lat': number(lat), 'lon': number(lon), 'date': dates(date), 'value': number(value),
                      'depth': np.nan if depth is None else depth})
    d['param'], d['tier'], d['source'] = param, TIER.get(source) if tier is None else tier, source
    if source in ('AquaMatch', 'ChemLotUS', 'AquaSat_v1', 'SeaBASS'):
        lo, hi = LIMITS[param]
        d = d[d.value.between(lo, hi) & d.lat.between(*US_BOX['lat']) & d.lon.between(*US_BOX['lon'])]
    return d.dropna(subset=['lat', 'lon', 'date', 'value'])


def aquamatch(files):
    depth = ['harmonized_discrete_depth_value', 'harmonized_top_depth_value', 'harmonized_bottom_depth_value']
    for param, f in files.items():
        d = pd.read_csv(f, usecols=lambda c: c in {'MonitoringLocationIdentifier', 'lat', 'lon', 'ActivityStartDate', 'harmonized_value', 'tier', *depth}, low_memory=False)
        z = pd.concat([number(d[c]) for c in depth if c in d], axis=1).bfill(axis=1).iloc[:, 0] if any(c in d for c in depth) else None
        yield frame('AquaMatch', d.MonitoringLocationIdentifier, d.lat, d.lon, d.ActivityStartDate, d.harmonized_value, param,
                    number(d.tier).map(AQUAMATCH_TIER).fillna('E'), z)


def chemlotus(files):
    cols = ['MonitoringLocationIdentifierCor', 'lat', 'lon', 'ActivityStartDate', 'CuratedResultMeasureValue', 'CuratedConstituent']
    for param, f in files.items():
        d = pd.read_csv(f, usecols=cols, low_memory=False)
        if param == 'TSS_Turbidity':      # one file holds both
            turbid = d.CuratedConstituent.astype(str).str.contains('turbid', case=False)
            parts = [('TSS', d[~turbid]), ('Turbidity', d[turbid])]
        else:
            parts = [(param, d)]
        for p, x in parts:
            yield frame('ChemLotUS', x.MonitoringLocationIdentifierCor, x.lat, x.lon, x.ActivityStartDate, x.CuratedResultMeasureValue, p)


def aquasat(f):
    columns = {'chl_a': 'Chla', 'doc': 'DOC', 'secchi': 'SDD', 'tss': 'TSS'}
    d = pd.read_csv(f, usecols=['SiteID', 'lat', 'long', 'date_unity', *columns], low_memory=False)
    for c, p in columns.items():
        yield frame('AquaSat_v1', 'AQSAT_' + d.SiteID.astype(str), d.lat, d.long, d.date_unity, d[c], p)


def seabass(f):
    d = pd.read_csv(f, low_memory=False)
    yield frame('SeaBASS', pd.Series([f'SB_{i}' for i in d.index], index=d.index), d.latitude, d.longitude, d.datetime, d.chlorophyll_a_mg_m3, 'Chla')


def long_table(f, source):
    """GLORIA and Caravan-Qual: one row per record with site_id, lat, lon, date, parameter, value."""
    d = pd.read_csv(f, low_memory=False)
    for p, x in d.groupby('parameter'):
        if p in PARAMS:
            yield frame(source, x.site_id, x.lat, x.lon, x.date, x.value, p)


def read_all(s):
    for name, parts in (('AquaMatch', aquamatch(s['aquamatch'])), ('ChemLotUS', chemlotus(s['chemlotus'])), ('AquaSat_v1', aquasat(s['aquasat_v1'])),
                        ('SeaBASS', seabass(s['seabass'])), ('GLORIA', long_table(s['gloria'], 'GLORIA')), ('Caravan_Qual', long_table(s['caravan_qual'], 'Caravan_Qual'))):
        d = pd.concat(parts, ignore_index=True)
        print(f'  {name:13s}{len(d):12,} records', flush=True)
        yield d


def merge(d):
    """One row per place, date and parameter."""
    d['la'], d['lo'], d['day'] = d.lat.round(4), d.lon.round(4), d.date.dt.normalize()
    key = ['param', 'day', 'la', 'lo']
    d['order'] = d.source.map(SOURCES.index)
    d = d.sort_values([*key, 'tier', 'order'], kind='stable')
    every = d.groupby(key, sort=False).agg(n_samples=('value', 'size'), n_stations=('site_id', 'nunique'), n_depths=('depth', 'nunique'))
    best = d[d.tier == d.groupby(key, sort=False).tier.transform('first')]
    g = best.groupby(key, sort=False)
    m = g.agg(site_id=('site_id', 'first'), latitude=('lat', 'first'), longitude=('lon', 'first'), value=('value', 'mean'), sd=('value', 'std'),
              n_used=('value', 'size'), quality_tier=('tier', 'first'))
    names = best.drop_duplicates([*key, 'source']).groupby(key, sort=False).source.agg(','.join)
    return m.join(names).join(every).reset_index().rename(columns={'param': 'parameter', 'day': 'date'}).drop(columns=['la', 'lo'])


def main():
    c = config()
    out = folder(c, 'insitu')
    print('Records after the value and location checks')
    d = pd.concat(read_all(c['insitu']), ignore_index=True)
    before = d.source.value_counts()
    m = merge(d)
    m['unit'] = m.parameter.map(UNITS)
    first = m.source.str.split(',').str[0]
    print(f'\n{"source":14s}{"before":>12s}{"after":>12s}{"sites":>10s}')
    for s in SOURCES:
        print(f'{s:14s}{before.get(s, 0):12,}{(first == s).sum():12,}{m.site_id[first == s].nunique():10,}')
    print(f'{"all":14s}{len(d):12,}{len(m):12,}{m.site_id.nunique():10,}')
    m.sort_values(['date', 'site_id', 'parameter']).to_parquet(out / 'insitu.parquet', index=False)
    s = m[['site_id', 'latitude', 'longitude', 'date']].drop_duplicates(['site_id', 'date']).rename(columns={'latitude': 'lat', 'longitude': 'lon'})
    s = s[s.date >= '1984-01-01'].assign(year=lambda x: x.date.dt.year, month=lambda x: x.date.dt.month, day=lambda x: x.date.dt.day)
    s.assign(date=s.date.dt.strftime('%Y-%m-%d')).to_csv(out / 'site_dates.csv', index=False)
    print(f'\nSaved {out / "insitu.parquet"} and {out / "site_dates.csv"} ({len(s):,} places and dates)')


if __name__ == '__main__':
    main()
