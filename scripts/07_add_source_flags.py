"""
Step 7. Add the information of the source databases to the matchup table.

    python scripts/07_add_source_flags.py

{param}_srcflag is one integer per parameter (Chl-a, SDD, TSS, turbidity, TOC). Its bits hold what the source reports:

    bits 0-1  method_class   0 unknown, 1 extraction or laboratory, 2 in vivo (Chl-a) or sensor (turbidity), 3 curated (GLORIA, SeaBASS)
    bits 2-3  quality_tier   0 not applicable, 1 restrictive, 2 narrowed, 3 inclusive (AquaMatch)
    bits 4-5  fraction       0 not applicable, 1 dissolved, 2 total, 3 unknown (ChemLotUS)
    bits 6-7  depth_type     0 not reported, 1 discrete, 2 integrated, 3 mixed (AquaMatch)
    bit  8    outlier        1 marked by the source as a possible outlier (ChemLotUS)
    bit  9    recommended    1 extraction-based method or AquaMatch restrictive tier

coord_centroid is 1 where the position is the center of the lake and not the sampling place (LAGOS-NE records in AquaSat v1).

Output: work/matchups/matchups_flagged.parquet
"""
import numpy as np
import pandas as pd

from common import config, dates, folder

LABORATORY = ('2540', '160.2', 'gravimetr', 'evapor', 'residue', 'filter', 'combustion', '5310', '415', 'non-purgeable', 'tss')
METHODS = {      # parts of the method names in the Water Quality Portal; the first class with a match counts
    'chla': ((2, ('in vivo', 'in-vivo', 'sonde', 'probe', 'ysi', 'field fluor')),
             (1, ('hplc', 'chromatograph', 'spectrophotom', '445', '10200', 'extracted', 'acetone', 'ethanol', 'trichromatic', 'monochromatic', 'fluorometric'))),
    'turbidity': ((2, ('nephelom', '2130', '180.1', 'sensor', 'sonde', 'probe', 'ysi', 'turbidimeter')),),
    'tss': ((1, LABORATORY),),
    'toc': ((1, LABORATORY),),
}
FRACTION = {'dissolved': 1, 'total': 2, 'unknown': 3}


def method_class(names, param):
    s = names.fillna('').astype(str).str.lower()
    out = pd.Series(0, index=names.index)
    for value, words in reversed(METHODS.get(param, ())):
        out[s.map(lambda t: any(w in t for w in words))] = value
    return out


def key(site, date):
    return site.astype(str) + '|' + dates(date).dt.strftime('%Y-%m-%d')


def aquamatch(f):
    d = pd.read_csv(f, usecols=['MonitoringLocationIdentifier', 'ActivityStartDate', 'tier', 'depth_flag'], low_memory=False)
    d['key'] = key(d.MonitoringLocationIdentifier, d.ActivityStartDate)
    d = d.sort_values('tier', kind='stable').drop_duplicates('key').set_index('key')      # the best tier of the day
    tier = (pd.to_numeric(d.tier, errors='coerce') + 1).clip(0, 3).fillna(0).astype(int)
    return tier * 4 + pd.to_numeric(d.depth_flag, errors='coerce').clip(0, 3).fillna(0).astype(int) * 64      # bits 2-3 and 6-7


def chemlotus(f, param):
    cols = ['MonitoringLocationIdentifierCor', 'ActivityStartDate', 'ResultAnalyticalMethod.MethodName', 'CuratedSampleFraction', 'OutlierFlag', 'CuratedConstituent']
    d = pd.read_csv(f, usecols=lambda c: c in cols, low_memory=False)
    if param in ('tss', 'turbidity'):
        d = d[d.CuratedConstituent.astype(str).str.contains('turbid', case=False) == (param == 'turbidity')]
    d['key'] = key(d.MonitoringLocationIdentifierCor, d.ActivityStartDate)
    d = d.drop_duplicates('key').set_index('key')
    fraction = d.CuratedSampleFraction.astype(str).str.lower().map(FRACTION).fillna(0).astype(int)
    outlier = d.OutlierFlag.astype(str).str.contains('potential', case=False).astype(int)
    return method_class(d['ResultAnalyticalMethod.MethodName'], param) + fraction * 16 + outlier * 256      # bits 0-1, 4-5 and 8


def main():
    c = config()
    place, s = folder(c, 'matchups'), c['insitu']
    t = pd.read_parquet(place / 'matchups.parquet')
    k = key(t.site_id, t.date_insitu)
    curated = t.source.isin(['GLORIA', 'SeaBASS'])
    files = {'chla': (s['aquamatch'].get('Chla'), s['chemlotus'].get('Chla')), 'sdd': (s['aquamatch'].get('SDD'), None),
             'tss': (None, s['chemlotus'].get('TSS_Turbidity')), 'turbidity': (None, s['chemlotus'].get('TSS_Turbidity')), 'toc': (None, s['chemlotus'].get('TOC'))}
    for p, (am, cl) in files.items():
        flag = pd.Series(0, index=t.index)
        if am:
            x = t.source.str.contains('AquaMatch')
            flag[x] = k[x].map(aquamatch(am)).fillna(0).astype(int)
        if cl:
            x = t.source.str.contains('ChemLotUS')
            flag[x] |= k[x].map(chemlotus(cl, p)).fillna(0).astype(int)
        if p != 'sdd':
            flag[curated] |= 3
        flag[t[f'{p}_value'].isna()] = 0
        lab = flag % 4 == 1
        good = lab | (flag // 4 % 4 == 1)
        flag += good * 512      # bit 9
        t[f'{p}_srcflag'] = flag.astype('int32')
        print(f'{p:10s}{(flag > 0).sum():10,} with information, {lab.sum():,} extraction or laboratory, {good.sum():,} recommended')
    lake = t.source.str.contains('AquaSat') & t.site_id.str.replace('AQSAT_', '', regex=False).str.isdigit()
    t['coord_centroid'] = lake.astype(np.int8)
    print(f'coord_centroid = 1 for {lake.sum():,} matchups')
    t.to_parquet(place / 'matchups_flagged.parquet', index=False)


if __name__ == '__main__':
    main()
