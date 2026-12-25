"""
Step 2. Find the cloud-free scenes of the same day in Google Earth Engine.

    python scripts/02_find_scenes.py --sensor landsat   --start 1984-01-01 --end 2024-12-31
    python scripts/02_find_scenes.py --sensor sentinel2 --start 2015-06-23 --end 2024-12-31

First upload site_dates.csv (step 1) as an Earth Engine table asset and write its name in config.yml. Each day is one export
task to Google Drive. The script can be stopped and started again: finished days are skipped.

A scene is listed when the pixel at the site is clear on the day of the field sample:
    Landsat     QA_PIXEL bits 1 to 4 (dilated cloud, cirrus, cloud, cloud shadow) are 0
    Sentinel-2  QA60 bits 10 and 11 (opaque cloud, cirrus) are 0
Earth Engine is used only to make the download list. Its surface reflectance is not used in the dataset.

Afterwards put all CSV files of one sensor in one folder and give this folder to steps 3 and 4.
"""
import argparse
import datetime
import json

from common import config, folder

LANDSAT = (('LANDSAT/LT05/C02/T1_L2', 'L5', '1984-03-01', '2012-05-05'), ('LANDSAT/LE07/C02/T1_L2', 'L7', '1999-05-28', '2024-12-31'),
           ('LANDSAT/LC08/C02/T1_L2', 'L8', '2013-03-18', '2100-01-01'), ('LANDSAT/LC09/C02/T1_L2', 'L9', '2021-10-31', '2100-01-01'))
SENTINEL2 = 'COPERNICUS/S2_HARMONIZED'


def search(ee, points, collection, start, sensor):
    """One feature for each site and scene of this day whose pixel at the site is clear."""
    images = ee.ImageCollection(collection).filterDate(start, start.advance(1, 'day'))
    landsat = sensor != 'S2'

    def at_site(point):
        def one(image):
            if landsat:
                clear = image.select('QA_PIXEL').bitwiseAnd(0b11110).eq(0)
                info = {'sensor': sensor, 'scene': image.get('system:index'), 'cloud_cover': image.get('CLOUD_COVER')}
            else:
                clear = image.select('QA60').bitwiseAnd(1 << 10 | 1 << 11).eq(0)
                s = ee.String('S2').cat(ee.String(image.get('PRODUCT_ID')).slice(2, 3))      # S2A or S2B
                name = s.cat('_').cat(image.date().format('yyyyMMdd')).cat('_T').cat(ee.String(image.get('MGRS_TILE')))
                info = {'sensor': s, 'scene': name, 'cloud_cover': image.get('CLOUDY_PIXEL_PERCENTAGE')}
            found = clear.rename('clear').reduceRegion(ee.Reducer.first(), point.geometry(), 30 if landsat else 10)
            return ee.Feature(None, info).set('clear', found.get('clear')).copyProperties(point, ['site_id', 'lat', 'lon', 'date'])
        return images.filterBounds(point.geometry()).map(one)

    return ee.FeatureCollection(points.map(at_site)).flatten().filter(ee.Filter.eq('clear', 1))


def main():
    a = argparse.ArgumentParser()
    a.add_argument('--sensor', choices=('landsat', 'sentinel2'), required=True)
    a.add_argument('--start', type=datetime.date.fromisoformat, required=True)
    a.add_argument('--end', type=datetime.date.fromisoformat, required=True)
    a = a.parse_args()
    import ee
    c = config()
    ee.Initialize(project=c['earth_engine']['project'])
    table = ee.FeatureCollection(c['earth_engine']['asset'])
    log = folder(c, 'scenes') / f'finished_{a.sensor}.json'
    done = set(json.loads(log.read_text())) if log.exists() else set()
    day = a.start
    while day <= a.end:
        name = f'{a.sensor}_{day:%Y_%m_%d}'
        if name not in done:
            points = table.filter(ee.Filter.And(ee.Filter.eq('year', day.year), ee.Filter.eq('month', day.month), ee.Filter.eq('day', day.day)))
            points = points.map(lambda f: ee.Feature(ee.Geometry.Point([f.getNumber('lon'), f.getNumber('lat')])).copyProperties(f))
            start = ee.Date(f'{day}')
            if a.sensor == 'landsat':
                parts = [search(ee, points, k, start, s) for k, s, first, last in LANDSAT if first <= str(day) <= last]
            else:
                parts = [search(ee, points, SENTINEL2, start, 'S2')]
            if parts:
                found = ee.FeatureCollection(parts).flatten()
                n = found.size().getInfo()
                if n:
                    ee.batch.Export.table.toDrive(collection=found, description=name, folder=c['earth_engine']['drive_folder'], fileFormat='CSV',
                                                  selectors=['sensor', 'scene', 'cloud_cover', 'site_id', 'lat', 'lon', 'date']).start()
                print(f'{day}  {n} clear', flush=True)
            done.add(name)
            log.write_text(json.dumps(sorted(done)))
        day += datetime.timedelta(days=1)


if __name__ == '__main__':
    main()
