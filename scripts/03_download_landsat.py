"""
Step 3. Download the Landsat Collection 2 Level-1 scenes from USGS (M2M API).

    export USGS_USERNAME=...  USGS_TOKEN=...          a token from https://ers.cr.usgs.gov (application "M2M API")
    python scripts/03_download_landsat.py SCENES_FOLDER [--part 1/10]

SCENES_FOLDER holds the CSV files of step 2 for Landsat. The tar files go to work/L1/landsat. Scenes that are already there, or
already corrected (step 5), are skipped, so the script can be started again. --part k/n takes only part k of n of the list, for
several jobs at the same time.
"""
import argparse
import os
import re
import tarfile
import time
from pathlib import Path

import pandas as pd
import requests

from common import config, folder, login

API = os.environ.get('USGS_API', 'https://m2m.cr.usgs.gov/api/api/json/stable/')
DATASET = {'LT05': 'landsat_tm_c2_l1', 'LE07': 'landsat_etm_c2_l1', 'LC08': 'landsat_ot_c2_l1', 'LC09': 'landsat_ot_c2_l1'}
SCENE = re.compile(r'L[TEC]0[5789]_\d{6}_\d{8}')
PAUSE = float(os.environ.get('AQUACORR_PAUSE', 30))


def scene_list(place):
    """Scene name -> one of its sites."""
    d = pd.concat([pd.read_csv(f, dtype=str) for f in sorted(Path(place).glob('*.csv'))], ignore_index=True)
    d['scene'] = d.scene.str.extract(f'({SCENE.pattern})')[0]
    d = d.dropna(subset=['scene']).drop_duplicates('scene').sort_values('scene')
    return [(s, float(a), float(b)) for s, a, b in zip(d.scene, d.lat, d.lon)]


class USGS:
    def __init__(self):
        self.user, self.token = login('USGS_USERNAME', 'USGS_TOKEN')
        self.key, self.born = None, 0

    def ask(self, endpoint, payload):
        if endpoint != 'login-token' and time.time() - self.born > 5400:      # a login lasts two hours
            self.key, self.born = self.ask('login-token', {'username': self.user, 'token': self.token}), time.time()
        for n in range(20):
            r = requests.post(API + endpoint, json=payload, headers={'X-Auth-Token': self.key} if endpoint != 'login-token' else {}, timeout=120).json()
            if 'RATE_LIMIT' not in str(r.get('errorCode')):
                break
            time.sleep(3 + n)
        if r.get('errorCode'):
            raise RuntimeError(f'USGS: {r["errorCode"]}')
        return r.get('data')

    def find(self, scene, lat, lon):
        """The Level-1 product with this sensor, path, row and date. Tier 1 terrain-corrected scenes come first."""
        sensor, path_row, day = scene.split('_')
        date = f'{day[:4]}-{day[4:6]}-{day[6:]}'
        box = {'filterType': 'mbr', 'lowerLeft': {'latitude': lat - .02, 'longitude': lon - .02}, 'upperRight': {'latitude': lat + .02, 'longitude': lon + .02}}
        r = self.ask('scene-search', {'datasetName': DATASET[sensor], 'maxResults': 100, 'sceneFilter': {'acquisitionFilter': {'start': date, 'end': date}, 'spatialFilter': box}}) or {}
        hit = [x for x in r.get('results') or [] if re.match(rf'{sensor}_L1\w\w_{path_row}_{day}_', x['displayId'])]
        return min(hit, key=lambda x: (not x['displayId'].endswith('T1'), 'L1TP' not in x['displayId'])) if hit else None

    def link(self, scene, sensor):
        """The address of the file. USGS may need some minutes to prepare it."""
        o = self.ask('download-options', {'datasetName': DATASET[sensor], 'entityIds': [scene['entityId']]}) or []
        o = [x for x in o if 'Product Bundle' in x.get('productName', '') and x.get('available')]
        if not o:
            return None
        label = f'aquacorr_{int(time.time())}_{os.getpid()}'
        d = self.ask('download-request', {'downloads': [{'entityId': o[0]['entityId'], 'productId': o[0]['id']}], 'label': label}) or {}
        for _ in range(10):
            ready = [x['url'] for x in d.get('availableDownloads') or d.get('available') or [] if x.get('url')]
            if ready:
                return ready[0]
            time.sleep(PAUSE)
            d = self.ask('download-retrieve', {'label': label}) or {}
        return None


def save(url, to):
    part = to.with_name(f'{to.name}.{os.getpid()}.part')
    with requests.get(url, stream=True, timeout=600) as r, open(part, 'wb') as h:
        r.raise_for_status()
        for block in r.iter_content(4 << 20):
            h.write(block)
        size = int(r.headers.get('content-length', 0))
    if (size and part.stat().st_size != size) or not tarfile.is_tarfile(part):
        part.unlink()
        raise RuntimeError('the download is not complete')
    os.replace(part, to)


def main():
    a = argparse.ArgumentParser()
    a.add_argument('scenes')
    a.add_argument('--part', default='1/1')
    a = a.parse_args()
    c = config()
    out, done = folder(c, 'L1/landsat'), folder(c, 'L2R')
    k, n = map(int, a.part.split('/'))
    todo, usgs = scene_list(a.scenes)[k - 1::n], USGS()
    corrected = {f'L{m[1]}_{m[5]}_{m[2]}{m[3]}{m[4]}' for f in done.rglob('L*_L2R.nc') if (m := re.match(r'L(\d)_\w+?_(\d{4})_(\d\d)_(\d\d)_\d\d_\d\d_\d\d_(\d{6})', f.name))}
    for i, (scene, lat, lon) in enumerate(todo, 1):
        sensor, path_row, day = scene.split('_')
        if f'L{sensor[3]}_{path_row}_{day}' in corrected or any(x.suffix == '.tar' for x in out.glob(f'{sensor}_L1??_{path_row}_{day}_*')):
            continue
        try:
            s = usgs.find(scene, lat, lon)
            url = usgs.link(s, sensor) if s else None
            if url:
                save(url, out / f'{s["displayId"]}.tar')
            result = 'saved' if url else 'being prepared by USGS, start again later' if s else 'not in the archive'
        except (requests.RequestException, RuntimeError) as e:
            result = f'failed ({type(e).__name__}: {str(e)[:80]}), start again later'
        print(f'[{i}/{len(todo)}] {scene}  {result}', flush=True)


if __name__ == '__main__':
    main()
