"""
Step 4. Download the Sentinel-2 Level-1C products from the Copernicus Data Space Ecosystem.

    export CDSE_USERNAME=...  CDSE_PASSWORD=...       a free account from https://dataspace.copernicus.eu
    python scripts/04_download_sentinel2.py SCENES_FOLDER [--part 1/4]

SCENES_FOLDER holds the CSV files of step 2 for Sentinel-2. The unpacked .SAFE folders go to work/L1/sentinel2. When Copernicus has
several versions of a product, the one with the newest processing baseline is taken. Products that are already there, or already
corrected (step 5), are skipped, so the script can be started again.
"""
import argparse
import os
import re
import time
import zipfile
from pathlib import Path

import pandas as pd
import requests

from common import config, folder, login

CATALOGUE = os.environ.get('CDSE_CATALOGUE', 'https://catalogue.dataspace.copernicus.eu/odata/v1/Products')
DOWNLOAD = os.environ.get('CDSE_DOWNLOAD', 'https://zipper.dataspace.copernicus.eu/odata/v1/Products')
TOKEN = os.environ.get('CDSE_TOKEN', 'https://identity.dataspace.copernicus.eu/auth/realms/CDSE/protocol/openid-connect/token')
PRODUCT = re.compile(r'(S2[AB])_MSIL1C_(\d{8})T\d{6}_N(\d{4})_R\d{3}_(T\w{5})_\d{8}T\d{6}')
PAUSE = float(os.environ.get('AQUACORR_PAUSE', 30))


def scene_list(place):
    """(sensor, day, tile) of every scene in the list, for example ('S2A', '20190704', 'T18TWL')."""
    d = pd.concat([pd.read_csv(f, dtype=str) for f in sorted(Path(place).glob('*.csv'))], ignore_index=True)
    return [tuple(x.split('_')) for x in sorted(d.scene.dropna().unique()) if re.fullmatch(r'S2[AB]_\d{8}_T\w{5}', x)]


class Copernicus:
    def __init__(self):
        self.user, self.password = login('CDSE_USERNAME', 'CDSE_PASSWORD')
        self.value, self.born = None, 0

    def token(self):
        if time.time() - self.born > 480:      # a token lasts ten minutes
            r = requests.post(TOKEN, data={'grant_type': 'password', 'client_id': 'cdse-public', 'username': self.user, 'password': self.password}, timeout=60)
            if r.status_code in (400, 401):
                raise SystemExit('Copernicus did not accept the login.')
            r.raise_for_status()
            self.value, self.born = r.json()['access_token'], time.time()
        return self.value

    @staticmethod
    def find(sensor, day, tile):
        q = ("Collection/Name eq 'SENTINEL-2' and Attributes/OData.CSC.StringAttribute/any(a:a/Name eq 'productType' and a/OData.CSC.StringAttribute/Value eq 'S2MSI1C') "
             f"and contains(Name,'_{tile}_') and contains(Name,'{sensor}_MSIL1C_{day}T')")
        r = requests.get(CATALOGUE, params={'$filter': q, '$top': 20}, timeout=90)
        r.raise_for_status()
        found = [(p['Name'], p['Id']) for p in r.json()['value'] if PRODUCT.match(p['Name'])]
        return max(found, key=lambda p: PRODUCT.match(p[0])[3]) if found else None

    def save(self, name, number, out):
        z = out / f'{name}.{os.getpid()}.zip'
        try:
            for _ in range(20):
                with requests.get(f'{DOWNLOAD}({number})/$value', headers={'Authorization': f'Bearer {self.token()}'}, stream=True, timeout=600) as r:
                    if r.status_code == 429:      # too many downloads at the same time
                        time.sleep(PAUSE)
                        continue
                    r.raise_for_status()
                    with open(z, 'wb') as h:
                        for block in r.iter_content(4 << 20):
                            h.write(block)
                    break
            part = out / f'{name}.part'
            with zipfile.ZipFile(z) as a:
                if any(m.startswith('/') or '..' in m.split('/') for m in a.namelist()):
                    raise RuntimeError('unexpected file name in the product')
                a.extractall(part)
            os.replace(next(part.glob('*.SAFE')), out / name)
            part.rmdir()
        finally:
            z.unlink(missing_ok=True)


def main():
    a = argparse.ArgumentParser()
    a.add_argument('scenes')
    a.add_argument('--part', default='1/1')
    a = a.parse_args()
    c = config()
    out, done = folder(c, 'L1/sentinel2'), folder(c, 'L2R')
    k, n = map(int, a.part.split('/'))
    todo, server = scene_list(a.scenes)[k - 1::n], Copernicus()
    for i, (sensor, day, tile) in enumerate(todo, 1):
        if any(x.name.endswith('.SAFE') for x in out.glob(f'{sensor}_MSIL1C_{day}T*_{tile}_*')) or any(done.rglob(f'{sensor}_MSI_{day[:4]}_{day[4:6]}_{day[6:]}_*_{tile}_L2R.nc')):
            continue
        try:
            p = server.find(sensor, day, tile)
            if p:
                server.save(*p, out)
            result = 'saved' if p else 'not at Copernicus'
        except (requests.RequestException, RuntimeError, OSError, zipfile.BadZipFile) as e:
            result = f'failed ({type(e).__name__}), start again later'
        print(f'[{i}/{len(todo)}] {sensor} {day} {tile}  {result}', flush=True)


if __name__ == '__main__':
    main()
