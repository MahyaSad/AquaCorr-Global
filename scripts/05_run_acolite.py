"""
Step 5. Atmospheric correction with ACOLITE, with the same settings for all six sensors (acolite/aquacorr_settings.txt).

    python scripts/05_run_acolite.py [--workers 8] [--part 1/4] [--delete-level1]

Input:  work/L1/landsat/*.tar and work/L1/sentinel2/*.SAFE (steps 3 and 4)
Output: work/L2R/YYYY_MM/*_L2R.nc with the surface reflectance bands of the dataset, latitude, longitude, the sun and view
        angles, and the brightness temperature of Landsat

ACOLITE reads the MERRA-2 fields from NASA with your Earthdata login (see the ACOLITE manual; a ~/.netrc file is the usual way). A scene
is saved only if ACOLITE used the settings above and read the MERRA-2 fields.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tarfile
from multiprocessing import Pool
from pathlib import Path

import netCDF4
import numpy as np

from common import BANDS, ROOT, config, folder, sensor_of

SETTINGS = ROOT / 'acolite' / 'aquacorr_settings.txt'
OTHER = ('lat', 'lon', 'sza', 'vza', 'raa', 'transverse_mercator', 'x', 'y')


def unpack(tar, to):
    to.mkdir(parents=True)
    with tarfile.open(tar) as t:
        for m in t.getmembers():
            if m.isfile():
                m.name = os.path.basename(m.name)
                t.extract(m, to)


def save(source, target, sensor):
    """Copy the bands of the dataset to a compressed file. A login in the file header is not copied."""
    part = target.with_name(target.name + '.part')
    with netCDF4.Dataset(source) as a, netCDF4.Dataset(part, 'w') as b:
        if a.dsf_spectrum_option != 'intercept':
            raise RuntimeError(f'wrong setting: dsf_spectrum_option={a.dsf_spectrum_option}')
        if abs(float(a.uoz) - .3) < 1e-6 and abs(float(a.uwv) - 1.5) < 1e-6:
            raise RuntimeError('the MERRA-2 fields were not read')
        bands = [f'rhos_{nm}' for nm in BANDS[sensor].values()]
        missing = [v for v in bands if v not in a.variables]
        if missing:
            raise RuntimeError('missing bands: ' + ' '.join(missing))
        b.setncatts({k: a.getncattr(k) for k in a.ncattrs() if 'EARTHDATA' not in k.upper()})
        for k, d in a.dimensions.items():
            b.createDimension(k, len(d))
        for k in [*bands, *(v for v in a.variables if v.startswith('bt')), *(v for v in OTHER if v in a.variables)]:
            x = a[k]
            at = {q: x.getncattr(q) for q in x.ncattrs()}
            x.set_auto_maskandscale(False)
            y = b.createVariable(k, x.dtype, x.dimensions, fill_value=at.pop('_FillValue', None), **(dict(zlib=True, complevel=4) if x.ndim == 2 else {}))
            y.set_auto_maskandscale(False)
            y.setncatts(at)
            y[...] = x[...]
        if not np.isfinite(np.ma.filled(a[bands[2]][::10, ::10].astype('f8'), np.nan)).any():
            raise RuntimeError('no valid pixel')
    os.replace(part, target)


def correct(job):
    scene, work, acolite, delete = job
    w = work / 'tmp' / scene.name.replace('.tar', '')
    shutil.rmtree(w, ignore_errors=True)
    try:
        (w / 'out').mkdir(parents=True)
        source = scene
        if scene.suffix == '.tar':
            source = w / scene.stem
            unpack(scene, source)
        s = w / 'settings.txt'
        s.write_text(SETTINGS.read_text() + f'\ninputfile={source}\noutput={w / "out"}\n')
        r = subprocess.run([sys.executable, str(acolite), '--cli', '--settings', str(s)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=4 * 3600)
        f = next((w / 'out').glob('*_L2R.nc'), None)
        if f is None:
            raise RuntimeError('ACOLITE made no file: ' + r.stdout.strip()[-200:])
        x = f.name.split('_')
        target = work / 'L2R' / f'{x[2]}_{x[3]}' / f.name
        target.parent.mkdir(parents=True, exist_ok=True)
        save(f, target, sensor_of(f.name))
        with open(work / 'L2R' / 'finished.txt', 'a') as h:
            h.write(scene.name + '\n')
        if delete:
            shutil.rmtree(scene) if scene.is_dir() else scene.unlink()
        return f'{scene.name}  saved'
    except Exception as e:
        return f'{scene.name}  FAILED: {e}'
    finally:
        shutil.rmtree(w, ignore_errors=True)


def main():
    a = argparse.ArgumentParser()
    a.add_argument('--workers', type=int, default=1, help='scenes at the same time; one Sentinel-2 scene can need 30 GB of memory')
    a.add_argument('--part', default='1/1')
    a.add_argument('--delete-level1', action='store_true', help='delete a Level-1 scene after its corrected file is saved')
    a = a.parse_args()
    c = config()
    work, acolite = Path(c['work']).resolve(), Path(c['acolite']) / 'launch_acolite.py'
    if not acolite.exists():
        sys.exit(f'ACOLITE not found: {acolite}')
    folder(c, 'L2R')
    log = work / 'L2R' / 'finished.txt'
    done = set(log.read_text().split('\n')) if log.exists() else set()
    k, n = map(int, a.part.split('/'))
    scenes = sorted([*work.glob('L1/landsat/*.tar'), *work.glob('L1/sentinel2/*.SAFE')])[k - 1::n]
    jobs = [(s, work, acolite, a.delete_level1) for s in scenes if s.name not in done]
    print(f'{len(jobs)} scenes to correct')
    with Pool(a.workers, maxtasksperchild=1) as p:
        for i, r in enumerate(p.imap_unordered(correct, jobs), 1):
            print(f'[{i}/{len(jobs)}] {r}', flush=True)


if __name__ == '__main__':
    main()
