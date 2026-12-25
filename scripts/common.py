"""Folders, bands, limits and small functions that several steps use."""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parent.parent
CONFIG = Path(os.environ.get('AQUACORR_CONFIG', ROOT / 'config.yml'))

PARAMS = ['Chla', 'TSS', 'SDD', 'aCDOM440', 'Turbidity', 'DOC', 'TOC']
UNITS = {'Chla': 'mg/m3', 'TSS': 'mg/L', 'SDD': 'm', 'aCDOM440': '1/m', 'Turbidity': 'NTU', 'DOC': 'mg/L', 'TOC': 'mg/L'}

# center wavelengths (nm) of the bands in the ACOLITE files
BANDS = {
    'L5': {'blue': 486, 'green': 571, 'red': 660, 'nir': 839, 'swir1': 1678, 'swir2': 2217},
    'L7': {'blue': 479, 'green': 561, 'red': 661, 'nir': 835, 'swir1': 1650, 'swir2': 2208},
    'L8': {'coastal': 443, 'blue': 483, 'green': 561, 'red': 655, 'nir': 865, 'swir1': 1609, 'swir2': 2201},
    'L9': {'coastal': 443, 'blue': 482, 'green': 561, 'red': 654, 'nir': 865, 'swir1': 1608, 'swir2': 2201},
    'S2A': {'blue': 492, 'green': 560, 'red': 665, 'nir': 865, 'swir1': 1614, 'swir2': 2202},
    'S2B': {'blue': 492, 'green': 559, 'red': 665, 'nir': 864, 'swir1': 1610, 'swir2': 2186},
}
VISIBLE = ('blue', 'green', 'red')
RESOLUTION = {'L5': 30, 'L7': 30, 'L8': 30, 'L9': 30, 'S2A': 10, 'S2B': 10}


def config():
    if not CONFIG.exists():
        sys.exit('config.yml not found. Copy config.example.yml to config.yml and set your folders.')
    with open(CONFIG) as h:
        return yaml.safe_load(h)


def folder(c, name):
    """An output folder below 'work', created when it does not exist."""
    p = Path(c['work']) / name
    p.mkdir(parents=True, exist_ok=True)
    return p


def login(user, secret):
    """User name and token from the environment. They are never written to a file or printed."""
    if not os.environ.get(user) or not os.environ.get(secret):
        sys.exit(f'Set {user} and {secret} in your terminal first.')
    return os.environ[user], os.environ[secret]


def dates(s):
    """Dates with or without a time, without a time zone."""
    if not pd.api.types.is_datetime64_any_dtype(s):
        s = pd.to_datetime(s, errors='coerce', format='ISO8601', utc=True)
    return s.dt.tz_localize(None) if s.dt.tz is not None else s


def sensor_of(name):
    """L5, L7, L8, L9, S2A or S2B from the name of an ACOLITE file, or None."""
    s = Path(name).name.split('_')[0].upper()
    return s if s in BANDS else None


def scene_files(folders):
    """All ACOLITE surface reflectance files as a list of (sensor, 'YYYY-MM-DD', path)."""
    out = []
    for f in sorted(p for d in folders for p in Path(d).rglob('*_L2R.nc')):
        s, x = sensor_of(f), f.name.split('_')
        if s and len(x) > 4 and x[2].isdigit():
            out.append((s, f'{x[2]}-{x[3]}-{x[4]}', f))
    return out


def nearest_pixel(lat_var, lon_var, lat, lon, max_m, step=50):
    """Row and column of the pixel at a point, or None when the point is farther than max_m (m) from every pixel center."""
    def read(v, w):
        x = np.ma.filled(v[w].astype('f8'), np.nan)
        x[np.abs(x) > 360] = np.nan
        return x
    c = np.cos(np.radians(lat))
    a, o = read(lat_var, np.s_[::step, ::step]), read(lon_var, np.s_[::step, ::step])
    q = (a - lat) ** 2 + ((o - lon) * c) ** 2
    if not np.isfinite(q).any():
        return None
    i, j = np.unravel_index(np.nanargmin(q), q.shape)
    r0, c0 = max(i * step - step - 10, 0), max(j * step - step - 10, 0)
    w = np.s_[r0:i * step + step + 11, c0:j * step + step + 11]
    q = (read(lat_var, w) - lat) ** 2 + ((read(lon_var, w) - lon) * c) ** 2
    if not np.isfinite(q).any():
        return None
    i, j = np.unravel_index(np.nanargmin(q), q.shape)
    return (i + r0, j + c0) if np.sqrt(q[i, j]) * 111195 <= max_m else None
