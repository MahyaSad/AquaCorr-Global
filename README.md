# AquaCorr-Global

Code of the AquaCorr-Global dataset: satellite reflectance over water, paired with field measurements of water quality on the same day.

![Sites of the field measurements by data source](docs/aquacorr_sites.png)

*Sites of the field measurements in AquaCorr-Global, colored by data source.*

- **Field data:** 12.5 million records of chlorophyll-a, total suspended solids, Secchi depth, CDOM absorption, turbidity, and dissolved and total organic carbon, from six public databases
- **Satellites:** Landsat 5, 7, 8, 9 and Sentinel-2A, 2B, 1984 to 2024
- **Atmospheric correction:** ACOLITE Dark Spectrum Fitting with the same settings for all six sensors
- **Matchups:** about 2 million, with quality flags

**Download the data:** https://doi.org/10.5281/zenodo.21927415

## Use the data

```python
import pandas as pd

t = pd.read_parquet('aquacorr_matchups.parquet')
good = t[t.passed_qc.astype(bool)]         # matchups that passed all quality checks
landsat8 = good[good.sensor == 'L8']
print(landsat8[['chla_value', 'rrs_483', 'rrs_561', 'rrs_655']].dropna().describe())
```

All columns and flags are explained in [docs/data_dictionary.md](docs/data_dictionary.md). A longer example is [examples/open_dataset.py](examples/open_dataset.py).

> **Units.** In version 1 of the Zenodo files, the `rrs_` columns hold water surface reflectance (no unit). Divide them by π to get remote sensing reflectance in sr⁻¹. The code here already does this.

## Steps

| Step | Script | What it does |
|---|---|---|
| 1 | `scripts/01_harmonize_insitu.py` | Merges the six field databases into one table |
| 2 | `scripts/02_find_scenes.py` | Finds the cloud-free scenes of the same day in Google Earth Engine |
| 3 | `scripts/03_download_landsat.py` | Downloads Landsat Level-1 from USGS |
| 4 | `scripts/04_download_sentinel2.py` | Downloads Sentinel-2 Level-1C from Copernicus |
| 5 | `scripts/05_run_acolite.py` | Atmospheric correction, with [acolite/aquacorr_settings.txt](acolite/aquacorr_settings.txt) |
| 6 | `scripts/06_build_matchups.py` | Reads the 3 x 3 pixels at each site and sets the quality flags |
| 7 | `scripts/07_add_source_flags.py` | Adds method, tier, depth and outlier information of the field databases |
| 8 | `scripts/08_export_dataset.py` | Writes the GeoParquet, CSV, Zarr and metadata files |

The comparison with the GLORIA field spectra is in `validation/`: first `land_reflectance_at_gloria.js` in the Earth Engine Code Editor, then `validate_gloria.py`.

## Installation

Python 3.11 or newer.

```bash
git clone https://github.com/MahyaSad/AquaCorr-Global.git
cd AquaCorr-Global
pip install -r requirements.txt
cp config.example.yml config.yml           # then set your folders in config.yml
python tests/test_pipeline.py              # small test, needs no account and no data
```

Step 5 also needs [ACOLITE](https://github.com/acolite/acolite) (generic distribution, commit `99f332c`) and its Python packages.

The field databases are not part of this repository. [docs/input_data.md](docs/input_data.md) lists where to get them.

## Accounts

| Step | Free account | How the scripts read it |
|---|---|---|
| 2 | [Google Earth Engine](https://earthengine.google.com) | `earthengine authenticate` |
| 3 | [USGS](https://ers.cr.usgs.gov) with an M2M token | `USGS_USERNAME`, `USGS_TOKEN` |
| 4 | [Copernicus Data Space](https://dataspace.copernicus.eu) | `CDSE_USERNAME`, `CDSE_PASSWORD` |
| 5 | [NASA Earthdata](https://urs.earthdata.nasa.gov), for the MERRA-2 fields | read by ACOLITE, see its manual |

The names in capital letters are environment variables. Never write a password or token into a file of this repository.

## Large runs

The full record has several hundred thousand scenes and needs a computing cluster. Steps 3 to 6 take `--part k/n`, so that n jobs can work at the same time. All steps can be stopped and started again. With `--delete-level1`, step 5 deletes each Level-1 scene after its corrected file is saved.

```bash
#SBATCH --array=1-20
python scripts/06_build_matchups.py --part $SLURM_ARRAY_TASK_ID/20      # when all jobs are finished: --merge
```

## Citation

Please cite the paper and the dataset:

> Hashemi, M. G. Z., Bolten, J. D., Kumar, S. V., & Seegers, B. N. AquaCorr-Global: A Multi-Sensor, Multi-Decadal Water Quality Matchup Dataset for Inland and Coastal Waters. *Water Resources Research*, in revision.

> Hashemi, M. G. Z., et al. (2026). AquaCorr-Global [Dataset]. Zenodo. https://doi.org/10.5281/zenodo.21927415

Please also cite the field databases that you use ([docs/input_data.md](docs/input_data.md)) and ACOLITE ([Vanhellemont and Ruddick, 2018](https://doi.org/10.1016/j.rse.2018.07.015); [Vanhellemont, 2019](https://doi.org/10.1016/j.rse.2019.03.010)).

## License and contact

The code has the MIT license, the dataset CC-BY-4.0. This work was supported by the NASA Earth Science Division.

Mahya Hashemi, NASA Goddard Space Flight Center: mahyasadat.ghazizadehhashemi@nasa.gov. Questions and problems are also welcome as a GitHub issue.
