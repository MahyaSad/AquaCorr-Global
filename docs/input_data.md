# Input data

The field databases are public. Download them, and write the file names into `config.yml`.

| Source | Water | File in `config.yml` | Reference |
|---|---|---|---|
| AquaMatch | Lakes and reservoirs, US | `chla_harmonized_final.csv`, `sdd_harmonized_final.csv` | [Brousil et al. (2024)](https://doi.org/10.6073/pasta/4c795593504d927ac546a36e5dc9fdb0), Chl-a; [EDI 1856](https://portal.edirepository.org/nis/mapbrowse?scope=edi&identifier=1856), Secchi depth |
| ChemLotUS | Rivers and streams, US | `ChemLotUSDataTableChla.csv`, `ChemLotUSDataTableTSSTu.csv`, `ChemLotUSDataTableTOC.csv` | [Fernandez et al. (2025)](https://doi.org/10.1029/2024WR039355) |
| AquaSat v1 | Lakes, rivers, estuaries, US | `sr_wq_rs_join.csv` | [Ross et al. (2019)](https://doi.org/10.1029/2019WR024883) |
| SeaBASS | Coastal waters and estuaries, US | prepared table, see below | [Werdell et al. (2003)](https://doi.org/10.1029/2003EO380001), https://seabass.gsfc.nasa.gov |
| GLORIA | Inland and coastal waters, worldwide | prepared table, see below | [Lehmann et al. (2023)](https://doi.org/10.1038/s41597-023-01973-y) |
| Caravan-Qual | Streams outside the US | prepared table, see below | [Jones et al. (2026)](https://doi.org/10.1038/s41597-026-07352-7) |

## Prepared tables

**SeaBASS** (`seabass`): chlorophyll-a at stations with a water depth of 200 m or less. Columns: `latitude`, `longitude`, `datetime` (UTC), `chlorophyll_a_mg_m3`.

**GLORIA** (`gloria`): one row per record, without the samples that have a GLORIA quality flag. Columns: `site_id`, `lat`, `lon`, `date`, `parameter` (`Chla`, `TSS`, `SDD`, `aCDOM440`), `value`.

**Caravan-Qual** (`caravan_qual`): one row per record, only stations outside the contiguous United States. Columns: `site_id`, `lat`, `lon`, `date`, `parameter` (`Chla`, `TSS`, `Turbidity`, `DOC`, `TOC`), `value`.

## Units and limits

Values outside these limits are left out.

| Parameter | Unit | Lowest | Highest |
|---|---|---|---|
| Chla, chlorophyll-a | mg m⁻³ | 0.001 | 5,000 |
| TSS, total suspended solids | mg L⁻¹ | 0.01 | 50,000 |
| SDD, Secchi depth | m | 0.01 | 50 |
| aCDOM440, CDOM absorption at 440 nm | m⁻¹ | 0.001 | 100 |
| Turbidity | NTU | 0.01 | 50,000 |
| DOC, dissolved organic carbon | mg L⁻¹ | 0.01 | 500 |
| TOC, total organic carbon | mg L⁻¹ | 0.01 | 1,000 |

## Validation

`gloria_metadata` and `gloria_rrs` are the files `GLORIA_meta_and_lab.csv` and `GLORIA_Rrs.csv` of [Lehmann et al. (2023)](https://doi.org/10.1038/s41597-023-01973-y).
