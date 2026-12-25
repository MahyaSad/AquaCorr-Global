# Columns of aquacorr_matchups

One row is one site, one day, one sensor and one scene.

| Column | Meaning |
|---|---|
| `matchup_id` | Number of the row |
| `site_id` | Name of the site in the source database |
| `source` | Source database. Two names, for example `AquaMatch,AquaSat_v1`: both contain the measurement |
| `quality_tier` | A to E, see below |
| `lat`, `lon` | Position of the site (degrees, WGS 84) |
| `date_insitu`, `date_satellite` | Day of the field sample and of the image. Always the same day |
| `sensor` | `L5`, `L7`, `L8`, `L9`, `S2A`, `S2B` |
| `scene_id` | Name of the ACOLITE file |
| `resolution_m` | Pixel size: 30 (Landsat) or 10 (Sentinel-2) |
| `sza`, `vza`, `raa` | Solar zenith, view zenith and relative azimuth angle (degrees) |
| `overpass_utc` | Time of the image (UTC) |
| `rrs_<nm>` | Remote sensing reflectance of the pixel at the site, at this center wavelength (sr⁻¹) |
| `rrs_<nm>_median`, `_mean`, `_std`, `_cv` | Statistics of the 3 x 3 pixels around the site |
| `window_valid_pixels` | Pixels of the 3 x 3 window with a value in all bands |
| `<param>_value` | Field measurement. `<param>`: `chla`, `tss`, `sdd`, `acdom440`, `turbidity`, `doc`, `toc` |
| `<param>_n_same_day` | Number of field samples of this day behind the value |
| `<param>_std_same_day` | Their standard deviation |
| `<param>_selection` | `single`, `daily_mean`, `daily_median` or `not_measured` |
| `<param>_srcflag` | Information of the source database, see below |
| `coord_centroid` | 1: the position is the center of the lake, not the sampling place |

In version 1 of the dataset, the `rrs_` columns are water surface reflectance. Divide them by π.

## Center wavelengths (nm)

| Sensor | Coastal | Blue | Green | Red | NIR | SWIR-1 | SWIR-2 |
|---|---|---|---|---|---|---|---|
| Landsat 5 | | 486 | 571 | 660 | 839 | 1678 | 2217 |
| Landsat 7 | | 479 | 561 | 661 | 835 | 1650 | 2208 |
| Landsat 8 | 443 | 483 | 561 | 655 | 865 | 1609 | 2201 |
| Landsat 9 | 443 | 482 | 561 | 654 | 865 | 1608 | 2201 |
| Sentinel-2A | | 492 | 560 | 665 | 865 | 1614 | 2202 |
| Sentinel-2B | | 492 | 559 | 665 | 864 | 1610 | 2186 |

## Quality flags of the satellite data

| Flag | True when |
|---|---|
| `flag_negative_rrs` | a visible band is negative at the site |
| `flag_high_cv` | the coefficient of variation of the 3 x 3 pixels is above 25% in a visible band |
| `flag_insufficient_pixels` | fewer than 5 of the 9 pixels are valid |
| `flag_high_sza` | the solar zenith angle is above 70°. Such scenes are not used, so this flag is never set |
| `flag_acolite` | no visible band has a value |
| `passed_qc` | none of the five flags is set |

All matchups are kept. Choose the flags that fit your application.

## Quality tiers of the field data

| Tier | Sources |
|---|---|
| A | GLORIA |
| B | SeaBASS |
| C | AquaMatch restrictive, ChemLotUS |
| D | AquaMatch narrowed, AquaSat v1 |
| E | AquaMatch inclusive, Caravan-Qual |

## Bits of `<param>_srcflag`

| Bits | Field | Values |
|---|---|---|
| 0-1 | `method_class` | 0 unknown, 1 extraction or laboratory, 2 in vivo (chlorophyll-a) or sensor (turbidity), 3 curated (GLORIA, SeaBASS) |
| 2-3 | `quality_tier` | 0 not applicable, 1 restrictive, 2 narrowed, 3 inclusive (AquaMatch) |
| 4-5 | `fraction` | 0 not applicable, 1 dissolved, 2 total, 3 unknown (ChemLotUS) |
| 6-7 | `depth_type` | 0 not reported, 1 discrete, 2 integrated, 3 mixed (AquaMatch) |
| 8 | `outlier` | 1 possible outlier in the source database (ChemLotUS) |
| 9 | `recommended` | 1 extraction-based method or AquaMatch restrictive tier |

```python
flag = t.chla_srcflag.to_numpy()
method_class = flag & 0b11
quality_tier = (flag >> 2) & 0b11
recommended = (flag >> 9) & 1
```

Laboratory extraction and in vivo fluorescence do not measure the same quantity. For chlorophyll-a algorithms, use the `recommended` records or select one `method_class`.
