# Himawari-8/9 AHI Land Surface Reflectance on AWS

<!-- DRAFT. Remaining TODO items are marked "TODO". -->

Ten-minute land surface reflectance (SR) from the Advanced Himawari Imager (AHI) on the
geostationary satellites Himawari-8 and Himawari-9. The data cover East Asia, Southeast Asia,
Oceania and the West Pacific (85°E–205°E, 60°N–60°S) from July 2015 onward. The dataset is
produced by the Ichii Laboratory, Center for Environmental Remote Sensing (CEReS), Chiba
University.

| | |
|---|---|
| Bucket | `s3://ceres-himawari-lsr/` (us-west-2), public, no AWS account needed |
| Registry entry | https://registry.opendata.aws/ceres-himawari-lsr/ (TODO, after launch) |
| Tutorial | [get-to-know-a-dataset.ipynb](get-to-know-a-dataset.ipynb) |
| License | [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) |
| Questions and issues | [GitHub Issues](https://github.com/Lw46/himawari-ahi-lsr/issues) |

## Quick start

List one day and download one file with the AWS CLI. You do not need credentials:

```bash
aws s3 ls --no-sign-request s3://ceres-himawari-lsr/data/cog/2024/07/15/
aws s3 cp --no-sign-request s3://ceres-himawari-lsr/data/cog/2024/07/15/H09_20240715_0300_B03_SR.tif .
```

Read only a small window directly from S3 with Python (rasterio). You do not need to
download the whole file:

```python
import os, rasterio
from rasterio.windows import from_bounds

os.environ["AWS_NO_SIGN_REQUEST"] = "YES"
url = "s3://ceres-himawari-lsr/data/cog/2024/07/15/H09_20240715_0300_B03_SR.tif"
with rasterio.open(url) as src:
    win = from_bounds(138.5, 34.8, 141.0, 36.9, src.transform)   # west, south, east, north
    red = src.read(1, window=win, masked=True) * src.scales[0]    # reflectance (0-1)
```

You can also use GDAL directly: `gdalinfo /vsis3/ceres-himawari-lsr/data/cog/...` with
`AWS_NO_SIGN_REQUEST=YES`.

## Bucket layout

```
s3://ceres-himawari-lsr/
└── data/cog/YYYY/MM/DD/
    ├── H0S_YYYYMMDD_HHMM_B01_SR.tif   ... H0S_YYYYMMDD_HHMM_B06_SR.tif
    └── H0S_YYYYMMDD_HHMM_CM.tif
```

- `YYYYMMDD_HHMM` is the start time of the full-disk scan, in **UTC**. Scans start every
  10 minutes.
- `H0S` is the satellite: `H08` (Himawari-8) for scans before 2022-12-13 05:00 UTC and `H09`
  (Himawari-9) from then on (see [Satellites](#satellites)).
- One folder holds one UTC day. For example, `2024/07/15/` holds the scans from
  00:00 to 13:50 UTC and from 23:00 to 23:50 UTC on 15 July 2024. The 23:xx scans are the
  morning of the *next* local day in East Asia.

### File naming and products

| File suffix | Content | Grid | Data type | Scale | Nodata |
|---|---|---|---|---|---|
| `B01_SR` | SR, band 1, 0.47 µm (blue) | 0.01°, 12000 × 12000 | int16 | 0.0001 | −32768 |
| `B02_SR` | SR, band 2, 0.51 µm (green) | 0.01°, 12000 × 12000 | int16 | 0.0001 | −32768 |
| `B03_SR` | SR, band 3, 0.64 µm (red) | 0.01°, 12000 × 12000 | int16 | 0.0001 | −32768 |
| `B04_SR` | SR, band 4, 0.86 µm (NIR) | 0.01°, 12000 × 12000 | int16 | 0.0001 | −32768 |
| `B05_SR` | SR, band 5, 1.6 µm (SWIR) | 0.02°, 6000 × 6000 | int16 | 0.0001 | −32768 |
| `B06_SR` | SR, band 6, 2.3 µm (SWIR) | 0.02°, 6000 × 6000 | int16 | 0.0001 | −32768 |
| `CM` | Cloud mask: clear-sky index, 0 (cloudy) to 100 (clear); ≥ 95 is treated as clear | 0.02°, 6000 × 6000 | uint8 | 0.01 | 255 |

To get physical values, multiply the stored integer by the scale. The scale is also stored in
the file (`src.scales` in rasterio). Example: a stored value of 2315 in `B04_SR` is a NIR
reflectance of 0.2315.

### Common properties

- **Coordinate system:** geographic latitude/longitude, WGS 84 (EPSG:4326). The grid
  extends past 180°E: longitudes run from 85° to 205°, not wrapped to −155°. To read a region
  east of the date line, add 360° to its longitude.
- **Extent:** 85°E–205°E, 60°N–60°S. The upper-left corner is (85°E, 60°N). Pixel values are
  for the pixel area (`AREA_OR_POINT=Area`).
- **Format:** GeoTIFF, stored as Cloud Optimized GeoTIFF (COG) with 512 × 512 internal tiles and ZSTD compression
  (predictor 2). Each file has internal overviews at 1/4, 1/16 and 1/64 of the full resolution
  (average resampling) for fast low-resolution views. Use the full resolution for analysis. It can be read by GDAL ≥ 3.4, rasterio, xarray/rioxarray and QGIS.
- **Metadata tags in every file:** `acquisition_time` (ISO 8601, UTC), `band`,
  `product`, `satellite`.

### Valid pixels

- `SR` files contain values **over land only**. Ocean and large inland water bodies, space
  (outside the Earth disk) and pixels without valid input are set to nodata.
- **Clouds are not removed from the SR files.** Use the `CM` file to select clear-sky
  pixels. Pixels with a clear-sky index ≥ 0.95 are treated as clear in our publications.
- SR is computed only during daytime. Pixels near the terminator and at very high solar
  or viewing zenith angles are less reliable. **We recommend using data with solar zenith angle
  < 60°** (see [Known issues](#known-issues)) and viewing zenith angle < 65–70°.
- The 0.02° bands (B05, B06, CM) line up exactly with 2 × 2 blocks of the 0.01° grid.

### Sun and viewing angles

Angle files are not distributed. Compute them with [`ahi_angles.py`](ahi_angles.py) (numpy only):

```python
import ahi_angles as aa
lon, lat = aa.grid(0.01, bbox=(139, 35, 141, 37))     # pixel centres; 0.01 or 0.02 deg
t = aa.scan_time("H09_20240902_0300_B03_SR.tif")       # scan start + 5 min = 03:05 UTC
sza, saa = aa.sun_angles(t, lon, lat)                  # solar zenith / azimuth (deg)
vza, vaa = aa.view_angles(lon, lat)                    # satellite zenith / azimuth (deg)
```

or from the command line (4-band GeoTIFF: SZA, SAA, VZA, VAA):

```bash
python ahi_angles.py H09_20240902_0300 --res 0.01 --bbox 139 35 141 37 -o angles.tif
```

Angles used in the atmospheric correction:

| Period | Sun angles | Viewing angles | Same as |
|---|---|---|---|
| 2015–2023 | Precomputed 0.04° grid at the middle of the scan (file time + 5 min), repeated to the 0.01° / 0.02° pixels | Precomputed static files | `sun_angles_coarse(scan_time(name), res)` and `view_angles` |
| 2024–2025 | Computed for every pixel at the nominal start time (file time) | Computed (spherical Earth) | `sun_angles(scan_time(name, offset_minutes=0), lon, lat)` and `view_angles` |

`ahi_angles.py` reproduces these within 0.2° (solar zenith) and 0.05° (other angles). The
default (`offset_minutes=5`, middle of the scan) is closest to the true observation time and is
recommended for new analyses. Azimuths are clockwise from north, towards the sun / satellite.
The full 12000 × 12000 grid takes about 5 s for the sun angles and 10 s for the viewing angles
on one CPU core (the viewing angles never change, so compute them once); `sun_angles_coarse`
takes about 1 s. A small box is instant.

## Coverage

### Time

| Item | Coverage |
|---|---|
| Period | 2015-07-07 onward |
| Scans per day | about 89: 00:00–13:50 and 23:00–23:50 UTC, every 10 minutes. This is the daytime part of the full disk. |
| Missing scans | 02:40 UTC every day (the satellite's housekeeping slot), and other scans that JMA did not distribute |
| Cloud mask times | 2015-08-06 to 2020-08 and 2024: matches the SR scans. 2020-09 to 2023-12: 00:00–08:50 UTC only. 2015-07-07 to 2015-08-05 and 2025: not yet available. |
| Update | Processing up to 2025 is complete and the archive is being uploaded step by step. After that, new data are added every 1–2 months. |

### Satellites

| Period (UTC) | Satellite |
|---|---|
| 2015-07-07 to 2022-12-13 | Himawari-8 |
| 2022-12-13 onward | Himawari-9 |

Both satellites carry the same AHI instrument and are at 140.7°E. The `satellite` tag in each
file gives the satellite that made the scan.

## Processing summary

1. **Input.** AHI Level-1 full-disk data from the Japan Meteorological Agency (JMA). TOA
   reflectance is computed and resampled to the fixed latitude/longitude grid.
2. **Atmospheric correction.** TOA reflectance is converted to SR with an emulator of the
   6SV radiative-transfer code. The emulator is driven by the solar and viewing geometry and
   by aerosol optical thickness, total column water vapour and total column ozone from the
   Copernicus Atmosphere Monitoring Service reanalysis (**CAMS EAC4**).
3. **Cloud mask.** The cloud mask is produced by the AHIcm algorithm (Yamamoto et al. 2018,
   2022).
4. **Validation.** SR was evaluated against other satellite products and ground
   observations. Details and accuracy are in Li et al. (2025) and Zhang et al. (2025).

The SR is **not** corrected for the bidirectional reflectance distribution function (BRDF).
The sun moves during the day, but the satellite view angle at a pixel is fixed. So the
reflectance of a pixel changes during the day partly because of the sun–target–sensor
geometry, not only because the surface changes.

## Size

| | Volume |
|---|---|
| One SR file, 0.01° band | about 20–40 MB |
| One day, all products | about 12–13 GB |
| One year | about 4.4 TB |
| Whole archive (2015-07 to 2025-09) | about 45 TB |

Because the files are Cloud Optimized GeoTIFFs, you rarely need to download whole files:
GDAL fetches only the tiles that cover your window. For large analyses, run your code in the
same AWS region as the bucket (**us-west-2**). This makes reading faster.

## Known issues

- **Over-correction of the red band at low sun under hazy conditions.** When the aerosol optical
  thickness is high (CAMS AOT at 550 nm > ~0.4) and the sun–target–satellite geometry is close to forward
  scattering (scattering angle < ~120°), the red reflectance can be too low or even negative,
  and NDVI is then too high. Because the satellite is at 140.7°E, this happens mostly in the
  afternoon with a low sun in regions west of the satellite, for example the North China Plain.
  In clean air (AOT < 0.1) the same geometry shows no such problem.

  Two effects add up in these cases:
  1. **The top-of-atmosphere (TOA) signal is already low.** In forward-scattering geometry the
     sensor sees the shaded side of the canopy and the sun is low, so the TOA red reflectance is
     small. At six AERONET sites on the North China Plain (XiangHe, Yufa_PEK, Shijiazhuang-SZF,
     SONET_Xingtai, XuZhou-CUMT, Zhengzhou; clear scans in September 2024), the median TOA red
     reflectance was 0.050 at scattering angles < 90°, against 0.107 at 150–180°.
  2. **The aerosol path radiance removed by the correction is largest in forward scattering.**
     At scattering angles < 90° the correction lowered red reflectance by a median of 0.034
     (TOA 0.050 → surface 0.013), while at other angles the change was below 0.005. A small
     overestimate of the aerosol signal (aerosol amount or phase function) is then enough to
     push the result below zero: 40 % of these scans had negative red reflectance.

  At the same six sites, negative red reflectance occurred in **0–2 % of clear scans with solar
  zenith angle < 60°**, but in **28 % of afternoon scans with solar zenith angle 60–75°**.
  **We therefore recommend using only data with solar zenith angle < 60°**, and excluding pixels
  with negative reflectance. For daily or multi-day composites, using scans around local noon
  (for example 10:00–14:00 local solar time) avoids most of these cases.
- TODO: list periods with missing or degraded data (for example, satellite maintenance and
  gaps in the JMA input).
- **Cloud-mask coverage.** From 2020-09 to 2023-12 the cloud mask is available only for
  00:00–08:50 UTC; afternoon (local time in the west of the domain) and 23:xx UTC scans have
  no cloud mask in this period. There is no cloud mask yet for 2015-07-07 to 2015-08-05 and
  for 2025.

## Citation

If you use this dataset, please cite the method paper and the evaluation paper:

> Li, W., Ichii, K., Zhang, B., Yamamoto, Y., Yang, W., Miura, T., et al. (2025). Estimation
> and Evaluation of Land Surface Reflectance from a Next-Generation Geostationary
> Meteorological Satellite, Himawari-8/9 AHI. *Journal of the Meteorological Society of
> Japan*. https://doi.org/10.2151/jmsj.2025-005

> Zhang, B., Ichii, K., Li, W., Yamamoto, Y., Yang, W., Sharma, R. C., et al. (2025).
> Evaluation of Himawari-8 AHI land surface reflectance at mid-latitudes using LEO sensors
> with off-nadir observation. *Remote Sensing of Environment*, 316, 114491.
> https://doi.org/10.1016/j.rse.2024.114491

If you use the cloud mask, please also cite:

> Yamamoto, Y., Ishikawa, H., Oku, Y., & Hu, Z. (2018). An algorithm for land surface
> temperature retrieval using three thermal infrared bands of Himawari-8. *Journal of the
> Meteorological Society of Japan*, 96B, 59–76. https://doi.org/10.2151/jmsj.2018-005

> Yamamoto, Y., Ichii, K., Ryu, Y., Kang, M., & Murayama, S. (2022). Uncertainty
> quantification in land surface temperature retrieved from Himawari-8/AHI data by
> operational algorithms. *ISPRS Journal of Photogrammetry and Remote Sensing*, 191, 171–187.
> https://doi.org/10.1016/j.isprsjprs.2022.07.008

## License

This dataset is released under the
[Creative Commons Attribution-NonCommercial 4.0 International License (CC BY-NC 4.0)](https://creativecommons.org/licenses/by-nc/4.0/).
You may share and adapt the data for non-commercial purposes if you give appropriate credit.
For commercial use, please contact liwei97@chiba-u.jp.

## Acknowledgements

Himawari-8/9 data were provided by the Japan Meteorological Agency. Aerosol, water vapour
and ozone fields are from the Copernicus Atmosphere Monitoring Service (CAMS) EAC4
reanalysis. Hosting is provided by the
[AWS Open Data Sponsorship Program](https://aws.amazon.com/opendata/open-data-sponsorship-program/).
This work was supported by the JSPS Core-to-Core Program (Grant Number JPJSCCA20220008),
the MEXT Virtual Laboratory (VL) project, and JSPS KAKENHI Grant Number JP22H05004.
