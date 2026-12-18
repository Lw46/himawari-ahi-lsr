"""Sun and viewing angles for the Himawari-8/9 AHI land surface reflectance grids.

The dataset does not ship angle files; compute them with this script instead.
Only numpy is needed (rasterio is optional, for writing GeoTIFF).

Conventions (the same as used in the atmospheric correction):
  * Grid: geographic lat/lon (EPSG:4326), upper-left corner 85E, 60N; 0.01 deg (12000 x 12000,
    bands 1-4) or 0.02 deg (6000 x 6000, bands 5-6 and cloud mask). Angles are computed at
    pixel centres.
  * Time: a full-disk scan takes 10 minutes, so the sun angles are computed at the middle of
    the scan, i.e. the file time HHMM + 5 minutes (UTC).
  * Zenith angles in degrees from the vertical; azimuth angles in degrees clockwise from north
    (0 = N, 90 = E), giving the direction from the pixel TOWARDS the sun / satellite.
  * Satellite: geostationary at 140.7E (Himawari-8 and Himawari-9).

Python:
    import datetime as dt, ahi_angles as aa
    lon, lat = aa.grid(0.01, bbox=(139, 35, 141, 37))          # west, south, east, north
    t = aa.scan_time("H09_20240902_0300_B03_SR.tif")             # 2024-09-02 03:05 UTC
    sza, saa = aa.sun_angles(t, lon, lat)
    vza, vaa = aa.view_angles(lon, lat)
    raa = aa.relative_azimuth(saa, vaa)

Command line (writes a 4-band float32 GeoTIFF: SZA, SAA, VZA, VAA):
    python ahi_angles.py H09_20240902_0300 --res 0.01 --bbox 139 35 141 37 -o angles.tif

Accuracy: the solar position follows the NOAA solar calculator (Meeus); it agrees with the
angle files used in the processing to better than 0.1 deg (see README).
"""
from __future__ import annotations

import argparse
import datetime as dt
import re

import numpy as np

SAT_LON = 140.7          # deg E, Himawari-8/9 nominal position
X0, Y0 = 85.0, 60.0      # upper-left corner of the grid (deg)
A_WGS84 = 6378.137       # km
F_WGS84 = 1 / 298.257223563
R_GEO = 42164.16         # km, geostationary orbit radius from Earth's centre


def grid(res: float = 0.01, bbox: tuple | None = None):
    """Pixel-centre lon/lat (2-D arrays) of the dataset grid, optionally cut to a bbox
    (west, south, east, north) snapped to whole pixels."""
    n = int(round(120 / res))
    j0, j1, i0, i1 = 0, n, 0, n
    if bbox is not None:
        w, s, e, nn = bbox
        j0, j1 = int(np.floor((w - X0) / res)), int(np.ceil((e - X0) / res))
        i0, i1 = int(np.floor((Y0 - nn) / res)), int(np.ceil((Y0 - s) / res))
        j0, i0, j1, i1 = max(j0, 0), max(i0, 0), min(j1, n), min(i1, n)
    lon = X0 + res * (np.arange(j0, j1) + 0.5)
    lat = Y0 - res * (np.arange(i0, i1) + 0.5)
    lon2, lat2 = np.meshgrid(lon, lat)
    return lon2, lat2


def scan_time(name: str) -> dt.datetime:
    """Middle of the scan (UTC) from a file name like H09_20240902_0300_..."""
    m = re.search(r"(\d{8})_(\d{4})", name)
    if not m:
        raise ValueError(f"no YYYYMMDD_HHMM in {name!r}")
    return dt.datetime.strptime(m.group(1) + m.group(2), "%Y%m%d%H%M") + dt.timedelta(minutes=5)


def sun_angles(t: dt.datetime, lon, lat):
    """Solar zenith and azimuth (deg) at UTC time t (naive datetime = UTC)."""
    lon = np.asarray(lon, dtype="f8")
    lat = np.asarray(lat, dtype="f8")
    if t.tzinfo is not None:
        t = t.astimezone(dt.timezone.utc).replace(tzinfo=None)
    # Julian century (NOAA solar calculator, Meeus)
    jd = (t - dt.datetime(2000, 1, 1, 12)).total_seconds() / 86400.0 + 2451545.0
    T = (jd - 2451545.0) / 36525.0
    L0 = np.radians((280.46646 + T * (36000.76983 + 0.0003032 * T)) % 360)
    M = np.radians(357.52911 + T * (35999.05029 - 0.0001537 * T))
    e = 0.016708634 - T * (0.000042037 + 0.0000001267 * T)
    C = np.radians(np.sin(M) * (1.914602 - T * (0.004817 + 0.000014 * T))
                   + np.sin(2 * M) * (0.019993 - 0.000101 * T) + np.sin(3 * M) * 0.000289)
    true_lon = L0 + C
    omega = np.radians(125.04 - 1934.136 * T)
    app_lon = true_lon - np.radians(0.00569 + 0.00478 * np.sin(omega))
    eps0 = 23 + (26 + (21.448 - T * (46.815 + T * (0.00059 - T * 0.001813))) / 60) / 60
    eps = np.radians(eps0 + 0.00256 * np.cos(omega))
    decl = np.arcsin(np.sin(eps) * np.sin(app_lon))
    y = np.tan(eps / 2) ** 2
    eqt = 4 * np.degrees(y * np.sin(2 * L0) - 2 * e * np.sin(M) + 4 * e * y * np.sin(M) * np.cos(2 * L0)
                         - 0.5 * y * y * np.sin(4 * L0) - 1.25 * e * e * np.sin(2 * M))   # minutes
    minutes = t.hour * 60 + t.minute + t.second / 60 + t.microsecond / 6e7
    tst = (minutes + eqt + 4 * lon) % 1440                      # true solar time, minutes
    ha = np.radians(np.where(tst / 4 < 0, tst / 4 + 180, tst / 4 - 180))
    la = np.radians(lat)
    cosz = np.clip(np.sin(la) * np.sin(decl) + np.cos(la) * np.cos(decl) * np.cos(ha), -1, 1)
    sza = np.degrees(np.arccos(cosz))
    saa = np.degrees(np.arctan2(np.sin(ha), np.cos(ha) * np.sin(la) - np.tan(decl) * np.cos(la))) + 180
    return sza, saa % 360


def view_angles(lon, lat, sat_lon: float = SAT_LON):
    """Viewing (satellite) zenith and azimuth (deg) for a geostationary satellite at sat_lon,
    on the WGS84 ellipsoid (geodetic lat/lon, surface height 0)."""
    lon = np.radians(np.asarray(lon, dtype="f8"))
    lat = np.radians(np.asarray(lat, dtype="f8"))
    e2 = F_WGS84 * (2 - F_WGS84)
    N = A_WGS84 / np.sqrt(1 - e2 * np.sin(lat) ** 2)
    p = np.stack([N * np.cos(lat) * np.cos(lon), N * np.cos(lat) * np.sin(lon), N * (1 - e2) * np.sin(lat)])
    sl = np.radians(sat_lon)
    s = np.array([R_GEO * np.cos(sl), R_GEO * np.sin(sl), 0.0]).reshape(3, *([1] * lat.ndim))
    v = s - p
    v /= np.linalg.norm(v, axis=0)
    up = np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
    east = np.stack([-np.sin(lon), np.cos(lon), np.zeros_like(lon)])
    north = np.stack([-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)])
    vza = np.degrees(np.arccos(np.clip((v * up).sum(0), -1, 1)))
    vaa = np.degrees(np.arctan2((v * east).sum(0), (v * north).sum(0))) % 360
    return vza, vaa


def relative_azimuth(saa, vaa):
    """Relative azimuth |SAA - VAA| folded to 0..180 deg."""
    d = np.abs(np.asarray(saa) - np.asarray(vaa)) % 360
    return np.where(d > 180, 360 - d, d)


def scattering_angle(sza, saa, vza, vaa):
    """Scattering angle (deg): 180 = exact backscatter (hotspot), small = forward scattering."""
    z0, z1 = np.radians(sza), np.radians(vza)
    phi = np.radians(np.asarray(saa) - np.asarray(vaa))
    c = -np.cos(z0) * np.cos(z1) - np.sin(z0) * np.sin(z1) * np.cos(phi)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("scan", help="file name or H0S_YYYYMMDD_HHMM of the scan")
    ap.add_argument("--res", type=float, default=0.01, choices=[0.01, 0.02])
    ap.add_argument("--bbox", type=float, nargs=4, metavar=("W", "S", "E", "N"))
    ap.add_argument("-o", "--out", default="angles.tif")
    a = ap.parse_args()
    import rasterio
    from rasterio.transform import from_origin
    lon, lat = grid(a.res, a.bbox)
    t = scan_time(a.scan)
    sza, saa = sun_angles(t, lon, lat)
    vza, vaa = view_angles(lon, lat)
    west, north = lon[0, 0] - a.res / 2, lat[0, 0] + a.res / 2
    prof = dict(driver="GTiff", width=lon.shape[1], height=lon.shape[0], count=4, dtype="float32",
                crs="EPSG:4326", transform=from_origin(west, north, a.res, a.res), compress="zstd",
                tiled=True, blockxsize=512, blockysize=512)
    with rasterio.open(a.out, "w", **prof) as d:
        for k, (name, arr) in enumerate([("SZA", sza), ("SAA", saa), ("VZA", vza), ("VAA", vaa)], 1):
            d.write(arr.astype("f4"), k)
            d.set_band_description(k, name)
        d.update_tags(time_utc=f"{t:%Y-%m-%dT%H:%M:%S}+00:00", note="sun angles at scan start + 5 min")
    print(f"wrote {a.out}: {lon.shape[0]} x {lon.shape[1]} pixels, sun at {t:%Y-%m-%d %H:%M} UTC")


if __name__ == "__main__":
    main()
