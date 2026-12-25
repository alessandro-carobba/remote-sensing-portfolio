"""
Final Project, Sentinel-1 flood damage assessment, Porto Alegre, 11 May 2024
Alessandro Carobba 115012050

Checks made outside Earth Engine. This script reads the GeoTIFFs of the HyP3
interferogram (11 May to 4 June 2024) and measures
  1. all the open water of 11 May, with the same cut used in Earth Engine
  2. the coherence of the built-up ground, by height above the lake
  3. the low built-up ground that lost its coherence
  4. the flooded area in nine towns, beside the numbers published by MapBiomas

Needs:  pip install numpy opencv-python tifffile
Usage:  python city_and_water.py <folder of the unzipped HyP3 product> [geojs-43-mun.json]
"""
import glob
import json
import sys

import cv2
import numpy as np
import tifffile

WINDOW = (-51.80, -30.25, -50.90, -29.72)   # study window: west, south, east, north
CUT_VV = -14.10                             # Otsu cut found by Earth Engine (dB)
PIXEL_KM2 = 0.0016                          # one 40 m pixel

# Land and urban land hit by the flood (ha), MapBiomas technical note, June 2024.
# These are the nine towns that lie entirely in the study window.
MAPBIOMAS = {
    'Alvorada': (1041, 61), 'Cachoeirinha': (358, 87), 'Canoas': (6408, 2895),
    'Charqueadas': (10651, 131), 'Eldorado do Sul': (19441, 710), 'Esteio': (1386, 374),
    'Nova Santa Rita': (11457, 192), 'Porto Alegre': (11193, 2631), 'Sapucaia do Sul': (575, 149)}


def read(folder, tag):
    """One layer of the product and its position (upper left corner, UTM 22S)."""
    path = glob.glob(f'{folder}/*_{tag}.tif')[0]
    page = tifffile.TiffFile(path).pages[0]
    corner = page.tags[33922].value
    return cv2.imread(path, cv2.IMREAD_UNCHANGED).astype(np.float32), corner[3], corner[4]


def lonlat(x, y, zone=22):
    """UTM south to longitude and latitude (WGS 84)."""
    a, f, k0 = 6378137.0, 1 / 298.257223563, 0.9996
    e2 = f * (2 - f)
    ep2 = e2 / (1 - e2)
    m = (y - 1e7) / k0
    mu = m / (a * (1 - e2 / 4 - 3 * e2**2 / 64 - 5 * e2**3 / 256))
    e1 = (1 - np.sqrt(1 - e2)) / (1 + np.sqrt(1 - e2))
    p = (mu + (3 * e1 / 2 - 27 * e1**3 / 32) * np.sin(2 * mu)
         + (21 * e1**2 / 16 - 55 * e1**4 / 32) * np.sin(4 * mu)
         + (151 * e1**3 / 96) * np.sin(6 * mu))
    c, t = ep2 * np.cos(p)**2, np.tan(p)**2
    n = a / np.sqrt(1 - e2 * np.sin(p)**2)
    r = a * (1 - e2) / (1 - e2 * np.sin(p)**2)**1.5
    d = (x - 5e5) / (n * k0)
    lat = p - (n * np.tan(p) / r) * (d**2 / 2 - (5 + 3*t + 10*c - 4*c**2 - 9*ep2) * d**4 / 24)
    lon = (d - (1 + 2*t + c) * d**3 / 6) / np.cos(p)
    return np.degrees(lon) + zone * 6 - 183, np.degrees(lat)


def utm(lon, lat, zone=22):
    """Longitude and latitude (WGS 84) to UTM south."""
    a, f, k0 = 6378137.0, 1 / 298.257223563, 0.9996
    e2 = f * (2 - f)
    ep2 = e2 / (1 - e2)
    p = np.radians(lat)
    n = a / np.sqrt(1 - e2 * np.sin(p)**2)
    t, c = np.tan(p)**2, ep2 * np.cos(p)**2
    d = np.radians(lon - (zone * 6 - 183)) * np.cos(p)
    m = a * ((1 - e2 / 4 - 3 * e2**2 / 64 - 5 * e2**3 / 256) * p
             - (3 * e2 / 8 + 3 * e2**2 / 32 + 45 * e2**3 / 1024) * np.sin(2 * p)
             + (15 * e2**2 / 256 + 45 * e2**3 / 1024) * np.sin(4 * p)
             - (35 * e2**3 / 3072) * np.sin(6 * p))
    x = 5e5 + k0 * n * (d + (1 - t + c) * d**3 / 6)
    y = 1e7 + k0 * (m + n * np.tan(p) * (d**2 / 2 + (5 - t + 9*c + 4*c**2) * d**4 / 24))
    return x, y


def mean(img, size):
    return cv2.blur(img.astype(np.float32), (size, size))


def sieve(mask, smallest):
    """Removes patches with fewer pixels than smallest."""
    _, label, stats, _ = cv2.connectedComponentsWithStats(mask.astype(np.uint8), connectivity=8)
    keep = stats[:, cv2.CC_STAT_AREA] >= smallest
    keep[0] = False
    return keep[label]


def main(folder, borders=None):
    power, x0, y0 = read(folder, 'amp')           # sigma0 VV of 11 May, linear power
    coh = read(folder, 'corr')[0]
    dem = read(folder, 'dem')[0]
    water_mask = read(folder, 'water_mask')[0]    # 0 = permanent water

    # cut to the study window, with a margin for the moving windows
    rows, cols = power.shape
    x = x0 + (np.arange(cols) + 0.5) * 40
    y = y0 - (np.arange(rows) + 0.5) * 40
    c = (x > 422000) & (x < 510500)
    r = (y < 6712900) & (y > 6652500)
    x, y = np.meshgrid(x[c], y[r])
    cut = np.ix_(r, c)
    power, coh, dem = power[cut], coh[cut], dem[cut]
    water_mask = water_mask[:rows, :cols][cut]
    lon, lat = lonlat(x, y)
    west, south, east, north = WINDOW
    inside = (lon > west) & (lon < east) & (lat > south) & (lat < north)

    valid = power > 0
    land = valid & (water_mask > 0.5)
    lake = np.median(dem[valid & ~land])
    height = dem - lake

    def km2(mask):
        return (mask & inside).sum() * PIXEL_KM2

    # 1. open water on 11 May: mean of 3x3 pixels on linear power, then dB
    vv = 10 * np.log10(np.maximum(mean(power * valid, 3) / np.maximum(mean(valid, 3), 1e-6), 1e-6))
    water = sieve((vv < CUT_VV) & land, 4)
    print(f'window {km2(valid):.0f} km2, lake level in the DEM {lake:.1f} m')
    print(f'open water outside permanent water: {km2(water):.1f} km2 '
          f'({100 * km2(water & (height < 8)) / km2(water):.0f} % of it below 8 m)')
    low = -16.3    # lowest point of the histogram, between the water peak and the land peak
    print(f'the same with a cut of {low} dB: {km2(sieve((vv < low) & land, 4)):.1f} km2')
    ok = inside & (coh > 0)
    print(f'mean coherence: open water {coh[ok & water].mean():.3f}, '
          f'permanent water {coh[ok & ~land].mean():.3f}, other land {coh[ok & land & ~water].mean():.3f}')

    # 2. built-up ground: at least 10 % of the pixels within 360 m return more than -2 dB
    share = mean((power > 10**-0.2) & land, 9) / np.maximum(mean(land, 9), 1e-3)
    built = (share > 0.10) & land & ~water & inside
    good = land & (coh > 0)
    coh360 = mean(coh * good, 9) / np.maximum(mean(good, 9), 1e-3)
    print('\nbuilt-up ground by height above the lake')
    for low, high in ((-50, 3), (3, 5), (5, 8), (8, 15), (15, 30), (30, 60)):
        m = built & (height >= low) & (height < high)
        print(f'  {max(low, 0):2d} to {high:2d} m  {km2(m):5.1f} km2   coherence {np.median(coh360[m]):.2f}   '
              f'below 0.60: {100 * (coh360[m] < 0.60).mean():3.0f} %')
    dry = built & (height >= 8) & (height < 60)
    print(f'  5th percentile of coherence between 8 and 60 m: {np.percentile(coh360[dry], 5):.2f}')

    # 3. low built-up ground that lost its coherence
    lost = sieve(built & (height < 8) & (coh360 < 0.60), 9)
    print(f'\nbuilt-up ground below 8 m: {km2(built & (height < 8)):.1f} km2, '
          f'of which lost its coherence: {km2(lost):.1f} km2')
    np.savez_compressed('classes_40m.npz', water=water & inside, lost=lost, built=built,
                        vv=vv.astype(np.float32), coh=coh, height=height, lon=lon, lat=lat)
    if borders:
        towns(borders, water & inside, lost, x[0, 0], y[0, 0])


def towns(borders, water, lost, x0, y0):
    """4. flooded area inside the borders of each town, beside MapBiomas."""
    print('\nflooded area (km2)      MapBiomas        this map\n'
          'town                    all   city      all   city')
    total = np.zeros(4)
    for town in json.load(open(borders, encoding='utf-8'))['features']:
        name = town['properties']['name']
        if name not in MAPBIOMAS:
            continue
        shape = town['geometry']['coordinates']
        polygons = shape if town['geometry']['type'] == 'MultiPolygon' else [shape]
        inside = np.zeros(water.shape, np.uint8)
        for polygon in polygons:
            for i, ring in enumerate(polygon):        # the first ring is the border, the others are holes
                e, n = utm(*np.array(ring, float).T[:2])
                pixel = np.stack([(e - x0) / 40, (y0 - n) / 40], 1)
                cv2.fillPoly(inside, [np.round(pixel * 16).astype(np.int32)], int(i == 0), shift=4)
        city = (lost & (inside > 0)).sum() * PIXEL_KM2
        both = (water & (inside > 0)).sum() * PIXEL_KM2 + city
        row = np.array([MAPBIOMAS[name][0] / 100, MAPBIOMAS[name][1] / 100, both, city])
        total += row
        print(f'{name:20s} {row[0]:6.1f} {row[1]:6.1f}   {row[2]:6.1f} {row[3]:6.1f}')
    print(f'{"nine towns":20s} {total[0]:6.1f} {total[1]:6.1f}   {total[2]:6.1f} {total[3]:6.1f}\n'
          f'share found: {100 * total[2] / total[0]:.1f} % of all the flooded land, '
          f'{100 * total[3] / total[1]:.1f} % of the flooded city')


if __name__ == '__main__':
    main(*sys.argv[1:3])
