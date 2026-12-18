"""Constantes et helpers partagés (projection Web Mercator, colormaps, GeoJSON)."""
import json
import os

import numpy as np
from matplotlib.colors import LinearSegmentedColormap

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(ROOT, "work")
DATA = os.path.join(ROOT, "data")
FRAMES = os.path.join(WORK, "frames")

LON_MIN, LON_MAX = -5.6, 10.0
LAT_MIN, LAT_MAX = 41.0, 51.6
YEAR_MIN, YEAR_MAX = 1950, 2025


def merc_x(lon):
    return np.radians(lon)


def merc_y(lat):
    return np.log(np.tan(np.pi / 4 + np.radians(lat) / 2))


def inv_merc_x(x):
    return np.degrees(x)


def inv_merc_y(y):
    return np.degrees(2 * np.arctan(np.exp(y)) - np.pi / 2)


X_MIN, X_MAX = float(merc_x(LON_MIN)), float(merc_x(LON_MAX))
Y_MIN, Y_MAX = float(merc_y(LAT_MIN)), float(merc_y(LAT_MAX))

ANOM_RANGE = (-3.5, 3.5)
TREND_RANGE = (0.15, 0.50)
DELTA_RANGE = (0.5, 1.7)

ANOM_CMAP = LinearSegmentedColormap.from_list("anom", [
    (0.00, "#08306b"), (0.14, "#2166ac"), (0.28, "#67a9cf"), (0.40, "#c6dbef"),
    (0.50, "#f7f7f7"),
    (0.60, "#fee090"), (0.72, "#fdae61"), (0.85, "#e34a33"), (0.94, "#b30000"),
    (1.00, "#67000d")])
TREND_CMAP = LinearSegmentedColormap.from_list("trend", [
    (0.00, "#fff7bc"), (0.20, "#fee08b"), (0.42, "#fdae61"), (0.62, "#f46d43"),
    (0.80, "#d73027"), (1.00, "#7f0000")])
DELTA_CMAP = TREND_CMAP

PAPER = "#f7f4ee"
INK = "#1e293b"
MUTED = "#526071"
ACCENT = "#a23b22"
OCEAN = "#e8eef2"

CITIES = [
    ("Paris", 48.8566, 2.3522, 6, 6),
    ("Lille", 50.6292, 3.0573, 6, -2),
    ("Strasbourg", 48.5734, 7.7521, 7, 4),
    ("Lyon", 45.7640, 4.8357, 6, -9),
    ("Marseille", 43.2965, 5.3698, -8, 10),
    ("Nice", 43.7102, 7.2620, 6, 4),
    ("Toulouse", 43.6047, 1.4442, -10, 12),
    ("Bordeaux", 44.8378, -0.5792, -12, -6),
    ("Nantes", 47.2184, -1.5536, -12, -8),
    ("Brest", 48.3904, -4.4861, 6, 8),
    ("Ajaccio", 41.9192, 8.7386, 6, 8),
]


def load_dept_xy():
    """Retourne [(code, nom, [ring_xy, ...]), ...] en coordonnées Mercator."""
    geo = json.load(open(os.path.join(DATA, "geo", "departements.geojson")))
    out = []
    for feat in geo["features"]:
        geom = feat["geometry"]
        polys = geom["coordinates"] if geom["type"] == "MultiPolygon" else [geom["coordinates"]]
        rings = []
        for poly in polys:
            for ring in poly:
                arr = np.asarray(ring, dtype=float)
                rings.append(np.c_[merc_x(arr[:, 0]), merc_y(arr[:, 1])])
        out.append((feat["properties"]["code"], feat["properties"]["nom"], rings))
    return out


def fmt_fr(x, decimals=2, sign=False):
    s = f"{x:+.{decimals}f}" if sign else f"{x:.{decimals}f}"
    return s.replace(".", ",")
