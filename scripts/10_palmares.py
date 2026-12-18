#!/usr/bin/env python3
"""Palmarès régional et départemental (tendances 1950-2025, IC 95 %, anomalies récentes)."""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize
from matplotlib.path import Path
from scipy.stats import t as tdist

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (ACCENT, DATA, INK, MUTED, PAPER, ROOT, TREND_CMAP, WORK, X_MAX, X_MIN,
                    Y_MAX, Y_MIN, fmt_fr, merc_x, merc_y)

FIGDIR = os.path.join(ROOT, "figures")
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED})

REGIONS = {
    "84": ("Auvergne-Rhône-Alpes", ["01", "03", "07", "15", "26", "38", "42", "43", "63", "69", "73", "74"]),
    "27": ("Bourgogne-Franche-Comté", ["21", "25", "39", "58", "70", "71", "89", "90"]),
    "53": ("Bretagne", ["22", "29", "35", "56"]),
    "24": ("Centre-Val de Loire", ["18", "28", "36", "37", "41", "45"]),
    "94": ("Corse", ["20"]),
    "44": ("Grand Est", ["08", "10", "51", "52", "54", "55", "57", "67", "68", "88"]),
    "32": ("Hauts-de-France", ["02", "59", "60", "62", "80"]),
    "11": ("Île-de-France", ["75", "77", "78", "91", "92", "93", "94", "95"]),
    "28": ("Normandie", ["14", "27", "50", "61", "76"]),
    "75": ("Nouvelle-Aquitaine", ["16", "17", "19", "23", "24", "33", "40", "47", "64", "79", "86", "87"]),
    "76": ("Occitanie", ["09", "11", "12", "30", "31", "32", "34", "46", "48", "65", "66", "81", "82"]),
    "52": ("Pays de la Loire", ["44", "49", "53", "72", "85"]),
    "93": ("Provence-Alpes-Côte d'Azur", ["04", "05", "06", "13", "83", "84"]),
}
DEPT_TO_REGION = {d: (code, name) for code, (name, ds) in REGIONS.items() for d in ds}
# Vérification : tous les départements métropolitains sont couverts
assert len(DEPT_TO_REGION) == 95, len(DEPT_TO_REGION)

gr = np.load(os.path.join(WORK, "grids.npz"))
lon_g, lat_g, land = gr["lon"], gr["lat"], gr["land"]
years = gr["years"].astype(int)
anom = gr["anom"]  # (years, NY, NX)
NY, NX = lon_g.shape
LAND = land > 0.5
Xg = merc_x(lon_g[LAND]); Yg = merc_y(lat_g[LAND])
Wflat = land[LAND] * np.cos(np.radians(lat_g[LAND]))

geo = json.load(open(os.path.join(DATA, "geo", "departements.geojson")))

# masque terrestre par département (point-dans-polygone sur les centres de maille)
dept_codes = sorted(DEPT_TO_REGION)
masks = {code: np.zeros(Xg.shape, dtype=bool) for code in dept_codes}
point_dept = np.full(Xg.shape, -1, dtype=int)
for ci, feat in enumerate(geo["features"]):
    raw_code = feat["properties"]["code"]
    code = "20" if raw_code in ("2A", "2B") else raw_code
    if code not in DEPT_TO_REGION:
        continue
    geom = feat["geometry"]
    polys = geom["coordinates"] if geom["type"] == "MultiPolygon" else [geom["coordinates"]]
    inside = np.zeros(Xg.shape, dtype=bool)
    for poly in polys:
        ext = np.asarray(poly[0], dtype=float)
        if len(ext) < 3:
            continue
        verts = np.c_[merc_x(ext[:, 0]), merc_y(ext[:, 1])]
        inside |= Path(verts).contains_points(np.c_[Xg, Yg], radius=1e-9)
    masks[code] |= inside
    point_dept[inside] = np.where(np.array(dept_codes) == code)[0][0]
print("Mailles terrestres assignées :", int((point_dept >= 0).sum()), "/", int(LAND.sum()))

dept_names = {("20" if f["properties"]["code"] in ("2A", "2B") else f["properties"]["code"]): f["properties"]["nom"] for f in geo["features"]}
dept_names["20"] = "Corse"
weights_by_dept = {}
for code in dept_codes:
    m = masks[code]
    w = np.where(m, Wflat, 0.0).astype(np.float64)
    weights_by_dept[code] = w / w.sum()
reg_weights = {}
for rcode, (rname, ds) in REGIONS.items():
    w = sum(np.where(masks[d], Wflat, 0.0) for d in ds).astype(np.float64)   # pondéré par la surface
    reg_weights[rcode] = w / w.sum()

# séries annuelles régionales/départementales pondérées
anom_flat = anom[:, LAND].astype(np.float64)  # (nyears, nland)
m50 = years >= 1950


def ols_slope(x, y):
    xm, ym = x.mean(), y.mean()
    return float(((x - xm) * (y - ym)).sum() / ((x - xm) ** 2).sum())


def trend_stats(y):
    """Tendance 1950-2025 (°C/déc.), IC 95 % bootstrap par blocs (longueur 5) et IC OLS."""
    x = years[m50].astype(float)
    v = y[m50]
    slope = ols_slope(x, v) * 10
    n = len(v)
    resid = v - np.polyval(np.polyfit(x, v, 1), x)
    se = np.sqrt((resid ** 2).sum() / (n - 2) / ((x - x.mean()) ** 2).sum()) * 10
    tc = tdist.ppf(0.975, n - 2)
    rng = np.random.default_rng(1234)
    block = 5
    nb = int(np.ceil(n / block))
    starts = rng.integers(0, n - block + 1, (1200, nb))
    boot = np.empty(1200)
    for k in range(1200):
        idx = np.concatenate([np.arange(s, s + block) for s in starts[k]])[:n]
        boot[k] = ols_slope(x[idx], v[idx]) * 10
    lo, hi = np.percentile(boot, [2.5, 97.5])
    # IC OLS (plus étroit) : on garde le bootstrap, plus prudent
    return slope, float(lo), float(hi), float(slope - tc * se), float(slope + tc * se)


st = pd.read_csv(os.path.join(DATA, "stations_tendances.csv"), dtype={"NUM_POSTE": str})
st["dept"] = st["dept"].astype(str).str.zfill(2)
long_st = st[st["long_terme"]].copy()
long_st["region_code"] = long_st["dept"].map(lambda d: DEPT_TO_REGION.get(d, (None, None))[0])

trend_grid = gr["trend"]; accel_grid = gr["accel"]; delta_grid = gr["delta"]
trend_flat = np.nan_to_num(trend_grid[LAND]).ravel()
accel_flat = np.nan_to_num(accel_grid[LAND]).ravel()
delta_flat = np.nan_to_num(delta_grid[LAND]).ravel()

rows_reg = []
for rcode, (rname, ds) in REGIONS.items():
    w = reg_weights[rcode]
    y = anom_flat @ w
    slope, lo, hi, lo_ols, hi_ols = trend_stats(y)
    anom_recent = float(y[(years >= 2000) & (years <= 2024)].mean())
    rows_reg.append({
        "code_region": rcode, "region": rname, "n_stations": int(long_st["region_code"].eq(rcode).sum()),
        "tendance_1950_2025": round(slope, 3), "ic95_bas": round(lo, 3), "ic95_haut": round(hi, 3),
        "anomalie_2000_2024": round(anom_recent, 2),
        "acceleration": round(float(accel_flat @ w), 3),
        "ecart_normales": round(float(delta_flat @ w), 2),
    })
pal_reg = pd.DataFrame(rows_reg).sort_values("tendance_1950_2025", ascending=False).reset_index(drop=True)
pal_reg["rang"] = np.arange(1, len(pal_reg) + 1)

rows_dep = []
for code in dept_codes:
    w = weights_by_dept[code]
    y = anom_flat @ w
    slope, lo, hi, lo_ols, hi_ols = trend_stats(y)
    anom_recent = float(y[(years >= 2000) & (years <= 2024)].mean())
    rcode, rname = DEPT_TO_REGION[code]
    rows_dep.append({
        "code_dept": code, "departement": dept_names.get(code, code), "region": rname,
        "n_stations": int((long_st["dept"] == code).sum()),
        "tendance_1950_2025": round(slope, 3), "ic95_bas": round(lo, 3), "ic95_haut": round(hi, 3),
        "anomalie_2000_2024": round(anom_recent, 2),
        "acceleration": round(float(accel_flat @ w), 3),
    })
pal_dep = pd.DataFrame(rows_dep).sort_values("tendance_1950_2025", ascending=False).reset_index(drop=True)
pal_dep["rang"] = np.arange(1, len(pal_dep) + 1)

pal_reg.to_csv(os.path.join(DATA, "palmares_regions.csv"), index=False)
pal_dep.to_csv(os.path.join(DATA, "palmares_departements.csv"), index=False)
print("\nPalmarès régional :")
print(pal_reg[["rang", "region", "n_stations", "tendance_1950_2025", "ic95_bas", "ic95_haut", "anomalie_2000_2024"]].to_string(index=False))
print("\nTop 5 départements :", list(zip(pal_dep.head(5)["departement"], pal_dep.head(5)["tendance_1950_2025"])))
print("Flop 5 départements :", list(zip(pal_dep.tail(5)["departement"], pal_dep.tail(5)["tendance_1950_2025"])))

# ---------------------------------------------------------------------------
# Figure palmarès
# ---------------------------------------------------------------------------
fig = plt.figure(figsize=(14.0, 8.7), dpi=170, facecolor=PAPER)
fw, fh = fig.get_size_inches()
fig.text(0.55 / fw, 1 - 0.32 / fh, "MÉTÉO-FRANCE  ·  DONNÉES CLIMATOLOGIQUES QUOTIDIENNES",
         fontsize=8.8, color=ACCENT, fontweight="bold")
fig.text(0.55 / fw, 1 - 0.62 / fh,
         "Palmarès régional et départemental du réchauffement en France (1950–2025)",
         fontsize=18.5, fontweight="bold", color=INK)
fig.text(0.55 / fw, 1 - 1.02 / fh,
         "Tendance linéaire 1950–2025 des températures moyennes annuelles (°C par décennie) · séries interpolées pondérées par la surface · IC 95 % bootstrap par blocs",
         fontsize=9.1, color=MUTED)

# --- Panel gauche : régions
axL = fig.add_axes([0.235, 0.17, 0.30, 0.665])
axL.set_facecolor(PAPER)
pr = pal_reg.sort_values("tendance_1950_2025", ascending=True)
ypos = np.arange(len(pr))
vals = pr["tendance_1950_2025"].to_numpy()
norm = Normalize(0.20, 0.42)
colors = TREND_CMAP(norm(np.clip(vals, 0.20, 0.42)))
axL.barh(ypos, vals, height=0.68, color=colors, edgecolor="none", zorder=2)
axL.errorbar(vals, ypos, xerr=[vals - pr["ic95_bas"].to_numpy(), pr["ic95_haut"].to_numpy() - vals],
             fmt="none", ecolor="#1e293b", elinewidth=1.0, capsize=2.4, zorder=4)
for i, (v, hi) in enumerate(zip(vals, pr["ic95_haut"].to_numpy())):
    axL.text(hi + 0.006, i, f"+{fmt_fr(v, 2)}", va="center", ha="left", fontsize=8.0,
             color=INK, fontweight="bold")
axL.set_yticks(ypos); axL.set_yticklabels(pr["region"], fontsize=8.6)
axL.set_xlim(0, 0.57)
axL.set_xlabel("Tendance 1950–2025 (°C par décennie)", fontsize=9, color=MUTED)
axL.tick_params(axis="x", labelsize=8.5, length=2.5, color="#94a3b8")
axL.grid(axis="x", color="#e2e8f0", lw=0.6, zorder=0)
axL.set_axisbelow(True)
for sp in ["top", "right"]:
    axL.spines[sp].set_visible(False)
axL.spines["left"].set_color("#cbd5e1"); axL.spines["bottom"].set_color("#cbd5e1")
axL.set_title("A. Les 13 régions métropolitaines", fontsize=11, fontweight="bold", color=INK, loc="left", pad=8)
nat_mean = json.load(open(os.path.join(WORK, "analysis_meta.json")))["national_slope10_1950"]
axL.axvline(nat_mean, color="#1e293b", lw=0.9, ls=(0, (4, 2.5)), zorder=3)
axL.text(nat_mean + 0.005, -0.85, f"France : +{fmt_fr(nat_mean, 2)}", fontsize=7.8, color="#1e293b", va="bottom")

# --- Panel droit : top/flop départements
axR = fig.add_axes([0.655, 0.17, 0.315, 0.665])
axR.set_facecolor(PAPER)
ranked = pal_dep[pal_dep["n_stations"] >= 2]   # moins de 2 stations long terme : tendance surtout empruntée aux voisins
top = ranked.head(8).copy(); top["groupe"] = "top"
flop = ranked.tail(8).copy(); flop["groupe"] = "flop"
sub = pd.concat([flop.iloc[::-1], top.iloc[::-1]]).reset_index(drop=True)
# ordre vertical : top en haut, flop en bas
sub = pd.concat([top, flop]).reset_index(drop=True)
sub["label"] = sub["departement"] + " (" + sub["code_dept"] + ")"
ypos2 = np.arange(len(sub))[::-1]
v2 = sub["tendance_1950_2025"].to_numpy()
colors2 = TREND_CMAP(Normalize(0.15, 0.50)(np.clip(v2, 0.15, 0.50)))
axR.barh(ypos2, v2, height=0.68, color=colors2, edgecolor="none", zorder=2)
axR.errorbar(v2, ypos2, xerr=[v2 - sub["ic95_bas"].to_numpy(), sub["ic95_haut"].to_numpy() - v2],
             fmt="none", ecolor="#1e293b", elinewidth=0.9, capsize=2.2, zorder=4)
for i, (yy, v, hi) in enumerate(zip(ypos2, v2, sub["ic95_haut"].to_numpy())):
    axR.text(hi + 0.008, yy, f"+{fmt_fr(v, 2)}", va="center", ha="left", fontsize=7.6, color=INK)
axR.set_yticks(ypos2); axR.set_yticklabels(sub["label"], fontsize=8.0)
axR.set_xlim(0, 0.63)
axR.set_xlabel("Tendance 1950–2025 (°C par décennie)", fontsize=9, color=MUTED)
axR.tick_params(axis="x", labelsize=8.5, length=2.5, color="#94a3b8")
axR.grid(axis="x", color="#e2e8f0", lw=0.6, zorder=0)
axR.set_axisbelow(True)
for sp in ["top", "right"]:
    axR.spines[sp].set_visible(False)
axR.spines["left"].set_color("#cbd5e1"); axR.spines["bottom"].set_color("#cbd5e1")
axR.set_title("B. Départements : 8 plus fortes et 8 plus faibles tendances", fontsize=10.3, fontweight="bold", color=INK, loc="left", pad=8)
axR.axhline(len(top) - 0.5, color="#94a3b8", lw=0.8, ls=":")
axR.axvline(nat_mean, color="#1e293b", lw=0.9, ls=(0, (4, 2.5)), zorder=3)

fig.text(0.055, 0.035,
         "Source : Météo-France, Données climatologiques de base – quotidiennes (RR-T-Vent), meteo.data.gouv.fr · Séries régionales/départementales issues des champs interpolés (noyau gaussien adaptatif ≥ 50 km) agrégés par surface ·\n"
         "Tendances 1950–2025 ; IC 95 % par bootstrap par blocs (longueur 5 ans, 1 200 tirages) · Départements ayant ≥ 2 stations de long terme · Classement indicatif : les rangs voisins ne se distinguent pas · Les IC reflètent la variabilité\n"
         "interannuelle et ne couvrent pas l'incertitude d'homogénéité des stations ·\n"
         "Tableaux complets : data/palmares_regions.csv et data/palmares_departements.csv · Licence Ouverte / Etalab.",
         fontsize=7.0, color="#64748b", linespacing=1.45)
out = os.path.join(FIGDIR, "palmares_regions.png")
fig.savefig(out, dpi=170, facecolor=PAPER); plt.close(fig)
print("écrit", out)

json.dump({"regions": pal_reg.to_dict(orient="records"),
           "departements": pal_dep.to_dict(orient="records"),
           "national_trend": nat_mean},
          open(os.path.join(WORK, "palmares.json"), "w"), ensure_ascii=False, indent=1)
