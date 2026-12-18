#!/usr/bin/env python3
"""Validation de la série nationale, robustesse du réseau et détection de ruptures."""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from scipy.spatial import cKDTree
from scipy.stats import pearsonr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (ACCENT, ANOM_CMAP, ANOM_RANGE, DATA, INK, MUTED, OCEAN, PAPER, ROOT,
                    WORK, X_MAX, X_MIN, Y_MAX, Y_MIN, fmt_fr, load_dept_xy, merc_x, merc_y)

FIGDIR = os.path.join(ROOT, "figures")
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED})

nat = pd.read_csv(os.path.join(DATA, "evolution_nationale.csv"))
st = pd.read_csv(os.path.join(DATA, "stations_tendances.csv"), dtype={"NUM_POSTE": str}).set_index("NUM_POSTE")
anom_df = pd.read_csv(os.path.join(WORK, "anomalies_stations.csv"), index_col=0, dtype={0: str})
anom_df.index = anom_df.index.astype(str).str.zfill(8)
anom_df.columns = anom_df.columns.astype(int)
years = nat["year"].to_numpy()
an = nat["anomalie_interpolee"].to_numpy()


def mean_between(v, y0, y1):
    m = (years >= y0) & (years <= y1)
    return float(v[m].mean())


def trend_between(v, y0, y1):
    m = (years >= y0) & (years <= y1)
    return float(np.polyfit(years[m], v[m], 1)[0] * 10)


# ---------------------------------------------------------------------------
# 1. Confrontation aux repères publiés Météo-France
# ---------------------------------------------------------------------------
v_2015_24 = mean_between(an, 2015, 2024)
v_1900_24 = mean_between(an, 1900, 1924)
v_diff_early = v_2015_24 - v_1900_24
v_trend_59_21 = trend_between(an, 1959, 2021)
v_1900_25 = trend_between(an, 1900, 2025) * 125 / 10
ref_rows = [
    {"indicateur": "Anomalie moyenne 2015–2024 vs normale 1961–1990 (°C)",
     "notre_serie": round(v_2015_24, 2), "reference_meteo_france": 1.9,
     "ecart": round(v_2015_24 - 1.9, 2),
     "commentaire": "Météo-France / ministère : +1,9 °C sur 2015–2024 par rapport à 1961–1990"},
    {"indicateur": "Tendance 1959–2021 (°C par décennie)",
     "notre_serie": round(v_trend_59_21, 2), "reference_meteo_france": 0.3,
     "ecart": round(v_trend_59_21 - 0.3, 2),
     "commentaire": "Météo-France : environ +0,3 °C par décennie sur 1959–2021"},
    {"indicateur": "Écart 2015–2024 vs début du XXe siècle (1900–1924, °C)",
     "notre_serie": round(v_diff_early, 2), "reference_meteo_france": 2.2,
     "ecart": round(v_diff_early - 2.2, 2),
     "commentaire": "Météo-France : +2,2 °C par rapport au début du XXe siècle"},
    {"indicateur": "Réchauffement total 1900–2025 (tendance linéaire × 125 ans, °C)",
     "notre_serie": round(v_1900_25, 2), "reference_meteo_france": 1.7,
     "ecart": round(v_1900_25 - 1.7, 2),
     "commentaire": "Météo-France annonce +1,7 °C depuis 1900 (méthode et période légèrement différentes)"},
]
val_ref = pd.DataFrame(ref_rows)
val_ref.to_csv(os.path.join(DATA, "validation_reference.csv"), index=False)
print(val_ref.to_string(index=False))

# ---------------------------------------------------------------------------
# 2. Robustesse interne : interpolation vs moyenne des postes, réseau primaire vs étendu
# ---------------------------------------------------------------------------
station_mean = nat["anomalie_moyenne_postes"].to_numpy()
r_interp_station = pearsonr(an, station_mean)[0]
rmse_interp_station = float(np.sqrt(((an - station_mean) ** 2).mean()))
prim_ids = st.index[st["reseau_reference"] == True].intersection(anom_df.index)  # noqa: E712
prim_series = anom_df.loc[prim_ids].mean(axis=0).reindex(years).to_numpy(float)
all_series = anom_df.mean(axis=0).reindex(years).to_numpy(float)
r_prim_all = pearsonr(prim_series, all_series)[0]
rmse_prim_all = float(np.sqrt(((prim_series - all_series) ** 2).mean()))
tr_prim_50 = trend_between(prim_series, 1950, 2025)
tr_all_50 = trend_between(all_series, 1950, 2025)
tr_interp_50 = trend_between(an, 1950, 2025)
tr_prim_00 = trend_between(prim_series, 1900, 2025)
tr_all_00 = trend_between(all_series, 1900, 2025)
print(f"\nInterpolée vs moyenne des postes : r={r_interp_station:.4f}, RMSE={rmse_interp_station:.3f} °C")
print(f"Réseau primaire ({len(prim_ids)} postes) vs réseau complet ({len(anom_df)} postes) : r={r_prim_all:.4f}, RMSE={rmse_prim_all:.3f} °C")
print(f"Tendances 1950–2025 (°C/déc.) : interpolée={tr_interp_50:.3f} | primaire={tr_prim_50:.3f} | complet={tr_all_50:.3f}")
print(f"Tendances 1900–2025 (°C/déc.) : primaire={tr_prim_00:.3f} | complet={tr_all_00:.3f}")

# IC 95 % de la tendance nationale 1950–2025 : OLS + bootstrap par blocs (longueur 5 ans)
m50 = years >= 1950
x50, y50 = years[m50].astype(float), an[m50]
n = len(x50)
coef = np.polyfit(x50, y50, 1)
resid = y50 - np.polyval(coef, x50)
se_slope = np.sqrt((resid ** 2).sum() / (n - 2) / ((x50 - x50.mean()) ** 2).sum()) * 10
from scipy.stats import t as tdist
tcrit = tdist.ppf(0.975, n - 2)
ic_ols = (tr_interp_50 - tcrit * se_slope, tr_interp_50 + tcrit * se_slope)
rng = np.random.default_rng(42)
block = 5
nblocks = int(np.ceil(n / block))
boot = []
for _ in range(3000):
    starts = rng.integers(0, n - block + 1, nblocks)
    idx = np.concatenate([np.arange(s, s + block) for s in starts])[:n]
    boot.append(np.polyfit(x50[idx], y50[idx], 1)[0] * 10)
ic_boot = tuple(np.percentile(boot, [2.5, 97.5]))
print(f"Tendance nationale 1950–2025 : {tr_interp_50:.3f} °C/déc. | IC95 OLS [{ic_ols[0]:.3f}, {ic_ols[1]:.3f}] | IC95 bootstrap blocs [{ic_boot[0]:.3f}, {ic_boot[1]:.3f}]")

# ---------------------------------------------------------------------------
# 3. Validation croisée spatiale (leave-one-out) de la carte de tendance
# ---------------------------------------------------------------------------
rupt = pd.read_csv(os.path.join(DATA, "stations_ruptures.csv"), dtype={"NUM_POSTE": str}).set_index("NUM_POSTE")
tr = st[st["long_terme"]].copy()   # toutes les stations long terme, ruptures comprises
yr = pd.read_pickle(os.path.join(WORK, "station_year.pkl"))
yr = yr[yr["complete"] & yr["year"].between(1950, 2025) & yr["NUM_POSTE"].isin(tr.index)]
tr["pente"] = yr.groupby("NUM_POSTE")[["year", "mean_t"]].apply(
    lambda g: np.polyfit(g["year"] - 1987.0, g["mean_t"], 1)[0] * 10)
for v in ("t", "tn", "tx"):
    tr[f"rupture_{v}"] = rupt.loc[tr.index, f"rupture_{v}"]
keep = ~tr["rupture_t"]
R_EARTH = 6371.0
KX = np.cos(np.radians(46.5))


def to_km(lon, lat):
    return np.radians(lon) * KX * R_EARTH, np.radians(lat) * R_EARTH


def loo(t):
    """Tendance de chaque station prédite par ses 24 voisines."""
    val = t["pente"].to_numpy()
    xy = np.c_[to_km(t["lon"].to_numpy(), t["lat"].to_numpy())]
    dist, idx = cKDTree(xy).query(xy, k=25)
    w = np.exp(-(dist[:, 1:] / 50.0) ** 2)
    return val, (w * val[idx[:, 1:]]).sum(axis=1) / w.sum(axis=1)


obs_all, pred_all = loo(tr)
r_loo_all = pearsonr(obs_all, pred_all)[0]
obs, pred_loo = loo(tr[keep])
r_loo = pearsonr(obs, pred_loo)[0]
rmse_loo = float(np.sqrt(((obs - pred_loo) ** 2).mean()))
mae_loo = float(np.abs(obs - pred_loo).mean())
print(f"\nValidation croisée LOO : r={r_loo_all:.3f} avec toutes les stations ({len(tr)}), "
      f"r={r_loo:.3f}, RMSE={rmse_loo:.3f} °C/déc. sans ruptures ({int(keep.sum())})")

# ---------------------------------------------------------------------------
# 4. Ruptures (détectées par 02b_homogeneite.py)
# ---------------------------------------------------------------------------
n_susp = int((~keep).sum())
print("Ruptures nettes parmi les stations long terme :",
      {v.upper(): int(tr[f"rupture_{v}"].sum()) for v in ("t", "tn", "tx")}, "/", len(tr))

# Sensibilité de la carte de tendance : avec ou sans les stations à rupture
gr = np.load(os.path.join(WORK, "grids.npz"))
lon_g, lat_g, land = gr["lon"], gr["lat"], gr["land"]
LAND = land > 0
NY, NX = lon_g.shape
GXY = np.c_[to_km(lon_g[LAND], lat_g[LAND])[0], to_km(lon_g[LAND], lat_g[LAND])[1]]
AREA_W = land * np.cos(np.radians(lat_g)).astype(np.float32)
AREA_W /= AREA_W.sum()


def kernel_grid(lon, lat, val):
    x, y = to_km(np.asarray(lon), np.asarray(lat))
    n = len(val)
    h = max(50.0, 1.2 * np.sqrt(550000.0 / n))
    kk = min(n, max(48, int(1.3 * n * np.pi * (1.8 * h) ** 2 / 550000.0)))
    t = cKDTree(np.c_[x, y])
    dd, ii = t.query(GXY, k=kk, workers=-1)
    if kk == 1:
        dd, ii = dd[:, None], ii[:, None]
    w = np.exp(-(dd / h) ** 2)
    out = np.full(NX * NY, np.nan, dtype=np.float32)
    out[LAND.ravel()] = (w * np.asarray(val)[ii]).sum(1) / w.sum(1)
    return out.reshape(NY, NX)


grid_all = np.where(land > 0, kernel_grid(tr["lon"], tr["lat"], tr["pente"]), np.nan)
trend_orig = np.nansum(grid_all * AREA_W)
trend_rob = np.nansum(gr["trend"] * AREA_W)
r_fields = pearsonr(grid_all[LAND], gr["trend"][LAND])[0]
print(f"Sensibilité de la carte : tendance moyenne France {trend_orig:.3f} (tous) vs {trend_rob:.3f} °C/déc. (sans ruptures, carte publiée) | r={r_fields:.4f}")

validation = {
    "reference": val_ref.to_dict(orient="records"),
    "interne": {
        "r_interp_station": round(float(r_interp_station), 4),
        "rmse_interp_station": round(rmse_interp_station, 3),
        "r_primaire_complet": round(float(r_prim_all), 4),
        "rmse_primaire_complet": round(rmse_prim_all, 3),
        "trend_1950_interp": round(float(tr_interp_50), 3),
        "trend_1950_primaire": round(float(tr_prim_50), 3),
        "trend_1950_complet": round(float(tr_all_50), 3),
        "trend_1950_ic95_ols": [round(float(ic_ols[0]), 3), round(float(ic_ols[1]), 3)],
        "trend_1950_ic95_bootstrap": [round(float(ic_boot[0]), 3), round(float(ic_boot[1]), 3)],
        "tendance_1900_primaire": round(float(tr_prim_00), 3),
        "tendance_1900_complet": round(float(tr_all_00), 3),
        "loo_r": round(float(r_loo), 3), "loo_r2": round(float(r_loo ** 2), 3),
        "loo_rmse": round(rmse_loo, 3), "loo_mae": round(mae_loo, 3),
        "loo_r_toutes": round(float(r_loo_all), 3), "n_ruptures_t": n_susp,
        "n_ruptures_tn": int(tr["rupture_tn"].sum()), "n_ruptures_tx": int(tr["rupture_tx"].sum()), "n_stations_testees": int(len(tr)),
        "trend_map_tous": round(float(trend_orig), 3), "trend_map_sans_suspects": round(float(trend_rob), 3),
        "r_champs": round(float(r_fields), 4),
    },
}
json.dump(validation, open(os.path.join(WORK, "validation.json"), "w"), indent=1, ensure_ascii=False)

# ---------------------------------------------------------------------------
# 5. Figure de validation
# ---------------------------------------------------------------------------
depts = load_dept_xy()
fig = plt.figure(figsize=(13.5, 9.8), dpi=170, facecolor=PAPER)
fw, fh = fig.get_size_inches()
fig.text(0.55 / fw, 1 - 0.32 / fh, "MÉTÉO-FRANCE  ·  DONNÉES CLIMATOLOGIQUES QUOTIDIENNES",
         fontsize=8.8, color=ACCENT, fontweight="bold")
fig.text(0.55 / fw, 1 - 0.62 / fh, "Validation de la série nationale et homogénéité des stations",
         fontsize=19, fontweight="bold", color=INK)
fig.text(0.55 / fw, 1 - 1.03 / fh,
         "Confrontation aux repères publiés Météo-France · robustesse du réseau · validation croisée spatiale · détection de ruptures",
         fontsize=9.2, color=MUTED)

# Panneau A : série nationale + repères
axA = fig.add_axes([0.055, 0.59, 0.90, 0.262])
axA.set_facecolor(PAPER)
axA.plot(years, an, color=ANOM_CMAP(0.86), lw=1.0, alpha=0.55, zorder=2)
ma = pd.Series(an).rolling(11, center=True, min_periods=8).mean().to_numpy()
axA.plot(years, ma, color="#0f172a", lw=2.2, zorder=4, label="Série interpolée (moyenne glissante 11 ans)")
axA.plot(years, prim_series, color="#2166ac", lw=1.1, ls=(0, (3, 2)), alpha=0.85, zorder=3,
         label=f"Réseau de référence seul ({len(prim_ids)} postes)")
axA.axhline(0, color="#64748b", lw=0.7)
axA.axvspan(2015, 2024, color="#e34a33", alpha=0.07, zorder=0)
axA.text(2014.5, 3.15, f"2015–2024\n{fmt_fr(v_2015_24, 2, sign=True)} °C (réf. +1,9)", ha="right", va="top", fontsize=7.8,
         color="#7f1d1d", fontweight="bold")
axA.set_xlim(1900, 2025); axA.set_ylim(-1.7, 3.3)
axA.set_xticks([1900, 1920, 1940, 1960, 1980, 2000, 2020])
axA.tick_params(labelsize=9, length=2.5, color="#94a3b8")
axA.grid(axis="y", color="#e2e8f0", lw=0.6)
axA.set_axisbelow(True)
for sp in ["top", "right"]:
    axA.spines[sp].set_visible(False)
axA.spines["left"].set_color("#cbd5e1"); axA.spines["bottom"].set_color("#cbd5e1")
axA.set_ylabel("Écart à la normale 1961–1990 (°C)", fontsize=9.3, color=MUTED)
leg = axA.legend(loc="upper left", fontsize=8.3, frameon=False)
for t in leg.get_texts():
    t.set_color(INK)
axA.set_title("A. Série nationale France (1900–2025) et repères Météo-France",
              fontsize=11, fontweight="bold", color=INK, loc="left", pad=6)

# Panneau B : validation croisée LOO
axB = fig.add_axes([0.055, 0.175, 0.37, 0.30])
axB.set_facecolor(PAPER)
axB.scatter(pred_loo, obs, s=17, color=ACCENT, alpha=0.55, edgecolor="none", zorder=2)
lims = [min(pred_loo.min(), obs.min()) - 0.03, max(pred_loo.max(), obs.max()) + 0.03]
axB.plot(lims, lims, color="#0f172a", lw=1.1, ls="--", zorder=3)
axB.set_xlim(lims); axB.set_ylim(lims)
axB.set_xlabel("Tendance prédite par les stations voisines (°C/décennie)", fontsize=8.8, color=MUTED)
axB.set_ylabel("Tendance observée (°C/décennie)", fontsize=8.8, color=MUTED)
axB.tick_params(labelsize=8.5, length=2.5, color="#94a3b8")
axB.grid(color="#e2e8f0", lw=0.5)
for sp in ["top", "right"]:
    axB.spines[sp].set_visible(False)
axB.spines["left"].set_color("#cbd5e1"); axB.spines["bottom"].set_color("#cbd5e1")
axB.set_title(f"B. Validation croisée spatiale (leave-one-out, {len(obs)} stations)",
              fontsize=10.3, fontweight="bold", color=INK, loc="left", pad=6)
axB.text(0.03, 0.96, f"r = {r_loo:.2f} · R² = {r_loo**2:.2f} · RMSE = {rmse_loo:.3f} °C/déc.\nDétail local peu fiable : lire les cartes à l'échelle régionale",
         transform=axB.transAxes, ha="left", va="top", fontsize=8.6, color="#334155",
         bbox=dict(boxstyle="round,pad=0.35", facecolor=(1, 1, 1, 0.85), edgecolor="#d7d0c4", lw=0.7))

# Panneau C : carte des stations signalées
axC = fig.add_axes([0.50, 0.135, 0.46, 0.365])
axC.set_xlim(X_MIN, X_MAX); axC.set_ylim(Y_MIN, Y_MAX); axC.set_aspect("equal"); axC.axis("off")
axC.add_patch(Rectangle((X_MIN, Y_MIN), X_MAX - X_MIN, Y_MAX - Y_MIN, facecolor=OCEAN, edgecolor="none", zorder=0))
for _, _, rings in depts:
    for r in rings:
        axC.fill(r[:, 0], r[:, 1], facecolor="#eef1f4", edgecolor="#ffffff", lw=0.5, zorder=1)
ok_mask = keep.to_numpy()
axC.scatter(merc_x(tr.loc[ok_mask, "lon"]), merc_y(tr.loc[ok_mask, "lat"]), s=7,
            color="#3b6ea5", alpha=0.55, edgecolor="none", zorder=3, label="Sans rupture nette")
axC.scatter(merc_x(tr.loc[~ok_mask, "lon"]), merc_y(tr.loc[~ok_mask, "lat"]), s=38,
            facecolor="none", edgecolor="#c2410c", linewidth=1.4, zorder=4,
            label=f"Rupture nette, écartée ({n_susp})")
axC.set_title(f"C. Homogénéité (T) : {n_susp} stations écartées sur {len(tr)}",
              fontsize=10.3, fontweight="bold", color=INK, loc="left", pad=4)
legc = axC.legend(loc="lower left", fontsize=8, frameon=True, facecolor=(1, 1, 1, 0.88),
                  edgecolor="#d7d0c4")
for t in legc.get_texts():
    t.set_color(INK)

fig.text(0.055, 0.025,
         "Sources : Météo-France, Données climatologiques de base – quotidiennes (RR-T-Vent), meteo.data.gouv.fr · Repères publiés : Météo-France / ministère de la Transition écologique (« Impacts du changement climatique », séries homogénéisées) ·\n"
         "Rupture nette : écart à la médiane des 12 stations voisines, test de Pettitt p < 0,01, saut > 0,5 °C décrit mieux par une marche que par une pente (1950–2025) ·\n"
         "Validation croisée : noyau gaussien (50 km, 24 plus proches voisins) · La série France reste robuste : r = " + f"{r_prim_all:.3f}" + " entre réseau de référence et réseau complet · Licence Ouverte / Etalab.",
         fontsize=7.0, color="#64748b", linespacing=1.45)
out = os.path.join(FIGDIR, "validation_homogeneite.png")
fig.savefig(out, dpi=170, facecolor=PAPER); plt.close(fig)
print("écrit", out)
