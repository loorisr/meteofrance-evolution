#!/usr/bin/env python3
"""Saisonnalité, jour/nuit et extrêmes climatiques (1950-2025) :
- séries nationales et tendances par station (hiver, printemps, été, automne, TN, TX)
- indicateurs extrêmes : jours de gel, nuits tropicales, jours >= 30 °C, jours >= 35 °C
- interpolation spatiale des tendances + images pour la carte interactive."""
import json
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DATA, FRAMES, ROOT, WORK, YEAR_MAX, YEAR_MIN, TREND_CMAP

START, END = 1950, 2025
meta = pd.read_csv(os.path.join(WORK, "stations_meta.csv"), dtype={"NUM_POSTE": str}).set_index("NUM_POSTE")
stations = pd.read_csv(os.path.join(DATA, "stations_tendances.csv"), dtype={"NUM_POSTE": str}).set_index("NUM_POSTE")
long_ids = stations.index[stations["long_terme"]]
rupt = pd.read_csv(os.path.join(DATA, "stations_ruptures.csv"), dtype={"NUM_POSTE": str}).set_index("NUM_POSTE")
VAR = {"tnuit": "tn", "gel": "tn", "nuits_tropicales": "tn", "tjour": "tx", "jours30": "tx", "jours35": "tx"}


def ids_for(key):
    """Stations long terme sans rupture nette sur la variable dont dépend l'indicateur."""
    return long_ids.difference(rupt.index[rupt[f"rupture_{VAR.get(key, 't')}"]])


print("Stations long terme :", len(long_ids))

monthly = pd.read_pickle(os.path.join(WORK, "monthly.pkl"))
yr = pd.read_pickle(os.path.join(WORK, "station_year.pkl"))
ext_year = pd.read_pickle(os.path.join(WORK, "extremes_year.pkl"))


def ols_slope(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    xm, ym = x.mean(), y.mean()
    return float(((x - xm) * (y - ym)).sum() / ((x - xm) ** 2).sum())


# ---------------------------------------------------------------------------
# 1. Tableaux saisonniers (T moyenne) + TN / TX annuels
# ---------------------------------------------------------------------------
mon = monthly[monthly["year"].between(1899, 2026)][
    ["NUM_POSTE", "year", "month", "n", "sum_t", "sum_tn", "sum_tx"]].copy()


def season_same(months, min_days=80):
    sub = mon[mon["month"].isin(months)]
    g = sub.groupby(["NUM_POSTE", "year"], as_index=False).agg(
        n_m=("n", "size"), n_days=("n", "sum"), sum_t=("sum_t", "sum"))
    g = g[(g["n_m"] == 3) & (g["n_days"] >= min_days)].copy()
    g["val"] = g["sum_t"] / g["n_days"]
    return g[["NUM_POSTE", "year", "val", "n_days"]]


dj = mon[mon["month"].isin([12, 1, 2])].copy()
dj["year_season"] = np.where(dj["month"] == 12, dj["year"] + 1, dj["year"])
g_dj = dj.groupby(["NUM_POSTE", "year_season"], as_index=False).agg(
    n_m=("n", "size"), n_days=("n", "sum"), sum_t=("sum_t", "sum"))
g_dj = g_dj[(g_dj["n_m"] == 3) & (g_dj["n_days"] >= 80) & g_dj["year_season"].between(1900, 2026)].copy()
g_dj["val"] = g_dj["sum_t"] / g_dj["n_days"]
hiver = g_dj.rename(columns={"year_season": "year"})[["NUM_POSTE", "year", "val", "n_days"]]

tables = {
    "hiver": hiver,
    "printemps": season_same([3, 4, 5]),
    "ete": season_same([6, 7, 8]),
    "automne": season_same([9, 10, 11]),
}
ann = yr[yr["complete"] & yr["year"].between(1900, END)][["NUM_POSTE", "year", "mean_tn", "mean_tx", "mean_t"]].copy()
tables["tnuit"] = ann.rename(columns={"mean_tn": "val"})[["NUM_POSTE", "year", "val"]]
tables["tjour"] = ann.rename(columns={"mean_tx": "val"})[["NUM_POSTE", "year", "val"]]
tables["annee"] = ann.rename(columns={"mean_t": "val"})[["NUM_POSTE", "year", "val"]]


# ---------------------------------------------------------------------------
# 2. Interpolation spatiale (identique à 03_analysis)
# ---------------------------------------------------------------------------
gr = np.load(os.path.join(WORK, "grids.npz"))
lon_g, lat_g, land = gr["lon"], gr["lat"], gr["land"]
NY, NX = lon_g.shape
LAND = land > 0
R_EARTH = 6371.0
KX = np.cos(np.radians(46.5))


def to_km(lon, lat):
    return np.radians(lon) * KX * R_EARTH, np.radians(lat) * R_EARTH


GX, GY = to_km(lon_g[LAND], lat_g[LAND])
GXY = np.c_[GX, GY]
AREA_W = land * np.cos(np.radians(lat_g)).astype(np.float32)
AREA_W /= AREA_W.sum()


def bandwidth_km(n):
    return max(50.0, 1.2 * np.sqrt(550000.0 / max(n, 1)))


def kernel_grid(st_lon, st_lat, st_val):
    sx, sy = to_km(np.asarray(st_lon), np.asarray(st_lat))
    n = len(st_val)
    h = bandwidth_km(n)
    kk = min(n, max(48, int(1.3 * n * np.pi * (1.8 * h) ** 2 / 550000.0)))
    tree = cKDTree(np.c_[sx, sy])
    dist, idx = tree.query(GXY, k=kk, workers=-1)
    if kk == 1:
        dist, idx = dist[:, None], idx[:, None]
    w = np.exp(-(dist / h) ** 2)
    vals = (w * np.asarray(st_val)[idx]).sum(axis=1) / w.sum(axis=1)
    out = np.full(NX * NY, np.nan, dtype=np.float32)
    out[LAND.ravel()] = vals
    out = out.reshape(NY, NX)
    return np.where(land > 0, out, np.nan)


# ---------------------------------------------------------------------------
# 3. Tendances par station (1950-2025) et séries nationales
# ---------------------------------------------------------------------------
station_out = pd.DataFrame(index=stations.index)
meta_layers = []
layer_grids = {}

WARM_LABELS = {
    "hiver": ("Hiver (déc.–fév.)", "Tendance hivernale (°C par décennie)"),
    "printemps": ("Printemps (mars–mai)", "Tendance printanière (°C par décennie)"),
    "ete": ("Été (juin–août)", "Tendance estivale (°C par décennie)"),
    "automne": ("Automne (sept.–nov.)", "Tendance automnale (°C par décennie)"),
    "tnuit": ("Nuits — TN", "Tendance des températures minimales (°C par décennie)"),
    "tjour": ("Jours — TX", "Tendance des températures maximales (°C par décennie)"),
}

warming_grids = {}
nat_season_rows = []
for key in ["hiver", "printemps", "ete", "automne", "tnuit", "tjour", "annee"]:
    df_all = tables[key]
    df_all = df_all[df_all["year"].between(1900, END)]
    df = df_all[df_all["year"].between(START, END)]
    # tendance par station long terme (>= 45 années valides)
    vals = {}
    for pid, g in df[df["NUM_POSTE"].isin(ids_for(key))].groupby("NUM_POSTE"):
        if len(g) >= 45:
            vals[pid] = ols_slope(g["year"], g["val"]) * 10
    vals = pd.Series(vals, dtype=float)
    # série nationale : postes de référence >=20 ans sur 1961-1990, anomalie vs normale
    base = (df_all[df_all["year"].between(1961, 1990)].groupby("NUM_POSTE")["val"]
            .agg(["count", "mean"]))
    prim = base.index[base["count"] >= 20]
    sub = df_all[df_all["NUM_POSTE"].isin(prim)].copy()
    sub["anom"] = sub["val"] - sub["NUM_POSTE"].map(base["mean"])
    ser = sub.groupby("year")["anom"].agg(["mean", "count"]).reindex(range(1900, END + 1))
    nat_slope = ols_slope(ser.loc[START:END].dropna().index,
                          ser.loc[START:END].dropna()["mean"]) * 10
    nat_1900 = ols_slope(ser.loc[1900:END].dropna().index,
                         ser.loc[1900:END].dropna()["mean"]) * 10
    print(f"{key:10s} | stations carte: {len(vals):3d} | tendance France 1950-2025 : {nat_slope:+.3f} °C/décennie "
          f"(1900-2025 : {nat_1900:+.3f}) | postes réf. : {len(prim)}")
    station_out[f"trend_{key}"] = vals.reindex(station_out.index)
    for y, row in ser.dropna(subset=["mean"]).iterrows():
        nat_season_rows.append({"variable": key, "year": int(y), "anomalie": round(float(row["mean"]), 3),
                                "n_postes": int(row["count"])})
    if key != "annee":
        sm = meta.loc[vals.index]
        grid = kernel_grid(sm["LON"], sm["LAT"], vals.values)
        warming_grids[key] = grid
        layer_grids[key] = grid

all_warm = np.concatenate([g[LAND] for g in warming_grids.values()])
warm_vmin = float(np.floor(np.quantile(all_warm, 0.01) / 0.05) * 0.05)
warm_vmax = float(np.ceil(np.quantile(all_warm, 0.99) / 0.05) * 0.05)
if warm_vmax - warm_vmin < 0.25:
    warm_vmax = warm_vmin + 0.25
print(f"Plage de couleur saisons/jour-nuit : [{warm_vmin:.2f}, {warm_vmax:.2f}] °C/décennie "
      f"(observé {all_warm.min():.2f} à {all_warm.max():.2f})")

pd.DataFrame(nat_season_rows).to_csv(os.path.join(DATA, "climatologie_saisons_nationales.csv"), index=False)

# ---------------------------------------------------------------------------
# 4. Extrêmes climatiques
# ---------------------------------------------------------------------------
ext_cols = {"gel": "n_frost", "nuits_tropicales": "n_tropical",
            "jours30": "n_hot30", "jours35": "n_hot35"}
ext_labels = {
    "gel": ("Jours de gel (TN < 0 °C)", "Évolution des jours de gel (jours par décennie)", -1),
    "nuits_tropicales": ("Nuits tropicales (TN ≥ 20 °C)", "Évolution des nuits tropicales (nuits par décennie)", +1),
    "jours30": ("Jours chauds (TX ≥ 30 °C)", "Évolution des jours ≥ 30 °C (jours par décennie)", +1),
    "jours35": ("Jours très chauds (TX ≥ 35 °C)", "Évolution des jours ≥ 35 °C (jours par décennie)", +1),
}
ext = ext_year.merge(yr[["NUM_POSTE", "year", "complete"]], on=["NUM_POSTE", "year"], how="left")
ext = ext[ext["complete"] == True]  # noqa: E712
ext = ext[ext["year"].between(START, END)]

FRAMES_COLORS = {
    "gel": LinearSegmentedColormap.from_list("gel", [
        (0.0, "#08306b"), (0.35, "#2171b5"), (0.70, "#6baed6"), (1.0, "#f7fbff")]),
    "hot": LinearSegmentedColormap.from_list("hot", [
        (0.0, "#fff5eb"), (0.35, "#fdbb84"), (0.70, "#e34a33"), (1.0, "#7f0000")]),
}

ext_grids = {}
nat_ext_rows = []
ext_meta = {}
EXT_CFG = {
    "gel": {"range": [-6.5, 0.0], "ticks": [-6, -4, -2, 0], "cmap": "gel"},
    "nuits_tropicales": {"range": [0.0, 8.5], "ticks": [0, 2, 4, 6, 8], "cmap": "hot"},
    "jours30": {"range": [0.0, 7.0], "ticks": [0, 2, 4, 6], "cmap": "hot"},
    "jours35": {"range": [0.0, 2.5], "ticks": [0, 0.5, 1.0, 1.5, 2.0, 2.5], "cmap": "hot"},
}
for key, col in ext_cols.items():
    # tendances par station long terme
    vals = {}
    ncount = {}
    for pid, g in ext[ext["NUM_POSTE"].isin(ids_for(key))].groupby("NUM_POSTE"):
        if len(g) >= 45:
            vals[pid] = ols_slope(g["year"], g[col]) * 10
            ncount[pid] = len(g)
    vals = pd.Series(vals, dtype=float)
    # série nationale : moyenne des postes long terme actifs chaque année
    nat = ext[ext["NUM_POSTE"].isin(ids_for(key))].groupby("year")[col].agg(["mean", "count"])
    nat = nat.reindex(range(START, END + 1))
    sl = nat.dropna(subset=["mean"])
    nat_slope = ols_slope(sl.index, sl["mean"]) * 10
    mean_611_90 = nat.loc[1961:1990, "mean"].mean()
    mean_2016_25 = nat.loc[2016:2025, "mean"].mean()
    print(f"{key:17s} | stations carte: {len(vals):3d} | moyenne 1961-1990 : {mean_611_90:5.1f} j | "
          f"2016-2025 : {mean_2016_25:5.1f} j | tendance France : {nat_slope:+.2f} j/décennie")
    station_out[f"trend_{key}"] = vals.reindex(station_out.index)
    for y, row in nat.dropna(subset=["mean"]).iterrows():
        nat_ext_rows.append({"indicateur": key, "year": int(y),
                             "moyenne_jours": round(float(row["mean"]), 2),
                             "n_postes": int(row["count"])})
    sm = meta.loc[vals.index]
    grid = kernel_grid(sm["LON"], sm["LAT"], vals.values)
    ext_grids[key] = grid
    layer_grids[key] = grid
    cfg = EXT_CFG[key]
    vmin, vmax = cfg["range"]
    ext_meta[key] = {"range": [vmin, vmax], "ticks": cfg["ticks"], "cmap": cfg["cmap"],
                     "national_trend": round(float(nat_slope), 2),
                     "mean_611_90": round(float(mean_611_90), 1),
                     "mean_2016_25": round(float(mean_2016_25), 1)}
    print(f"    plage {key}: [{vmin:.1f}, {vmax:.1f}] | observé {np.nanmin(grid[LAND]):.2f} à {np.nanmax(grid[LAND]):.2f}")

pd.DataFrame(nat_ext_rows).to_csv(os.path.join(DATA, "extreme_climatiques_nationaux.csv"), index=False)

# ---------------------------------------------------------------------------
# 5. Sauvegardes données + frames (PNG RGBA)
# ---------------------------------------------------------------------------
station_out.to_csv(os.path.join(DATA, "stations_saisons_extremes.csv"), index_label="NUM_POSTE")
np.savez_compressed(os.path.join(WORK, "seasons_extremes_grids.npz"),
                    **{f"warm_{k}": v for k, v in warming_grids.items()},
                    **{f"ext_{k}": v for k, v in ext_grids.items()})


def render_rgba(values, vmin, vmax, cmap):
    norm = np.clip((values - vmin) / (vmax - vmin), 0, 1)
    rgba = (cmap(np.nan_to_num(norm)) * 255).astype(np.uint8)
    rgba[..., 3] = (land * 255).astype(np.uint8)
    return Image.fromarray(rgba, mode="RGBA")


nice_ticks_warm = [round(warm_vmin + i * 0.05, 2) for i in range(int(round((warm_vmax - warm_vmin) / 0.05)) + 1)]
n_map = {k: int(station_out[f"trend_{k}"].notna().sum()) for k in layer_grids}
layers = []
for key, grid in layer_grids.items():
    if key in WARM_LABELS:
        label, title = WARM_LABELS[key]
        render_rgba(grid, warm_vmin, warm_vmax, TREND_CMAP).save(os.path.join(FRAMES, f"layer_{key}.png"))
        nat_val = float(np.nansum(grid * AREA_W))
        layers.append({"key": key, "group": "saisons" if key in ("hiver", "printemps", "ete", "automne") else "journuit",
                       "label": label, "title": title, "cmap": "warm",
                       "range": [warm_vmin, warm_vmax], "ticks": nice_ticks_warm,
                       "national": round(nat_val, 2), "n": n_map[key], "frame": f"layer_{key}.png"})
    else:
        label, title, sign = ext_labels[key]
        em = ext_meta[key]
        cmap = FRAMES_COLORS["gel"] if em["cmap"] == "gel" else FRAMES_COLORS["hot"]
        render_rgba(grid, em["range"][0], em["range"][1], cmap).save(os.path.join(FRAMES, f"layer_{key}.png"))
        layers.append({"key": key, "group": "extremes", "label": label, "title": title,
                       "cmap": em["cmap"], "range": em["range"], "ticks": em["ticks"],
                       "national": round(float(np.nansum(grid * AREA_W)), 2), "n": n_map[key],
                       "frame": f"layer_{key}.png", "sign": sign})

meta_se = {
    "warm_range": [warm_vmin, warm_vmax], "warm_ticks": nice_ticks_warm,
    "layers": layers, "extremes": ext_meta,
}
json.dump(meta_se, open(os.path.join(WORK, "seasons_extremes.json"), "w"), ensure_ascii=False, indent=1)
print("Sauvegardé: data/stations_saisons_extremes.csv, data/climatologie_saisons_nationales.csv,")
print("            data/extreme_climatiques_nationaux.csv, work/seasons_extremes_grids.npz, frames layer_*.png")
