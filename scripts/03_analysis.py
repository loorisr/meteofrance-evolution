#!/usr/bin/env python3
"""Analyse (1900-2025) : tendances par station, anomalies annuelles, interpolation spatiale
et génération des images de fond pour la carte interactive.

Réseau de référence : postes avec >= 20 années complètes sur 1961-1990 (normale directe).
Réseau étendu : autres postes avec >= 10 années complètes et >= 8 années de recouvrement
avec le réseau de référence ; leur normale 1961-1990 est estimée en les calant sur le champ
d'anomalie du réseau de référence pendant leurs années communes.
"""
import base64
import io
import json
import os

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image, ImageDraw
from scipy.spatial import cKDTree

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(ROOT, "work")
DATA = os.path.join(ROOT, "data")
FRAMES = os.path.join(WORK, "frames")
os.makedirs(FRAMES, exist_ok=True)
os.makedirs(DATA, exist_ok=True)

YEAR_MIN, YEAR_MAX = 1900, 2025
TREND_MIN = 1950
YEARS = np.arange(YEAR_MIN, YEAR_MAX + 1)
NXY = 360
OCEAN_RGB = np.array([232, 238, 242], dtype=np.float32)

# ---------------------------------------------------------------------------
# 1. Données station-année
# ---------------------------------------------------------------------------
meta = pd.read_csv(os.path.join(WORK, "stations_meta.csv"), dtype={"NUM_POSTE": str})
meta["dept"] = meta["dept_file"].astype(str).str.zfill(2)
meta = meta.set_index("NUM_POSTE")
yr_all = pd.read_pickle(os.path.join(WORK, "station_year.pkl"))
yr = yr_all[yr_all["year"].between(YEAR_MIN, YEAR_MAX) & yr_all["complete"]].copy()

# --- Réseau de référence : normale 1961-1990 fiable (>=20 ans)
n_base = yr[yr["year"].between(1961, 1990)].groupby("NUM_POSTE").size()
base_ids = n_base[n_base >= 20].index
baseline = (yr[yr["NUM_POSTE"].isin(base_ids) & yr["year"].between(1961, 1990)]
            .groupby("NUM_POSTE")["mean_t"].mean())
anom_B = (yr[yr["NUM_POSTE"].isin(base_ids)]
          .pivot(index="NUM_POSTE", columns="year", values="mean_t")
          .sub(baseline, axis=0)
          .reindex(index=base_ids, columns=YEARS))
print(f"Réseau de référence (normale 1961-1990, >=20 ans) : {len(base_ids)} postes")

# --- Champ d'anomalie de référence évalué aux coordonnées des autres postes
R_EARTH = 6371.0
KX = np.cos(np.radians(46.5))


def to_km(lon, lat):
    return np.radians(lon) * KX * R_EARTH, np.radians(lat) * R_EARTH


AREA_FR_KM2 = 550000.0


def bandwidth_km(n):
    """Portée adaptée à la densité du réseau (50 km dès ~350 postes, plus large sinon)."""
    return max(50.0, 1.2 * np.sqrt(AREA_FR_KM2 / max(n, 1)))


def nb_voisins(n, h):
    return int(min(n, max(48, 1.3 * n * np.pi * (1.8 * h) ** 2 / AREA_FR_KM2)))


cand_ids = [p for p in yr["NUM_POSTE"].unique() if p not in set(base_ids)]
cand_meta = meta.loc[cand_ids]
cx, cy = to_km(cand_meta["LON"].to_numpy(), cand_meta["LAT"].to_numpy())
CAND_XY = np.c_[cx, cy]

ref_at_cand = {}
support = {}
for y in YEARS:
    if y not in anom_B.columns:
        continue
    col = anom_B[y].dropna()
    if len(col) < 10:
        continue
    ids = col.index
    tx, ty = to_km(meta.loc[ids, "LON"].to_numpy(), meta.loc[ids, "LAT"].to_numpy())
    tree = cKDTree(np.c_[tx, ty])
    h = bandwidth_km(len(ids))
    kk = min(nb_voisins(len(ids), h), len(ids))
    dist, idx = tree.query(CAND_XY, k=kk, workers=-1)
    if dist.ndim == 1:
        dist, idx = dist[:, None], idx[:, None]
    w = np.exp(-(dist / h) ** 2)
    ref_at_cand[y] = (w * col.to_numpy()[idx]).sum(axis=1) / w.sum(axis=1)
    support[y] = np.exp(-(dist[:, 0] / h) ** 2)
ref_at_cand = pd.DataFrame(ref_at_cand, index=cand_ids).reindex(columns=YEARS)
support = pd.DataFrame(support, index=cand_ids).reindex(columns=YEARS)

# --- Réseau étendu : calage sur le champ de référence
extra_rows = []
extra_baseline = {}
extra_diag = {}
for p in cand_ids:
    ts = yr[yr["NUM_POSTE"] == p].set_index("year")["mean_t"]
    if len(ts) < 10:
        continue
    ov = [y for y in ts.index if y in ref_at_cand.columns
          and not np.isnan(ref_at_cand.loc[p, y]) and support.loc[p, y] >= 0.10]
    if len(ov) < 8:
        continue
    pseudo_norm = ts.loc[ov].mean() - ref_at_cand.loc[p, ov].mean()
    extra_baseline[p] = pseudo_norm
    extra_diag[p] = len(ov)
    for y, v in ts.items():
        extra_rows.append((p, int(y), float(v - pseudo_norm)))

extra_anom = (pd.DataFrame(extra_rows, columns=["NUM_POSTE", "year", "anom"])
              .pivot(index="NUM_POSTE", columns="year", values="anom")
              .reindex(columns=YEARS))
all_ids = list(base_ids) + list(extra_anom.index)
anom_mat = pd.concat([anom_B, extra_anom], axis=0).reindex(index=all_ids, columns=YEARS)
baseline_all = pd.concat([baseline, pd.Series(extra_baseline)])
is_primary = pd.Series(False, index=all_ids)
is_primary.loc[base_ids] = True
print(f"Réseau étendu calé : {len(extra_anom)} postes | total : {len(all_ids)} postes")
cnt_active = anom_mat.notna().sum(axis=1)
print("Postes actifs par an (extraits) :",
      {int(y): int(anom_mat[y].notna().sum()) for y in
       [1900, 1910, 1920, 1930, 1935, 1940, 1945, 1949, 1950, 1960, 1970, 1980, 1990,
        2000, 2010, 2020, 2025]})

# ---------------------------------------------------------------------------
# 2. Tendances (carte 1950-2025, postes long terme)
# ---------------------------------------------------------------------------
yr_trend = yr_all[yr_all["year"].between(TREND_MIN, YEAR_MAX) & yr_all["complete"]].copy()
stats_trend = yr_trend.groupby("NUM_POSTE")["year"].agg(n_5025="count", first_5025="min",
                                                         last_5025="max")
trend_ids = stats_trend[(stats_trend["first_5025"] <= 1965) &
                        (stats_trend["last_5025"] >= 2020) &
                        (stats_trend["n_5025"] >= 50)].index
long_ids = trend_ids
rupt = pd.read_csv(os.path.join(DATA, "stations_ruptures.csv"), dtype={"NUM_POSTE": str}).set_index("NUM_POSTE")
trend_ids = trend_ids.difference(rupt.index[rupt["rupture_t"]])   # voir 02b_homogeneite.py
print(f"Postes long terme : {len(long_ids)}, dont {len(trend_ids)} sans rupture nette pour la carte de tendance 1950-2025")


def ols(g):
    x = g["year"].to_numpy(float)
    y = g["mean_t"].to_numpy(float)
    n = len(x)
    xm, ym = x.mean(), y.mean()
    sxx = ((x - xm) ** 2).sum()
    slope = ((x - xm) * (y - ym)).sum() / sxx
    intercept = ym - slope * xm
    resid = y - (intercept + slope * x)
    se = np.sqrt((resid ** 2).sum() / (n - 2) / sxx)
    r2 = 1 - (resid ** 2).sum() / ((y - ym) ** 2).sum()
    return pd.Series({"slope10": slope * 10, "se10": se * 10, "r2": r2,
                      "t_start": int(x.min()), "t_end": int(x.max()),
                      "n_years_trend": n, "mean_period": float(ym)})


trend_tbl = yr_trend[yr_trend["NUM_POSTE"].isin(trend_ids)].groupby("NUM_POSTE").apply(
    ols, include_groups=False)


def quad_accel(g):
    """Accélération = dérivée seconde de la température (ajustement quadratique 1950-2025),
    en °C par décennie²."""
    x = g["year"].to_numpy(float) - 1987.5
    y = g["mean_t"].to_numpy(float)
    c = np.polyfit(x, y, 2)
    return pd.Series({"accel10_2": 2.0 * c[0] * 100.0,
                      "r2_quad": 1 - ((y - np.polyval(c, x)) ** 2).sum() / ((y - y.mean()) ** 2).sum()})


accel_tbl = (yr_trend[yr_trend["NUM_POSTE"].isin(trend_ids)]
             .groupby("NUM_POSTE").apply(quad_accel, include_groups=False))
print("Accélération moyenne des postes (°C/décennie²) :",
      round(float(accel_tbl["accel10_2"].mean()), 3), "| médiane :",
      round(float(accel_tbl["accel10_2"].median()), 3))

# Écart des normales 1991-2020 vs 1961-1990
n61 = yr_all[yr_all["year"].between(1961, 1990) & yr_all["complete"]].groupby("NUM_POSTE").size()
n91 = yr_all[yr_all["year"].between(1991, 2020) & yr_all["complete"]].groupby("NUM_POSTE").size()
both = n61[n61 >= 20].index.intersection(n91[n91 >= 20].index)
norm61 = (yr_all[yr_all["NUM_POSTE"].isin(both) & yr_all["year"].between(1961, 1990) & yr_all["complete"]]
          .groupby("NUM_POSTE")["mean_t"].mean())
norm91 = (yr_all[yr_all["NUM_POSTE"].isin(both) & yr_all["year"].between(1991, 2020) & yr_all["complete"]]
          .groupby("NUM_POSTE")["mean_t"].mean())
delta_tbl = pd.DataFrame({"norm61_90": norm61, "norm91_20": norm91})
delta_tbl["delta_normales"] = delta_tbl["norm91_20"] - delta_tbl["norm61_90"]
delta_long = delta_tbl.loc[delta_tbl.index.intersection(trend_ids)]
print(f"Postes avec les deux normales : {len(both)} (dont {len(delta_long)} postes long terme)")

# ---------------------------------------------------------------------------
# 3. Projection Web Mercator + grille + masque France
# ---------------------------------------------------------------------------
LON_MIN, LON_MAX = -5.6, 10.0
LAT_MIN, LAT_MAX = 41.0, 51.6


def merc_x(lon):
    return np.radians(lon)


def merc_y(lat):
    return np.log(np.tan(np.pi / 4 + np.radians(lat) / 2))


def inv_merc_y(y):
    return np.degrees(2 * np.arctan(np.exp(y)) - np.pi / 2)


X_MIN, X_MAX = merc_x(LON_MIN), merc_x(LON_MAX)
Y_MIN, Y_MAX = merc_y(LAT_MIN), merc_y(LAT_MAX)
NX = NXY
NY = int(round(NXY * (Y_MAX - Y_MIN) / (X_MAX - X_MIN)))
print(f"Grille {NX} x {NY}")

xs = X_MIN + (np.arange(NX) + 0.5) * (X_MAX - X_MIN) / NX
ys = Y_MAX - (np.arange(NY) + 0.5) * (Y_MAX - Y_MIN) / NY
LON_G, LAT_G = np.meshgrid(np.degrees(xs), inv_merc_y(ys))

geo = json.load(open(os.path.join(DATA, "geo", "departements.geojson")))


def rings_to_px(ring):
    lon = np.array([p[0] for p in ring])
    lat = np.array([p[1] for p in ring])
    u = (merc_x(lon) - X_MIN) / (X_MAX - X_MIN) * NX * SS
    v = (Y_MAX - merc_y(lat)) / (Y_MAX - Y_MIN) * NY * SS
    return list(zip(u.tolist(), v.tolist()))


SS = 3
mask_hi = Image.new("L", (NX * SS, NY * SS), 0)
draw = ImageDraw.Draw(mask_hi)
for feat in geo["features"]:
    geom = feat["geometry"]
    polys = geom["coordinates"] if geom["type"] == "MultiPolygon" else [geom["coordinates"]]
    for poly in polys:
        draw.polygon(rings_to_px(poly[0]), fill=255)
        for hole in poly[1:]:
            draw.polygon(rings_to_px(hole), fill=0)
land = np.asarray(mask_hi.resize((NX, NY), Image.LANCZOS), dtype=np.float32) / 255.0
LAND_MASK = land > 0
print(f"Cellules terrestres : {int((land > 0.5).sum())} / {NX*NY}")

AREA_W = land * np.cos(np.radians(LAT_G)).astype(np.float32)
AREA_W /= AREA_W.sum()

GX, GY = to_km(LON_G[LAND_MASK], LAT_G[LAND_MASK])
GXY_LAND = np.c_[GX, GY]


def kernel_grid(st_lon, st_lat, st_val, k_max=256, bandwidth=None):
    """Régression par noyau gaussien sur les cellules terrestres ; NaN ailleurs."""
    sx, sy = to_km(np.asarray(st_lon), np.asarray(st_lat))
    tree = cKDTree(np.c_[sx, sy])
    n = len(st_val)
    h = bandwidth_km(n) if bandwidth is None else bandwidth
    kk = min(nb_voisins(n, h), k_max, n)
    dist, idx = tree.query(GXY_LAND, k=kk, workers=-1)
    if kk == 1:
        dist, idx = dist[:, None], idx[:, None]
    w = np.exp(-(dist / h) ** 2)
    vals = (w * np.asarray(st_val)[idx]).sum(axis=1) / w.sum(axis=1)
    out = np.full(NX * NY, np.nan, dtype=np.float32)
    out[LAND_MASK.ravel()] = vals
    return out.reshape(NY, NX)


# --- Carte de tendance 1950-2025
sm = meta.loc[trend_tbl.index]
trend_grid = kernel_grid(sm["LON"], sm["LAT"], trend_tbl["slope10"].values)
trend_grid = np.where(land > 0, trend_grid, np.nan)

# --- Écart des normales (postes long terme)
smd = meta.loc[delta_long.index]
delta_grid = kernel_grid(smd["LON"], smd["LAT"], delta_long["delta_normales"].values)
delta_grid = np.where(land > 0, delta_grid, np.nan)

# --- Carte d'accélération (dérivée seconde, postes long terme 1950-2025)
accel_vals = accel_tbl.loc[trend_tbl.index, "accel10_2"].to_numpy()
accel_grid = kernel_grid(sm["LON"], sm["LAT"], accel_vals)
accel_grid = np.where(land > 0, accel_grid, np.nan)
accel_national = float(np.nansum(accel_grid * AREA_W))
print(f"Accélération moyenne interpolée (France) : {accel_national:.3f} °C/décennie²")

# --- Anomalies annuelles interpolées (1900-2025, réseau combiné, réseau étendu)
anom_grids = np.full((len(YEARS), NY, NX), np.nan, dtype=np.float32)
national = []
station_mean = []
n_active = []
for i, y in enumerate(YEARS):
    vals = anom_mat[y]
    ok = vals.notna()
    ids = vals.index[ok]
    g = kernel_grid(meta.loc[ids, "LON"], meta.loc[ids, "LAT"], vals[ok].to_numpy())
    anom_grids[i] = g
    nat = float(np.nansum(g * AREA_W))
    national.append(nat)
    station_mean.append(float(vals[ok].mean()))
    n_active.append(int(ok.sum()))
national = np.array(national)
station_mean = np.array(station_mean)
nat_series = pd.DataFrame({"year": YEARS, "anomalie_interpolee": national,
                           "anomalie_moyenne_postes": station_mean,
                           "nb_stations": n_active})
coef_all = np.polyfit(YEARS, national, 1)
nat_slope10_all = coef_all[0] * 10
nat_total_all = coef_all[0] * (YEAR_MAX - YEAR_MIN)
mask50 = YEARS >= TREND_MIN
coef50 = np.polyfit(YEARS[mask50], national[mask50], 1)
nat_slope10_50 = coef50[0] * 10
nat_total_50 = coef50[0] * (YEAR_MAX - TREND_MIN)
print(f"\nTendance nationale interpolée 1900-2025 : {nat_slope10_all:.3f} °C/décennie | soit {nat_total_all:+.2f} °C sur 125 ans")
print(f"Tendance nationale interpolée 1950-2025 : {nat_slope10_50:.3f} °C/décennie | soit {nat_total_50:+.2f} °C sur 75 ans")
print("Moyennes par décennie :", nat_series.assign(dec=(nat_series.year // 10) * 10).groupby("dec")["anomalie_interpolee"].mean().round(2).to_dict())
d1 = nat_series[nat_series.year.between(1901, 1930)]["anomalie_interpolee"].mean()
d2 = nat_series[nat_series.year.between(1996, 2025)]["anomalie_interpolee"].mean()
print(f"1901-1930 : {d1:+.2f} °C | 1996-2025 : {d2:+.2f} °C | écart {d2-d1:+.2f} °C")
# --- Périodes de 25 ans (1900-1924, ..., 2000-2024)
PERIODS = [(1900, 1924), (1925, 1949), (1950, 1974), (1975, 1999), (2000, 2024)]
period_grids = []
period_stats = []
for p0, p1 in PERIODS:
    cols = [y for y in YEARS if p0 <= y <= p1]
    sub = anom_mat[cols]
    cnt = sub.notna().sum(axis=1)
    sel = cnt >= 8
    pm = sub[sel].mean(axis=1)
    ids = pm.index
    g = kernel_grid(meta.loc[ids, "LON"], meta.loc[ids, "LAT"], pm.to_numpy())
    period_grids.append(g)
    nat_p = float(np.nansum(g * AREA_W))
    period_stats.append({"label": f"{p0}–{p1}", "start": int(p0), "end": int(p1),
                         "national": round(nat_p, 3), "n_stations": int(sel.sum())})
    print(f"Période {p0}–{p1} : {int(sel.sum())} postes (>=8 ans) | anomalie France {nat_p:+.2f} °C")
period_grids = np.array(period_grids, dtype=np.float32)

top = nat_series.sort_values("anomalie_interpolee", ascending=False).head(8)
print("Années les plus chaudes :", [(int(r.year), round(r.anomalie_interpolee, 2)) for r in top.itertuples()])
cold = nat_series.sort_values("anomalie_interpolee").head(5)
print("Années les plus froides :", [(int(r.year), round(r.anomalie_interpolee, 2)) for r in cold.itertuples()])
print(f"Tendance moyenne interpolée (carte 1950-2025) : {float(np.nansum(trend_grid * AREA_W)):.3f} °C/décennie | écart normales moyen : {float(np.nansum(delta_grid * AREA_W)):+.2f} °C")

# ---------------------------------------------------------------------------
# 4. Sauvegardes
# ---------------------------------------------------------------------------
np.savez_compressed(os.path.join(WORK, "grids.npz"),
                    lon=LON_G.astype(np.float32), lat=LAT_G.astype(np.float32),
                    land=land, trend=trend_grid, delta=delta_grid, accel=accel_grid,
                    anom=anom_grids, period=period_grids, years=YEARS)
nat_series.to_csv(os.path.join(DATA, "evolution_nationale.csv"), index=False)

stats_all = yr.groupby("NUM_POSTE")["year"].agg(n_years="count", first_year="min", last_year="max")
st = pd.DataFrame(index=meta.index)
st["NUM_POSTE"] = meta.index
st["nom"] = meta["NOM_USUEL"]
st["lat"] = meta["LAT"]
st["lon"] = meta["LON"]
st["alti"] = meta["ALTI"]
st["dept"] = meta["dept"]
st["first_year"] = stats_all["first_year"]
st["last_year"] = stats_all["last_year"]
st["n_years"] = stats_all["n_years"]
st = st.join(trend_tbl[["slope10", "se10", "r2", "t_start", "t_end", "n_years_trend"]])
st = st.join(accel_tbl[["accel10_2", "r2_quad"]])
st = st.join(delta_tbl[["norm61_90", "norm91_20", "delta_normales"]])
st = st.join(baseline_all.rename("normale_1961_1990"))
st["long_terme"] = st.index.isin(long_ids)
st["reseau_reference"] = is_primary.reindex(st.index)
st["annees_calage"] = pd.Series(extra_diag).reindex(st.index)
st.to_csv(os.path.join(DATA, "stations_tendances.csv"), index=False)
anom_mat.to_csv(os.path.join(WORK, "anomalies_stations.csv"), index_label="NUM_POSTE")
print("Sauvegardes work/grids.npz, data/evolution_nationale.csv, data/stations_tendances.csv,")
print("           work/anomalies_stations.csv")
print("Postes:", len(st), "| tendance:", int(st["slope10"].notna().sum()),
      "| anomalies:", int(anom_mat.notna().any(axis=1).sum()),
      "| écart normales:", int(st["delta_normales"].notna().sum()))

# ---------------------------------------------------------------------------
# 5. Rendu des images (frames) pour la carte interactive
# ---------------------------------------------------------------------------
ANOM_CMAP = LinearSegmentedColormap.from_list("anom", [
    (0.00, "#08306b"), (0.14, "#2166ac"), (0.28, "#67a9cf"), (0.40, "#c6dbef"),
    (0.50, "#f7f7f7"),
    (0.60, "#fee090"), (0.72, "#fdae61"), (0.85, "#e34a33"), (0.94, "#b30000"),
    (1.00, "#67000d")])
TREND_CMAP = LinearSegmentedColormap.from_list("trend", [
    (0.00, "#fff7bc"), (0.20, "#fee08b"), (0.42, "#fdae61"), (0.62, "#f46d43"),
    (0.80, "#d73027"), (1.00, "#7f0000")])
DELTA_CMAP = TREND_CMAP

ANOM_RANGE = (-3.5, 3.5)
TREND_RANGE = (0.15, 0.50)
DELTA_RANGE = (0.5, 1.7)
ACCEL_RANGE = (0.04, 0.20)
PERIOD_ANOM_RANGE = (-2.0, 2.0)


def render_rgba(values, vmin, vmax, cmap):
    norm = np.clip((values - vmin) / (vmax - vmin), 0, 1)
    rgba = (cmap(np.nan_to_num(norm)) * 255).astype(np.uint8)
    rgba[..., 3] = (land * 255).astype(np.uint8)
    return Image.fromarray(rgba, mode="RGBA")


def render_rgb_jpg(values, vmin, vmax, cmap, path):
    """Image RGB (fond océan inclus) pour l'animation web/GIF — compacte en JPEG."""
    norm = np.clip((values - vmin) / (vmax - vmin), 0, 1)
    col = (cmap(np.nan_to_num(norm))[..., :3] * 255).astype(np.float32)
    a = land[..., None].astype(np.float32)
    rgb = col * a + OCEAN_RGB * (1 - a)
    Image.fromarray(np.clip(rgb, 0, 255).astype(np.uint8), mode="RGB").save(
        path, format="JPEG", quality=90, optimize=True)
    return Image.open(path)


def render_frames():
    render_rgba(trend_grid, *TREND_RANGE, TREND_CMAP).save(os.path.join(FRAMES, "trend.png"))
    render_rgba(delta_grid, *DELTA_RANGE, DELTA_CMAP).save(os.path.join(FRAMES, "delta.png"))
    render_rgba(accel_grid, *ACCEL_RANGE, TREND_CMAP).save(os.path.join(FRAMES, "accel.png"))
    # Nettoyage des anciennes frames PNG d'anomalies
    for f in os.listdir(FRAMES):
        if f.startswith("anom_") and f.endswith(".png"):
            os.remove(os.path.join(FRAMES, f))
    for i, y in enumerate(YEARS):
        render_rgb_jpg(anom_grids[i], *ANOM_RANGE, ANOM_CMAP,
                       os.path.join(FRAMES, f"anom_{y}.jpg"))
    for i in range(len(PERIODS)):
        render_rgb_jpg(period_grids[i], *PERIOD_ANOM_RANGE, ANOM_CMAP,
                       os.path.join(FRAMES, f"period_{i}.jpg"))
    size = sum(os.path.getsize(os.path.join(FRAMES, f)) for f in os.listdir(FRAMES))
    print(f"Frames générées dans work/frames ({size/1e6:.2f} Mo)")


if __name__ == "__main__":
    render_frames()
    out = {
        "year_min": int(YEAR_MIN), "year_max": int(YEAR_MAX), "trend_min": int(TREND_MIN),
        "years": [int(y) for y in YEARS],
        "national_anomaly": [round(float(v), 3) for v in national],
        "trend_range": TREND_RANGE, "delta_range": DELTA_RANGE, "anom_range": ANOM_RANGE,
        "accel_range": ACCEL_RANGE, "accel_national": round(float(accel_national), 3),
        "period_anom_range": PERIOD_ANOM_RANGE,
        "periods": period_stats,
        "national_slope10_1950": round(float(nat_slope10_50), 3),
        "national_trend_total_1950": round(float(nat_total_50), 2),
        "national_slope10_1900": round(float(nat_slope10_all), 3),
        "national_trend_total_1900": round(float(nat_total_all), 2),
        "map_trend_mean_1950": round(float(np.nansum(trend_grid * AREA_W)), 3),
        "delta_national": round(float(np.nansum(delta_grid * AREA_W)), 3),
        "n_primary": int(len(base_ids)), "n_extended": int(len(extra_anom)),
        "n_all": int(len(all_ids)),
    }
    json.dump(out, open(os.path.join(WORK, "analysis_meta.json"), "w"), indent=1)
    print("analysis_meta.json écrit")
