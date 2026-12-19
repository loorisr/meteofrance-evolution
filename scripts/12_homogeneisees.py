#!/usr/bin/env python3
"""Cartes de tendance sur les séries mensuelles homogénéisées de Météo-France (LSH), 1959-2022.

Elles complètent les cartes 1950-2025 de 03 et 07 (données non corrigées), sans les remplacer.
Une série LSH peut réunir plusieurs stations successives : ne pas la mélanger avec la série
brute du même numéro de poste.
"""
import importlib
import io
import json
import os
import sys
import zipfile

import numpy as np
import pandas as pd
from matplotlib.path import Path
from PIL import Image
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DATA, FRAMES, ROOT, WORK, merc_x, merc_y
quot = importlib.import_module("03b_indicateurs_quotidiens")   # interpolation et mise en page

BASE = "https://meteofrance.s3.sbg.io.cloud.ovh.net/data/synchro_ftp/REF_CC/LSH/"
CACHE = os.path.join(WORK, "lsh")
START, END, MIN_YEARS = 1959, 2022, 45
TREND_RANGE = (0.15, 0.60)   # plus large que 1950-2025 : l'été dépasse 0,50 dans l'Est
ACCEL_RANGE = (0.02, 0.20)
SEASONS = {"hiver": (12, 1, 2), "printemps": (3, 4, 5), "ete": (6, 7, 8), "automne": (9, 10, 11)}
# clé : (libellé, titre de la légende)
LAYERS = {
    "annee": ("Année", "Tendance annuelle, séries homogénéisées (°C par décennie)"),
    "accel": ("Accélération", "Accélération, séries homogénéisées (°C par décennie²)"),
    "hiver": ("Hiver (déc.–fév.)", "Tendance hivernale, séries homogénéisées (°C par décennie)"),
    "printemps": ("Printemps (mars–mai)", "Tendance printanière, séries homogénéisées (°C par décennie)"),
    "ete": ("Été (juin–août)", "Tendance estivale, séries homogénéisées (°C par décennie)"),
    "automne": ("Automne (sept.–nov.)", "Tendance automnale, séries homogénéisées (°C par décennie)"),
    "tnuit": ("Nuits — TN", "Tendance des minimales, séries homogénéisées (°C par décennie)"),
    "tjour": ("Jours — TX", "Tendance des maximales, séries homogénéisées (°C par décennie)"),
}


def fetch(name):
    path = os.path.join(CACHE, name)
    if not os.path.exists(path):
        os.makedirs(CACHE, exist_ok=True)
        content = quot.agg.fetch(BASE + name)
        with open(path + ".tmp", "wb") as f:
            f.write(content)
        os.replace(path + ".tmp", path)
    with open(path, "rb") as f:
        return f.read()


def load(var):
    """(inventaire des postes, table (poste, année) x mois des seules valeurs homogénéisées)."""
    lst = pd.read_csv(io.BytesIO(fetch(f"Liste_SH_{var}_metro.csv")), sep=";", comment="#", dtype={"num_poste": str})
    lst.columns = [c.split("(")[0] for c in lst.columns]
    lst["num_poste"] = lst["num_poste"].str.zfill(8)   # la liste perd le zéro initial
    with zipfile.ZipFile(io.BytesIO(fetch(f"SH_{var}_metropole.zip"))) as z:
        d = pd.concat([pd.read_csv(z.open(f), sep=";", comment="#").assign(poste=p)
                       for f, p in zip(lst["nom_fichier"], lst["num_poste"])], ignore_index=True)
    d = d[d["Q_HOM"] == 1]   # 0 = mois prolongés sans correction
    d["an"], d["mois"] = d["YYYYMM"] // 100, d["YYYYMM"] % 100
    meta = lst.set_index("num_poste").rename(columns={"nom_usuel": "nom", "latitude": "LAT", "longitude": "LON", "altitude": "alti"})
    return meta[["nom", "LAT", "LON", "alti"]], d.pivot(index=["poste", "an"], columns="mois", values="VALEUR")


def mean_of(table, months):
    """Moyenne par poste (lignes) et par année (colonnes) ; NaN s'il manque un mois."""
    t = table[list(months)].copy()
    if 12 in months and 1 in months and len(months) == 3:   # hiver : décembre de l'année N-1
        dec = t[12].rename(index=lambda a: a + 1, level="an")
        t = t.drop(columns=12).join(dec)
    s = t.mean(axis=1, skipna=False).unstack("an").reindex(columns=range(START, END + 1))
    return s[s.notna().sum(axis=1) >= MIN_YEARS]


def fit(s, degree):
    """Coefficient de plus haut degré de l'ajustement de chaque série."""
    x = s.columns.to_numpy(float) - (START + END) / 2
    return s.apply(lambda v: np.polyfit(x[v.notna()], v.dropna(), degree)[0], axis=1)


def loo(meta, v):
    """Validation croisée de 09_validation.py : chaque station prédite par ses 24 voisines."""
    xy = np.c_[np.radians(meta.loc[v.index, "LON"]) * np.cos(np.radians(46.5)) * 6371, np.radians(meta.loc[v.index, "LAT"]) * 6371]
    dist, idx = cKDTree(xy).query(xy, k=25)
    w = np.exp(-(dist[:, 1:] / 50.0) ** 2)
    pred = (w * v.to_numpy()[idx[:, 1:]]).sum(axis=1) / w.sum(axis=1)
    return float(np.corrcoef(v, pred)[0, 1]), float(np.sqrt(((v - pred) ** 2).mean()))


def trend_ci(y):
    """Tendance (°C/décennie) et IC 95 % bootstrap par blocs de 5 ans, comme 10_palmares.py."""
    x, v, n = y.index.to_numpy(float), y.to_numpy(), len(y)
    x = x - x.mean()
    starts = np.random.default_rng(1234).integers(0, n - 4, (1200, -(-n // 5)))
    idx = (starts[..., None] + np.arange(5)).reshape(1200, -1)[:, :n]
    boot = [np.polyfit(x[i], v[i], 1)[0] * 10 for i in idx]
    return [round(float(q), 3) for q in (np.polyfit(x, v, 1)[0] * 10, *np.percentile(boot, [2.5, 97.5]))]


def regions(field, yearly):
    """Tendance de chaque région : moyenne surfacique des anomalies annuelles interpolées."""
    g = np.load(os.path.join(WORK, "grids.npz"))
    pts = np.c_[merc_x(g["lon"][field.land]), merc_y(g["lat"][field.land])]
    with open(os.path.join(DATA, "geo", "regions.geojson"), encoding="utf-8") as f:
        feats = json.load(f)["features"]
    rows = []
    for feat in feats:
        geom = feat["geometry"]
        polys = geom["coordinates"] if geom["type"] == "MultiPolygon" else [geom["coordinates"]]
        inside = np.zeros(len(pts), bool)
        for poly in polys:
            ring = np.asarray(poly[0], float)
            inside |= Path(np.c_[merc_x(ring[:, 0]), merc_y(ring[:, 1])]).contains_points(pts)
        w = field.area * inside
        slope, lo, hi = trend_ci(yearly.apply(lambda v: v @ w / w.sum(), axis=1))
        rows.append({"code_region": feat["properties"]["code"], "region": feat["properties"]["nom"],
                     f"tendance_{START}_{END}": slope, "ic95_bas": lo, "ic95_haut": hi})
    out = pd.DataFrame(rows).sort_values(f"tendance_{START}_{END}", ascending=False, ignore_index=True)
    out["rang"] = out.index + 1
    return out


def figure(layers, values, fields, meta):
    fig = quot.new_figure(f"Tendances sur les séries homogénéisées ({START}–{END})",
                          "Séries mensuelles corrigées par Météo-France des déplacements de stations et des changements d'instruments · "
                          "lissage spatial adaptatif · France métropolitaine", size=(20, 13.6))
    fig.texts[0].set_text("MÉTÉO-FRANCE  ·  SÉRIES MENSUELLES HOMOGÉNÉISÉES")
    for i, L in enumerate(layers):
        k = L["key"].removeprefix("hom_")
        st = meta.loc[values[k].index].rename(columns={"LAT": "lat", "LON": "lon"}).assign(v=values[k])
        box = (0.03 + 0.24 * (i % 4), 0.515 if i < 4 else 0.095, 0.22, 0.30)
        quot.draw_map(fig, box, f"{L['label']} : {quot.minus(L['national'], L['dec'], True)} {L['unitShort']} ({L['n']} séries)",
                      fields[k].rgba(values[k], L["range"]), st, "v", L["range"])
    fig.text(0.04, 0.018, "Source : Météo-France, séries mensuelles homogénéisées (LSH), meteo.data.gouv.fr · T = (TN+TX)/2 · "
             f"≥ {MIN_YEARS} années ou saisons complètes · Période différente des cartes 1950–2025 · Licence Ouverte / Etalab.",
             fontsize=8, color=quot.MUTED)
    fig.savefig(os.path.join(ROOT, "figures", "carte_series_homogeneisees.png"), dpi=130, facecolor=quot.PAPER)


def main():
    (meta_n, tn), (meta_x, tx) = load("TN"), load("TX")
    meta = pd.concat([meta_n, meta_x])
    meta = meta[~meta.index.duplicated()].sort_index()
    t = ((tn + tx) / 2).dropna(how="all")   # postes présents dans les deux listes
    year = range(1, 13)
    series = {"annee": mean_of(t, year), **{k: mean_of(t, m) for k, m in SEASONS.items()},
              "tnuit": mean_of(tn, year), "tjour": mean_of(tx, year)}
    values = {k: fit(s, 1) * 10 for k, s in series.items()}
    values["accel"] = fit(series["annee"], 2) * 2 * 100

    layers, fields, check = [], {}, {}
    for k, (label, title) in LAYERS.items():
        v = values[k]
        fields[k] = field = quot.Field(meta, v.index)
        accel = k == "accel"
        rng = ACCEL_RANGE if accel else TREND_RANGE
        ticks = [0.04, 0.08, 0.12, 0.16, 0.2] if accel else [0.2, 0.3, 0.4, 0.5, 0.6]
        Image.fromarray(field.rgba(v, rng), mode="RGBA").save(os.path.join(FRAMES, f"hom_{k}.png"))
        r, rmse = loo(meta, v)
        check[k] = {"r": round(r, 2), "rmse": round(rmse, 3), "ecart_type": round(float(v.std()), 3)}
        layers.append({"key": f"hom_{k}", "group": "hom", "label": label, "title": title, "cmap": "warm",
                       "range": list(rng), "ticks": ticks, "dec": 3 if accel else 2, "national": round(field.france(v), 3),
                       "n": len(v), "unit": "°C/décennie²" if accel else "°C/décennie", "unitShort": "°C/déc²" if accel else "°C/déc",
                       "frame": f"hom_{k}.png",
                       "caption": f"séries mensuelles homogénéisées {START}–{END} (≥ {MIN_YEARS} ans), lissage spatial adaptatif"})
        g = field.values(v)
        print(f"{k:10s} {len(v)} séries | France {layers[-1]['national']:+.3f} | carte {g.min():.2f} à {g.max():.2f} | voisines {check[k]}")

    ann = series["annee"]
    anom = ann.sub(ann.loc[:, 1961:1990].mean(axis=1), axis=0)
    yearly = pd.DataFrame({y: fields["annee"].values(anom[y]) for y in anom}).T
    pal = regions(fields["annee"], yearly)
    national = trend_ci(yearly.apply(lambda v: v @ fields["annee"].area, axis=1))
    raw = pd.read_csv(os.path.join(DATA, "evolution_nationale.csv")).set_index("year")["anomalie_interpolee"].loc[START:END]
    raw_slope = trend_ci(raw)[0]
    assert abs(national[0] - raw_slope) < 0.05, (national, raw_slope)   # l'homogénéisation change peu la moyenne France
    print(f"France {START}-{END} : homogénéisé {national} | données actuelles {raw_slope}")
    print(pal.to_string(index=False))

    pal.to_csv(os.path.join(DATA, "palmares_regions_homogeneisees.csv"), index=False)
    out = meta.rename(columns={"LAT": "lat", "LON": "lon"})
    for k in LAYERS:
        out[f"trend_hom_{k}"] = values[k].round(4)
    out.to_csv(os.path.join(DATA, "stations_homogeneisees.csv"), index_label="NUM_POSTE")
    with open(os.path.join(WORK, "homogeneisees.json"), "w", encoding="utf-8") as f:
        json.dump({"layers": layers, "national": national, "national_brut": raw_slope, "voisines": check}, f, ensure_ascii=False, indent=1)
    figure(layers, values, fields, meta)


if __name__ == "__main__":
    main()
