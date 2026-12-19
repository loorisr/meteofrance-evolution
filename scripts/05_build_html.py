#!/usr/bin/env python3
"""Construit la carte interactive autonome (HTML + JS/CSS embarqués)."""
import base64
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (ANOM_RANGE, CITIES, DATA, DELTA_RANGE, FRAMES, ROOT, TREND_RANGE,
                    WORK, YEAR_MAX, YEAR_MIN)

TEMPLATE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "template.html")
OUT = os.path.join(ROOT, "index.html")


def img_uri(path, mime):
    return f"data:{mime};base64," + base64.b64encode(open(path, "rb").read()).decode()


def round_coords(obj, nd=3):
    if isinstance(obj, list):
        if obj and isinstance(obj[0], (int, float)):
            return [round(float(v), nd) for v in obj]
        return [round_coords(o, nd) for o in obj]
    return obj


def series(name, stats):
    """Série nationale d'un indicateur de 03b, avec ses moyennes par période."""
    s = pd.read_csv(os.path.join(DATA, f"evolution_{name}.csv"))
    assert len(s) == 60, (name, len(s))   # le graphique suppose 2 x 30 ans
    return {"seasons": s["annee_debut"].tolist(), "national": s["ecart"].tolist(), "n": stats["n"],
            "delta": round(stats["delta"]), "mean1": round(stats["mean1"]), "mean2": round(stats["mean2"]),
            "pct": round(stats.get("pct", 0), 1)}


def add_homogenised(data, ids):
    """Ajoute les couches et le palmarès des séries homogénéisées (12) ; ids : postes de data["stations"]."""
    hom = json.load(open(os.path.join(WORK, "homogeneisees.json")))
    df = pd.read_csv(os.path.join(DATA, "stations_homogeneisees.csv"), dtype={"NUM_POSTE": str}).set_index("NUM_POSTE")
    n = len(data["layers"])
    data["layers"] += [{**l, "img": img_uri(os.path.join(FRAMES, l["frame"]), "image/png")} for l in hom["layers"]]
    rows = dict(zip(ids, data["stations"]))
    for pid, r in df.iterrows():
        if pid not in rows:   # série homogénéisée sans données quotidiennes exploitables
            rows[pid] = [r["nom"], r["lat"], r["lon"], int(r["alti"]), pid[:2], None, None, 0] + [None] * 6 + [0, None, None, None]
            data["stations"].append(rows[pid])
        vals = [None if pd.isna(r[f"trend_{l['key']}"]) else round(float(r[f"trend_{l['key']}"]), 3) for l in hom["layers"]]
        rows[pid][17] = (rows[pid][17] or [None] * n) + vals
    data["stats"]["nStations"] = len(data["stations"])
    pal = pd.read_csv(os.path.join(DATA, "palmares_regions_homogeneisees.csv"))
    data["palmaresHom"] = [{"rang": int(r.rang), "region": r.region, "trend": r.tendance_1959_2022,
                            "lo": r.ic95_bas, "hi": r.ic95_haut} for r in pal.itertuples()]


def main():
    meta = pd.read_csv(os.path.join(DATA, "stations_tendances.csv"), dtype={"NUM_POSTE": str})
    anom = pd.read_csv(os.path.join(WORK, "anomalies_stations.csv"),
                       index_col=0, dtype={0: str})
    anom.index = anom.index.astype(str).str.zfill(8)
    nat = pd.read_csv(os.path.join(DATA, "evolution_nationale.csv"))
    aj = json.load(open(os.path.join(WORK, "analysis_meta.json")))
    qm = json.load(open(os.path.join(WORK, "quotidien_meta.json")))
    dju, clim, gel = (pd.read_csv(os.path.join(DATA, f"stations_{n}.csv"), dtype={"NUM_POSTE": str}).set_index("NUM_POSTE")
                      for n in ("dju18", "dju_climatisation", "gelees"))
    se_meta = json.load(open(os.path.join(WORK, "seasons_extremes.json")))
    se_df = pd.read_csv(os.path.join(DATA, "stations_saisons_extremes.csv"),
                        dtype={"NUM_POSTE": str}).set_index("NUM_POSTE")
    # couches issues de 03b : (clé, données par poste, colonne, définition)
    quot = "1996–2025 moins 1966–1995, ≥ 24 années sur 30 par période, lissage spatial adaptatif"
    extra = [
        ("clim", clim, "delta", {"group": "clim", "label": "Degrés-jours base 21 °C", "range": qm["clim"]["range"],
         "ticks": [0, 30, 60, 90, 120, 150], "national": qm["clim"]["delta"], "n": qm["clim"]["n"], "unit": "DJ/an", "unitShort": "DJ/an", "dec": 0,
         "title": "Variation des degrés-jours de climatisation, 1er mai – 30 septembre"}),
        ("gel_last", gel, "delta_last", {"group": "gelees", "label": "Dernière gelée", "range": qm["gel"]["ranges"]["last"],
         "ticks": [0, -5, -10, -15, -20], "national": qm["gel"]["last"]["delta"], "n": qm["gel"]["n"], "unit": "jours", "unitShort": "j", "dec": 1,
         "title": "Décalage de la dernière gelée de printemps (jours ; négatif = plus tôt)"}),
        ("gel_first", gel, "delta_first", {"group": "gelees", "label": "Première gelée", "range": qm["gel"]["ranges"]["first"],
         "ticks": [0, 5, 10, 15, 20], "national": qm["gel"]["first"]["delta"], "n": qm["gel"]["n"], "unit": "jours", "unitShort": "j", "dec": 1,
         "title": "Décalage de la première gelée d'automne (jours ; positif = plus tard)"}),
    ]
    for key, df, col, d in extra:
        se_df[f"trend_{key}"] = df[col]
        se_meta["layers"].append({**d, "key": key, "cmap": "warm", "frame": f"{key}.png", "caption": quot
                                  + (" ; zones sans couleur : gel trop rare ou aucune station proche" if df is gel else "")})
    layer_keys = [l["key"] for l in se_meta["layers"]]
    pal_reg = pd.read_csv(os.path.join(DATA, "palmares_regions.csv"))
    layer_data = []
    for l in se_meta["layers"]:
        d = dict(l)
        d["img"] = img_uri(os.path.join(FRAMES, l["frame"]), "image/png")
        if l["group"] == "extremes":
            d["unit"] = "nuits/décennie" if l["key"] == "nuits_tropicales" else "jours/décennie"
            d["unitShort"] = "nuits/déc" if l["key"] == "nuits_tropicales" else "j/déc"
        elif "unit" not in d:
            d["unit"] = "°C/décennie"
            d["unitShort"] = "°C/déc"
        layer_data.append(d)
    years = nat["year"].to_numpy()
    anoms = nat["anomalie_interpolee"].to_numpy()
    assert int(years[0]) == 1900 and int(years[-1]) == 2025
    slope1900 = float(aj["national_slope10_1900"])
    total1900 = float(aj["national_trend_total_1900"])
    slope1950 = float(aj["national_slope10_1950"])
    total1950 = float(aj["national_trend_total_1950"])
    warm_i = int(np.argmax(anoms))

    geo = json.load(open(os.path.join(DATA, "geo", "departements.geojson")))
    feats = []
    for f in geo["features"]:
        geom = f["geometry"]
        feats.append({"p": [f["properties"]["code"], f["properties"]["nom"]],
                      "t": geom["type"], "c": round_coords(geom["coordinates"], 3)})
    geo_compact = {"type": "FeatureCollection", "features": feats}

    mask = (meta["slope10"].notna() | meta["NUM_POSTE"].isin(anom.index)
            | meta["delta_normales"].notna() | meta["NUM_POSTE"].isin(dju.index.union(clim.index).union(gel.index)))
    sub = meta[mask].copy()
    stations = []
    n_counts = np.zeros(len(years), dtype=int)
    for row in sub.itertuples(index=False):
        pid = row.NUM_POSTE
        anom_b64 = None
        if pid in anom.index:
            vals = anom.loc[pid].to_numpy()
            q = np.where(np.isnan(vals), -128,
                         np.clip(np.round(vals * 10), -127, 127)).astype(np.int8)
            n_counts += (~np.isnan(vals)).astype(int)
            anom_b64 = base64.b64encode(q.tobytes()).decode()

        def num(v, nd=3):
            return None if pd.isna(v) else round(float(v), nd)

        primary = bool(row.reseau_reference) if not pd.isna(row.reseau_reference) else False
        se_vals = None
        if pid in se_df.index:
            vals = se_df.loc[pid, [f"trend_{k}" for k in layer_keys]].to_numpy(dtype=float)
            se_vals = [None if np.isnan(v) else round(float(v), 3) for v in vals]
        stations.append([
            str(row.nom),
            round(float(row.lat), 5), round(float(row.lon), 5),
            None if pd.isna(row.alti) else int(round(row.alti)),
            str(row.dept),
            None if pd.isna(row.first_year) else int(row.first_year),
            None if pd.isna(row.last_year) else int(row.last_year),
            0 if pd.isna(row.n_years) else int(row.n_years),
            num(row.slope10, 3),
            None if pd.isna(row.t_start) else int(row.t_start),
            None if pd.isna(row.t_end) else int(row.t_end),
            num(row.delta_normales, 2),
            num(row.normale_1961_1990, 2),
            anom_b64,
            1 if primary else 0,
            num(row.accel10_2, 3),
            [round(float(v)) for v in dju.loc[pid, ["periode_1", "periode_2"]]] if pid in dju.index else None,
            se_vals,
        ])

    data = {
        "years": [int(y) for y in years],
        "national": [round(float(v), 3) for v in anoms],
        "stationCounts": [int(v) for v in n_counts],
        "ranges": {"trend": list(TREND_RANGE), "delta": list(DELTA_RANGE), "anom": list(ANOM_RANGE),
                   "accel": list(aj["accel_range"]), "period": list(aj["period_anom_range"]),
                   "dju": qm["dju"]["range"]},
        "periods": aj["periods"],
        "dju": series("dju18", qm["dju"]),
        "clim": series("dju_climatisation", qm["clim"]),
        "gel": {**series("gelees", {**qm["gel"]["duree"], "n": qm["gel"]["n"]}),
                "last": [qm["gel"]["last"]["date1"], qm["gel"]["last"]["date2"]],
                "first": [qm["gel"]["first"]["date1"], qm["gel"]["first"]["date2"]]},
        "hom": json.load(open(os.path.join(WORK, "validation.json")))["interne"],
        "stats": {
            "slope1900": round(slope1900, 3), "total1900": round(total1900, 2),
            "slope1950": round(slope1950, 3), "total1950": round(total1950, 2),
            "trendMapMean": round(float(aj["map_trend_mean_1950"]), 3),
            "deltaNational": round(float(aj["delta_national"]), 2),
            "warmestYear": int(years[warm_i]),
            "warmestAnom": round(float(anoms[warm_i]), 2),
            "nTotal": int(len(meta)),
            "nTrend": int(meta["slope10"].notna().sum()),
            "nBaseline": int(len(anom.index)),
            "nDelta": int((meta["slope10"].notna() & meta["delta_normales"].notna()).sum()),
            "nPrimary": int(aj["n_primary"]), "nExtended": int(aj["n_extended"]),
            "nStations": int(len(stations)),
            "coldestYear": int(years[int(np.argmin(anoms))]),
            "coldestAnom": round(float(anoms.min()), 2),
            "accelNational": round(float(aj["accel_national"]), 3),
        },
        "layers": layer_data,
        "palmares": [{"rang": int(r.rang), "region": r.region, "n": int(r.n_stations),
                       "trend": round(float(r.tendance_1950_2025), 3),
                       "lo": round(float(r.ic95_bas), 3), "hi": round(float(r.ic95_haut), 3),
                       "anom": round(float(r.anomalie_2000_2024), 2)}
                      for r in pal_reg.itertuples()],
        "cities": [{"n": n, "la": la, "lo": lo, "dx": dx, "dy": dy} for n, la, lo, dx, dy in CITIES],
        "geo": geo_compact,
        "stations": stations,
        "frames": {
            "trend": img_uri(os.path.join(FRAMES, "trend.png"), "image/png"),
            "delta": img_uri(os.path.join(FRAMES, "delta.png"), "image/png"),
            "accel": img_uri(os.path.join(FRAMES, "accel.png"), "image/png"),
            "dju": img_uri(os.path.join(FRAMES, "dju.png"), "image/png"),
            "periods": [img_uri(os.path.join(FRAMES, f"period_{i}.jpg"), "image/jpeg")
                        for i in range(len(aj["periods"]))],
            "anom": [img_uri(os.path.join(FRAMES, f"anom_{y}.jpg"), "image/jpeg") for y in years],
        },
    }
    add_homogenised(data, sub["NUM_POSTE"].tolist())
    write_html(data)
    print("stations embarquées:", len(stations), "| frames:", len(years), "| stats:", data["stats"])


def write_html(data):
    data_json = json.dumps(data, ensure_ascii=False, separators=(",", ":"))
    html = open(TEMPLATE, encoding="utf-8").read()
    assert "__DATA_JSON__" in html
    html = html.replace("__DATA_JSON__", data_json)
    with open(OUT, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"écrit {OUT} ({os.path.getsize(OUT)/1e6:.2f} Mo)")


if __name__ == "__main__":
    main()
