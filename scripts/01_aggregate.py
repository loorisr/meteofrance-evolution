#!/usr/bin/env python3
"""Télécharge les données quotidiennes Météo-France (RR-T-Vent) par département
et agrège les températures au pas mensuel par station.

Source : https://meteo.data.gouv.fr/datasets/donnees-climatologiques-de-base-quotidiennes
"""
import io
import json
import os
import pickle
import sys
import time
import urllib.request
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(ROOT, "work")
AGG = os.path.join(WORK, "agg")
META_URL = "https://www.data.gouv.fr/api/1/datasets/6569b51ae64326786e4e8e1a/"
COLS = ["NUM_POSTE", "NOM_USUEL", "LAT", "LON", "ALTI", "AAAAMMJJ",
        "TN", "QTN", "TX", "QTX"]
VALID_Q = {0, 1, 9}  # 0 protégée, 1 validée, 9 filtrée ; 2 = douteuse -> exclue


def get_urls():
    cache = os.path.join(WORK, "dataset.json")
    if not os.path.exists(cache):
        os.makedirs(WORK, exist_ok=True)
        with urllib.request.urlopen(META_URL, timeout=60) as r:
            open(cache, "wb").write(r.read())
    d = json.load(open(cache))
    urls = {}
    for res in d["resources"]:
        url = res["url"]
        fn = url.rsplit("/", 1)[-1]
        if not fn.startswith("Q_") or not fn.endswith("_RR-T-Vent.csv.gz"):
            continue
        parts = fn.split("_")
        dept = parts[1]
        if "previous-1950-2024" in fn:
            urls.setdefault(dept, {})["prev"] = url
        elif "latest-2025-2026" in fn:
            urls.setdefault(dept, {})["latest"] = url
        elif "avant-1949" in fn:
            urls.setdefault(dept, {})["avant"] = url
    # France métropolitaine uniquement (Corse incluse dans le dép. 20)
    keep = [f"{i:02d}" for i in range(1, 96)]
    return {k: v for k, v in urls.items() if k in keep}


def fetch(url, retries=4):
    last = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=180) as r:
                return r.read()
        except Exception as e:  # noqa
            last = e
            time.sleep(2 + 3 * attempt)
    raise RuntimeError(f"échec téléchargement {url}: {last}")


def process_dept(args):
    dept, periods = args
    out = os.path.join(AGG, f"dept_{dept}.pkl")
    if os.path.exists(out):
        return dept, "déjà fait", 0
    frames = []
    for period in ("avant", "prev", "latest"):
        if period not in periods:
            continue
        raw = fetch(periods[period])
        df = pd.read_csv(io.BytesIO(raw), sep=";", usecols=COLS,
                         dtype={"NUM_POSTE": str}, low_memory=False,
                         compression="gzip")
        frames.append(df)
    df = pd.concat(frames, ignore_index=True)
    date = df["AAAAMMJJ"].to_numpy()
    df["year"] = date // 10000
    df["month"] = (date // 100) % 100
    df = df[(df["year"] >= 1750) & (df["year"] <= 2026)]
    df = df[(df["month"] >= 1) & (df["month"] <= 12)]

    tn_ok = df["TN"].notna() & df["QTN"].isin(VALID_Q)
    tx_ok = df["TX"].notna() & df["QTX"].isin(VALID_Q)
    ok = tn_ok & tx_ok
    d = df.loc[ok, ["NUM_POSTE", "NOM_USUEL", "LAT", "LON", "ALTI",
                    "year", "month", "TN", "TX"]].copy()
    d["T"] = (d["TN"] + d["TX"]) / 2.0

    # Agrégats mensuels
    m = d.groupby(["NUM_POSTE", "year", "month"], as_index=False).agg(
        n=("T", "size"), sum_t=("T", "sum"), sum_tn=("TN", "sum"), sum_tx=("TX", "sum"))
    # Indicateurs d'extrêmes (nombre de jours par station et par année)
    d["frost"] = (d["TN"] < 0).astype("int8")
    d["tropical"] = (d["TN"] >= 20).astype("int8")
    d["hot30"] = (d["TX"] >= 30).astype("int8")
    d["hot35"] = (d["TX"] >= 35).astype("int8")
    ext = d.groupby(["NUM_POSTE", "year"], as_index=False).agg(
        n_frost=("frost", "sum"), n_tropical=("tropical", "sum"),
        n_hot30=("hot30", "sum"), n_hot35=("hot35", "sum"))
    # Métadonnées : dernière occurrence (coordonnées les plus récentes)
    d = d.sort_values(["NUM_POSTE", "year", "month"])
    meta = d.groupby("NUM_POSTE", as_index=False).agg(
        NOM_USUEL=("NOM_USUEL", "last"), LAT=("LAT", "last"), LON=("LON", "last"),
        ALTI=("ALTI", "last"), first_year=("year", "min"), last_year=("year", "max"),
        n_days_total=("T", "size"))
    meta["dept_file"] = dept
    with open(out + ".tmp", "wb") as f:
        pickle.dump({"dept": dept, "meta": meta, "monthly": m, "ext_year": ext,
                     "n_raw": len(df), "n_valid_days": int(ok.sum())}, f)
    os.replace(out + ".tmp", out)
    return dept, f"{len(meta)} postes, {int(ok.sum()):,} jours valides", len(df)


def main():
    os.makedirs(AGG, exist_ok=True)
    urls = get_urls()
    tasks = [(d, urls[d]) for d in sorted(urls)]
    print(f"{len(tasks)} départements à traiter")
    t0 = time.time()
    done = 0
    with ProcessPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(process_dept, t): t[0] for t in tasks}
        for fut in as_completed(futs):
            dept = futs[fut]
            try:
                d, msg, n = fut.result()
            except Exception as e:
                print(f"[ERREUR] {dept}: {e}", flush=True)
                continue
            done += 1
            if done % 5 == 0 or done == len(tasks):
                print(f"[{done}/{len(tasks)}] dép. {d}: {msg} ({time.time()-t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
