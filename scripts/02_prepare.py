#!/usr/bin/env python3
"""Consolide les agrégats par département et construit les tables station-année."""
import glob
import os
import pickle

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(ROOT, "work")
AGG = os.path.join(WORK, "agg")

metas, mons, exts = [], [], []
for f in sorted(glob.glob(os.path.join(AGG, "dept_*.pkl"))):
    d = pickle.load(open(f, "rb"))
    metas.append(d["meta"])
    mons.append(d["monthly"])
    exts.append(d["ext_year"])

meta = pd.concat(metas, ignore_index=True)
monthly = pd.concat(mons, ignore_index=True)
ext_year = pd.concat(exts, ignore_index=True)

# Déduplication des postes présents dans plusieurs fichiers départementaux
dup = meta["NUM_POSTE"].duplicated().sum()
print("lignes méta:", len(meta), "| doublons NUM_POSTE:", dup)
meta = meta.sort_values(["NUM_POSTE", "last_year", "n_days_total"])
meta = meta.drop_duplicates("NUM_POSTE", keep="last").reset_index(drop=True)

# France métropolitaine uniquement (Corse incluse)
mask_metro = meta["LAT"].between(41.0, 51.6) & meta["LON"].between(-5.6, 10.0) & meta["ALTI"].notna()
print("postes hors métropole / coordonnées invalides:", int((~mask_metro).sum()))
print(meta.loc[~mask_metro, ["NUM_POSTE", "NOM_USUEL", "LAT", "LON", "dept_file"]].head(20))
meta = meta[mask_metro].reset_index(drop=True)

monthly = monthly[monthly["NUM_POSTE"].isin(meta["NUM_POSTE"])].copy()
monthly = monthly.merge(meta[["NUM_POSTE"]], on="NUM_POSTE", how="inner")
ext_year = ext_year[ext_year["NUM_POSTE"].isin(meta["NUM_POSTE"])].copy()

# Table station-année : moyenne pondérée par le nombre de jours de chaque mois
yr = monthly.groupby(["NUM_POSTE", "year"], as_index=False).agg(
    n_days=("n", "sum"), sum_t=("sum_t", "sum"),
    sum_tn=("sum_tn", "sum"), sum_tx=("sum_tx", "sum"),
    n_days_month=("n", "size"))
yr["mean_t"] = yr["sum_t"] / yr["n_days"]
yr["mean_tn"] = yr["sum_tn"] / yr["n_days"]
yr["mean_tx"] = yr["sum_tx"] / yr["n_days"]
yr["complete"] = (yr["n_days"] >= 330) & (yr["n_days_month"] == 12)

print("\nPostes métropole:", len(meta))
print("Années:", yr["year"].min(), "-", yr["year"].max())
print("\nNb de postes avec année complète (>=330 j et 12 mois), par année:")
c = yr[yr["complete"]].groupby("year")["NUM_POSTE"].nunique()
print(c.to_string())

ann = yr[yr["complete"]].copy()
stats = ann.groupby("NUM_POSTE")["year"].agg(n_years="count", first="min", last="max")
print("\nRépartition du nombre d'années complètes par poste:")
print(stats["n_years"].describe())
for k in [10, 20, 30, 40, 50, 60, 70]:
    print(f"  >= {k} ans: {(stats['n_years'] >= k).sum()} postes")
long = stats[(stats["first"] <= 1960) & (stats["last"] >= 2020) & (stats["n_years"] >= 55)]
print("\nPostes long terme (début<=1960, fin>=2020, >=55 ans):", len(long))
long2 = stats[(stats["n_years"] >= 50)]
print("Postes >=50 ans:", len(long2))

meta.to_csv(os.path.join(WORK, "stations_meta.csv"), index=False)
monthly.to_pickle(os.path.join(WORK, "monthly.pkl"))
yr.to_pickle(os.path.join(WORK, "station_year.pkl"))
ext_year.to_pickle(os.path.join(WORK, "extremes_year.pkl"))
print("\nSauvegardé: work/stations_meta.csv, work/monthly.pkl, work/station_year.pkl, work/extremes_year.pkl")
