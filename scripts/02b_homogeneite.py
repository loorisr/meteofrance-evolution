#!/usr/bin/env python3
"""Repère les stations à rupture nette (déplacement, changement d'instrument) en 1950-2025.

Chaque station est comparée à la médiane de ses 12 voisines, ce qui retire le climat commun.
Rupture nette = test de Pettitt p < 0,01, saut > 0,5 °C, et une marche qui décrit l'écart mieux
qu'une pente (une pente peut être une vraie différence locale de réchauffement).
Testé séparément sur la moyenne (T), les minimales (TN) et les maximales (TX).
"""
import os

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(ROOT, "work")
MIN_YEARS, N_NEIGH, MIN_JUMP, P_MAX = 45, 12, 0.5, 0.01


def find_break(years, diff):
    """(p de Pettitt, première année après la rupture, saut, rupture nette ?)"""
    n = len(diff)
    u = 2 * np.cumsum(pd.Series(diff).rank().to_numpy()) - np.arange(1, n + 1) * (n + 1)
    k = int(np.abs(u[:-1]).argmax()) + 1
    p = min(1.0, 2 * np.exp(-6 * u[k - 1] ** 2 / (n ** 3 + n ** 2)))
    before, after = diff[:k], diff[k:]
    jump = after.mean() - before.mean()
    sse_step = ((before - before.mean()) ** 2).sum() + ((after - after.mean()) ** 2).sum()
    sse_ramp = ((diff - np.polyval(np.polyfit(years - years.mean(), diff, 1), years - years.mean())) ** 2).sum()
    return p, int(years[k]), jump, bool(p < P_MAX and abs(jump) > MIN_JUMP and sse_step < sse_ramp)


def self_check():
    y = np.arange(1950, 2026)
    noise = np.random.default_rng(0).normal(0, 0.2, len(y))
    p, year, jump, flag = find_break(y, noise + 1.0 * (y >= 1984))
    assert flag and abs(year - 1984) <= 1 and abs(jump - 1) < 0.15
    assert not find_break(y, noise)[3]
    assert not find_break(y, noise + 0.02 * (y - 1950))[3]   # dérive régulière : conservée


def main():
    self_check()
    meta = pd.read_csv(os.path.join(WORK, "stations_meta.csv"), dtype={"NUM_POSTE": str}).set_index("NUM_POSTE")
    yr = pd.read_pickle(os.path.join(WORK, "station_year.pkl"))
    yr = yr[yr["complete"] & yr["year"].between(1950, 2025)]
    n = yr.groupby("NUM_POSTE").size()
    ids = n.index[n >= MIN_YEARS]
    m = meta.loc[ids]
    xy = np.c_[np.radians(m["LON"]) * np.cos(np.radians(46.5)), np.radians(m["LAT"])] * 6371
    neigh = cKDTree(xy).query(xy, k=N_NEIGH + 1)[1][:, 1:]

    out = m[["NOM_USUEL", "LAT", "LON", "ALTI"]].copy()
    for var, col in (("t", "mean_t"), ("tn", "mean_tn"), ("tx", "mean_tx")):
        tab = yr.pivot(index="NUM_POSTE", columns="year", values=col).reindex(ids)
        years = tab.columns.to_numpy()
        a = tab.sub(tab.mean(axis=1), axis=0).to_numpy()
        rows = []
        for i in range(len(ids)):
            near = a[neigh[i]]
            ok = np.isfinite(a[i]) & (np.isfinite(near).sum(axis=0) >= 3)
            rows.append(find_break(years[ok], a[i, ok] - np.nanmedian(near[:, ok], axis=0)))
        out[[f"p_{var}", f"annee_{var}", f"saut_{var}", f"rupture_{var}"]] = pd.DataFrame(rows, index=ids)
        print(f"{var.upper():2s} : {int(out[f'rupture_{var}'].sum())} ruptures nettes sur {len(ids)} postes")
    out.round(4).to_csv(os.path.join(ROOT, "data", "stations_ruptures.csv"), index_label="NUM_POSTE")


if __name__ == "__main__":
    main()
