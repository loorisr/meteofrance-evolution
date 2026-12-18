#!/usr/bin/env python3
"""Indicateurs qui exigent les données quotidiennes, comparés entre deux périodes de 30 ans :
- DJU 18 de chauffage, 1er octobre - 20 mai : somme de max(0, 18 - T) ;
- DJ 21 de climatisation, 1er mai - 30 septembre : somme de max(0, T - 21) (base du SDES) ;
- dernière gelée de printemps et première gelée d'automne (TN < 0 °C).

T = (TN+TX)/2. Une saison de chauffe est désignée par l'année de son mois d'octobre.
"""
import importlib
import io
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator
from PIL import Image

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (ACCENT, DATA, FRAMES, INK, MUTED, OCEAN, PAPER, ROOT, TREND_CMAP, WORK,
                    X_MAX, X_MIN, Y_MAX, Y_MIN, fmt_fr, load_dept_xy, merc_x, merc_y)
agg = importlib.import_module("01_aggregate")

CACHE = os.path.join(WORK, "quotidien")
MIN_COVER = 0.8      # part minimale de jours valides dans chaque mois (degrés-jours)
MIN_COVER_GEL = 0.9  # idem sur chaque semestre (gelées)
MIN_YEARS = 24       # années exigées sur 30, dans chacune des deux périodes
MIN_FROST = 0.8      # part minimale d'années avec gel : ailleurs la date n'a pas de sens
NO_LAST, NO_FIRST = 0, 366  # pas de gel au 1er semestre / au 2nd : bornes du calendrier
CUM = np.cumsum([0, 0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30])  # jours avant chaque mois
MONTH_NAMES = ["", "janvier", "février", "mars", "avril", "mai", "juin", "juillet", "août",
               "septembre", "octobre", "novembre", "décembre"]

HEAT = {"key": "dju", "days": {10: 31, 11: 30, 12: 31, 1: 31, 2: 28.25, 3: 31, 4: 30, 5: 20},
        "months": ["Oct.", "Nov.", "Déc.", "Janv.", "Févr.", "Mars", "Avr.", "1–20 mai"],
        "p1": (1965, 1994), "p2": (1995, 2024), "lab1": "1965–1995", "lab2": "1995–2025",
        "range": (-150, -350), "warm_sign": -1, "unit": "DJU 18", "fig": "evolution_dju18.png",
        "title": "Besoins de chauffage : {pct} % de DJU 18 entre {lab1} et {lab2}",
        "sub": "Degrés-jours unifiés base 18 °C, cumulés du 1er octobre au 20 mai",
        "formula": "DJU du jour = max(0 ; 18 − (TN+TX)/2) · Saisons 1965/66–1994/95 et 1995/96–2024/25"}
COOL = {"key": "clim", "days": {5: 31, 6: 30, 7: 31, 8: 31, 9: 30},
        "months": ["Mai", "Juin", "Juillet", "Août", "Sept."],
        "p1": (1966, 1995), "p2": (1996, 2025), "lab1": "1966–1995", "lab2": "1996–2025",
        "range": (0, 150), "warm_sign": 1, "unit": "DJ 21", "fig": "evolution_dju_climatisation.png",
        "title": "Besoins de climatisation : {pct} % de degrés-jours entre {lab1} et {lab2}",
        "sub": "Degrés-jours de climatisation base 21 °C, cumulés du 1er mai au 30 septembre",
        "formula": "DJ du jour = max(0 ; (TN+TX)/2 − 21)"}
FROST = {"p1": (1966, 1995), "p2": (1996, 2025), "lab1": "1966–1995", "lab2": "1996–2025"}


def minus(x, d=0, sign=False):
    return fmt_fr(x, d, sign=sign).replace("-", "−")


def doy_to_text(doy):
    month = int(np.searchsorted(CUM[1:], round(doy), side="left"))
    day = int(round(doy) - CUM[month])
    return f"{'1er' if day == 1 else day} {MONTH_NAMES[month]}"


# --- Agrégation des fichiers quotidiens -----------------------------------------------------
def aggregate(df):
    """(chauffage, climatisation) par poste/année/mois et gelées par poste/année."""
    year, month, day = df["AAAAMMJJ"] // 10000, df["AAAAMMJJ"] // 100 % 100, df["AAAAMMJJ"] % 100
    tn_ok = df["TN"].notna() & df["QTN"].isin(agg.VALID_Q)
    both = tn_ok & df["TX"].notna() & df["QTX"].isin(agg.VALID_Q)
    t = (df["TN"] + df["TX"]) / 2

    def monthly(value, keep, season):
        d = pd.DataFrame({"NUM_POSTE": df["NUM_POSTE"], "an": season, "month": month, "v": value})[both & keep]
        return d.groupby(["NUM_POSTE", "an", "month"], as_index=False).agg(n=("v", "size"), v=("v", "sum"))

    heat = monthly((18 - t).clip(lower=0), month.isin(HEAT["days"]) & ~((month == 5) & (day > 20)), year - (month <= 5))
    cool = monthly((t - 21).clip(lower=0), month.isin(COOL["days"]), year)

    f = pd.DataFrame({"NUM_POSTE": df["NUM_POSTE"], "an": year, "s1": month <= 6, "s2": month >= 7})[tn_ok]
    doy, frost = (CUM[month] + day)[tn_ok], df["TN"][tn_ok] < 0
    f["last"] = doy.where(frost & f["s1"])
    f["first"] = doy.where(frost & f["s2"])
    frosts = f.groupby(["NUM_POSTE", "an"], as_index=False).agg(
        n1=("s1", "sum"), n2=("s2", "sum"), last=("last", "max"), first=("first", "min"))
    return heat, cool, frosts


def process_dept(args):
    dept, urls = args
    out = os.path.join(CACHE, f"dept_{dept}.pkl")
    if not os.path.exists(out):
        df = pd.concat([pd.read_csv(io.BytesIO(agg.fetch(urls[p])), sep=";", compression="gzip",
                                    usecols=["NUM_POSTE", "AAAAMMJJ", "TN", "QTN", "TX", "QTX"],
                                    dtype={"NUM_POSTE": str})
                        for p in ("prev", "latest")], ignore_index=True)
        pd.to_pickle([t[t["an"].between(1965, 2025)] for t in aggregate(df)], out + ".tmp")
        os.replace(out + ".tmp", out)
    return pd.read_pickle(out)


def load():
    os.makedirs(CACHE, exist_ok=True)
    with ProcessPoolExecutor(max_workers=6) as ex:
        parts = list(ex.map(process_dept, sorted(agg.get_urls().items())))
    return [pd.concat(p, ignore_index=True) for p in zip(*parts)]


def degree_days(m, cfg):
    """Table (poste, année) x mois, restreinte aux saisons complètes."""
    nominal = m["month"].map(cfg["days"])
    m = m[m["n"] >= MIN_COVER * nominal].copy()
    m["v"] *= m["month"].map(cfg["days"]) / m["n"]   # jours manquants = moyenne du mois
    return m.pivot(index=["NUM_POSTE", "an"], columns="month", values="v")[list(cfg["days"])].dropna()


def frost_dates(f):
    f = f[(f["n1"] >= MIN_COVER_GEL * 181) & (f["n2"] >= MIN_COVER_GEL * 184)].set_index(["NUM_POSTE", "an"])
    return f[["last", "first"]].fillna({"last": NO_LAST, "first": NO_FIRST})


def two_periods(table, cfg, exclude):
    """Moyennes par poste sur les deux périodes, stations assez complètes et sans rupture."""
    an = table.index.get_level_values("an")
    g1, g2 = (table[(an >= a) & (an <= b)].groupby("NUM_POSTE") for a, b in (cfg["p1"], cfg["p2"]))
    n1, n2 = g1.size(), g2.size()
    ids = n1[n1 >= MIN_YEARS].index.intersection(n2[n2 >= MIN_YEARS].index)
    kept = ids.difference(exclude)
    print(f"  {len(ids)} postes assez complets, {len(ids) - len(kept)} écartés pour rupture nette")
    return g1.mean().loc[kept], g2.mean().loc[kept]


# --- Interpolation (même noyau gaussien que 03_analysis.py) ---------------------------------
class Field:
    def __init__(self, meta, ids, min_support=0.0):
        g = np.load(os.path.join(WORK, "grids.npz"))
        self.alpha, self.land = g["land"].copy(), g["land"] > 0
        lon, lat = meta.loc[ids, "LON"].to_numpy(), meta.loc[ids, "LAT"].to_numpy()
        def km(lo, la):
            return np.radians(lo) * np.cos(np.radians(46.5)) * 6371, np.radians(la) * 6371
        gx, gy = km(g["lon"][self.land], g["lat"][self.land])
        sx, sy = km(lon, lat)
        h = max(50.0, 1.2 * np.sqrt(550000 / len(ids)))
        self.W = np.exp(-((gx[:, None] - sx) ** 2 + (gy[:, None] - sy) ** 2) / h ** 2)
        ok = self.W.max(axis=1) >= min_support   # zones sans station proche : laissées vides
        self.alpha[self.land] *= ok
        area = self.alpha[self.land] * np.cos(np.radians(g["lat"][self.land]))
        self.area = area / area.sum()

    def values(self, v):
        v = np.asarray(v, float)
        ok = np.isfinite(v)
        return self.W @ np.where(ok, v, 0) / (self.W @ ok.astype(float))

    def france(self, v):
        return float(self.area @ self.values(v))

    def rgba(self, v, rng):
        grid = np.zeros(self.alpha.shape)
        grid[self.land] = self.values(v)
        out = (TREND_CMAP(np.clip((grid - rng[0]) / (rng[1] - rng[0]), 0, 1)) * 255).astype(np.uint8)
        out[..., 3] = (self.alpha * 255).astype(np.uint8)
        return out

    def yearly(self, series, base, cfg):
        tab = series.unstack("an").loc[base.index].sub(base, axis=0)
        return pd.Series({int(y): self.france(tab[y]) for y in tab if cfg["p1"][0] <= y <= cfg["p2"][1]})


# --- Figures --------------------------------------------------------------------------------
def new_figure(title, sub, size=(14, 8.2)):
    fig = plt.figure(figsize=size, dpi=170, facecolor=PAPER)
    fig.text(0.04, 0.955, "MÉTÉO-FRANCE  ·  DONNÉES CLIMATOLOGIQUES QUOTIDIENNES",
             fontsize=8.8, color=ACCENT, fontweight="bold")
    fig.text(0.04, 0.91, title, fontsize=19, fontweight="bold", color=INK)
    fig.text(0.04, 0.873, sub, fontsize=9.8, color=MUTED)
    return fig


def draw_map(fig, box, title, rgba, st, col, rng):
    x, y, w, h = box
    ax = fig.add_axes(box)
    ax.set_xlim(X_MIN, X_MAX); ax.set_ylim(Y_MIN, Y_MAX); ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([]); ax.set_facecolor(OCEAN)
    for _, _, rings in load_dept_xy():
        for r in rings:
            ax.fill(r[:, 0], r[:, 1], color="#d5dce2", lw=0, zorder=0)
            ax.plot(r[:, 0], r[:, 1], color="#ffffff", lw=0.45, alpha=0.72, zorder=2)
    ax.imshow(rgba, extent=[X_MIN, X_MAX, Y_MIN, Y_MAX], interpolation="bilinear", zorder=1)
    t = np.clip((st[col] - rng[0]) / (rng[1] - rng[0]), 0, 1)
    ax.scatter(merc_x(st["lon"]), merc_y(st["lat"]), s=8, c=TREND_CMAP(t), edgecolors="white", linewidths=0.35, zorder=3)
    fig.text(x + w / 2, y + h + 0.018, title, fontsize=10.8, fontweight="bold", color=INK, ha="center")
    cax = fig.add_axes([x + w * 0.2, y - 0.045, w * 0.6, 0.018])
    cax.imshow(np.linspace(0, 1, 512)[None, :], aspect="auto", cmap=TREND_CMAP, extent=[*rng, 0, 1])
    cax.set_yticks([]); cax.tick_params(axis="x", length=2.5, labelsize=8.5)
    for s in [*ax.spines.values(), *cax.spines.values()]:
        s.set_visible(False)


def style(a, title, ylabel):
    a.set_facecolor(PAPER); a.set_axisbelow(True)
    a.set_title(title, fontsize=10.8, fontweight="bold", color=INK, loc="left", pad=10)
    a.set_ylabel(ylabel, fontsize=9, color=MUTED)
    a.grid(axis="y", color="#d8dee6", lw=0.6); a.axhline(0, color="#64748b", lw=0.8)
    a.tick_params(length=2.5, labelsize=8.8, color="#94a3b8")
    for sp in a.spines.values():
        sp.set_visible(False)


def draw_years(a, nat, cfg, warm_sign, delta, unit):
    a.bar(nat.index, nat, width=0.78, color=np.where(nat * warm_sign > 0, "#d73027", "#2166ac"))
    for (p0, p1), v in ((cfg["p1"], 0), (cfg["p2"], delta)):
        a.plot([p0 - .4, p1 + .4], [v, v], color=INK, lw=2)
    top = warm_sign > 0   # texte du côté laissé libre par la première période
    a.text(0.01, 0.96 if top else 0.04, f"Traits noirs : moyennes par période\n{cfg['lab2']} : {minus(delta, 0, True)} {unit}",
           transform=a.transAxes, va="top" if top else "bottom", fontsize=8.8, color=INK, fontweight="bold")


SOURCE = "Source : Météo-France, Données climatologiques de base – quotidiennes (RR-T-Vent), meteo.data.gouv.fr · "


def save(fig, note, name):
    fig.text(0.04, 0.03, SOURCE + note + "\nInterpolation par noyau gaussien (≥ 50 km), moyenne France pondérée par la surface, "
             "non par la population · Stations à rupture nette écartées, données non homogénéisées · Licence Ouverte / Etalab.",
             fontsize=7.1, color="#64748b", linespacing=1.45)
    out = os.path.join(ROOT, "figures", name)
    fig.savefig(out, facecolor=PAPER)
    plt.close(fig)
    print("écrit", out)


def figure_degree_days(cfg, st, field, stats, nat, months):
    fig = new_figure(cfg["title"].format(pct=minus(stats["pct"], 0, True), **cfg),
                     f"{cfg['sub']} · moyenne France : de {minus(stats['mean1'])} à {minus(stats['mean2'])} · {stats['n']} postes observés sur les deux périodes")
    draw_map(fig, [0.03, 0.17, 0.47, 0.63], f"Variation par an ({cfg['unit']})",
             field.rgba(st["delta"], cfg["range"]), st, "delta", cfg["range"])
    a = fig.add_axes([0.575, 0.50, 0.395, 0.315])
    style(a, f"Année par année : écart à la moyenne {cfg['lab1']}", cfg["unit"])
    draw_years(a, nat, cfg, cfg["warm_sign"], stats["delta"], cfg["unit"])
    if cfg is HEAT:
        ticks = [1965, 1975, 1985, 1995, 2005, 2015, 2024]
        a.set_xticks(ticks, [f"{t}/{(t + 1) % 100:02d}" for t in ticks])
    b = fig.add_axes([0.575, 0.125, 0.395, 0.265])
    style(b, f"Mois par mois : {cfg['lab2']} moins {cfg['lab1']}", cfg["unit"])
    bars = b.bar(cfg["months"], months, width=0.6, color="#d73027")
    b.bar_label(bars, [minus(v, 0, True) for v in months], padding=3, fontsize=8.8, color=INK)
    b.margins(y=0.16)
    b.yaxis.set_major_locator(MaxNLocator(6, integer=True))
    save(fig, f"{cfg['formula']} · ≥ {MIN_YEARS} saisons complètes sur 30 par poste et par période.", cfg["fig"])


def figure_frost(st, field, stats, nat, ranges):
    fig = new_figure(f"Gelées : {minus(stats['duree']['delta'], 0, True)} jours sans gel entre {FROST['lab1']} et {FROST['lab2']}",
                     f"Dernière gelée de printemps : du {stats['last']['date1']} au {stats['last']['date2']} · Première gelée d'automne : du "
                     f"{stats['first']['date1']} au {stats['first']['date2']} (moyennes France, {stats['n']} postes)")
    for x, col, title in ((0.0, "last", "Dernière gelée : avance (jours)"), (0.30, "first", "Première gelée : recul (jours)")):
        draw_map(fig, [x + 0.02, 0.24, 0.29, 0.50], title, field.rgba(st[f"delta_{col}"], ranges[col]), st, f"delta_{col}", ranges[col])
    a = fig.add_axes([0.665, 0.24, 0.31, 0.50])
    style(a, f"Durée sans gel : écart à {FROST['lab1']}", "Jours")
    draw_years(a, nat, FROST, 1, stats["duree"]["delta"], "jours")
    save(fig, f"Gelée : TN < 0 °C sous abri · Semestres couverts à ≥ 90 %,\n≥ {MIN_YEARS} années sur 30 par période. En gris : gel trop rare "
         "(moins de 8 années sur 10) ou aucune station proche. Première gelée cherchée du 1er juillet au 31 décembre.", "evolution_gelees.png")


# --- Programme ------------------------------------------------------------------------------
def self_check():
    df = pd.DataFrame({"NUM_POSTE": "x", "AAAAMMJJ": [19941231, 19950101, 19950520, 19950521, 19950701, 19951001, 19951102],
                       "TN": [-1., 10., 20., 0., 22., 0., -2.], "TX": [11., 14., 24., 0., 30., 4., 8.], "QTN": 1, "QTX": [1, 1, 1, 1, 1, 2, 1]})
    heat, cool, frosts = aggregate(df)
    assert heat.set_index(["an", "month"])["v"].to_dict() == {(1994, 12): 13, (1994, 1): 6, (1994, 5): 0, (1995, 11): 15}
    assert cool.set_index(["an", "month"])["v"].to_dict() == {(1995, 5): 1, (1995, 7): 5}
    f = frosts.set_index("an")
    assert f.loc[1994, "first"] == 365 and np.isnan(f.loc[1995, "last"]) and f.loc[1995, "first"] == 306
    assert [doy_to_text(d) for d in (1, 31, 32, 306, 365)] == ["1er janvier", "31 janvier", "1er février", "2 novembre", "31 décembre"]


def station_frame(meta, ids):
    return meta.loc[ids, ["NOM_USUEL", "LAT", "LON", "ALTI"]].set_axis(["nom", "lat", "lon", "alti"], axis=1)


def run_degree_days(monthly, cfg, meta, exclude):
    print(cfg["unit"])
    table = degree_days(monthly, cfg)
    m1, m2 = two_periods(table, cfg, exclude)
    st = station_frame(meta, m1.index)
    st["periode_1"], st["periode_2"] = m1.sum(axis=1), m2.sum(axis=1)
    st["delta"] = st["periode_2"] - st["periode_1"]
    field = Field(meta, st.index)
    base = field.france(st["periode_1"])
    stats = {"n": len(st), "delta": field.france(st["delta"]), "mean1": base, "mean2": field.france(st["periode_2"])}
    stats["pct"] = 100 * stats["delta"] / base
    nat = field.yearly(table.sum(axis=1), st["periode_1"], cfg)
    months = [field.france((m2 - m1)[m]) for m in cfg["days"]]
    print("  ", {k: round(v, 1) for k, v in stats.items()}, "| mois", np.round(months, 1),
          "| postes 2-98 %", st["delta"].quantile([.02, .98]).round().tolist())
    Image.fromarray(field.rgba(st["delta"], cfg["range"])).save(os.path.join(FRAMES, f"{cfg['key']}.png"))
    figure_degree_days(cfg, st, field, stats, nat, months)
    return st, stats, nat


def run_frost(frosts, meta, exclude):
    print("Gelées")
    table = frost_dates(frosts)
    table["duree"] = table["first"] - table["last"]
    an = table.index.get_level_values("an")
    seen = (table["last"] > NO_LAST) & (table["first"] < NO_FIRST)
    share = [seen[(an >= a) & (an <= b)].groupby("NUM_POSTE").mean() for a, b in (FROST["p1"], FROST["p2"])]
    rare = share[0].index[(share[0] < MIN_FROST)].union(share[1].index[share[1] < MIN_FROST])
    print(f"  {len(rare)} postes où le gel est trop rare")
    m1, m2 = two_periods(table[~table.index.get_level_values("NUM_POSTE").isin(rare)], FROST, exclude)
    st = station_frame(meta, m1.index)
    field = Field(meta, st.index, min_support=0.3)
    stats, ranges = {"n": len(st)}, {"last": (0, -20), "first": (0, 20)}
    for c in ("last", "first", "duree"):
        st[f"{c}_1"], st[f"{c}_2"] = m1[c], m2[c]
        st[f"delta_{c}"] = m2[c] - m1[c]
        stats[c] = {"mean1": field.france(m1[c]), "mean2": field.france(m2[c]), "delta": field.france(st[f"delta_{c}"])}
        print("  ", c, {k: round(v, 1) for k, v in stats[c].items()}, "| postes 2-98 %", st[f"delta_{c}"].quantile([.02, .98]).round().tolist())
    for c in ("last", "first"):
        stats[c]["date1"], stats[c]["date2"] = doy_to_text(stats[c]["mean1"]), doy_to_text(stats[c]["mean2"])
        Image.fromarray(field.rgba(st[f"delta_{c}"], ranges[c])).save(os.path.join(FRAMES, f"gel_{c}.png"))
    nat = field.yearly(table["duree"], st["duree_1"], FROST)
    figure_frost(st, field, stats, nat, ranges)
    return st, stats, nat, ranges


def main():
    self_check()
    meta = pd.read_csv(os.path.join(WORK, "stations_meta.csv"), dtype={"NUM_POSTE": str}).set_index("NUM_POSTE")
    rup = pd.read_csv(os.path.join(DATA, "stations_ruptures.csv"), dtype={"NUM_POSTE": str}).set_index("NUM_POSTE")
    heat, cool, frosts = load()
    meta_out = {}
    for monthly, cfg, name in ((heat, HEAT, "dju18"), (cool, COOL, "dju_climatisation")):
        st, stats, nat = run_degree_days(monthly, cfg, meta, rup.index[rup["rupture_t"]])
        st.round(1).to_csv(os.path.join(DATA, f"stations_{name}.csv"), index_label="NUM_POSTE")
        nat.round(1).rename("ecart").to_csv(os.path.join(DATA, f"evolution_{name}.csv"), index_label="annee_debut")
        meta_out[cfg["key"]] = {**stats, "range": cfg["range"]}
    st, stats, nat, ranges = run_frost(frosts, meta, rup.index[rup["rupture_tn"]])
    st.round(1).to_csv(os.path.join(DATA, "stations_gelees.csv"), index_label="NUM_POSTE")
    nat.round(1).rename("ecart").to_csv(os.path.join(DATA, "evolution_gelees.csv"), index_label="annee_debut")
    meta_out["gel"] = {**stats, "ranges": ranges}
    json.dump(meta_out, open(os.path.join(WORK, "quotidien_meta.json"), "w"), ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
