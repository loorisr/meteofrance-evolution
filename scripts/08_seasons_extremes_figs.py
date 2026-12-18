#!/usr/bin/env python3
"""Figures statiques : tendances saisonnières, jour/nuit, extrêmes climatiques."""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (ACCENT, ANOM_CMAP, ANOM_RANGE, CITIES, DATA, FRAMES, INK, MUTED,
                    OCEAN, PAPER, ROOT, TREND_CMAP, WORK, X_MAX, X_MIN, Y_MAX, Y_MIN,
                    YEAR_MAX, YEAR_MIN, fmt_fr, load_dept_xy, merc_x, merc_y)

FIGDIR = os.path.join(ROOT, "figures")
DEPT_XY = load_dept_xy()
GR = np.load(os.path.join(WORK, "seasons_extremes_grids.npz"))
LAND = np.load(os.path.join(WORK, "grids.npz"))["land"]
SE_META = json.load(open(os.path.join(WORK, "seasons_extremes.json")))
EXT_NAT = pd.read_csv(os.path.join(DATA, "extreme_climatiques_nationaux.csv"))
SAIS_NAT = pd.read_csv(os.path.join(DATA, "climatologie_saisons_nationales.csv"))

plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED})

CMAP_GEL = LinearSegmentedColormap.from_list("gel", [
    (0.0, "#08306b"), (0.35, "#2171b5"), (0.70, "#6baed6"), (1.0, "#f7fbff")])
CMAP_HOT = LinearSegmentedColormap.from_list("hot", [
    (0.0, "#fff5eb"), (0.35, "#fdbb84"), (0.70, "#e34a33"), (1.0, "#7f0000")])


def axes_in(fig, l, b, w, h):
    fw, fh = fig.get_size_inches()
    return fig.add_axes([l / fw, b / fh, w / fw, h / fh])


def draw_france(ax, grid, vmin, vmax, cmap, title_lines, border_lw=0.5, cities=False):
    ax.set_xlim(X_MIN, X_MAX); ax.set_ylim(Y_MIN, Y_MAX)
    ax.set_aspect("equal"); ax.axis("off")
    ax.add_patch(Rectangle((X_MIN, Y_MIN), X_MAX - X_MIN, Y_MAX - Y_MIN,
                           facecolor=OCEAN, edgecolor="none", zorder=0))
    norm = np.clip((np.nan_to_num(grid) - vmin) / (vmax - vmin), 0, 1)
    rgba = (cmap(norm) * 255).astype(np.uint8)
    rgba[..., 3] = (LAND * 255).astype(np.uint8)
    ax.imshow(rgba, extent=[X_MIN, X_MAX, Y_MIN, Y_MAX], origin="upper",
              interpolation="bilinear", zorder=1)
    for _, _, rings in DEPT_XY:
        for r in rings:
            ax.plot(r[:, 0], r[:, 1], color="#ffffff", lw=border_lw, alpha=0.78, zorder=2)
    if cities:
        for name, lat, lon, dx, dy in CITIES:
            x, y = float(merc_x(lon)), float(merc_y(lat))
            ax.plot([x], [y], marker="o", ms=2.2, mfc="#fff", mec="#1f2937", mew=0.6, zorder=4)
    # étiquette dans le coin supérieur gauche
    txt = "\n".join(title_lines)
    ax.text(0.025, 0.975, txt, transform=ax.transAxes, ha="left", va="top",
            fontsize=10.2, color=INK, zorder=8, linespacing=1.35,
            bbox=dict(boxstyle="round,pad=0.38", facecolor=(1, 1, 1, 0.86),
                      edgecolor="#d7d0c4", linewidth=0.7))


def draw_cbar(fig, cax, vmin, vmax, cmap, ticks, title, tick_dec=2):
    grad = np.linspace(vmin, vmax, 512)[None, :]
    cax.imshow(grad, aspect="auto", cmap=cmap, extent=[vmin, vmax, 0, 1])
    cax.set_yticks([])
    cax.set_xticks(ticks)
    cax.set_xticklabels([fmt_fr(t, tick_dec) for t in ticks], fontsize=8.5)
    for s in cax.spines.values():
        s.set_visible(False)
    cax.tick_params(axis="x", length=2.5, pad=2, color="#64748b")
    cax.set_title(title, fontsize=8.8, color=INK, loc="left", pad=3)


def header(fig, title, subtitle):
    fw, fh = fig.get_size_inches()
    fig.text(0.55 / fw, 1 - 0.32 / fh, "MÉTÉO-FRANCE  ·  DONNÉES CLIMATOLOGIQUES QUOTIDIENNES",
             fontsize=8.8, color=ACCENT, fontweight="bold")
    fig.text(0.55 / fw, 1 - 0.62 / fh, title, fontsize=19, fontweight="bold", color=INK)
    fig.text(0.55 / fw, 1 - 1.03 / fh, subtitle, fontsize=9.4, color=MUTED)


def footer(fig, text):
    fw, fh = fig.get_size_inches()
    fig.text(0.55 / fw, 0.22 / fh, text, fontsize=7.0, color="#64748b", linespacing=1.45,
             va="bottom")


def make_seasons_maps():
    fig = plt.figure(figsize=(13.5, 14.9), dpi=170, facecolor=PAPER)
    header(fig,
           "Tendances saisonnières des températures en France (1950–2025)",
           "Tendance linéaire par station (1950–2025), lissage spatial adaptatif · °C par décennie · France métropolitaine")
    layers = {l["key"]: l for l in SE_META["layers"]}
    order = ["hiver", "printemps", "ete", "automne"]
    titles = {"hiver": "Hiver (déc.–fév.)", "printemps": "Printemps (mars–mai)",
              "ete": "Été (juin–août)", "automne": "Automne (sept.–nov.)"}
    w, h = 5.75, 5.75 * (Y_MAX - Y_MIN) / (X_MAX - X_MIN)
    xs = [0.55, 6.95]
    ys = [7.95, 2.06]
    for i, key in enumerate(order):
        L = layers[key]
        ax = axes_in(fig, xs[i % 2], ys[i // 2], w, h)
        grid = GR[f"warm_{key}"]
        draw_france(ax, grid, *L["range"], TREND_CMAP,
                    [titles[key], f"+{fmt_fr(L['national'], 2)} °C/décennie (moyenne spatiale)"])
    # colorbar partagée en bas
    cax = axes_in(fig, 0.55 + 1.9, 1.28, 4.2, 0.17)
    draw_cbar(fig, cax, *L["range"], TREND_CMAP, L["ticks"],
              f"Tendance (°C par décennie) · {L['n']} stations de long terme", tick_dec=2)
    footer(fig,
           "Source : Météo-France, Données climatologiques de base – quotidiennes (RR-T-Vent), meteo.data.gouv.fr · Température moyenne journalière = (TN+TX)/2 ·\n"
           "Saisons complètes : 3 mois présents et ≥ 80 jours valides · ≥ 45 saisons valides sur 1950–2025, stations à rupture nette écartées · Hiver = décembre (année N−1) + janvier-février (année N) ·\n"
           "Interpolation par noyau gaussien adaptatif (≥ 50 km) · Données non homogénéisées · Licence Ouverte / Etalab.")
    out = os.path.join(FIGDIR, "carte_saisons_tendances.png")
    fig.savefig(out, dpi=170, facecolor=PAPER); plt.close(fig)
    print("écrit", out)


def make_daynight_maps():
    fig = plt.figure(figsize=(13.5, 8.35), dpi=170, facecolor=PAPER)
    header(fig,
           "Nuits et jours : tendances des températures minimales et maximales (1950–2025)",
           "Tendance linéaire par station, lissage spatial adaptatif · °C par décennie · France métropolitaine")
    layers = {l["key"]: l for l in SE_META["layers"]}
    w, h = 5.75, 5.75 * (Y_MAX - Y_MIN) / (X_MAX - X_MIN)
    xs = [0.55, 6.95]
    y = 1.40
    titles = {"tnuit": "Nuits — température minimale (TN)", "tjour": "Jours — température maximale (TX)"}
    for i, key in enumerate(["tnuit", "tjour"]):
        L = layers[key]
        ax = axes_in(fig, xs[i], y, w, h)
        draw_france(ax, GR[f"warm_{key}"], *L["range"], TREND_CMAP,
                    [titles[key], f"+{fmt_fr(L['national'], 2)} °C/décennie (moyenne spatiale)"], cities=True)
    cax = axes_in(fig, 0.55 + 1.9, 0.85, 4.2, 0.17)
    draw_cbar(fig, cax, *L["range"], TREND_CMAP, L["ticks"],
              f"Tendance (°C par décennie) · {layers['tnuit']['n']} stations (TN), {layers['tjour']['n']} (TX)", tick_dec=2)
    footer(fig,
           "Source : Météo-France, Données climatologiques de base – quotidiennes (RR-T-Vent), meteo.data.gouv.fr · TN = température minimale quotidienne, TX = température maximale quotidienne ·\n"
           "≥ 45 années complètes sur 1950–2025, stations à rupture nette écartées · Interpolation par noyau gaussien adaptatif (≥ 50 km) · Données non homogénéisées · Licence Ouverte / Etalab.")
    out = os.path.join(FIGDIR, "carte_nuit_jour_tendances.png")
    fig.savefig(out, dpi=170, facecolor=PAPER); plt.close(fig)
    print("écrit", out)


def make_extremes_maps():
    fig = plt.figure(figsize=(13.5, 15.2), dpi=170, facecolor=PAPER)
    header(fig,
           "Évolution des extrêmes climatiques en France (1950–2025)",
           "Tendance linéaire par station, lissage spatial adaptatif · jours (ou nuits) par décennie · France métropolitaine")
    layers = {l["key"]: l for l in SE_META["layers"]}
    order = ["gel", "nuits_tropicales", "jours30", "jours35"]
    titles = {"gel": "Jours de gel (TN < 0 °C)", "nuits_tropicales": "Nuits tropicales (TN ≥ 20 °C)",
              "jours30": "Jours chauds (TX ≥ 30 °C)", "jours35": "Jours très chauds (TX ≥ 35 °C)"}
    w, h = 5.55, 5.55 * (Y_MAX - Y_MIN) / (X_MAX - X_MIN)
    xs = [0.60, 6.95]
    ys = [8.50, 1.90]
    for i, key in enumerate(order):
        em = SE_META["extremes"][key]
        cmap = CMAP_GEL if em["cmap"] == "gel" else CMAP_HOT
        grid = GR[f"ext_{key}"]
        ax = axes_in(fig, xs[i % 2], ys[i // 2], w, h)
        L = layers[key]
        nat = L["national"]
        sign = "" if em["cmap"] == "gel" else "+"
        draw_france(ax, grid, *em["range"], cmap,
                    [titles[key], f"{sign}{fmt_fr(nat, 2).replace('-', '−')} par décennie (moyenne spatiale, {L['n']} stations)"])
        cax = axes_in(fig, xs[i % 2] + 0.65, ys[i // 2] - 0.42, w - 1.3, 0.16)
        grad = np.linspace(em["range"][0], em["range"][1], 512)[None, :]
        cax.imshow(grad, aspect="auto", cmap=cmap, extent=[*em["range"], 0, 1])
        cax.set_yticks([])
        cax.set_xticks(em["ticks"])
        cax.set_xticklabels([fmt_fr(t, 1 if abs(t - round(t)) > 1e-9 else 0) for t in em["ticks"]],
                            fontsize=8.2)
        for s in cax.spines.values():
            s.set_visible(False)
        cax.tick_params(axis="x", length=2.5, pad=2, color="#64748b")
        cax.set_title("Jours par décennie" if key != "nuits_tropicales" else "Nuits par décennie",
                      fontsize=8.2, color=MUTED, loc="left", pad=2)
    footer(fig,
           "Source : Météo-France, Données climatologiques de base – quotidiennes (RR-T-Vent), meteo.data.gouv.fr · Indicateurs calculés sur les jours où TN et TX sont valides ·\n"
           "≥ 45 années complètes sur 1950–2025, stations à rupture nette écartées · Interpolation par noyau gaussien adaptatif (≥ 50 km) · Les « jours très chauds » (TX ≥ 35 °C) sont un indicateur\n"
           "simple de chaleur intense, distinct de la définition officielle des canicules · Données non homogénéisées · Licence Ouverte / Etalab.")
    out = os.path.join(FIGDIR, "carte_extremes_climatiques.png")
    fig.savefig(out, dpi=170, facecolor=PAPER); plt.close(fig)
    print("écrit", out)


def make_extremes_series():
    fig = plt.figure(figsize=(12.5, 8.6), dpi=170, facecolor=PAPER)
    header(fig,
           "Évolution nationale des extrêmes climatiques en France (1950–2025)",
           "Moyenne annuelle des stations de long terme, non pondérée par la surface · jours (ou nuits) par an · tendance linéaire 1950–2025")
    order = ["gel", "nuits_tropicales", "jours30", "jours35"]
    titles = {"gel": "Jours de gel (TN < 0 °C)", "nuits_tropicales": "Nuits tropicales (TN ≥ 20 °C)",
              "jours30": "Jours chauds (TX ≥ 30 °C)", "jours35": "Jours très chauds (TX ≥ 35 °C)"}
    colors = {"gel": "#2166ac", "nuits_tropicales": "#c2410c",
              "jours30": "#d94801", "jours35": "#a50f15"}
    fw, fh = fig.get_size_inches()
    for i, key in enumerate(order):
        sub = EXT_NAT[EXT_NAT["indicateur"] == key]
        col = i % 2
        row = i // 2
        ax = axes_in(fig, 0.75 + col * 6.15, 4.55 - row * 3.45, 5.25, 2.55)
        ax.set_facecolor(PAPER)
        em = SE_META["extremes"][key]
        c = colors[key]
        ax.bar(sub["year"], sub["moyenne_jours"], width=0.85, color=c, alpha=0.32, edgecolor="none")
        # moyenne glissante 10 ans
        roll = sub["moyenne_jours"].rolling(10, center=True, min_periods=7).mean()
        ax.plot(sub["year"], roll, color=c, lw=2.4, solid_capstyle="round")
        fit = np.polyfit(sub["year"], sub["moyenne_jours"], 1)
        ax.plot(sub["year"], np.polyval(fit, sub["year"]), color="#1e293b", lw=1.2, ls=(0, (4, 2.5)))
        ax.axhline(em["mean_611_90"], color="#64748b", lw=0.8, ls=":")
        sign = "" if key == "gel" else "+"
        ax.set_title(f"{titles[key]}   ·   {sign}{fmt_fr(em['national_trend'], 2)} /décennie",
                     fontsize=10.2, fontweight="bold", color=INK, loc="left", pad=6)
        ax.text(0.985, 0.94, f"1961–1990 : {fmt_fr(em['mean_611_90'], 1)}  →  2016–2025 : {fmt_fr(em['mean_2016_25'], 1)}",
                transform=ax.transAxes, ha="right", va="top", fontsize=8.1, color="#334155")
        ax.set_xlim(1948.5, 2027)
        ymax = max(float(sub["moyenne_jours"].max()), em["mean_611_90"])
        ax.set_ylim(0, ymax * 1.16)
        ax.set_xticks([1950, 1960, 1970, 1980, 1990, 2000, 2010, 2020])
        ax.tick_params(labelsize=8.3, length=2.5, color="#94a3b8")
        ax.grid(axis="y", color="#e2e8f0", lw=0.6, alpha=0.9, zorder=0)
        ax.set_axisbelow(True)
        for sp in ["top", "right"]:
            ax.spines[sp].set_visible(False)
        ax.spines["left"].set_color("#cbd5e1"); ax.spines["bottom"].set_color("#cbd5e1")
        ax.set_ylabel("Jours par an" if key != "nuits_tropicales" else "Nuits par an",
                      fontsize=8.3, color=MUTED)
    footer(fig,
           "Source : Météo-France, Données climatologiques de base – quotidiennes (RR-T-Vent), meteo.data.gouv.fr · Barres = moyenne annuelle des stations de long terme sans rupture nette ; ligne épaisse = moyenne glissante 10 ans ;\n"
           "pointillés = moyenne 1961–1990 · Les « jours très chauds » (TX ≥ 35 °C) sont un indicateur simple de chaleur intense, distinct de la définition officielle des canicules ·\n"
           "Données non homogénéisées : les changements de réseau peuvent influencer légèrement les séries · Licence Ouverte / Etalab.")
    out = os.path.join(FIGDIR, "evolution_extremes_climatiques.png")
    fig.savefig(out, dpi=170, facecolor=PAPER); plt.close(fig)
    print("écrit", out)


def make_seasons_series():
    fig = plt.figure(figsize=(12.5, 6.8), dpi=170, facecolor=PAPER)
    header(fig,
           "Évolution saisonnière des températures en France (1900–2025)",
           "Écart à la normale 1961–1990 (°C) · moyenne des postes de référence · moyennes glissantes centrées sur 11 ans")
    ax = axes_in(fig, 0.75, 1.05, 11.1, 4.35)
    ax.set_facecolor(PAPER)
    names = {"hiver": "Hiver", "printemps": "Printemps", "ete": "Été", "automne": "Automne"}
    colors = {"hiver": "#2166ac", "printemps": "#2f9e44", "ete": "#d73027", "automne": "#d97706"}
    for key in ["hiver", "printemps", "ete", "automne"]:
        sub = SAIS_NAT[SAIS_NAT["variable"] == key].sort_values("year")
        sub = sub[sub["year"] >= 1900]
        since50 = sub[sub["year"] >= 1950]
        trend = np.polyfit(since50["year"], since50["anomalie"], 1)[0] * 10
        roll = sub["anomalie"].rolling(11, center=True, min_periods=8).mean()
        ax.plot(sub["year"], roll, color=colors[key], lw=2.1,
                label=f"{names[key]}  ·  +{fmt_fr(trend, 2)} °C/décennie (1950–2025)")
    ax.axhline(0, color="#64748b", lw=0.8)
    ax.set_xlim(1900, 2025)
    ax.set_ylim(-1.4, 2.8)
    ax.set_xticks([1900, 1920, 1940, 1960, 1980, 2000, 2020])
    ax.tick_params(labelsize=9, length=2.5, color="#94a3b8")
    ax.grid(axis="y", color="#e2e8f0", lw=0.6, alpha=0.9)
    ax.set_axisbelow(True)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    ax.spines["left"].set_color("#cbd5e1"); ax.spines["bottom"].set_color("#cbd5e1")
    ax.set_ylabel("Écart à la normale 1961–1990 (°C)", fontsize=9.5, color=MUTED)
    leg = ax.legend(loc="upper left", fontsize=8.6, frameon=False)
    for t in leg.get_texts():
        t.set_color(INK)
    footer(fig,
           "Source : Météo-France, Données climatologiques de base – quotidiennes (RR-T-Vent), meteo.data.gouv.fr · Postes de référence (≥ 20 ans sur 1961–1990) : 911 à 954 selon la saison ·\n"
           "Hiver = décembre (année N−1) + janvier-février (année N) · Saisons complètes : 3 mois présents et ≥ 80 jours valides · Courbes lissées par moyenne glissante centrée sur 11 ans ·\n"
           "Données non homogénéisées · Licence Ouverte / Etalab.")
    out = os.path.join(FIGDIR, "evolution_saisons_nationales.png")
    fig.savefig(out, dpi=170, facecolor=PAPER); plt.close(fig)
    print("écrit", out)


if __name__ == "__main__":
    make_seasons_maps()
    make_daynight_maps()
    make_extremes_maps()
    make_extremes_series()
    make_seasons_series()
