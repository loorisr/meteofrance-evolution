#!/usr/bin/env python3
"""Cartes statiques (PNG) : affiche carte de tendance + graphique national 1900-2025."""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle
from PIL import Image

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (ACCENT, ANOM_CMAP, ANOM_RANGE, CITIES, FRAMES, INK, MUTED, OCEAN,
                    PAPER, ROOT, DATA, TREND_CMAP, TREND_RANGE, WORK, X_MAX, X_MIN,
                    Y_MAX, Y_MIN, YEAR_MAX, YEAR_MIN, fmt_fr, load_dept_xy, merc_x,
                    merc_y)

FIGDIR = os.path.join(ROOT, "figures")
os.makedirs(FIGDIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "text.color": INK,
    "axes.edgecolor": "#94a3b8",
    "xtick.color": MUTED,
    "ytick.color": MUTED,
})

meta = pd.read_csv(os.path.join(DATA, "stations_tendances.csv"), dtype={"NUM_POSTE": str})
nat = pd.read_csv(os.path.join(DATA, "evolution_nationale.csv"))
n_trend = int(meta["slope10"].notna().sum())
aj = json.load(open(os.path.join(WORK, "analysis_meta.json")))
depts = load_dept_xy()

years = nat["year"].to_numpy()
anoms = nat["anomalie_interpolee"].to_numpy()
fit_all = np.polyfit(years, anoms, 1)
slope1900 = fit_all[0] * 10
line_all = np.polyval(fit_all, years)
mask50 = years >= 1950
fit50 = np.polyfit(years[mask50], anoms[mask50], 1)
slope1950 = fit50[0] * 10
warmest_idx = int(np.argmax(anoms))
warmest_year = int(years[warmest_idx])
warmest_val = float(anoms[warmest_idx])


def draw_map_base(ax):
    ax.add_patch(Rectangle((X_MIN, Y_MIN), X_MAX - X_MIN, Y_MAX - Y_MIN,
                           facecolor=OCEAN, edgecolor="none", zorder=0))
    for _, _, rings in depts:
        for r in rings:
            ax.plot(r[:, 0], r[:, 1], color="#ffffff", lw=0.75, alpha=0.85, zorder=2,
                    solid_joinstyle="round")
    for _, _, rings in depts:
        for r in rings:
            ax.plot(r[:, 0], r[:, 1], color="#2b3a45", lw=0.35, alpha=0.18, zorder=1.9)


def add_cities(ax):
    for name, lat, lon, dx, dy in CITIES:
        x, y = float(merc_x(lon)), float(merc_y(lat))
        ax.plot([x], [y], marker="o", ms=3.4, mfc="#ffffff", mec="#1f2937",
                mew=0.9, zorder=6)
        ax.annotate(name, (x, y), xytext=(dx, dy), textcoords="offset points",
                    fontsize=8.2, color="#1f2937", zorder=7,
                    path_effects=[pe.withStroke(linewidth=2.4, foreground="#ffffff")])


def colorbar_trend(fig, rect):
    cax = fig.add_axes(rect)
    grad = np.linspace(TREND_RANGE[0], TREND_RANGE[1], 512)[None, :]
    cax.imshow(grad, aspect="auto", cmap=TREND_CMAP, extent=[*TREND_RANGE, 0, 1])
    cax.set_yticks([])
    ticks = np.arange(0.15, 0.501, 0.05)
    cax.set_xticks(ticks)
    cax.set_xticklabels([fmt_fr(t, 2) for t in ticks], fontsize=8.2)
    cax.tick_params(axis="x", length=2.5, pad=2, color="#64748b")
    for s in cax.spines.values():
        s.set_visible(False)
    cax.set_title("Tendance (°C par décennie)", fontsize=8.8, color=INK, loc="left", pad=5)


def draw_national_chart(ax, compact=True):
    norm = Normalize(*ANOM_RANGE)
    colors = ANOM_CMAP(norm(anoms))
    ax.bar(years, anoms, width=0.82, color=colors, edgecolor="none", zorder=2)
    ax.axhline(0, color="#64748b", lw=0.8, zorder=3)
    if compact:
        lab_all = f"1900–2025 : +{fmt_fr(slope1900)} °C/déc."
        lab_50 = f"1950–2025 : +{fmt_fr(slope1950)} °C/déc."
    else:
        lab_all = f"Tendance 1900–2025 : +{fmt_fr(slope1900)} °C/décennie"
        lab_50 = f"Tendance 1950–2025 : +{fmt_fr(slope1950)} °C/décennie"
    ax.plot(years, line_all, color="#1e293b", lw=1.25, ls=(0, (4, 2.5)), zorder=4,
            label=lab_all)
    ax.plot(years[mask50], np.polyval(fit50, years[mask50]), color=ACCENT, lw=1.7,
            ls=(0, (3, 2)), zorder=5, label=lab_50)
    if not compact:
        idx = warmest_idx
        ax.annotate(f"{warmest_year}\n{fmt_fr(anoms[idx], 1, sign=True)} °C",
                    xy=(years[idx], anoms[idx]), xytext=(-26, 12),
                    textcoords="offset points", fontsize=9.5,
                    color="#7f1d1d", ha="center", fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color="#7f1d1d", lw=0.8),
                    zorder=6)
        ax.annotate("2025", xy=(2025, anoms[-1]), xytext=(3, 12),
                    textcoords="offset points", fontsize=9,
                    color="#7f1d1d", ha="center", zorder=6)
    ax.set_xlim(1896.5, 2028.5)
    ymin = min(-1.6, float(np.floor(anoms.min() * 2) / 2 - 0.1))
    ax.set_ylim(ymin, 3.05 if compact else 3.7)
    ax.set_xticks([1900, 1920, 1940, 1960, 1980, 2000, 2020])
    ax.set_xticklabels(["1900", "1920", "1940", "1960", "1980", "2000", "2020"],
                       fontsize=7.4 if compact else 9.5)
    yticks = [-1, 0, 1, 2, 3]
    ax.set_yticks(yticks)
    ax.set_yticklabels([fmt_fr(t, 1, sign=(t > 0)) for t in yticks],
                       fontsize=7.4 if compact else 9.5)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    ax.spines["left"].set_color("#cbd5e1")
    ax.spines["bottom"].set_color("#cbd5e1")
    ax.grid(axis="y", color="#d8dee6", lw=0.6, alpha=0.8, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(length=2.5, color="#94a3b8")
    if compact:
        ax.set_ylabel("Écart à la normale\n1961–1990 (°C)", fontsize=7.4, color=MUTED,
                      labelpad=4)
        leg = ax.legend(loc="upper left", fontsize=6.8, frameon=False,
                        handlelength=1.7, borderaxespad=0.1, labelspacing=0.25)
        for t in leg.get_texts():
            t.set_color(INK)
    else:
        ax.set_ylabel("Écart à la moyenne 1961–1990 (°C)", fontsize=10.5, color=MUTED)
        ax.legend(loc="upper left", fontsize=10, frameon=False)


# ===========================================================================
# 1. Affiche principale : carte de tendance 1950-2025 + panneau 1900-2025
# ===========================================================================
def make_poster():
    fig = plt.figure(figsize=(16, 11), dpi=170, facecolor=PAPER)
    ax = fig.add_axes([0.022, 0.095, 0.60, 0.865])
    ax.set_xlim(X_MIN, X_MAX)
    ax.set_ylim(Y_MIN, Y_MAX)
    ax.set_aspect("equal")
    ax.axis("off")
    draw_map_base(ax)
    img = np.asarray(Image.open(os.path.join(FRAMES, "trend.png")).convert("RGBA"))
    ax.imshow(img, extent=[X_MIN, X_MAX, Y_MIN, Y_MAX], origin="upper",
              interpolation="bilinear", zorder=1.5)
    add_cities(ax)
    ax.text(0.012, 0.982, "Tendance des températures moyennes annuelles (1950–2025)",
            transform=ax.transAxes, fontsize=11.5, fontweight="bold", color=INK,
            va="top", ha="left")
    ax.text(0.012, 0.947, f"France métropolitaine · {n_trend} stations de long terme · 1950–2025",
            transform=ax.transAxes, fontsize=8.8, color=MUTED, va="top", ha="left")
    colorbar_trend(fig, [0.075, 0.052, 0.30, 0.0145])

    # --- panneau latéral
    x0 = 0.655
    fig.text(x0, 0.955, "MÉTÉO-FRANCE  ·  DONNÉES CLIMATOLOGIQUES QUOTIDIENNES",
             fontsize=8.6, color=ACCENT, fontweight="bold")
    fig.text(x0, 0.920, "Évolution des\ntempératures en France", fontsize=27,
             fontweight="bold", color=INK, linespacing=1.06, va="top")
    fig.text(x0, 0.827, "1900–2025 · France métropolitaine · carte de tendance 1950–2025",
             fontsize=9.9, color=MUTED, linespacing=1.3, va="top")

    # grand chiffre (depuis 1900)
    fig.text(x0, 0.777, "+1,9 °C", fontsize=40, fontweight="bold", color=ACCENT,
             va="top")
    fig.text(x0 + 0.185, 0.766, "de réchauffement\ndepuis 1900", fontsize=10.6,
             color=INK, linespacing=1.3, va="top")
    fig.text(x0, 0.708,
             "Tendance linéaire de la température moyenne annuelle en France\n"
             "métropolitaine entre 1900 et 2025 : +0,15 °C par décennie, dont\n"
             "+0,31 °C par décennie depuis 1950 (moyenne spatiale interpolée).",
             fontsize=8.9, color="#334155", linespacing=1.40, va="top")

    stats = [
        ("+2,3 °C", "depuis 1950\n(+0,31 °C par décennie)"),
        ("2022", f"année la plus chaude\n({fmt_fr(warmest_val, 1, sign=True)} °C)"),
        ("3 457", "postes analysés\ndepuis 1900"),
        (str(n_trend), "stations pour la carte\nde tendance 1950–2025"),
    ]
    ys = [0.641, 0.568]
    for i, (val, lab) in enumerate(stats):
        col = i % 2
        row = i // 2
        xx = x0 + col * 0.172
        fig.text(xx, ys[row], val, fontsize=16.5, fontweight="bold", color=INK, va="top")
        fig.text(xx, ys[row] - 0.028, lab, fontsize=7.5, color=MUTED, va="top",
                 linespacing=1.33)

    # graphique national 1900-2025
    fig.text(x0, 0.502, "Anomalie annuelle de la température en France (1900–2025)",
             fontsize=9.9, fontweight="bold", color=INK, va="top")
    axc = fig.add_axes([0.665, 0.178, 0.292, 0.275])
    axc.set_facecolor(PAPER)
    draw_national_chart(axc, compact=True)

    # lecture
    fig.text(x0, 0.152,
             "Lecture : toutes les régions se réchauffent depuis 1950 ; la hausse est\n"
             "plus marquée dans le Sud-Ouest, la vallée du Rhône et le Centre-Est\n"
             "(jusqu'à +0,43 °C/décennie localement) et plus modérée en Bretagne\n"
             "(≈ +0,22 °C/décennie à Brest). L'accélération est nette : +0,31 °C par\n"
             "décennie sur 1950–2025, contre +0,15 °C sur 1900–2025.",
             fontsize=8.0, color="#334155", linespacing=1.38, va="top")

    # source
    fig.text(x0, 0.050,
             "Source : Météo-France, Données climatologiques de base – quotidiennes (RR-T-Vent), meteo.data.gouv.fr\n"
             "Température moyenne journalière = (TN+TX)/2 · 3 457 postes (1900–2025) : 920 postes de référence (≥ 20 ans sur\n"
             f"1961–1990) + 2 537 postes calés · Carte 1950–2025 : {n_trend} stations (≥ 50 ans) · Noyau gaussien adaptatif (≥ 50 km)\n"
             "· Données non homogénéisées · Licence Ouverte / Etalab.",
             fontsize=6.5, color="#64748b", linespacing=1.42, va="top")

    out = os.path.join(FIGDIR, "carte_evolution_temperatures_france.png")
    fig.savefig(out, dpi=170, facecolor=PAPER)
    plt.close(fig)
    print("écrit", out)


# ===========================================================================
# 2. Graphique autonome : évolution nationale 1900-2025
# ===========================================================================
def make_national_chart():
    fig = plt.figure(figsize=(12, 6.8), dpi=170, facecolor=PAPER)
    fig.text(0.055, 0.94, "MÉTÉO-FRANCE  ·  DONNÉES CLIMATOLOGIQUES QUOTIDIENNES",
             fontsize=9, color=ACCENT, fontweight="bold")
    fig.text(0.055, 0.895, "Évolution de la température moyenne annuelle en France (1900–2025)",
             fontsize=20, fontweight="bold", color=INK)
    fig.text(0.055, 0.842,
             "Écart à la normale 1961–1990 (°C) · moyenne spatiale interpolée sur la France métropolitaine · 1900–2025",
             fontsize=10.2, color=MUTED)
    ax = fig.add_axes([0.075, 0.16, 0.885, 0.62])
    ax.set_facecolor(PAPER)
    draw_national_chart(ax, compact=False)
    ax.axhline(0, color="#475569", lw=0.8)
    for yb in [-1, 1, 2, 3]:
        ax.axhline(yb, color="#e2e8f0", lw=0.6, zorder=0)
    fig.text(0.075, 0.04,
             "Source : Météo-France, Données climatologiques de base – quotidiennes (RR-T-Vent), meteo.data.gouv.fr · Température moyenne journalière = (TN+TX)/2\n"
             "3 457 postes (1900–2025) : 920 postes de référence (≥ 20 ans sur 1961–1990) + 2 537 postes calés sur le champ de référence · Noyau gaussien adaptatif (≥ 50 km) · Licence Ouverte / Etalab.",
             fontsize=7.3, color="#64748b", linespacing=1.45)
    out = os.path.join(FIGDIR, "evolution_nationale_temperatures.png")
    fig.savefig(out, dpi=170, facecolor=PAPER)
    plt.close(fig)
    print("écrit", out)


if __name__ == "__main__":
    make_poster()
    make_national_chart()
