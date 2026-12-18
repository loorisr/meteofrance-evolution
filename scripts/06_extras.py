#!/usr/bin/env python3
"""Figures complémentaires : évolution + accélération (moyenne glissante 20 ans,
tendance glissante 20 ans) et carte des périodes de 25 ans."""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (ACCENT, ANOM_CMAP, ANOM_RANGE, INK, MUTED, OCEAN, PAPER, ROOT,
                    DATA, TREND_CMAP, WORK, X_MAX, X_MIN, Y_MAX, Y_MIN, fmt_fr,
                    load_dept_xy)

FIGDIR = os.path.join(ROOT, "figures")
PERIOD_RANGE = (-2.0, 2.0)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "text.color": INK,
    "xtick.color": MUTED, "ytick.color": MUTED,
})

nat = pd.read_csv(os.path.join(DATA, "evolution_nationale.csv"))
aj = json.load(open(os.path.join(WORK, "analysis_meta.json")))
years = nat["year"].to_numpy()
anoms = nat["anomalie_interpolee"].to_numpy()
n = len(years)

# Moyenne glissante 20 ans centrée : fenêtre [y-9, y+10], tracée en y+0.5
ma20 = [(years[i] + 0.5, anoms[i - 9:i + 11].mean()) for i in range(9, n - 10)]
ma_x = np.array([p[0] for p in ma20])
ma_v = np.array([p[1] for p in ma20])

# Tendance linéaire glissante sur 20 ans (fenêtre se terminant à l'année y)
roll20 = []
for i in range(19, n):
    slope = np.polyfit(years[i - 19:i + 1].astype(float), anoms[i - 19:i + 1], 1)[0] * 10
    roll20.append((years[i], slope))
roll_x = np.array([p[0] for p in roll20])
roll_v = np.array([p[1] for p in roll20])

periods = aj["periods"]
warmest_idx = int(np.argmax(anoms))


def make_acceleration_figure():
    fig = plt.figure(figsize=(12.5, 8.8), dpi=170, facecolor=PAPER)
    fig.text(0.06, 0.955, "MÉTÉO-FRANCE  ·  DONNÉES CLIMATOLOGIQUES QUOTIDIENNES",
             fontsize=8.8, color=ACCENT, fontweight="bold")
    fig.text(0.06, 0.913,
             "Réchauffement et accélération des températures en France (1900–2025)",
             fontsize=19.5, fontweight="bold", color=INK)
    fig.text(0.06, 0.868,
             "Anomalies annuelles, moyenne glissante sur 20 ans et moyennes par périodes de 25 ans · France métropolitaine · écart à la normale 1961–1990",
             fontsize=9.8, color=MUTED)

    # ---- panneau 1 : anomalies + moyenne glissante 20 ans + périodes de 25 ans
    ax = fig.add_axes([0.07, 0.475, 0.89, 0.345])
    ax.set_facecolor(PAPER)
    norm = Normalize(*ANOM_RANGE)
    ax.bar(years, anoms, width=0.82, color=ANOM_CMAP(norm(anoms)), edgecolor="none", zorder=2)
    ax.axhline(0, color="#64748b", lw=0.8, zorder=3)
    # périodes de 25 ans (moyennes spatiales)
    p_color = "#d97706"
    for p in periods:
        ax.plot([p["start"] - 0.45, p["end"] + 0.45], [p["national"], p["national"]],
                color=p_color, lw=3.2, solid_capstyle="round", zorder=5)
        ax.text((p["start"] + p["end"]) / 2, p["national"] + (0.17 if p["national"] < 0.8 else -0.34),
                fmt_fr(p["national"], 1, sign=True) + " °C", ha="center", va="bottom",
                fontsize=7.8, color="#92400e", fontweight="bold", zorder=6,
                path_effects=[matplotlib.patheffects.withStroke(linewidth=2.2, foreground=PAPER)])
    ax.plot(ma_x, ma_v, color="#0f172a", lw=2.3, zorder=6, solid_capstyle="round",
            label="Moyenne glissante 20 ans (centrée)")
    ax.plot([], [], color=p_color, lw=3.0, label="Moyenne par période de 25 ans")
    # annotation 2022
    ax.annotate(f"2022\n{fmt_fr(anoms[warmest_idx], 1, sign=True)} °C",
                xy=(years[warmest_idx], anoms[warmest_idx]), xytext=(-28, 2),
                textcoords="offset points", fontsize=8.8, color="#7f1d1d",
                ha="center", fontweight="bold",
                arrowprops=dict(arrowstyle="-", color="#7f1d1d", lw=0.8), zorder=7)
    ax.set_xlim(1896.5, 2028.5)
    ax.set_ylim(-1.7, 3.55)
    ax.set_xticks([1900, 1920, 1940, 1960, 1980, 2000, 2020])
    ax.set_xticklabels(["1900", "1920", "1940", "1960", "1980", "2000", "2020"], fontsize=9)
    ax.set_yticks([-1, 0, 1, 2, 3])
    ax.set_yticklabels([fmt_fr(t, 0, sign=(t > 0)) for t in [-1, 0, 1, 2, 3]], fontsize=9)
    ax.set_ylabel("Écart à la normale 1961–1990 (°C)", fontsize=9.5, color=MUTED)
    ax.grid(axis="y", color="#d8dee6", lw=0.6, alpha=0.8, zorder=0)
    ax.set_axisbelow(True)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    ax.spines["left"].set_color("#cbd5e1"); ax.spines["bottom"].set_color("#cbd5e1")
    ax.tick_params(length=2.5, color="#94a3b8")
    leg = ax.legend(loc="upper left", fontsize=8.6, frameon=False, handlelength=2.0)
    for t in leg.get_texts():
        t.set_color(INK)

    # ---- panneau 2 : tendance glissante sur 20 ans
    ax2 = fig.add_axes([0.07, 0.15, 0.89, 0.20])
    ax2.set_facecolor(PAPER)
    ax2.fill_between(roll_x, roll_v, 0, where=(roll_v >= 0), color=ACCENT, alpha=0.11, interpolate=True)
    ax2.fill_between(roll_x, roll_v, 0, where=(roll_v < 0), color="#2166ac", alpha=0.11, interpolate=True)
    ax2.axhline(0, color="#64748b", lw=0.8)
    ax2.plot(roll_x, roll_v, color=ACCENT, lw=2.2, solid_joinstyle="round", solid_capstyle="round")
    ax2.plot([roll_x[-1]], [roll_v[-1]], marker="o", ms=4.5, mfc=ACCENT, mec="white", mew=1.2, zorder=5)
    ax2.annotate(f"2025 : {fmt_fr(roll_v[-1], 2, sign=True)} °C/décennie",
                 xy=(roll_x[-1], roll_v[-1]), xytext=(-12, 6), textcoords="offset points",
                 ha="right", va="bottom", fontsize=8.2, color=ACCENT, fontweight="bold")
    i_min = int(np.argmin(roll_v))
    ax2.annotate(f"{int(roll_x[i_min])} : {fmt_fr(roll_v[i_min], 2, sign=True)}",
                 xy=(roll_x[i_min], roll_v[i_min]), xytext=(0, -15), textcoords="offset points",
                 ha="center", va="top", fontsize=7.6, color="#2166ac")
    ax2.set_xlim(1896.5, 2028.5)
    ax2.set_ylim(-0.55, 0.95)
    ax2.set_xticks([1900, 1920, 1940, 1960, 1980, 2000, 2020])
    ax2.set_xticklabels(["1900", "1920", "1940", "1960", "1980", "2000", "2020"], fontsize=9)
    ax2.set_yticks([-0.4, 0, 0.4, 0.8])
    ax2.set_yticklabels([fmt_fr(t, 1, sign=(t > 0)) for t in [-0.4, 0, 0.4, 0.8]], fontsize=9)
    ax2.set_ylabel("Pente sur 20 ans\n(°C par décennie)", fontsize=9.2, color=MUTED)
    ax2.grid(axis="y", color="#d8dee6", lw=0.6, alpha=0.8, zorder=0)
    ax2.set_axisbelow(True)
    for sp in ["top", "right"]:
        ax2.spines[sp].set_visible(False)
    ax2.spines["left"].set_color("#cbd5e1"); ax2.spines["bottom"].set_color("#cbd5e1")
    ax2.tick_params(length=2.5, color="#94a3b8")
    fig.text(0.07, 0.392, "Tendance glissante sur 20 ans : la pente du réchauffement s'accentue",
             fontsize=10.3, fontweight="bold", color=INK)
    fig.text(0.07, 0.369, "Moyenne mobile de la pente linéaire des 20 années précédentes ; une lecture lissée de la dérivée seconde.",
             fontsize=8.2, color=MUTED)

    fig.text(0.06, 0.065,
             "Source : Météo-France, Données climatologiques de base – quotidiennes (RR-T-Vent), meteo.data.gouv.fr · Température moyenne journalière = (TN+TX)/2 · 3 457 postes (1900–2025) :\n"
             "920 postes de référence + 2 537 postes calés · Interpolation par noyau gaussien adaptatif (≥ 50 km), moyenne France pondérée par la surface · Périodes de 25 ans : ≥ 8 années complètes par poste.\n"
             "Moyenne glissante 20 ans centrée (1909–2015) · Tendance glissante : pente des 20 dernières années, une lecture lissée de la dérivée seconde · Licence Ouverte / Etalab.",
             fontsize=7.1, color="#64748b", linespacing=1.45)
    out = os.path.join(FIGDIR, "evolution_acceleration_temperatures.png")
    fig.savefig(out, dpi=170, facecolor=PAPER)
    plt.close(fig)
    print("écrit", out)


def make_periods_figure():
    grids = np.load(os.path.join(WORK, "grids.npz"))
    land = grids["land"]
    period_grids = grids["period"]
    depts = load_dept_xy()
    fig = plt.figure(figsize=(16, 5.8), dpi=170, facecolor=PAPER)
    fig.text(0.035, 0.945, "MÉTÉO-FRANCE  ·  DONNÉES CLIMATOLOGIQUES QUOTIDIENNES",
             fontsize=8.8, color=ACCENT, fontweight="bold")
    fig.text(0.035, 0.90, "Réchauffement moyen en France par périodes de 25 ans (1900–2024)",
             fontsize=19, fontweight="bold", color=INK)
    fig.text(0.035, 0.842,
             "Anomalie moyenne des températures annuelles par rapport à la normale 1961–1990 (°C) · France métropolitaine",
             fontsize=9.6, color=MUTED)

    norm = Normalize(*PERIOD_RANGE)
    width, height, gap, left, bottom = 0.178, 0.485, 0.009, 0.033, 0.245
    cmap = TREND_CMAP  # non utilisé ici
    for i, p in enumerate(periods):
        ax = fig.add_axes([left + i * (width + gap), bottom, width, height])
        ax.set_xlim(X_MIN, X_MAX); ax.set_ylim(Y_MIN, Y_MAX)
        ax.set_aspect("equal"); ax.axis("off")
        ax.add_patch(Rectangle((X_MIN, Y_MIN), X_MAX - X_MIN, Y_MAX - Y_MIN,
                               facecolor=OCEAN, edgecolor="none", zorder=0))
        g = period_grids[i]
        rgba = (ANOM_CMAP(np.clip((np.nan_to_num(g) - norm.vmin) / (norm.vmax - norm.vmin), 0, 1)) * 255).astype(np.uint8)
        rgba[..., 3] = (land * 255).astype(np.uint8)
        ax.imshow(rgba, extent=[X_MIN, X_MAX, Y_MIN, Y_MAX], origin="upper",
                  interpolation="bilinear", zorder=1)
        for _, _, rings in depts:
            for r in rings:
                ax.plot(r[:, 0], r[:, 1], color="#ffffff", lw=0.45, alpha=0.72, zorder=2)
        val = p["national"]
        col = "#b3261e" if val >= 0 else "#2166ac"
        ax.text(0.5, 1.105, p["label"], transform=ax.transAxes, ha="center", va="bottom",
                fontsize=12, fontweight="bold", color=INK)
        ax.text(0.5, 1.015, f"{fmt_fr(val, 1, sign=True)} °C", transform=ax.transAxes,
                ha="center", va="bottom", fontsize=13, fontweight="bold", color=col)
        ax.text(0.5, -0.045, f"{p['n_stations']} postes", transform=ax.transAxes,
                ha="center", va="top", fontsize=8, color=MUTED)

    cax = fig.add_axes([0.315, 0.110, 0.37, 0.021])
    grad = np.linspace(PERIOD_RANGE[0], PERIOD_RANGE[1], 512)[None, :]
    cax.imshow(grad, aspect="auto", cmap=ANOM_CMAP, extent=[*PERIOD_RANGE, 0, 1])
    cax.set_yticks([])
    ticks = [-2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2]
    cax.set_xticks(ticks)
    labels = []
    for t in ticks:
        if t == int(t):
            labels.append(("+" if t > 0 else ("−" if t < 0 else "")) + str(abs(int(t))))
        else:
            labels.append(fmt_fr(t, 1, sign=True).replace(".", ","))
    cax.set_xticklabels(labels, fontsize=8.5)
    for s in cax.spines.values():
        s.set_visible(False)
    cax.tick_params(axis="x", length=2.5, pad=2, color="#64748b")
    fig.text(0.5, 0.168, "Anomalie moyenne par rapport à la normale 1961–1990 (°C)",
             fontsize=8.6, color=INK, ha="center")
    fig.text(0.035, 0.026,
             "Source : Météo-France, Données climatologiques de base – quotidiennes (RR-T-Vent), meteo.data.gouv.fr · Température moyenne journalière = (TN+TX)/2 · 3 457 postes (1900–2025) :\n"
             "920 postes de référence + 2 537 postes calés · ≥ 8 années complètes par poste et par période · Interpolation par noyau gaussien adaptatif (≥ 50 km) · Licence Ouverte / Etalab.",
             fontsize=7.0, color="#64748b", linespacing=1.45)
    out = os.path.join(FIGDIR, "carte_periodes_25ans.png")
    fig.savefig(out, dpi=170, facecolor=PAPER)
    plt.close(fig)
    print("écrit", out)


if __name__ == "__main__":
    import matplotlib.patheffects
    make_acceleration_figure()
    make_periods_figure()
