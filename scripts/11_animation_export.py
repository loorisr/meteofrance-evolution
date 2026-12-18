#!/usr/bin/env python3
"""Export de l'animation 1900–2025 en GIF et MP4 (sans navigateur)."""
import json
import os
import shutil
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image, ImageDraw, ImageFont

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ANOM_CMAP, ANOM_RANGE, DATA, FRAMES, PAPER, ROOT, WORK, fmt_fr, load_dept_xy, merc_x, merc_y

FIGDIR = os.path.join(ROOT, "figures")
TMP = os.path.join(WORK, "anim_frames")
os.makedirs(TMP, exist_ok=True)

nat = pd.read_csv(os.path.join(DATA, "evolution_nationale.csv"))
years = nat["year"].to_numpy()
anoms = nat["anomalie_interpolee"].to_numpy()
depts = load_dept_xy()

# Projection Web Mercator (mêmes bornes que les images interpolées)
LON_MIN, LON_MAX, LAT_MIN, LAT_MAX = -5.6, 10.0, 41.0, 51.6
XR = float(merc_x(LON_MAX) - merc_x(LON_MIN))
YMAX = float(merc_y(LAT_MAX)); YMIN = float(merc_y(LAT_MIN))
YR = YMAX - YMIN


def proj_px(lon, lat, left, top, w, h):
    x = (float(merc_x(lon)) - float(merc_x(LON_MIN))) / XR * w + left
    y = (YMAX - float(merc_y(lat))) / YR * h + top
    return x, y


# Polices
font_dir = os.path.join(matplotlib.get_data_path(), "fonts", "ttf")
F_BOLD = lambda s: ImageFont.truetype(os.path.join(font_dir, "DejaVuSans-Bold.ttf"), s)
F_REG = lambda s: ImageFont.truetype(os.path.join(font_dir, "DejaVuSans.ttf"), s)

W, H = 760, 1000
LEFT, TOP, MAP_W = 30, 128, 700
MAP_H = int(round(MAP_W * YR / XR))

# bordures pré-projetées dans le repère de la carte
border_segments = []
for _, _, rings in depts:
    for r in rings:
        pts = [proj_px(lon, lat, 0, 0, MAP_W, MAP_H) for lon, lat in
               zip(np.degrees(r[:, 0]), np.degrees(2 * np.arctan(np.exp(r[:, 1])) - np.pi / 2))]
        border_segments.append(pts)


def draw_centered(draw, xy, text, font, fill):
    x, y = xy
    box = draw.textbbox((0, 0), text, font=font)
    tw, th = box[2] - box[0], box[3] - box[1]
    draw.text((x - tw / 2, y - th / 2 - box[1]), text, font=font, fill=fill)


def base_layer():
    img = Image.new("RGB", (W, H), PAPER)
    d = ImageDraw.Draw(img)
    d.text((30, 20), "MÉTÉO-FRANCE  ·  DONNÉES CLIMATOLOGIQUES QUOTIDIENNES", font=F_BOLD(11),
           fill=(162, 59, 34))
    d.text((30, 42), "Évolution des températures en France (1900–2025)", font=F_BOLD(25),
           fill=(30, 41, 59))
    d.text((30, 84), "Anomalie annuelle par rapport à la normale 1961–1990 · France métropolitaine · température (TN+TX)/2",
           font=F_REG(11), fill=(82, 96, 113))
    # légende dégradé
    grad = np.linspace(ANOM_RANGE[0], ANOM_RANGE[1], 512)[None, :]
    rgb = (ANOM_CMAP((grad - ANOM_RANGE[0]) / (ANOM_RANGE[1] - ANOM_RANGE[0]))[..., :3] * 255).astype(np.uint8)
    bar = Image.fromarray(rgb, mode="RGB").resize((MAP_W, 14), Image.LANCZOS)
    img.paste(bar, (LEFT, 852))
    d.rectangle([LEFT, 852, LEFT + MAP_W - 1, 852 + 14], outline=(180, 175, 165), width=1)
    d.text((LEFT, 830), "Anomalie par rapport à la normale 1961–1990 (°C)", font=F_BOLD(11),
           fill=(30, 41, 59))
    for t in [-3, -2, -1, 0, 1, 2, 3]:
        x = LEFT + (t - ANOM_RANGE[0]) / (ANOM_RANGE[1] - ANOM_RANGE[0]) * MAP_W
        draw_centered(d, (x, 877), ("+" if t > 0 else ("−" if t < 0 else "")) + str(abs(t)),
                      F_REG(10), (82, 96, 113))
    d.text((30, 945),
           "Source : Météo-France, Données climatologiques de base – quotidiennes (RR-T-Vent), meteo.data.gouv.fr",
           font=F_REG(9), fill=(100, 116, 139))
    d.text((30, 962),
           "3 457 postes (1900–2025) : 920 postes de référence + 2 537 postes calés · interpolation par noyau gaussien adaptatif · Licence Ouverte / Etalab",
           font=F_REG(8), fill=(100, 116, 139))
    return img


base_img = base_layer()
# bordures des départements en surimpression (avec transparence)
border_overlay = Image.new("RGBA", (MAP_W, MAP_H), (0, 0, 0, 0))
bd = ImageDraw.Draw(border_overlay)
for pts in border_segments:
    bd.line(pts, fill=(255, 255, 255, 190), width=1, joint="curve")
base_img.paste(Image.new("RGB", (MAP_W, MAP_H), (232, 238, 242)), (LEFT, TOP))

for k, y in enumerate(years):
    img = base_img.copy()
    frame = Image.open(os.path.join(FRAMES, f"anom_{y}.jpg")).convert("RGB").resize((MAP_W, MAP_H), Image.LANCZOS)
    img.paste(frame, (LEFT, TOP))
    img.paste(border_overlay, (LEFT, TOP), border_overlay)
    d = ImageDraw.Draw(img)
    # badge année + anomalie
    val = float(anoms[k])
    col = (179, 38, 30) if val >= 0 else (33, 102, 172)
    bx0, by0, bx1, by1 = LEFT + MAP_W - 208, TOP + 14, LEFT + MAP_W - 14, TOP + 78
    d.rounded_rectangle([bx0, by0, bx1, by1], radius=12, fill=(255, 253, 249), outline=(230, 223, 211), width=1)
    d.text((bx0 + 14, by0 + 12), str(y), font=F_BOLD(27), fill=(15, 23, 42))
    d.text((bx0 + 96, by0 + 15), "anomalie", font=F_REG(10), fill=(100, 116, 139))
    d.text((bx0 + 96, by0 + 27), "annuelle", font=F_REG(10), fill=(100, 116, 139))
    d.text((bx0 + 96, by0 + 42), (fmt_fr(val, 1, sign=True) + " °C").replace(".", ",").replace("-", "−"),
           font=F_BOLD(16), fill=col)
    img.save(os.path.join(TMP, f"frame_{k:04d}.png"), optimize=True)

print(f"{len(years)} images générées dans {TMP}")

# --- MP4
mp4 = os.path.join(FIGDIR, "animation_temperatures_france_1900-2025.mp4")
cmd_mp4 = ["ffmpeg", "-y", "-loglevel", "error", "-framerate", "7", "-i",
           os.path.join(TMP, "frame_%04d.png"), "-c:v", "libx264", "-crf", "20",
           "-preset", "slow", "-pix_fmt", "yuv420p", "-movflags", "+faststart", mp4]
subprocess.run(cmd_mp4, check=True)
print("écrit", mp4, f"({os.path.getsize(mp4)/1e6:.2f} Mo)")

# --- GIF (palette globale via ffmpeg)
gif = os.path.join(FIGDIR, "animation_temperatures_france_1900-2025.gif")
palette = os.path.join(TMP, "palette.png")
subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", "7", "-i",
                os.path.join(TMP, "frame_%04d.png"), "-vf",
                "palettegen=max_colors=256:stats_mode=full", palette], check=True)
subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", "7", "-i",
                os.path.join(TMP, "frame_%04d.png"), "-i", palette, "-lavfi",
                "paletteuse=dither=bayer:bayer_scale=4:diff_mode=rectangle", "-loop", "0", gif], check=True)
print("écrit", gif, f"({os.path.getsize(gif)/1e6:.2f} Mo)")
