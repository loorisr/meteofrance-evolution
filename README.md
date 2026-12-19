# Évolution des températures en France (1900–2025)

**[Voir la carte interactive](https://loorisr.github.io/meteofrance-evolution/)**

Analyse et cartographie de l'évolution des températures moyennes annuelles en France
métropolitaine à partir des **Données climatologiques de base – quotidiennes** de
Météo-France (`RR-T-Vent`), publiées sur
[meteo.data.gouv.fr](https://meteo.data.gouv.fr/datasets/donnees-climatologiques-de-base-quotidiennes).

## Livrables

| Fichier | Contenu |
|---|---|
| `index.html` | **Carte interactive autonome** (4,2 Mo, aucun serveur requis ; seule la galerie de figures en bas de page a besoin du dossier `figures/`) : 9 modes — Tendance 1950–2025, Animation 1900–2025, Périodes de 25 ans, Accélération (dérivée seconde), Saisons & indicateurs (13 sous-cartes : saisons, jour/nuit, extrêmes, climatisation, dates de gelée), Écart des normales, Chauffage (DJU 18), Climatisation, Séries homogénéisées (8 sous-cartes, 1959–2022) ; survol des stations ; **clic sur une station = série annuelle 1900–2025** ; graphiques nationaux (anomalies, moyenne glissante 20 ans, tendance glissante 20 ans, DJU, climatisation, durée sans gel) ; palmarès régional. |
| `figures/carte_evolution_temperatures_france.png` | Affiche : carte de tendance 1950–2025 + synthèse nationale 1900–2025. |
| `figures/evolution_nationale_temperatures.png` | Anomalies annuelles 1900–2025 et tendances 1900–2025 / 1950–2025. |
| `figures/evolution_acceleration_temperatures.png` | Anomalies, moyenne glissante 20 ans, moyennes par périodes de 25 ans et tendance glissante 20 ans. |
| `figures/carte_periodes_25ans.png` | Cinq cartes du réchauffement moyen par période de 25 ans (1900–1924 → 2000–2024). |
| `figures/carte_saisons_tendances.png` | Quatre cartes : tendances hiver, printemps, été, automne (1950–2025). |
| `figures/carte_nuit_jour_tendances.png` | Deux cartes : tendances des minima (nuits, TN) et maxima (jours, TX). |
| `figures/carte_series_homogeneisees.png` | Huit cartes sur les séries homogénéisées 1959–2022 : année, accélération, saisons, nuits, jours. |
| `figures/evolution_saisons_nationales.png` | Séries nationales saisonnières 1900–2025 (écart à la normale 1961–1990). |
| `figures/carte_extremes_climatiques.png` | Quatre cartes : jours de gel, nuits tropicales, jours ≥ 30 °C, jours ≥ 35 °C. |
| `figures/evolution_extremes_climatiques.png` | Séries nationales 1950–2025 des quatre indicateurs extrêmes. |
| `figures/validation_homogeneite.png` | Validation : série France vs repères Météo-France, validation croisée spatiale, carte des stations écartées. |
| `figures/palmares_regions.png` | Palmarès régional (13 régions, IC 95 %) et top/flop 8 départements. |
| `figures/evolution_dju18.png` | Degrés-jours de chauffage (DJU 18) par saison de chauffe : carte, séries, détail par mois. |
| `figures/evolution_dju_climatisation.png` | Degrés-jours de climatisation (base 21 °C), même présentation. |
| `figures/evolution_gelees.png` | Dates de dernière et première gelée (cartes) et durée sans gel (série). |
| `figures/animation_temperatures_france_1900-2025.gif` / `.mp4` | Animation de l'anomalie annuelle 1900–2025 (GIF 11 Mo, MP4 2 Mo). |

### Données dérivées (`data/`)

- `stations_homogeneisees.csv`, `palmares_regions_homogeneisees.csv` : tendances 1959–2022 par série homogénéisée et par région.
- `evolution_nationale.csv` : série annuelle interpolée (anomalie, moyenne des postes, nb de postes).
- `stations_tendances.csv` : 5 029 postes métropolitains (coordonnées, période, tendance, accélération, normales, écart des normales, réseau).
- `climatologie_saisons_nationales.csv`, `stations_saisons_extremes.csv` : séries et tendances par saison et TN/TX.
- `extreme_climatiques_nationaux.csv` : séries nationales des 4 indicateurs extrêmes.
- `validation_reference.csv` : confrontation aux repères officiels.
- `stations_ruptures.csv` : contrôle d'homogénéité par station (T, TN, TX) : année, saut, rupture nette ou non.
- `palmares_regions.csv`, `palmares_departements.csv` : tendances 1950–2025, IC 95 %, anomalie 2000–2024.
- `stations_dju18.csv`, `stations_dju_climatisation.csv`, `stations_gelees.csv` : moyennes par station sur les deux périodes (`_1`, `_2`) et écart ; dates de gelée en jour de l'année.
- `evolution_dju18.csv`, `evolution_dju_climatisation.csv`, `evolution_gelees.csv` : écart national par année à la première période.
- `geo/` : contours départementaux simplifiés (france-geojson).

## Principaux résultats (France métropolitaine)

- **1900–2025** : tendance linéaire **+0,15 °C/décennie**, soit **+1,9 °C** sur 125 ans.
- **1950–2025** : **+0,31 °C/décennie**, soit **+2,3 °C** sur 75 ans (IC 95 % bootstrap par blocs : [0,22 ; 0,41]).
- **Périodes de 25 ans** (anomalie moyenne vs 1961–1990) : 1900–1924 **−0,2 °C**, 1925–1949 **+0,1 °C**, 1950–1974 **−0,1 °C**, 1975–1999 **+0,4 °C**, 2000–2024 **+1,4 °C**.
- **Année la plus chaude** : 2022 (+2,7 °C) ; plus froides : 1917 (−1,3 °C), 1956 (−1,2 °C), 1963 (−1,0 °C).
- **Saisons 1950–2025** (série nationale) : hiver **+0,28**, printemps **+0,27**, été **+0,37**, automne **+0,28** °C/décennie — l'été se réchauffe le plus vite ; moyenne spatiale des tendances locales : hiver +0,30, printemps +0,31, été +0,41, automne +0,29 °C/décennie.
- **Nuits / jours** (TN / TX) : +0,29 / +0,32 °C/décennie (série nationale) ; moyenne spatiale +0,30 / +0,36.
- **Extrêmes 1950–2025** (moyenne spatiale des tendances ; entre parenthèses, moyenne simple des stations, 1961–1990 → 2016–2025) : jours de gel **−3,07 j/décennie** (57,0 → 39,9), nuits tropicales **+0,66** (2,5 → 7,8), jours ≥ 30 °C **+2,46** (11,0 → 28,0), jours ≥ 35 °C **+0,58** (0,8 → 5,1).
- **Accélération** (dérivée seconde, ajustement quadratique 1950–2025, 318 stations) : **+0,11 °C/décennie²** ; plus forte dans l'Est, les Alpes et le Sud-Est.
- **Carte de tendance** : plus marquée dans le Sud-Ouest, la vallée du Rhône et le Centre-Est ; plus modérée en Bretagne.
- **Palmarès régional** (tendance interpolée) : Auvergne-Rhône-Alpes et Grand Est en tête (≈ +0,33 °C/décennie), Bretagne et Corse en retrait (≈ +0,26–0,27) ; les rangs voisins ne se distinguent pas. Départements (≥ 2 stations long terme) les plus forts : Haute-Savoie, Bas-Rhin, Haut-Rhin ; les plus faibles : Finistère, Pyrénées-Orientales, Ille-et-Vilaine.
- **DJU 18** (période de chauffe, 1er oct.–20 mai) : −251 DJU (2 478 → 2 227, −10,1 %) entre 1965–1995 et 1995–2025.
- **Climatisation** (degrés-jours base 21 °C, mai–septembre) : 47 → 89 par an (**+91 %**) entre 1966–1995 et 1996–2025 ; surtout le pourtour méditerranéen et la Corse.
- **Gelées** : dernière gelée du 15 au 6 avril, première du 3 au 9 novembre, soit **+14 jours sans gel** entre 1966–1995 et 1996–2025 (281 stations où il gèle au moins 8 années sur 10).
- **Séries homogénéisées 1959–2022** (moyenne spatiale des tendances, °C/décennie) : année **+0,35**, hiver +0,30, printemps +0,34, été **+0,45**, automne +0,29, nuits +0,29, jours +0,40 ; accélération +0,10 °C/décennie². Régions en tête : Provence-Alpes-Côte d'Azur, Grand Est, Auvergne-Rhône-Alpes, Bourgogne-Franche-Comté (≈ +0,36–0,37) ; en retrait : Bretagne et Corse (≈ +0,29–0,30) ; les IC se recouvrent. À ne pas comparer directement aux valeurs 1950–2025 : la période diffère.

## Validation

- **Séries homogénéisées** : série France 1959–2022 = **+0,344 °C/décennie**, contre +0,339 pour les données non corrigées sur la même période. Validation croisée spatiale : r = 0,82 (RMSE 0,020 °C/décennie) pour la tendance annuelle, 0,89 pour TN, 0,79 pour TX. Ce gain est en partie mécanique, car l'homogénéisation s'appuie sur les stations voisines.

- **Repères publiés Météo-France** : 2015–2024 = **+1,93 °C** vs normale 1961–1990 (réf. +1,9 °C) ; tendance 1959–2021 = **+0,32 °C/décennie** (réf. ≈ +0,3) ; écart 2015–2024 vs 1900–1924 = **+2,15 °C** (réf. +2,2) ; tendance 1900–2025 = +1,9 °C (réf. Météo-France +1,7 °C depuis 1900, méthode/période différentes).
- **Robustesse interne** : série interpolée vs moyenne des postes r = 0,999 (RMSE 0,04 °C) ; réseau de référence (920 postes) vs réseau complet (3 457) r = 0,998, tendances 1950–2025 : 0,304 vs 0,307 °C/décennie.
- **Validation croisée spatiale** (leave-one-out) : r = 0,29 avec les 355 stations long terme, 0,36 (RMSE 0,061 °C/décennie) sans les stations à rupture. **Le détail local des cartes reste peu fiable** : les lire à l'échelle régionale.
- **Homogénéité** (`02b_homogeneite.py`) : chaque station est comparée à la médiane de ses 12 voisines ; rupture nette si Pettitt p < 0,01, saut > 0,5 °C et marche plus plausible qu'une pente. Parmi les 355 stations long terme : **37 pour T, 81 pour TN, 83 pour TX**, écartées des cartes de tendance, degrés-jours et gelées. Moyenne France presque inchangée (0,333 → 0,332 °C/décennie). La série nationale, l'animation, les périodes de 25 ans et le palmarès utilisent toujours tout le réseau.
- **Limites** : données non homogénéisées (hors cartes LSH) ; réseau plus clairsemé avant 1925 (53 postes actifs en 1900) ; les IC par bootstrap par blocs reflètent la variabilité interannuelle mais pas l'incertitude d'homogénéité ; le classement régional est indicatif (IC recouvrants) ; les « jours ≥ 35 °C » sont un proxy de chaleur intense, pas la définition officielle des canicules.

## Méthodologie

### Données
- 285 fichiers départementaux métropolitains (95 départements × 3 périodes : `avant-1949`, `1950–2024`, `2025–2026`) en `RR-T-Vent`, ~1,1 Go compressé, **5 029 postes**.
- Température moyenne journalière = `(TN + TX) / 2` (codes qualité 0, 1, 9 ; code 2 exclu). Année complète : ≥ 330 jours valides et 12 mois présents. 2026 (arrêtée au 13/12/2026) est exclue.
- Indices extrêmes comptés sur les jours où TN et TX sont valides : gel (TN < 0), nuit tropicale (TN ≥ 20), jour chaud (TX ≥ 30), jour très chaud (TX ≥ 35).
- Saisons : 3 mois présents et ≥ 80 jours valides ; hiver = décembre (N−1) + janvier-février (N).
- DJU 18 (chauffage) : cumul quotidien de `max(0 ; 18 − (TN+TX)/2)` du 1er octobre au 20 mai ; 30 saisons 1965/66–1994/95 vs 1995/96–2024/25.
- Climatisation : cumul quotidien de `max(0 ; (TN+TX)/2 − 21)` du 1er mai au 30 septembre, base 21 °C du [SDES](https://www.statistiques.developpement-durable.gouv.fr/des-temperatures-exceptionnelles-tout-au-long-de-lete-2026) ; 1966–1995 vs 1996–2025.
- Pour ces degrés-jours : mois retenu si ≥ 80 % de jours valides (jours manquants = moyenne du mois), ≥ 24 saisons complètes sur 30 dans chaque période. Le pourcentage est le rapport des moyennes France.
- Gelées (TN < 0 °C) : dernier jour du 1er janvier au 30 juin, premier du 1er juillet au 31 décembre ; semestres couverts à ≥ 90 %. Une année sans gel compte pour la borne du calendrier ; stations où il gèle moins de 8 années sur 10 exclues, ce qui sous-estime un peu le recul du gel en bord de mer.

- Séries homogénéisées ([LSH](https://www.data.gouv.fr/datasets/6569b2c4f1937611d4c8b1a3), mensuelles) : mois `Q_HOM = 1` seulement ; T = (TN + TX)/2 pour les postes présents dans les deux listes ; ≥ 45 années ou saisons complètes sur 1959–2022, soit 255 séries pour T, 294 pour TN, 321 pour TX. Une série peut réunir plusieurs stations successives.

### Réseaux
- **Référence (920 postes)** : ≥ 20 années complètes sur 1961–1990, normale directe.
- **Étendu (2 537 postes)** : ≥ 10 années complètes et ≥ 8 ans de recouvrement avec le champ d'anomalie du réseau de référence ; normale estimée par calage sur ce champ.
- **Total 3 457 postes** pour la série nationale, l'animation 1900–2025 et les cartes par périodes de 25 ans.
- **355 stations long terme** (≥ 50 années complètes entre 1950 et 2025, début ≤ 1965, fin ≥ 2020), moins celles à rupture nette (reste 318 pour T, 274 pour TN, 272 pour TX), pour les cartes de tendance, accélération, saisons, TN/TX et extrêmes (≥ 45 années/saisons valides).

### Interpolation et indicateurs
- Noyau gaussien sur grille Web Mercator 360 × 356, portée adaptative `h = max(50 km, 1,2 × √(550 000 / n))` ; moyenne France pondérée par la surface (cos lat).
- Accélération : `2 × coefficient quadratique × 100` d'un ajustement 1950–2025 par station (°C/décennie²) ; lecture temporelle par la pente linéaire glissante sur 20 ans.
- Palmarès : séries régionales/départementales issues des champs interpolés agrégés par surface ; IC 95 % bootstrap par blocs (longueur 5 ans, 1 200 tirages).

## Reproduire

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python3 scripts/01_aggregate.py               # téléchargement (3 périodes) + agrégats mensuels & extrêmes
python3 scripts/02_prepare.py                 # consolidation station-année
python3 scripts/02b_homogeneite.py            # stations à rupture nette
python3 scripts/03_analysis.py                # tendances, accélération, périodes, interpolation, frames
python3 scripts/03b_indicateurs_quotidiens.py # chauffage, climatisation, gelées (télécharge les quotidiennes 1950-2025)
python3 scripts/04_static_maps.py             # affiche + graphique national
python3 scripts/06_extras.py                  # figures accélération + périodes de 25 ans
python3 scripts/07_seasons_extremes.py        # calculs saisons, TN/TX, extrêmes + frames
python3 scripts/08_seasons_extremes_figs.py   # figures saisons, nuit/jour, extrêmes
python3 scripts/09_validation.py              # validation, figure
python3 scripts/10_palmares.py                # palmarès régional/départemental + figure
python3 scripts/12_homogeneisees.py           # séries homogénéisées 1959-2022 (télécharge les LSH), cartes, palmarès, figure
python3 scripts/05_build_html.py              # carte interactive (après 07, 09, 10 et 12, dont elle lit les résultats)
python3 scripts/11_animation_export.py        # GIF + MP4 de l'animation 1900–2025
```

Dépendances : Python 3.12, ffmpeg et les paquets de `requirements.txt`.

## Licence

Code sous licence [MIT](LICENSE). Données : Météo-France / meteo.data.gouv.fr, Licence Ouverte / Etalab.
