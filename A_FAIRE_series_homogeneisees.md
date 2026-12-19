# Séries homogénéisées (LSH) : fait et reste à faire

Noté le 15 décembre 2026, mis à jour le 19 décembre 2026.

**Fait** (`scripts/12_homogeneisees.py`) : étapes 1 à 3, cartes de tendance, accélération, saisons, jour/nuit, palmarès régional et validation croisée.
Les cartes LSH s'ajoutent aux cartes 1950–2025, elles ne les remplacent pas : les étapes 4 et 5 ci-dessous sont donc adaptées en ce sens.

**Reste** :
- écart des normales sur les LSH (à décider) ;
- contrôle des gelées, degrés-jours et extrêmes avec les SQR (étape 7) ;
- palmarès départemental LSH : non fait, 255 séries pour 95 départements, c'est peu.

## Pourquoi

Les données actuelles ne sont pas corrigées des déplacements de stations ni des changements d'instruments.
Météo-France publie des séries mensuelles corrigées, les LSH (Longues Séries Homogénéisées).

Comparaison sur les mêmes stations et les mêmes années, 1959–2022 (≥ 45 années communes) :

| | TN (228 stations) | TX (237 stations) |
|---|---|---|
| Tendance moyenne, données actuelles (°C/décennie) | +0,301 | +0,393 |
| Tendance moyenne, LSH | +0,299 | +0,410 |
| Écart-type entre stations, actuelles → LSH | 0,087 → 0,045 | 0,107 → 0,055 |
| Corrélation avec les voisines (leave-one-out), actuelles → LSH | 0,15 → 0,75 | 0,34 → 0,65 |

Les moyennes France actuelles sont donc solides, mais une bonne part des contrastes locaux vient des instruments.
Réserve : l'homogénéisation s'appuie elle-même sur des stations voisines, la hausse de corrélation est en partie mécanique.

## Ce qui change, ce qui reste

| Élément | Source |
|---|---|
| Tendance, accélération, saisons, jour/nuit, palmarès | **LSH**, environ 1959–2022 |
| Animation, périodes de 25 ans et série nationale depuis 1900 | données actuelles (les LSH ne commencent qu'en 1951) |
| Écart des normales 1961–1990 / 1991–2020 | à décider : les LSH couvrent les deux périodes |
| DJU, climatisation, gelées, extrêmes | données quotidiennes actuelles, à contrôler avec les SQR |

## Étapes

1. Télécharger les LSH TN et TX de métropole, et ne garder que les lignes `Q_HOM = 1`.
2. Calculer T = (TN + TX) / 2 pour les stations présentes dans les deux listes (nombre à vérifier : moins de 294).
3. Fixer la période commune. Proposition : 1959–2022, avec un minimum de 45 années complètes.
4. Remplacer la source des tendances dans `03_analysis.py` (tendance, accélération) et `07_seasons_extremes.py` (saisons, TN, TX).
   L'exclusion des ruptures (`02b_homogeneite.py`) devient inutile pour ces cartes, mais reste nécessaire pour les indicateurs quotidiens.
5. Palmarès (`10_palmares.py`) : il utilise aujourd'hui les champs annuels interpolés de tout le réseau. Interpoler à la place les anomalies LSH, puis revoir le seuil de 2 stations par département.
6. Refaire la validation croisée (`09_validation.py`) et comparer anciennes et nouvelles cartes.
7. Contrôler gelées, degrés-jours et extrêmes sur les stations SQR qui couvrent les deux périodes.
8. Mettre à jour les périodes « 1950–2025 », les nombres de stations et la méthode : figures, `template.html`, `README.md`. Puis relancer la chaîne dans l'ordre du README.

## Les fichiers

Base : `https://meteofrance.s3.sbg.io.cloud.ovh.net/data/synchro_ftp/REF_CC/`

- LSH : `LSH/SH_TN_metropole.zip`, `LSH/SH_TX_metropole.zip` (environ 1 Mo chacun), listes `LSH/Liste_SH_TN_metro.csv` et `LSH/Liste_SH_TX_metro.csv`
- SQR : `SQR/SQR_TN_metropole.zip`, `SQR/SQR_TX_metropole.zip` (14 et 16 Mo), listes `SQR/Liste_SQR_TN_metro.csv` et `SQR/Liste_SQR_TX_metro.csv`

Format LSH : un CSV par station, séparateur `;`, en-tête en lignes `#`, colonnes `YYYYMM;VALEUR;Q_HOM`.

```python
d = pd.read_csv(f, sep=";", comment="#")
d = d[d["Q_HOM"] == 1]                    # 0 = mois prolongés sans correction
poste = str(num_poste).zfill(8)           # les listes perdent le zéro initial (1089001 -> 01089001)
```

## Pièges

- LSH : 294 séries TN et 321 TX, dont 273 et 287 commencent en 1960 ou avant.
- Les corrections s'arrêtent entre 2019 et 2023, le plus souvent en 2022. Ne pas prolonger avec `Q_HOM = 0`.
- Une série LSH peut réunir plusieurs stations successives : ne pas la mélanger avec la série brute du même numéro.
- SQR : données sélectionnées, mais non corrigées. Seules 79 stations TN et 93 TX couvrent la période depuis 1966 : assez pour contrôler, pas pour cartographier.
- Les chiffres déjà publiés changeront, en partie à cause de la période plus courte : le signaler.

## Autres sources examinées (documentation seulement, données non testées)

- **ANASTASIA** (1 km, quotidien, depuis 1947) : intéressant pour des cartes de niveaux en montagne ; homogène à l'échelle nationale seulement à partir des années 1970, donc à éviter pour des tendances depuis 1950.
- **SIM/SAFRAN** (8 km, quotidien) : humidité des sols et sécheresse.
- **E-OBS** (grille européenne) : biais connus au sud des Alpes, non recommandé ici.

## Liens

- LSH : https://www.data.gouv.fr/datasets/6569b2c4f1937611d4c8b1a3
- SQR : https://www.data.gouv.fr/datasets/donnees-changement-climatique-sqr-series-quotidiennes-de-reference
- ANASTASIA : https://www.data.gouv.fr/datasets/analyse-anastasia et https://asr.copernicus.org/articles/16/149/2019/
- SIM quotidienne : https://www.data.gouv.fr/datasets/donnees-changement-climatique-sim-quotidienne
- E-OBS : https://climatedataguide.ucar.edu/climate-data/e-obs-high-resolution-gridded-meanmaxmin-temperature-precipitation-and-sea-level
