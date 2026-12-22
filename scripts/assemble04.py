"""Assemble le rapport 04 : prose versionnée + tableaux générés, sans recopie à la main.

POURQUOI. Obligation de méthode 8.3 du pré-enregistrement : « La prose du rapport vit
dans un fichier source et les tableaux y sont insérés par un script d'assemblage,
comme pour les rapports 06 et 07 du dépôt voisin. Aucun tableau recopié à la main. »
Une copie collée une fois ne se met pas à jour quand les tableaux sont régénérés, et
rien n'empêche alors une divergence silencieuse entre les deux.

La prose vit donc dans `rapport-04-source.md`, où chaque tableau est un marqueur
`<!--TN-->`, et ce script produit `rapport-04-structure-artefact.md` en y insérant
les tableaux courants de `results/gtex/tables04.md`.

DEUX GARDES, ET ELLES ÉCHOUENT AU LIEU DE PASSER (obligation 8.4) :
  - un marqueur sans tableau correspondant arrête le script, au lieu de laisser un
    trou dans le rapport publié ;
  - un tableau généré qu'aucun marqueur n'appelle arrête le script aussi : un
    tableau invisible est une omission probable, pas un détail.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/assemble04.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
OUT = RACINE / "results" / "gtex"
SOURCE = RACINE / "rapport-04-source.md"
SORTIE = RACINE / "rapport-04-structure-artefact.md"
TABLES = OUT / "tables04.md"

if not SOURCE.exists():
    sys.exit(f"ARRÊT : {SOURCE.name} absent.")
if not TABLES.exists():
    sys.exit(f"ARRÊT : {TABLES} absent. Lancer scripts/tables04.py.")

prose = SOURCE.read_text(encoding="utf-8")
tab = TABLES.read_text(encoding="utf-8")

blocs = re.split(r"(?m)^### Tableau (\d+) — ", tab)[1:]
tableaux = {}
for i in range(0, len(blocs), 2):
    titre, corps = blocs[i + 1].rstrip().split("\n", 1)
    tableaux[blocs[i]] = f"### Tableau {blocs[i]} — {titre}\n{corps}"

demandes = re.findall(r"<!--T(\d+)-->", prose)
doublons = [d for d in set(demandes) if demandes.count(d) > 1]
if doublons:
    sys.exit(f"ARRÊT : le(s) marqueur(s) {sorted(doublons)} apparaissent plusieurs "
             f"fois dans la prose : un tableau inséré deux fois est une divergence "
             f"en attente.")
manquants = [d for d in demandes if d not in tableaux]
if manquants:
    sys.exit(f"ARRÊT : la prose demande le(s) tableau(x) {manquants}, absent(s) de "
             f"tables04.md. Relancer scripts/tables04.py.")
inutilises = [t for t in tableaux if t not in demandes]
if inutilises:
    sys.exit(f"ARRÊT : le(s) tableau(x) {sorted(inutilises)} sont générés mais "
             f"absents du rapport. Les citer dans rapport-04-source.md, ou cesser "
             f"de les générer.")

for num, bloc in tableaux.items():
    prose = prose.replace(f"<!--T{num}-->", bloc)
# L'encart « Fichier source » n'est vrai que du fichier source.
encart = re.search(r"(?m)^> \*\*Fichier source\.\*\*.*\n(?:>.*\n)*\n", prose)
if not encart:
    sys.exit("ARRÊT : encart « Fichier source » introuvable dans la prose.")
prose = prose.replace(encart.group(), "> Assemblé par `scripts/assemble04.py` depuis "
                      "`rapport-04-source.md` : ne pas modifier ici.\n\n")
SORTIE.write_text(prose, encoding="utf-8")
print(f"{SORTIE.name} : {len(tableaux)} tableaux insérés")
