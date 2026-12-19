"""Verifie que chaque chiffre d'un rapport provient bien des resultats calcules.

Un rapport honnete ne doit contenir aucun nombre qui n'existe pas dans le JSON
de resultats. Ce script extrait tous les nombres du rapport, tous ceux du JSON,
et signale ceux du rapport qui ne correspondent a rien -- a la precision
affichee dans le rapport.

Les nombres legitimement absents du JSON (seuils fixes par le pre-enregistrement,
dates, tailles de fichiers, references bibliographiques) doivent etre declares
explicitement dans ALLOWED, avec leur justification. Tout le reste est suspect.

Usage : python scripts/check_report_figures.py rapport.md resultats.json [autres.json ...]
Sortie : code 0 si tout est explique, 1 sinon.
"""
from __future__ import annotations

import io as _io

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import json
import math
import re

# Nombres autorises sans correspondance dans le JSON, avec leur origine.
ALLOWED: dict[float, str] = {
    0.05: "seuil de significativite, fige par le pre-enregistrement",
    0.25: "seuil de H2, fige par le pre-enregistrement",
    0.10: "seuil de H2/H3, fige par le pre-enregistrement",
    0.90: "seuil de H3, fige par le pre-enregistrement",
    10.0: "seuil de H1 (>=10/49), fige par le pre-enregistrement",
    4.0: "seuil de H1 (<=4/49), fige par le pre-enregistrement",
    70.0: "seuil d'inclusion des tissus, fige par le pre-enregistrement",
    90.0: "seuil de H3 en pourcentage, fige par le pre-enregistrement",
    948.0: "sujets GTEx retenus ; verifiable dans data/GTEx_v8/samples.csv",
    329.0: "fragment de 17 329 echantillons ; voir data/GTEx_v8/samples.csv",
    33.0: "sujets GTEx de la tranche 70-79 ; voir SubjectPhenotypes.txt",
    # References bibliographiques : volumes, pages, annees, identifiants.
    2026.0: "annee de publication de markeR",
    2022.0: "annee de publication de SenMayo",
    2020.0: "annee de publication de l'atlas GTEx v8",
    369.0: "volume de Science (GTEx v8)",
    1318.0: "premiere page (GTEx v8)",
    1330.0: "derniere page (GTEx v8)",
    4827.0: "numero d'article Nat Commun (SenMayo)",
    35974106.0: "PMID de SenMayo",
    45803.0: "identifiant systematique MSigDB de SAUL_SEN_MAYO",
    # Tickets amont cites dans les rapports.
    3845.0: "numero de scverse/scanpy issue #3845",
    4373.0: "numero de scverse/scanpy PR #4373",
    2016.0: "annee de publication de Tirosh et al., reference du scoring",
    1.14: "jalon scanpy 1.14.0 porte par l'issue #3845",
    241.0: "ligne de scanpy/_score_genes.py citee",
    249.0: "ligne de scanpy/_score_genes.py citee",
    155.0: "ligne de scanpy/_score_genes.py citee",
    163.0: "ligne de scanpy/_score_genes.py citee",
    167.0: "ligne de scanpy/_score_genes.py citee",
    287.0: "ligne de Seurat R/utilities.R citee",
    298.0: "ligne de Seurat R/utilities.R citee",
    299.0: "ligne de Seurat R/utilities.R citee",
    8.0: "volume de NAR Genom Bioinform (markeR)",
    13.0: "volume de Nat Commun (SenMayo)",
    57.0: "numero d'article lqag057 (markeR)",
    # References propres au rapport 01.
    41571679.0: "PMID de l'atlas single-cell du poumon",
    199.0: "milliers de cellules de l'atlas pulmonaire (199 400)",
    2025.0: "annee de publication de Sen-Age",
    609.0: "survivants du cancer dans Sen-Age",
    2018.0: "annee de publication de Fleischer et al.",
    2021.0: "annee de publication de l'etude GESTALT",
    2014.0: "annee de publication de Lu et al. / volume Nature Communications",
    221.0: "numero d'article Genome Biology (Fleischer)",
    507.0: "volume de Nature (Lu et al.)",
    448.0: "premiere page (Lu et al.)",
    454.0: "derniere page (Lu et al.)",
    124.0: "taille de SenMayo telle qu'exposee par MSigDB",
    125.0: "taille de SenMayo annoncee par la publication",
    2.0: "petit entier de redaction",
    3.0: "petit entier de redaction",
    1.0: "petit entier de redaction",
    0.0: "zero",
}

NUM = re.compile(r"(?<![\w/.-])(-?\d+(?:[.,]\d+)?)(?![\w/-])")


def numbers_in_json(obj, out: set[float]) -> None:
    if isinstance(obj, dict):
        for v in obj.values():
            numbers_in_json(v, out)
    elif isinstance(obj, list):
        for v in obj:
            numbers_in_json(v, out)
    elif isinstance(obj, bool):
        pass
    elif isinstance(obj, (int, float)):
        out.add(float(obj))


def main() -> int:
    # La console Windows est en cp1252 : le rapport contient des caracteres
    # qui n'y existent pas. On force utf-8 en sortie.
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    if len(_sys.argv) < 3:
        print(__doc__)
        return 2
    report = _Path(_sys.argv[1]).read_text(encoding="utf-8")
    sources = [_Path(a) for a in _sys.argv[2:]]

    # On ignore les blocs de code et les liens, qui ne sont pas des resultats.
    report = re.sub(r"```.*?```", " ", report, flags=re.S)
    report = re.sub(r"\]\([^)]*\)", "] ", report)

    pool: set[float] = set()
    for src in sources:
        numbers_in_json(json.loads(src.read_text(encoding="utf-8")), pool)
    # Les pourcentages et les valeurs arrondies du rapport doivent aussi passer.
    extended = set(pool)
    for v in pool:
        extended.add(v * 100)
        extended.add(round(v * 100))
        extended.add(abs(v))
        # Un rapport ecrit souvent "3,5 x 10^-10" la ou le JSON stocke
        # 3.49e-10 : la mantisse doit etre reconnue comme provenant du JSON.
        if v != 0:
            exp = math.floor(math.log10(abs(v)))
            extended.add(abs(v) / 10 ** exp)
            extended.add(v / 10 ** exp)

    unexplained: list[tuple[str, float]] = []
    for raw in NUM.findall(report):
        val = float(raw.replace(",", "."))
        if val in ALLOWED:
            continue
        # Un nombre du rapport est explique s'il egale une valeur du JSON
        # arrondie a la precision avec laquelle il est ecrit.
        dec = len(raw.split(",")[-1].split(".")[-1]) if ("," in raw or "." in raw) else 0
        if any(round(c, dec) == val for c in extended):
            continue
        unexplained.append((raw, val))

    if not unexplained:
        n = len(set(NUM.findall(report)))
        print(f"OK — {n} nombres distincts dans le rapport, tous retrouves dans "
              f"{len(sources)} fichier(s) de resultats ou declares dans ALLOWED.")
        return 0

    print(f"{len(unexplained)} nombre(s) du rapport sans correspondance :\n")
    for raw, _ in unexplained:
        ctx = [l.strip() for l in report.splitlines()
               if re.search(rf"(?<![\w.-]){re.escape(raw)}(?![\w-])", l)]
        print(f"  {raw:>10}   {ctx[0][:96] if ctx else ''}")
    print("\nChacun doit etre soit corrige, soit declare dans ALLOWED avec son origine.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
