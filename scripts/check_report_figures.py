"""Verifie que chaque chiffre d'un rapport provient bien des resultats calcules.

CE QUE CE SCRIPT NE VERIFIE PAS, ET QUI A MIEUX DESORMAIS (note du 2026-12-24)
=============================================================================
Ce controle teste l'APPARTENANCE : il demande qu'un nombre du rapport existe
QUELQUE PART dans les resultats, sous une de ses mises en forme plausibles. Il ne
verifie JAMAIS qu'il designe la bonne grandeur, ni qu'il vient de la cle qu'on
croit. Mesure du 2026-12-22, faite dans le depot voisin : d'une note contenant
quatre facteurs calcules a la main, un controle d'appartenance n'en a refuse
qu'UN, les trois autres passant par coincidence de chiffres. Mesure du 2026-12-24
dans ce depot-ci, sur les clefs de results/ et results/gtex/ : le rendu « 0 » se
rattache a plus de 45 000 cles, « 1 » a plus de 6 000, « 5 » a plus de 700.

Les rapports suivants ont maintenant un controle de PROVENANCE PAR CLE, qui
reparcourt le chemin de cle declare, relit la valeur et refait la mise en forme
par une implementation distincte de celle du generateur :

  rapport-01-replication.md       -> scripts/verifie_rapport01.py
  rapport-02-gtex.md              -> scripts/verifie_rapport02.py
  rapport-03-variantes.md         -> scripts/verifie_rapport03.py
  rapport-04-structure-artefact.md-> scripts/verifie_rapport04.py
  rapport-07-structure-ne-predit-pas.md -> scripts/verifie_rapport07.py
  rapport-08-usages-publies.md    -> scripts/verifie_rapport08.py

Pour ces rapports, ce script-ci n'est plus le garde-fou : c'est au mieux un
second filet, beaucoup plus lache. Les rapports 05 et 06 sont assembles par cle
declaree avec un auto-test, mais sans verificateur separe.

Ce fichier n'est PAS modifie par ailleurs : son comportement, ses seuils et sa
liste ALLOWED sont inchanges. Seule cette note est ajoutee.

Un rapport honnete ne doit contenir aucun nombre qui n'existe pas dans le JSON
de resultats. Ce script extrait tous les nombres du rapport, tous ceux du JSON,
et signale ceux du rapport qui ne correspondent a rien -- a la precision
affichee dans le rapport.

Les nombres legitimement absents du JSON (seuils fixes par le pre-enregistrement,
dates, tailles de fichiers, references bibliographiques) doivent etre declares
explicitement dans ALLOWED, avec leur justification. Tout le reste est suspect.

CE QUE CE CONTROLE GARANTIT, ET CE QU'IL NE GARANTIT PAS
--------------------------------------------------------
Il verifie qu'un nombre du rapport existe QUELQUE PART dans les resultats. Il
ne verifie jamais qu'il correspond a la BONNE grandeur : un p apparie ecrit a
la place d'un p uniforme passe sans alerte. C'est un garde-fou contre les
chiffres inventes ou perimes, pas une validation du rapport.

Sa force reelle se mesure, et l'option --self-test la mesure : elle tire des
valeurs au hasard au format des nombres du rapport et compte celles qui
passent. Le taux de detection obtenu doit etre cite partout ou l'on affirme
qu'un rapport est "verifie".

Usage : python scripts/check_report_figures.py rapport.md resultats.json [autres.json ...]
        python scripts/check_report_figures.py rapport.md resultats.json --self-test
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

import numpy as np

# Nombres autorises sans correspondance dans le JSON, avec leur origine.
ALLOWED: dict[float, str] = {
    0.05: "seuil de significativite, fige par le pre-enregistrement",
    0.25: "seuil de H2, fige par le pre-enregistrement",
    0.10: "seuil de H2/H3, fige par le pre-enregistrement",
    0.90: "seuil de H3, fige par le pre-enregistrement",
    # Ce fichier sert les rapports 02 ET 03, qui n'ont pas les memes seuils.
    # Les deux lignes ci-dessous sont ceux du rapport 02 ; celles du rapport 03
    # sont D_B <= 5 ou >= 12 et F_B < 0,15 ou >= 0,35.
    10.0: "seuil de H1 du rapport 02 (>=10/49), fige par son pre-enregistrement",
    4.0: "seuil de H1 du rapport 02 (<=4/49), fige par son pre-enregistrement",
    5.0: "seuil de D_B du rapport 03 (<=5/49), fige par son pre-enregistrement",
    12.0: "seuil de D_B du rapport 03 (>=12/49), fige par son pre-enregistrement",
    0.15: "seuil de F_B du rapport 03, fige par son pre-enregistrement",
    0.35: "seuil de F_B du rapport 03, fige par son pre-enregistrement",
    70.0: "seuil d'inclusion des tissus, fige par le pre-enregistrement",
    90.0: "seuil de H3 en pourcentage, fige par le pre-enregistrement",
    948.0: "sujets GTEx retenus ; verifiable dans data/GTEx_v8/samples.csv",
    980.0: "sujets GTEx avant deduplication ; SubjectPhenotypes.txt",
    100.0: "pourcentage, petit entier de redaction",
    # Rapports de deux p publies, calcules dans le rapport 01 section 4.4 pour
    # corriger un "facteur qui peut depasser 5" qu'aucun chiffre n'atteignait.
    # Chacun est le quotient de deux nombres presents dans results/resultats.json.
    2.85: "p_uniform_null / p_matched_null, GSE113957 (0,12135 / 0,04259)",
    3.09: "p_matched_null / p_uniform_null, GSE164471 (0,11431 / 0,03704)",
    # Numeros de ligne cites dans les sources lues. Verifiables en ouvrant le
    # fichier nomme a cote du chiffre, pas dans un JSON de resultats.
    241.0: "scanpy 1.10.4 _score_genes.py l.241, boucle sur les classes",
    249.0: "scanpy 1.10.4 _score_genes.py l.249-250, tirage par classe",
    250.0: "scanpy 1.10.4 _score_genes.py l.249-250, tirage par classe",
    155.0: "scanpy 1.10.4 _score_genes.py l.155, union des controles",
    163.0: "scanpy 1.10.4 _score_genes.py l.163-167, moyenne a plat",
    167.0: "scanpy 1.10.4 _score_genes.py l.163-167, moyenne a plat",
    287.0: "Seurat R/utilities.R l.287-298, boucle sur les genes",
    298.0: "Seurat R/utilities.R l.287-298, boucle sur les genes",
    299.0: "Seurat R/utilities.R l.299, unique()",
    307.0: "Seurat R/utilities.R l.307, colMeans",
    32.0: "sujets de la tranche 70-79 parmi les 948 retenus",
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


def accepted(val: float, dec: int, extended: set[float], allowed: dict) -> bool:
    """Le controle accepterait-il cette valeur, ecrite avec `dec` decimales ?"""
    if val in allowed:
        return True
    return any(round(c, dec) == val for c in extended)


def self_test(report: str, extended: set[float], n_per_number: int,
              rng: np.random.Generator) -> dict:
    """Controle negatif : des valeurs inventees passent-elles ?

    Pour chaque nombre du rapport on tire `n_per_number` valeurs au hasard,
    de meme nombre de decimales et de meme ordre de grandeur, et on compte
    celles que le controle laisserait passer. C'est le taux de faux negatifs.
    """
    by_dec: dict[int, list[float]] = {}
    for raw in set(NUM.findall(report)):
        val = float(raw.replace(",", "."))
        dec = len(raw.split(",")[-1].split(".")[-1]) if ("," in raw or "." in raw) else 0
        by_dec.setdefault(dec, []).append(abs(val))

    total = passed = 0
    per_dec = {}
    for dec, vals in sorted(by_dec.items()):
        lo, hi = min(vals), max(vals)
        hi = max(hi, lo + 10 ** -dec)
        n = p = 0
        for _ in range(n_per_number * len(vals)):
            cand = round(float(rng.uniform(lo, hi)), dec)
            n += 1
            if accepted(cand, dec, extended, ALLOWED):
                p += 1
        per_dec[dec] = {"tirages": n, "acceptes": p, "taux_accepte": p / n}
        total += n
        passed += p
    # Les classes de precision ou plus de la moitie des valeurs inventees
    # passent sont de fait NON CONTROLEES : on nomme les chiffres du rapport
    # qui s'y trouvent, pour savoir exactement ce qui n'est pas verifie.
    # Le rapport cite des TAUX DE DETECTION par classe ; ils n'etaient pas
    # persistes, donc ces chiffres-la ne sortaient d'aucun fichier et le controle
    # les refusait a juste titre.
    for v in per_dec.values():
        v["taux_detection"] = 1 - v["taux_accepte"]
        v["taux_detection_pourcent"] = 100 * (1 - v["taux_accepte"])
    weak = sorted(d for d, v in per_dec.items() if v["taux_accepte"] > 0.5)
    weak_numbers = sorted(
        {raw for raw in NUM.findall(report)
         if (len(raw.split(",")[-1].split(".")[-1])
             if ("," in raw or "." in raw) else 0) in weak},
        key=lambda r: float(r.replace(",", ".")))
    return {"tirages": total, "acceptes": passed,
            "taux_faux_negatif": passed / total if total else 0.0,
            "taux_detection": 1 - (passed / total if total else 0.0),
            "par_nombre_de_decimales": per_dec,
            "decimales_non_controlees": weak,
            "nombres_du_rapport_non_controles": weak_numbers}


def main() -> int:
    # La console Windows est en cp1252 : le rapport contient des caracteres
    # qui n'y existent pas. On force utf-8 en sortie.
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    argv = [a for a in _sys.argv[1:] if a != "--self-test"]
    do_self_test = "--self-test" in _sys.argv
    if len(argv) < 2:
        print(__doc__)
        return 2
    report = _Path(argv[0]).read_text(encoding="utf-8")
    sources = [_Path(a) for a in argv[1:]]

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

    if do_self_test:
        st = self_test(report, extended, 400, np.random.default_rng(0))
        print(f"\nCONTROLE NEGATIF : {st['tirages']:,} valeurs inventees, "
              f"au format des nombres du rapport")
        for dec, d in st["par_nombre_de_decimales"].items():
            print(f"   {dec} decimale(s) : {d['acceptes']:>5}/{d['tirages']:>5} "
                  f"passent sans alerte ({d['taux_accepte'] * 100:5.1f} %)")
        print(f"   TAUX DE DETECTION GLOBAL : {st['taux_detection'] * 100:.1f} % "
              f"({st['acceptes']:,} valeurs inventees sur {st['tirages']:,} "
              f"passeraient)")
        if st["nombres_du_rapport_non_controles"]:
            print(f"   NON CONTROLES ({len(st['decimales_non_controlees'])} classe(s) "
                  f"de precision ou plus d'une valeur inventee sur deux passe) :")
            print("     " + ", ".join(st["nombres_du_rapport_non_controles"][:40]))
            print("     -> ecrire ces chiffres avec plus de decimales les rendrait "
                  "verifiables")
        out = _Path(argv[0]).with_suffix("").name
        dest = _Path("results") / f"controle_negatif_{out}.json"
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(json.dumps(st, indent=2))
        print(f"   ecrit : {dest}")

    if not unexplained:
        n = len(set(NUM.findall(report)))
        print(f"\nOK — {n} nombres distincts dans le rapport, tous retrouves dans "
              f"{len(sources)} fichier(s) de resultats ou declares dans ALLOWED.")
        print("   Rappel : ce controle n'etablit PAS qu'un nombre designe la "
              "bonne grandeur.")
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
