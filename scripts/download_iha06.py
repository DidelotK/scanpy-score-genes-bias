"""Analyse 06 : telechargement du Human Immune Health Atlas (cellules uniques).

Rien n'est calcule ici : ce script ne fait que telecharger et attester.

POURQUOI CE JEU DE DONNEES
--------------------------
Les analyses 01 a 05 portent toutes sur du tissu entier (bulk). Le README du
depot nomme cette limite comme la plus serieuse : rien n'est mesure sur
cellules uniques, qui est l'usage principal de `scanpy.tl.score_genes`. Il
fallait donc une matrice creuse, publique, telechargeable par script, annotee
en types cellulaires et portant une variable de sortie reelle.

Le Human Immune Health Atlas (Allen Institute for Immunology, Gong et al.,
Nature 2025, doi 10.1038/s41586-025-09686-5) a trois proprietes que les
alternatives examinees n'avaient pas toutes :

  - 108 donneurs sains, pediatriques, jeunes adultes et adultes ages, sans
    antecedent de maladie chronique ou auto-immune ;
  - l'age du donneur est porte PAR CELLULE (`obs/sample.subjectAgeAtDraw`),
    donc la question posee est exactement celle des analyses bulk : le score
    monte-t-il avec l'age ;
  - des annotations de type cellulaire standardisees (`obs/cell_type`, ontologie
    Cell Ontology) et une hierarchie propre a l'atlas (`AIFI_L1/L2/L3`).

Alternative ecartee et pourquoi : Tabula Sapiens couvre 35 tissus, ce qui
ressemble davantage aux 49 tissus GTEx, mais n'a que 3 a 15 donneurs par tissu
(3 pour le pancreas). La question de l'age y serait sans puissance. Un atlas
multi-tissus mal dote en donneurs est moins utile ici qu'un seul compartiment
bien dote.

CE QUI EST TELECHARGE, ET POURQUOI CES FICHIERS-LA
--------------------------------------------------
La collection expose huit fichiers : l'atlas entier (11,53 Gio) et sept
fichiers par lignage. Les sept lignages PARTITIONNENT exactement l'atlas --
leurs effectifs somment a 1 821 725 cellules, soit le compte de l'atlas entier.
On telecharge donc les sept, et pas l'atlas : il n'y a aucune selection, et
l'assertion est verifiee par ce script, qui echoue si la somme ne tombe pas
juste. Telecharger « les plus petits » aurait ete un choix a justifier.

LICENCE ET CITATION : CE QUI EST VERIFIE ET CE QUI NE L'EST PAS
---------------------------------------------------------------
Verifie le 2026-12-22 : les donnees sont publiquement telechargeables sans
compte, de-identifiees (schema CELLxGENE 7.1.0, aucun identifiant direct), et
l'article est publie dans Nature. Chaque fichier porte sa propre chaine de
citation dans `uns/citation`, que ce script recopie telle quelle dans le
registre -- c'est elle qui sera citee.

NON verifie, et il faut le dire : les pages lues de CZ CELLxGENE Discover
(https://cellxgene.cziscience.com/tos/, « Last Updated: December 15, 2025 »)
n'enoncent AUCUNE licence Creative Commons pour les jeux heberges. Des sources
secondaires annoncent du CC BY 4.0 ; la source primaire, elle, decrit une
permission accordee a Biohub d'heberger et de deriver, pas une licence au
reutilisateur. On n'affirme donc pas « CC BY 4.0 ». Ce qui est affirme :
acces libre, donnees de-identifiees, citation de l'article et de la version du
jeu. Les donnees de sequence brutes (dbGaP phs003841) sont en acces controle et
ne sont PAS utilisees.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/download_iha06.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import json

from common import DATA, die, download, record_checksum, sha256

COLLECTION = "77f9d7e9-5675-49c3-abed-ce02f39eef1b"
BASE = "https://datasets.cellxgene.cziscience.com/"
DOI = "10.1038/s41586-025-09686-5"
DOSSIER = DATA / "iha06"

# nom local -> (identifiant du jeu CELLxGENE, cellules annoncees par l'API le 2026-12-22)
LIGNAGES = {
    "iha_other.h5ad":      ("70dd5115-cec8-49ad-a2fb-f985067b193f",   10_937),
    "iha_dc.h5ad":         ("4f925e42-3e42-4e2d-8394-4e88bf9a0ff2",   23_287),
    "iha_nk_ilc.h5ad":     ("6e3efab0-6f7d-4c2e-be29-3690ad9bf762",  148_605),
    "iha_b_plasma.h5ad":   ("b6986a7f-981e-4e04-93ed-57f444749b8b",  160_632),
    "iha_monocyte.h5ad":   ("61da72ba-9073-417c-af14-612d9faef6d0",  327_919),
    "iha_cd8t.h5ad":       ("3f63935d-f0e3-40c1-bd0a-dc51a18ded91",  406_730),
    "iha_cd4t.h5ad":       ("21242fc7-faf3-41a9-a7d0-b3689b381cf0",  743_615),
}
# Compte de l'atlas entier, annonce par la meme API. La partition est verifiee
# contre ce nombre, pas contre une somme recopiee a la main.
CELLULES_ATLAS = 1_821_725


def main() -> int:
    somme = sum(n for _, n in LIGNAGES.values())
    if somme != CELLULES_ATLAS:
        die(f"les sept lignages somment a {somme:,} cellules et l'atlas en "
            f"annonce {CELLULES_ATLAS:,} : ce ne serait plus une partition, "
            f"donc le choix des fichiers deviendrait une selection a justifier")

    DOSSIER.mkdir(parents=True, exist_ok=True)
    registre = {"collection": COLLECTION, "doi": DOI,
                "cellules_annoncees_atlas": CELLULES_ATLAS,
                "partition_verifiee": True, "fichiers": {}}

    import h5py
    for nom, (ident, n_cell) in LIGNAGES.items():
        chemin = download(BASE + ident + ".h5ad", DOSSIER / nom)
        record_checksum(chemin)
        with h5py.File(chemin, "r") as f:
            forme = [int(v) for v in f["X"].attrs["shape"]]
            citation = f["uns/citation"][()].decode()
            titre = f["uns/title"][()].decode()
            schema = f["uns/schema_version"][()].decode()
        if forme[0] != n_cell:
            die(f"{nom} : {forme[0]:,} cellules dans le fichier, {n_cell:,} "
                f"annoncees par l'API. Le compte qui fonde la partition est "
                f"faux : on ne poursuit pas.")
        registre["fichiers"][nom] = {
            "dataset_id": ident, "titre": titre, "schema_cellxgene": schema,
            "n_cellules": forme[0], "n_genes": forme[1],
            "octets": chemin.stat().st_size, "sha256": sha256(chemin),
            "citation": citation,
        }
        print(f"  [ok  ] {nom:<22} {forme[0]:>9,} x {forme[1]:>6}  {titre}")

    genes = {v["n_genes"] for v in registre["fichiers"].values()}
    if len(genes) != 1:
        die(f"les lignages n'ont pas le meme univers de genes : {sorted(genes)}. "
            f"Un univers commun ne serait plus derivable sans choix arbitraire.")
    registre["n_genes_commun"] = genes.pop()

    (DOSSIER / "provenance06.json").write_text(
        json.dumps(registre, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nEcrit : {DOSSIER / 'provenance06.json'}")
    print(f"{sum(v['n_cellules'] for v in registre['fichiers'].values()):,} "
          f"cellules, {registre['n_genes_commun']:,} genes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
