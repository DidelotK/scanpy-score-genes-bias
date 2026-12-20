"""Telecharge les signatures publiees de l'analyse 04 depuis MSigDB.

Reprend le dispositif de `download_senmayo.py` sans le modifier : une source
versionnee par signature, identifiant systematique, PMID, source exacte et somme
de controle consignes. **Aucune composition de liste n'est ecrite a la main**,
ni reprise d'un resume, d'une page secondaire ou de ma propre description : le
seul contenu retenu est celui du JSON renvoye par MSigDB.

Ce script ne score rien. Il ne lit ni GTEx, ni un age, ni un resultat.

LIMITE DE SELECTION, declaree avant le premier telechargement
-------------------------------------------------------------
MSigDB n'expose pas d'enumeration mecanique de ses noms de jeux : la page de
recherche est une coquille JavaScript (4 425 octets, aucun nom dedans) et les
fichiers de collection complets demandent un compte, ce que les interdits du
pre-enregistrement excluent. La liste CANDIDATS ci-dessous est donc un
**echantillon de convenance** de noms connus de moi, pas un recensement
exhaustif des signatures de senescence ou de vieillissement de MSigDB. C'est une
limite du travail et elle sera ecrite comme telle dans le rapport.

Ce qui protege malgre tout contre le choix apres coup : la liste est ecrite et
commitee **avant** le premier telechargement et avant tout score, et aucun nom
n'y sera ajoute ensuite. Une signature qui echoue aux regles d'inclusion est
**comptee et dite**, jamais remplacee par une autre.

REGLES D'INCLUSION, fixees ici
------------------------------
1. MSigDB renvoie un JSON contenant une liste `geneSymbols` non vide.
2. Le jeu porte un `systematicName` **et** au moins un de `pmid` /
   `exactSource` : sans provenance tracable, il est ecarte.
3. Apres intersection avec l'univers commun aux 49 tissus GTEx (25 474 genes),
   la taille est comprise entre 20 et 600 genes. La grille de calibration couvre
   30 a 500 ; 20-600 en autorise les bords, au-dela l'extrapolation n'est pas
   couverte. Cette regle est appliquee par `score_signatures04.py`, qui est le
   seul a connaitre l'univers GTEx : ce script-ci enregistre la taille brute.
4. `SAUL_SEN_MAYO` n'est pas dans les candidats : l'analyse 03 me l'a deja fait
   voir, elle sert de repere non aveugle et jamais de test (section 5 du
   pre-enregistrement).
5. Les variantes UP et DN sont gardees toutes les deux : `W` ne depend pas du
   sens de regulation.

Usage : .venv/Scripts/python.exe -I scripts/download_signatures04.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import json
import urllib.error

from common import DATA, download, record_checksum, die

URL = ("https://www.gsea-msigdb.org/gsea/msigdb/download_geneset.jsp"
       "?geneSetName={nom}&fileType=json")

# Ecrite et commitee AVANT le premier telechargement. Aucun ajout apres coup.
CANDIDATS = [
    "FRIDMAN_SENESCENCE_UP",
    "FRIDMAN_SENESCENCE_DN",
    "REACTOME_CELLULAR_SENESCENCE",
    "REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP",
    "REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE",
    "REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE",
    "REACTOME_ONCOGENE_INDUCED_SENESCENCE",
    "GOBP_CELLULAR_SENESCENCE",
    "GOBP_REPLICATIVE_SENESCENCE",
    "GOBP_AGING",
    "GOBP_CELL_AGING",
    "WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER",
    "KAMMINGA_SENESCENCE",
    "TANG_SENESCENCE_TP53_TARGETS_UP",
    "TANG_SENESCENCE_TP53_TARGETS_DN",
    "COURTOIS_SENESCENCE_TRIGGERS",
    "DEMAGALHAES_AGING_UP",
    "DEMAGALHAES_AGING_DN",
    "LY_AGING_OLD_UP",
    "LY_AGING_PREMATURE_DN",
]

DOSSIER = DATA / "signatures04"


def une_signature(nom: str) -> dict:
    """Telecharge un jeu et en extrait la provenance. Ne juge pas la taille."""
    brut = DOSSIER / f"{nom}.json"
    try:
        download(URL.format(nom=nom), brut)
    except (urllib.error.HTTPError, urllib.error.URLError, RuntimeError) as e:
        return {"nom": nom, "retenue": False,
                "motif_exclusion": f"telechargement impossible : {e}"}
    record_checksum(brut)

    try:
        charge = json.loads(brut.read_text(encoding="utf-8"))
    except json.JSONDecodeError as e:
        return {"nom": nom, "retenue": False,
                "motif_exclusion": f"reponse illisible : {e}"}
    if nom not in charge:
        return {"nom": nom, "retenue": False,
                "motif_exclusion": "cle absente de la reponse MSigDB"}

    e = charge[nom]
    genes = sorted(set(e.get("geneSymbols") or []))
    syst = e.get("systematicName")
    pmid, source = e.get("pmid"), e.get("exactSource")

    # Regle 1 et 2. Le garde-fou echoue quand il ne peut pas verifier la
    # provenance ; il ne retient pas le jeu "en attendant".
    if not genes:
        return {"nom": nom, "retenue": False,
                "motif_exclusion": "liste de genes vide"}
    if not syst:
        return {"nom": nom, "retenue": False,
                "motif_exclusion": "pas d'identifiant systematique"}
    if not (pmid or source):
        return {"nom": nom, "retenue": False,
                "motif_exclusion": "ni PMID ni source exacte"}

    return {"nom": nom, "retenue": True, "identifiant_systematique": syst,
            "pmid": pmid or None, "source_exacte": source or None,
            "url": URL.format(nom=nom), "n_genes_msigdb": len(genes),
            "genes": genes}


def main() -> int:
    DOSSIER.mkdir(parents=True, exist_ok=True)
    fiches = [une_signature(nom) for nom in CANDIDATS]

    retenues = [f for f in fiches if f["retenue"]]
    exclues = [f for f in fiches if not f["retenue"]]
    if not retenues:
        die("aucune signature sourcable : rien a scorer, et ce n'est pas un "
            "resultat a contourner")

    sortie = {
        "nature": "provenance seule : aucun score, aucun age, aucun seuil",
        "limite_de_selection": (
            "echantillon de convenance de noms MSigDB, pas un recensement "
            "exhaustif : MSigDB n'expose pas d'enumeration mecanique sans "
            "compte, et les interdits du pre-enregistrement excluent d'en creer "
            "un. Liste commitee avant le premier telechargement."
        ),
        "repere_non_aveugle_exclu_des_candidats": "SAUL_SEN_MAYO",
        "n_candidats": len(CANDIDATS),
        "n_retenues": len(retenues),
        "n_exclues": len(exclues),
        "exclusions": [{k: v for k, v in f.items() if k != "genes"}
                       for f in exclues],
        "signatures": retenues,
    }
    dest = DOSSIER / "provenance04.json"
    dest.write_text(json.dumps(sortie, indent=2, ensure_ascii=False),
                    encoding="utf-8")

    print(f"\n{len(retenues)}/{len(CANDIDATS)} signatures sourcees -> {dest}")
    for f in retenues:
        print(f"  {f['nom']:<58} {f['n_genes_msigdb']:>4} genes  "
              f"{f['identifiant_systematique']}  PMID {f['pmid']}")
    for f in exclues:
        print(f"  ECARTEE {f['nom']:<50} {f['motif_exclusion']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
