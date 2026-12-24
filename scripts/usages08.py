"""Analyse 08 : combien de travaux publies contiennent ces chaines ?

QUESTION-08.md. On lit `hitCount` de l'API publique d'Europe PMC pour une liste
de requetes FIGEE dans le pre-enregistrement, section 4. Rien n'est ecrit sur
l'API : ce sont des lectures.

Client automatise generique : aucune donnee personnelle n'est transmise.

Le compte recense des DOCUMENTS DONT LE TEXTE INDEXE CONTIENT UNE CHAINE, pas
des travaux qui emploient la fonction, et c'est une borne inferieure -- Europe
PMC n'indexe le texte integral que de l'acces ouvert. C'est ecrit en section 3
du pre-enregistrement et repete dans le rapport.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/usages08.py
    .venv\\Scripts\\python.exe -I scripts/usages08.py --sans-github
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import datetime
import json
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request

RACINE = _Path(__file__).resolve().parent.parent
SORTIE = RACINE / "results" / "usages08.json"

API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
AGENT = "bench-recherche-bio/1.0 (generic automated client)"
PAUSE = 1.0                      # une requete par seconde, pas davantage

# Les requetes de QUESTION-08.md section 4, dans l'ordre, telles quelles.
REQUETES = {
    "score_genes": '"score_genes"',
    "score_genes_et_scanpy": '"score_genes" AND "scanpy"',
    "score_genes_cell_cycle": '"score_genes_cell_cycle"',
    "score_genes_cell_cycle_et_scanpy": '"score_genes_cell_cycle" AND "scanpy"',
    "scanpy": '"scanpy"',
    "AddModuleScore": '"AddModuleScore"',
    "AddModuleScore_et_Seurat": '"AddModuleScore" AND "Seurat"',
    "CellCycleScoring": '"CellCycleScoring"',
    "AUCell": '"AUCell"',
    "UCell": '"UCell"',
    "singscore": '"singscore"',
}
REQUETE_PAR_ANNEE = "score_genes_et_scanpy"
ANNEES = list(range(2022, datetime.date.today().year + 1))

CODE_GITHUB = "score_genes_cell_cycle language:python"


def interroge(requete: str) -> dict:
    """hitCount et version de l'API pour une requete. Echoue bruyamment."""
    url = API + "?" + urllib.parse.urlencode(
        {"query": requete, "format": "json", "pageSize": 1,
         "resultType": "idlist"})
    demande = urllib.request.Request(url, headers={"User-Agent": AGENT})
    try:
        with urllib.request.urlopen(demande, timeout=60) as r:
            d = json.loads(r.read().decode("utf-8"))
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
        raise SystemExit(
            f"ARRET : la requete « {requete} » n'a pas abouti "
            f"({type(exc).__name__}: {exc}). Un recensement qui ne peut pas "
            f"compter s'arrete, il ne rend pas zero.") from exc
    if "hitCount" not in d:
        raise SystemExit(f"ARRET : pas de hitCount pour « {requete} » : "
                         f"{sorted(d)}")
    if d.get("request", {}).get("queryString") != requete:
        raise SystemExit(
            f"ARRET : l'API dit avoir execute "
            f"{d.get('request', {}).get('queryString')!r} au lieu de "
            f"{requete!r} ; on ne compte pas une requete qu'on n'a pas posee")
    return {"requete": requete, "hitCount": int(d["hitCount"]),
            "version_api": d.get("version")}


def code_github(requete: str) -> dict:
    """Compte de la recherche de code GitHub, population DIFFERENTE.

    Passe par le client `gh` deja authentifie. Facultatif : sans compte GitHub
    la mesure n'est pas reproductible, et le dire vaut mieux que l'omettre.
    """
    try:
        p = subprocess.run(
            ["gh", "api", "-X", "GET", "search/code", "-f", f"q={requete}",
             "--jq", ".total_count"],
            capture_output=True, text=True, timeout=120, check=True)
    except (OSError, subprocess.SubprocessError) as exc:
        return {"requete": requete, "total_count": None,
                "a_tourne": False,
                "motif": f"{type(exc).__name__}: {exc}"}
    return {"requete": requete, "total_count": int(p.stdout.strip()),
            "a_tourne": True,
            "note": "fichiers de code, PAS des publications ; demande un "
                    "compte GitHub, donc non reproductible sans compte"}


def main() -> int:
    sans_github = "--sans-github" in _sys.argv
    aujourdhui = datetime.date.today().isoformat()
    print(f"Europe PMC, {len(REQUETES)} requetes figees dans QUESTION-08.md\n")

    recensement, versions = {}, set()
    for nom, requete in REQUETES.items():
        d = interroge(requete)
        recensement[nom] = d
        versions.add(d["version_api"])
        print(f"  {nom:<34} {d['hitCount']:>7}")
        time.sleep(PAUSE)

    print(f"\npar annee, requete « {REQUETES[REQUETE_PAR_ANNEE]} »")
    par_annee = {}
    for an in ANNEES:
        d = interroge(f"{REQUETES[REQUETE_PAR_ANNEE]} AND PUB_YEAR:{an}")
        par_annee[str(an)] = d["hitCount"]
        print(f"  {an} {d['hitCount']:>5}")
        time.sleep(PAUSE)

    if len(versions) != 1:
        raise SystemExit(f"ARRET : l'API a repondu avec plusieurs versions "
                         f"{sorted(versions)} pendant le recensement ; les "
                         f"comptes ne sont pas comparables entre eux")

    sortie = {
        "nature": "analyse 08 ; recensement de chaines, regles de QUESTION-08.md",
        "date": aujourdhui,
        "source": API,
        "version_api": versions.pop(),
        "ce_que_ce_n_est_pas": (
            "un compte de travaux employant la fonction : on compte des "
            "documents dont le texte indexe contient une chaine, et c'est une "
            "borne inferieure, Europe PMC n'indexant le texte integral que de "
            "l'acces ouvert"),
        "part_de_faux_positifs": "inconnue, non estimee, non echantillonnee",
        "recensement": recensement,
        "par_annee": {"requete": REQUETES[REQUETE_PAR_ANNEE],
                      "comptes": par_annee},
    }
    sortie["derives"] = {
        "part_de_scanpy_citant_score_genes":
            recensement["score_genes_et_scanpy"]["hitCount"]
            / recensement["scanpy"]["hitCount"],
        "rapport_AddModuleScore_sur_score_genes":
            recensement["AddModuleScore_et_Seurat"]["hitCount"]
            / recensement["score_genes_et_scanpy"]["hitCount"],
        "rapport_CellCycleScoring_sur_score_genes_cell_cycle":
            recensement["CellCycleScoring"]["hitCount"]
            / recensement["score_genes_cell_cycle_et_scanpy"]["hitCount"],
        "part_de_score_genes_hors_contexte_scanpy":
            1 - recensement["score_genes_et_scanpy"]["hitCount"]
            / recensement["score_genes"]["hitCount"],
    }
    sortie["github"] = ({"a_tourne": False, "motif": "--sans-github"}
                        if sans_github else code_github(CODE_GITHUB))

    SORTIE.write_text(json.dumps(sortie, indent=1, ensure_ascii=False),
                      encoding="utf-8")
    print(f"\necrit {SORTIE.name} ({aujourdhui})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
