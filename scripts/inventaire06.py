"""Analyse 06, etape 0 : inventaire du jeu de cellules uniques.

CE QUE CE SCRIPT MESURE, ET POURQUOI C'EST LEGITIME AVANT LE PRE-ENREGISTREMENT
------------------------------------------------------------------------------
Il ne produit QUE des effectifs : nombre de cellules, de types cellulaires, de
donneurs, distribution des ages, et taille de l'univers de genes selon
plusieurs regles de detection candidates. Aucun `W`, aucun `Delta`, aucune
p-value, aucune classe d'abondance, aucun taux de zeros.

Cette etape a un precedent explicite dans le depot : la phase `population` de
l'analyse 05 a tourne avant le commit de `QUESTION-05.md`, pour verifier que
chaque signature avait assez de comparables, et la section 2 du
pre-enregistrement le declare. Le principe est le meme : on ne fixe pas des
regles qu'on n'a pas verifie pouvoir appliquer. L'analyse 04 a paye cette
lecon -- six signatures sur treize se sont revelees ineprouvables APRES que
H2 ait ete fixee, et c'etait calculable le jour meme.

Ce que l'inventaire NE mesure pas, deliberement : le taux de zeros par unite et
le nombre de classes d'abondance occupees. Les deux sont sous hypothese (S4), et
les regarder avant de fixer son seuil serait exactement la faute que la section
10 de QUESTION-04.md interdit. Seule la TAILLE de l'univers de genes est
mesuree, parce que sans elle on ne sait pas si l'analyse peut tourner du tout.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/inventaire06.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import json

import h5py
import numpy as np

from common import die
from download_iha06 import DOSSIER, LIGNAGES

OUT = _Path(__file__).resolve().parent.parent / "results" / "sc06"

# Regles de detection candidates, a departager dans QUESTION-06.md.
# « detecte » = compte brut non nul. La regle du depot pour le bulk
# (MIN_DETECTED_FRAC = 0,20) est l'une d'elles, pour voir ce qu'elle donne ici.
REGLES = {"min_3_cellules": ("cellules", 3), "min_1pct": ("fraction", 0.01),
          "min_5pct": ("fraction", 0.05), "min_20pct_regle_bulk": ("fraction", 0.20)}


def lit_categorie(f, chemin: str) -> np.ndarray:
    """Valeurs d'une colonne obs categorielle, en texte."""
    g = f[chemin]
    if isinstance(g, h5py.Group):              # groupe => categorielle
        cats = [x.decode() if isinstance(x, bytes) else str(x)
                for x in g["categories"][:]]
        return np.asarray(cats, dtype=object)[g["codes"][:]]
    return np.asarray([x.decode() if isinstance(x, bytes) else str(x)
                       for x in g[:]], dtype=object)


def main() -> int:
    prov = DOSSIER / "provenance06.json"
    if not prov.exists():
        die("provenance06.json absent : lancer download_iha06.py. Un inventaire "
            "qui ne peut pas attester sa source echoue.")
    registre = json.loads(prov.read_text(encoding="utf-8"))

    OUT.mkdir(parents=True, exist_ok=True)
    n_genes = registre["n_genes_commun"]
    # Nombre de cellules ou chaque gene est detecte, cumule sur les sept lignages.
    detecte = np.zeros(n_genes, dtype=np.int64)
    symboles_ref = None
    par_type: dict[str, dict] = {}
    n_cellules_total = 0
    ages_tous: list[np.ndarray] = []
    donneurs_tous: set[str] = set()

    for nom in LIGNAGES:
        chemin = DOSSIER / nom
        if not chemin.exists():
            die(f"{chemin} absent : lancer download_iha06.py")
        with h5py.File(chemin, "r") as f:
            symboles = np.asarray(
                [x.decode() if isinstance(x, bytes) else str(x)
                 for x in f["var/gene_symbols"][:]], dtype=object)
            if symboles_ref is None:
                symboles_ref = symboles
            elif not np.array_equal(symboles, symboles_ref):
                die(f"{nom} : l'ordre des genes differe du premier lignage. "
                    f"L'univers commun ne serait plus un simple index partage.")

            types = lit_categorie(f, "obs/cell_type")
            donneurs = lit_categorie(f, "obs/donor_id")
            ages = f["obs/sample.subjectAgeAtDraw"][:].astype(np.int64)
            n = len(types)
            n_cellules_total += n
            ages_tous.append(ages)
            donneurs_tous.update(donneurs.tolist())

            # Detection par gene : compte des cellules a valeur non nulle dans
            # raw.X (comptes bruts), lu par morceaux pour ne pas tout charger.
            ind = f["raw/X/indices"]
            ptr = f["raw/X/indptr"][:]
            pas = 200_000
            for s in range(0, n, pas):
                e = min(s + pas, n)
                bloc = ind[ptr[s]:ptr[e]]
                detecte += np.bincount(bloc, minlength=n_genes)

            for t in np.unique(types):
                m = types == t
                fiche = par_type.setdefault(t, {
                    "n_cellules": 0, "donneurs": set(), "ages": [],
                    "lignages": []})
                fiche["n_cellules"] += int(m.sum())
                fiche["donneurs"].update(donneurs[m].tolist())
                fiche["ages"].append(ages[m])
                fiche["lignages"].append(nom)
        print(f"  lu {nom:<22} {n:>9,} cellules", flush=True)

    if n_cellules_total != registre["cellules_annoncees_atlas"]:
        die(f"{n_cellules_total:,} cellules lues contre "
            f"{registre['cellules_annoncees_atlas']:,} attendues")

    ages_tous_c = np.concatenate(ages_tous)
    univers = {}
    for cle, (mode, seuil) in REGLES.items():
        s = seuil if mode == "cellules" else seuil * n_cellules_total
        univers[cle] = {"regle": f"{mode} >= {seuil}",
                        "n_genes": int((detecte >= s).sum())}

    types_sortie = {}
    for t, fiche in sorted(par_type.items(), key=lambda kv: -kv[1]["n_cellules"]):
        a = np.concatenate(fiche["ages"])
        types_sortie[t] = {
            "n_cellules": fiche["n_cellules"],
            "n_donneurs": len(fiche["donneurs"]),
            "lignages": sorted(set(fiche["lignages"])),
            "age_min": int(a.min()), "age_max": int(a.max()),
            "age_median": float(np.median(a)),
            "n_ages_distincts": int(len(np.unique(a))),
        }

    sortie = {
        "nature": "inventaire : effectifs seuls, aucun W, aucun Delta, "
                  "aucune p-value, aucune classe d'abondance, aucun taux de zeros",
        "source": {"collection": registre["collection"], "doi": registre["doi"]},
        "n_cellules": n_cellules_total, "n_genes_annotes": n_genes,
        "n_donneurs": len(donneurs_tous), "n_types_cellulaires": len(par_type),
        "age": {"min": int(ages_tous_c.min()), "max": int(ages_tous_c.max()),
                "median": float(np.median(ages_tous_c)),
                "n_distincts": int(len(np.unique(ages_tous_c))),
                "quantiles": {str(q): float(np.quantile(ages_tous_c, q))
                              for q in (0, .1, .25, .5, .75, .9, 1)},
                "histogramme_par_decennie": {
                    str(d): int(((ages_tous_c // 10) == d).sum())
                    for d in np.unique(ages_tous_c // 10)}},
        "univers_de_genes_par_regle": univers,
        "par_type_cellulaire": types_sortie,
    }
    (OUT / "inventaire06.json").write_text(
        json.dumps(sortie, indent=2, ensure_ascii=False), encoding="utf-8")
    # Le compte de detection par gene est persiste pour que la construction des
    # unites n'ait pas a relire les 15 Gio. C'est un effectif, pas une mesure.
    np.savez_compressed(OUT / "detection06.npz", detecte=detecte,
                        symboles=symboles_ref.astype("U"),
                        n_cellules=np.int64(n_cellules_total))

    print(f"\n{n_cellules_total:,} cellules, {len(donneurs_tous)} donneurs, "
          f"{len(par_type)} types cellulaires")
    print(f"ages {ages_tous_c.min()} a {ages_tous_c.max()}, "
          f"{len(np.unique(ages_tous_c))} valeurs distinctes")
    for cle, v in univers.items():
        print(f"  univers {cle:<24} {v['n_genes']:>6} genes")
    print(f"\nEcrit : {OUT / 'inventaire06.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
