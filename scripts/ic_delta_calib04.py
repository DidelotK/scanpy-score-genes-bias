"""Intervalles reechantillonnes de Delta, aux deux niveaux, pour la calibration 04.

CE QUE CE SCRIPT REPARE. `calib_artefact04.py` publie un champ
`erreur_type_mc_mediane` dont le nom annonce l'incertitude du Delta median et
dont le calcul rend tout autre chose : la **mediane des erreurs types par tissu
de la ponderation A seule**. Trois grandeurs differentes portaient un seul nom.
Verifie sur `k30_s0` : champ publie 0,003622, qui est exactement median(SE_A) ;
median(SE_B) vaut 0,003707 et n'entre nulle part ; l'erreur type par tissu de
`ecart_abs` vaut 0,005123.

Et le correctif n'est pas de renommer le champ. La section 7 du
pre-enregistrement demandait autre chose, avant tout resultat : « Toute
statistique agregee sur les 49 tissus sera accompagnee d'un intervalle
reechantillonne a deux niveaux : par tissu, et par grappe anatomique (29
unites), comme `ic_grille_cprime.py` l'a fait pour l'analyse 03. Le second est
le chiffre a citer. » Delta est une statistique agregee sur les 49 tissus, et
elle n'avait pas cet intervalle. On le produit ici, avec le dispositif de
`ic_grille_cprime.py` repris tel quel.

L'INTERVALLE REPOND A LA QUESTION, PAS L'ERREUR TYPE. L'amendement affirmait
« Delta est strictement positif pour les 50 listes, au minimum a 2,46 erreurs
types ». Ce 2,46 etait pris sur le Delta **par tissu** alors que la regle
imposait la grappe, et divise par un denominateur qui ne mesurait pas ce que son
nom disait. Ce script etablit a la place combien de listes ont un intervalle a
95 % qui exclut zero, aux deux niveaux. C'est la forme verifiable de la meme
affirmation, et elle peut la dementir.

LIMITE A DIRE. Les erreurs types et les Delta par tissu ne vivent que dans les
points de reprise par liste (`results/gtex/calib04_par_liste*/`), qui sont
gitignores parce que volumineux : le JSON agrege, lui, retire `par_tissu`. Les
chiffres produits ici sont donc commites, mais leurs entrees ne sont pas dans la
piste d'audit. Elles sont regenerables par un nouveau run de la calibration.

Usage : .venv/Scripts/python.exe -I scripts/ic_delta_calib04.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import json

import numpy as np
import pandas as pd

from analyze_gtex import GTEX, OUT
from calib_structure04 import grappe
from common import die

N_BOOT, GRAINE = 10_000, 0
TIRAGES = {0: ("calib_artefact04.json", "calib04_par_liste"),
           1: ("calib_artefact04_g1.json", "calib04_par_liste_g1")}


def ic(valeurs: np.ndarray) -> list[float]:
    return [float(np.quantile(valeurs, 0.025)),
            float(np.quantile(valeurs, 0.975))]


def tire(n: int, groupes: list | None, rng: np.random.Generator) -> np.ndarray:
    """Un tirage : par tissu si groupes est None, sinon par grappe entiere."""
    if groupes is None:
        return rng.integers(0, n, n)
    cles = sorted(set(groupes))
    idx = []
    for i in rng.integers(0, len(cles), len(cles)):
        idx.extend(np.flatnonzero(np.array(groupes) == cles[i]))
    return np.array(idx, dtype=int)


def une_liste(par_tissu: dict, noms_grappes: dict) -> dict:
    """Intervalles de la mediane de l'ecart, par tissu et par grappe."""
    slugs = sorted(par_tissu)
    ecarts = np.array([par_tissu[s]["ecart_abs"] for s in slugs])
    groupes = [noms_grappes[s] for s in slugs]
    sa = np.array([par_tissu[s]["A_scanpy_bin"]["erreur_type"] for s in slugs])
    sb = np.array([par_tissu[s]["B_pr4373_gene"]["erreur_type"] for s in slugs])

    out = {
        "n_tissus": len(slugs),
        "n_grappes": len(set(groupes)),
        # Les trois grandeurs que l'ancien champ confondait, nommees chacune.
        "mediane_erreur_type_mc_de_A_seule": float(np.median(sa)),
        "mediane_erreur_type_mc_de_B_seule": float(np.median(sb)),
        "mediane_erreur_type_mc_de_l_ecart_par_tissu":
            float(np.median(np.sqrt(sa ** 2 + sb ** 2))),
    }
    for libelle, groupage in (("par_tissu", None), ("par_grappe", groupes)):
        rng = np.random.default_rng(GRAINE)
        if groupage is None:
            tirs = np.array([np.median(ecarts[tire(len(slugs), None, rng)])
                             for _ in range(N_BOOT)])
        else:
            # La statistique affichee est la mediane des medianes de grappe : c'est
            # elle qu'on reechantillonne. Jusqu'au 2026-12-22 on tirait des grappes
            # puis on prenait la mediane de leurs TISSUS mis en commun, soit un
            # intervalle qui ne portait pas sur le chiffre qu'il accompagnait.
            meds = np.array([np.median(ecarts[np.array(groupes) == c])
                             for c in sorted(set(groupes))])
            tirs = np.median(meds[rng.integers(0, len(meds), (N_BOOT, len(meds)))],
                             axis=1)
        bas, haut = ic(tirs)
        out[libelle] = {
            "mediane": float(np.median(ecarts)) if groupage is None else float(
                np.median([np.median(ecarts[np.array(groupes) == c])
                           for c in sorted(set(groupes))])),
            "ic95": [bas, haut],
            "exclut_zero": bool(bas > 0),
            "erreur_type_bootstrap": float(tirs.std(ddof=1)),
        }
    return out


def main() -> int:
    samples = pd.read_csv(GTEX / "samples.csv")
    noms_grappes = {
        r["tissue_slug"]: grappe(r["tissue"])
        for _, r in samples.drop_duplicates("tissue_slug").iterrows()}

    sortie = {
        "nature": "intervalles reechantillonnes de Delta ; aucun score refait, "
                  "aucun seuil fixe ici",
        "n_bootstrap": N_BOOT, "graine": GRAINE,
        "regle_invoquee": "section 7 du pre-enregistrement : deux niveaux, le "
                          "second est le chiffre a citer",
        "remplace": "le champ erreur_type_mc_mediane, dont le nom annoncait "
                    "l'incertitude du Delta median et dont le calcul rendait la "
                    "mediane des erreurs types par tissu de la ponderation A "
                    "seule",
        "limite": "les Delta par tissu ne vivent que dans les points de reprise, "
                  "gitignores : les chiffres ci-dessous sont commites, leurs "
                  "entrees non, mais elles sont regenerables",
        "tirages": {},
    }

    for graine, (fichier, dossier) in TIRAGES.items():
        agrege = OUT / fichier
        ckpt = OUT / dossier
        if not agrege.exists():
            die(f"{fichier} absent : rien a confronter")
        if not ckpt.exists():
            die(f"{dossier}/ absent : les Delta par tissu n'y sont pas, et un "
                f"intervalle qui ne peut pas etre calcule n'est pas publie "
                f"approximativement")
        deja = {x["id"]: x for x in
                json.loads(agrege.read_text(encoding="utf-8"))["listes"]}

        lignes = []
        for ident, ligne in deja.items():
            if ligne.get("ecartee"):
                lignes.append({"id": ident, "k": ligne["k"], "ecartee": True})
                continue
            f = ckpt / f"{ident}.json"
            if not f.exists():
                die(f"point de reprise {f.name} absent : la liste {ident} est "
                    f"dans le JSON agrege mais ses Delta par tissu ne sont nulle "
                    f"part")
            pt = json.loads(f.read_text(encoding="utf-8"))["par_tissu"]
            bloc = une_liste(pt, noms_grappes)
            # Le bootstrap doit retrouver la mediane deja publiee, sinon il ne
            # porte pas sur la meme liste.
            for niveau, champ in (("par_tissu", "delta_median_par_tissu"),
                                  ("par_grappe", "delta_median_par_grappe")):
                if abs(bloc[niveau]["mediane"] - ligne[champ]) > 1e-12:
                    die(f"{ident} : mediane {niveau} recalculee "
                        f"{bloc[niveau]['mediane']:.12f} contre "
                        f"{ligne[champ]:.12f} dans le JSON agrege")
            bloc.update(id=ident, k=ligne["k"], ecartee=False,
                        non_aveugle="senmayo" in ident)
            lignes.append(bloc)

        testees = [l for l in lignes if not l.get("ecartee")
                   and not l.get("non_aveugle")]
        sortie["tirages"][str(graine)] = {
            "fichier_confronte": fichier,
            "n_listes": len(lignes),
            "n_listes_testees": len(testees),
            "n_ic95_excluant_zero_par_tissu":
                sum(l["par_tissu"]["exclut_zero"] for l in testees),
            "n_ic95_excluant_zero_par_grappe":
                sum(l["par_grappe"]["exclut_zero"] for l in testees),
            "listes": lignes,
        }
        b = sortie["tirages"][str(graine)]
        print(f"graine {graine} : {b['n_listes_testees']} listes testees | "
              f"IC95 excluant zero : "
              f"{b['n_ic95_excluant_zero_par_tissu']} par tissu, "
              f"{b['n_ic95_excluant_zero_par_grappe']} par grappe")
        for l in testees:
            if not l["par_grappe"]["exclut_zero"]:
                print(f"   n'exclut pas zero par grappe : {l['id']} "
                      f"(mediane {l['par_grappe']['mediane']:+.4f}, "
                      f"IC [{l['par_grappe']['ic95'][0]:+.4f} ; "
                      f"{l['par_grappe']['ic95'][1]:+.4f}])")

    dest = OUT / "ic_delta_calib04.json"
    dest.write_text(json.dumps(sortie, indent=2, ensure_ascii=False),
                    encoding="utf-8")
    print(f"\nEcrit : {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
