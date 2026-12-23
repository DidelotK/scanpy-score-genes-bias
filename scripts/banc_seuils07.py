"""Banc d'essai de l'analyse 07, lance AVANT le commit de QUESTION-07.md.

Il importe les fonctions qui decideront -- pas une recopie -- et verifie que
les TROIS branches de chacune des quatre regles sont atteignables. Une regle
dont une branche ne peut pas se produire n'est pas une regle.

Il verifie aussi deux choses qu'un resultat ne montrerait pas :
  - que W vaut ce que la formule dit, sur un cas calcule a la main ;
  - que le reechantillonnage groupe par JEU DE GENES et non par comparaison.
    Une erreur de groupement fabriquerait des intervalles etroits et resterait
    invisible dans la sortie.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/banc_seuils07.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import numpy as np

import regle07 as R

ECHECS: list[str] = []


def exige(condition: bool, quoi: str) -> None:
    if not condition:
        ECHECS.append(quoi)


def branches_h1_h3_h4() -> None:
    """H1, H3 et H4 passent toutes par verdict_borne_haute."""
    exige(R.verdict_borne_haute((0.75, 0.90), 0.70, 0.60) == "atteinte",
          "H1 : un IC au-dessus de 0,70 doit etre atteinte")
    exige(R.verdict_borne_haute((0.30, 0.55), 0.70, 0.60) == "rejetee",
          "H1 : un IC sous 0,60 doit etre rejetee")
    exige(R.verdict_borne_haute((0.50, 0.80), 0.70, 0.60) == "indeterminee",
          "H1 : un IC a cheval doit etre indeterminee")

    exige(R.verdict_borne_haute((0.01, 0.09), 0.0, 0.0) == "atteinte",
          "H3 : un IC entierement positif doit etre atteinte")
    exige(R.verdict_borne_haute((-0.09, -0.01), 0.0, 0.0) == "rejetee",
          "H3 : un IC entierement negatif doit etre rejetee")
    exige(R.verdict_borne_haute((-0.02, 0.05), 0.0, 0.0) == "indeterminee",
          "H3 : un IC qui enjambe 0 doit etre indeterminee")

    exige(R.verdict_borne_haute((0.85, 0.95), 0.80, 0.80) == "atteinte",
          "H4 : un IC au-dessus de 0,80 doit etre atteinte")
    exige(R.verdict_borne_haute((0.10, 0.40), 0.80, 0.80) == "rejetee",
          "H4 : un IC sous 0,80 doit etre rejetee")
    exige(R.verdict_borne_haute((0.70, 0.90), 0.80, 0.80) == "indeterminee",
          "H4 : un IC a cheval doit etre indeterminee")


def branches_h2() -> None:
    """H2 exige les DEUX : sensibilite haute ET part signalee basse."""
    exige(R.verdict_h2((0.85, 0.95), (0.20, 0.40)) == "atteinte",
          "H2 : sensible et econome doit etre atteinte")
    exige(R.verdict_h2((0.50, 0.70), (0.20, 0.40)) == "rejetee",
          "H2 : une sensibilite entierement sous 0,80 doit etre rejetee")
    exige(R.verdict_h2((0.85, 0.95), (0.60, 0.80)) == "rejetee",
          "H2 : une part signalee entierement au-dessus de 0,50 doit etre rejetee")
    exige(R.verdict_h2((0.75, 0.90), (0.20, 0.40)) == "indeterminee",
          "H2 : une sensibilite a cheval doit etre indeterminee")
    exige(R.verdict_h2((0.85, 0.95), (0.30, 0.60)) == "indeterminee",
          "H2 : une part signalee a cheval doit etre indeterminee")
    # le cas qui compte : attraper tout n'est pas reussir
    exige(R.verdict_h2((0.99, 1.00), (0.95, 1.00)) == "rejetee",
          "H2 : tout signaler doit etre rejetee, pas atteinte")


def w_calcule_a_la_main() -> None:
    """bins = [0,0,1,2], liste = genes 0,1,2 -> k=3, B=2, W = 1/6."""
    bins = np.array([0, 0, 1, 2])
    idx = np.array([0, 1, 2])
    attendu = 0.5 * (abs(2 / 3 - 1 / 2) + abs(1 / 3 - 1 / 2))
    obtenu = R.w_d_une_liste(bins, idx)
    exige(abs(obtenu - attendu) < 1e-12,
          f"W sur le cas a la main : {obtenu} au lieu de {attendu}")
    exige(R.classes_occupees(bins, idx) == 2,
          "B sur le cas a la main : 2 classes occupees")

    # une liste repartie exactement comme la ponderation par classe : W = 0
    bins2 = np.array([0, 1, 2, 3])
    exige(abs(R.w_d_une_liste(bins2, np.array([0, 1, 2, 3]))) < 1e-12,
          "W doit valoir 0 quand chaque classe occupee porte un gene")
    # une liste entiere dans une seule classe : W = 0 aussi, et c'est voulu
    exige(abs(R.w_d_une_liste(bins2, np.array([0, 0, 0]))) < 1e-12,
          "W doit valoir 0 quand la liste tient dans une seule classe")


def auroc_connue() -> None:
    """Separation parfaite, separation inverse, et absence de classe."""
    y = np.array([0, 0, 1, 1], dtype=bool)
    exige(abs(R.auroc(y, np.array([0.0, 0.1, 0.9, 1.0])) - 1.0) < 1e-12,
          "AUROC d'une separation parfaite doit valoir 1")
    exige(abs(R.auroc(y, np.array([1.0, 0.9, 0.1, 0.0])) - 0.0) < 1e-12,
          "AUROC d'une separation inverse doit valoir 0")
    exige(abs(R.auroc(y, np.array([1.0, 1.0, 1.0, 1.0])) - 0.5) < 1e-12,
          "AUROC de scores tous egaux doit valoir 0,5")
    exige(np.isnan(R.auroc(np.array([0, 0], dtype=bool), np.array([0.0, 1.0]))),
          "AUROC sans positif doit etre nan, jamais 0,5")


def seuil_atteint_sa_cible() -> None:
    """Le seuil rendu doit atteindre la sensibilite demandee, et pas plus bas."""
    rng = np.random.default_rng(1)
    w = rng.random(500)
    y = w > 0.5
    s = R.seuil_par_sensibilite(w, y, 0.90)
    sens, part = R.sensibilite_et_part(w, y, s)
    exige(sens >= 0.90 - 1e-9, f"sensibilite {sens:.3f} sous la cible 0,90")
    # un seuil plus haut doit faire tomber la sensibilite sous la cible :
    # c'est ce qui prouve qu'on a bien pris le PLUS GRAND seuil acceptable
    plus_haut = w[w > s]
    if len(plus_haut):
        sens2, _ = R.sensibilite_et_part(w, y, plus_haut.min())
        exige(sens2 < 0.90 + 1e-9,
              f"un seuil plus haut garde une sensibilite de {sens2:.3f} : "
              f"le seuil rendu n'etait pas le plus grand acceptable")
    exige(0.0 <= part <= 1.0, "la part signalee doit etre une proportion")


def reechantillonnage_groupe_par_jeu() -> None:
    """Un seul jeu de genes -> tous les tirages sont identiques.

    Si la fonction reechantillonnait les comparaisons, l'intervalle serait
    large ici. C'est le seul test qui distingue les deux.
    """
    noms = np.array(["A"] * 40)
    valeurs = np.arange(40, dtype=float)
    lo, hi = R.ic_par_jeu(noms, lambda i: valeurs[i].mean(), n_boot=200)
    exige(abs(hi - lo) < 1e-9,
          f"un seul jeu de genes doit donner un IC degenere, obtenu "
          f"[{lo:.4f} ; {hi:.4f}] : le reechantillonnage porte sur les "
          f"comparaisons et non sur les jeux")

    # deux jeux tres differents : l'intervalle doit, lui, etre large
    noms2 = np.array(["A"] * 20 + ["B"] * 20)
    v2 = np.array([0.0] * 20 + [1.0] * 20)
    lo2, hi2 = R.ic_par_jeu(noms2, lambda i: v2[i].mean(), n_boot=200)
    exige(hi2 - lo2 > 0.5,
          "deux jeux opposes doivent donner un IC large")


def parts_ne_coupent_pas_un_jeu() -> None:
    """Une meme liste ne doit jamais se trouver des deux cotes du decoupage."""
    noms = np.array([f"L{i // 7}" for i in range(140)])
    parts = R.parts_par_jeu(noms, n_parts=5)
    for nom in np.unique(noms):
        exige(len(np.unique(parts[noms == nom])) == 1,
              f"{nom} est coupe entre plusieurs parts : il y aurait fuite "
              f"entre apprentissage et mesure")
    exige(len(np.unique(parts)) == 5, "les cinq parts doivent etre peuplees")


def main() -> int:
    for epreuve in (branches_h1_h3_h4, branches_h2, w_calcule_a_la_main,
                    auroc_connue, seuil_atteint_sa_cible,
                    reechantillonnage_groupe_par_jeu,
                    parts_ne_coupent_pas_un_jeu):
        epreuve()
    if ECHECS:
        print(f"ECHEC : {len(ECHECS)} epreuve(s)")
        for e in ECHECS:
            print(f"  - {e}")
        return 1
    print("OK : les quatre regles ont leurs trois branches vivantes, W est "
          "juste sur un cas calcule a la main, et le reechantillonnage groupe "
          "bien par jeu de genes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
