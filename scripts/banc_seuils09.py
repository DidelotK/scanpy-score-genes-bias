"""Banc d'essai de l'analyse 09, lance AVANT le commit de QUESTION-09.md.

Il importe les fonctions qui decideront -- pas une recopie, et pour la bande
d'equivalence c'est meme la fonction de l'analyse 06 qui a rejete S5 -- et
verifie que les TROIS branches de chacune des quatre regles sont atteignables.
Une regle dont une branche ne peut pas se produire n'est pas une regle.

Il verifie aussi cinq choses qu'un resultat ne montrerait pas :
  - que W vaut ce que la formule dit, sur un cas calcule a la main ;
  - que les DEUX voies de calcul de W (par indices de genes, par comptes de
    classes) coincident : sans cela la distribution de reference de W et le W
    des jeux de genes ne mesureraient pas la meme quantite ;
  - que le tirage hypergeometrique des comptes rend la meme distribution de W
    que le tirage explicite de listes uniformes de l'analyse 04 ;
  - que le reechantillonnage groupe par JEU DE GENES (ou par unite) et non par
    observation -- une erreur de groupement fabriquerait des intervalles
    etroits et resterait invisible dans la sortie ;
  - que les garde-fous S'ARRETENT au lieu de rendre un chiffre : Delta <= 0
    dans un ajustement en log, liste vide, intervalle non formable.

Il imprime enfin, sous des lois declarees NON SOURCEES, la frequence des trois
issues de chaque regle, pour qu'on ne decouvre pas apres coup qu'une branche
est vivante mais rarissime.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/banc_seuils09.py
"""
from __future__ import annotations

import contextlib
import io
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import numpy as np

import regle09 as R
from calib_structure04 import w_des_listes

ROOT = _Path(__file__).resolve().parent.parent
SORTIE = ROOT / "results" / "banc_seuils09.json"
N_TIRAGES_LOIS = 200_000

ECHECS: list[str] = []


def exige(condition: bool, quoi: str) -> None:
    if not condition:
        ECHECS.append(quoi)


def s_arrete(appel) -> bool:
    """Vrai si l'appel s'arrete franchement (die) au lieu de rendre un chiffre."""
    err = io.StringIO()
    try:
        with contextlib.redirect_stderr(err):
            appel()
    except SystemExit:
        return True
    except Exception:
        return False
    return False


# ------------------------------------------------------------ les branches

def branches_c1() -> None:
    exige(R.verdict_c1((0.45, 0.70)) == "atteinte",
          "C1 : un IC au-dessus de 0,30 doit etre atteinte")
    exige(R.verdict_c1((-0.10, 0.05)) == "rejetee",
          "C1 : un IC sous 0,10 doit etre rejetee")
    exige(R.verdict_c1((-0.70, -0.40)) == "rejetee",
          "C1 : un IC franchement negatif doit etre rejetee, pas atteinte")
    exige(R.verdict_c1((0.20, 0.55)) == "indeterminee",
          "C1 : un IC a cheval doit etre indeterminee")


def branches_c2_et_c4() -> None:
    """Les deux passent par la bande de S5, importee de sc06."""
    exige(R.verdict_bande((0.85, 1.20), 40) == "atteinte",
          "C2 : un IC dans la bande doit etre atteinte")
    exige(R.verdict_bande((0.10, 0.40), 40) == "rejetee",
          "C2 : un IC entierement sous 0,75 doit etre rejetee")
    exige(R.verdict_bande((1.50, 2.00), 40) == "rejetee",
          "C2 : un IC entierement au-dessus de 1,333 doit etre rejetee")
    exige(R.verdict_bande((0.60, 1.10), 40) == "indeterminee",
          "C2 : un IC qui deborde la bande par le bas doit etre indeterminee")
    exige(R.verdict_bande((0.90, 1.60), 40) == "indeterminee",
          "C2 : un IC qui deborde la bande par le haut doit etre indeterminee")
    exige(R.verdict_bande((0.85, 1.20), R.N_MIN_JUGEABLES - 1) == "indeterminee",
          "C2 : trop peu de jeux jugeables doit etre indeterminee, meme avec "
          "un IC parfait")
    # C4 compte des UNITES, avec son propre plancher
    exige(R.verdict_bande((0.85, 1.20), R.N_MIN_UNITES,
                          R.N_MIN_UNITES) == "atteinte",
          "C4 : 15 unites jugeables et un IC dans la bande doit etre atteinte")
    exige(R.verdict_bande((0.85, 1.20), R.N_MIN_UNITES - 1,
                          R.N_MIN_UNITES) == "indeterminee",
          "C4 : moins de 15 unites jugeables doit etre indeterminee")
    exige(R.verdict_bande((0.10, 0.40), R.N_MIN_UNITES,
                          R.N_MIN_UNITES) == "rejetee",
          "C4 : un IC entierement sous la bande doit etre rejetee")
    exige(R.verdict_bande((1.50, 2.00), R.N_MIN_UNITES,
                          R.N_MIN_UNITES) == "rejetee",
          "C4 : un IC entierement au-dessus de la bande doit etre rejetee")


def branches_c3() -> None:
    exige(R.verdict_c3((0.05, 0.60)) == "atteinte",
          "C3 : un gain entierement positif doit etre atteinte")
    exige(R.verdict_c3((-0.60, -0.05)) == "rejetee",
          "C3 : un gain entierement negatif doit etre rejetee")
    exige(R.verdict_c3((-0.10, 0.30)) == "indeterminee",
          "C3 : un IC qui enjambe 0 doit etre indeterminee")


# ------------------------------------------------------------------- W

def w_calcule_a_la_main() -> None:
    """bins = [0,0,1,2], liste = genes 0,1,2 -> k=3, B=2, W = 1/6."""
    bins = np.array([0, 0, 1, 2])
    idx = np.array([0, 1, 2])
    attendu = 0.5 * (abs(2 / 3 - 1 / 2) + abs(1 / 3 - 1 / 2))
    exige(abs(float(w_des_listes(bins, idx[None, :])[0]) - attendu) < 1e-12,
          "W (voie par indices) sur le cas a la main")
    exige(abs(float(R.w_des_comptes(np.array([2, 1, 1, 0]))) - attendu) < 1e-12,
          "W (voie par comptes) sur le cas a la main")
    # une liste repartie exactement comme la ponderation par classe : W = 0
    exige(abs(float(R.w_des_comptes(np.array([1, 1, 1, 1])))) < 1e-12,
          "W doit valoir 0 quand chaque classe occupee porte un gene")
    # une liste entiere dans une seule classe : W = 0 aussi, et c'est voulu
    exige(abs(float(R.w_des_comptes(np.array([3, 0, 0, 0])))) < 1e-12,
          "W doit valoir 0 quand la liste tient dans une seule classe")


def deux_voies_de_W() -> None:
    """Les comptes et les indices doivent donner le meme W, sinon rien ne tient."""
    rng = np.random.default_rng(909)
    bins = rng.integers(0, 25, 4000)
    n_b = int(bins.max()) + 1
    for k in (30, 124, 500):
        listes = np.array([rng.choice(4000, k, replace=False) for _ in range(200)])
        par_indices = w_des_listes(bins, listes)
        comptes = np.array([np.bincount(bins[l], minlength=n_b) for l in listes])
        par_comptes = R.w_des_comptes(comptes)
        exige(float(np.max(np.abs(par_indices - par_comptes))) < 1e-12,
              f"les deux voies de calcul de W divergent a k={k} : la "
              f"distribution de reference ne mesurerait pas la meme quantite "
              f"que le W des jeux de genes")


def tirage_hypergeometrique_fidele() -> None:
    """La loi des comptes doit etre celle d'un tirage de listes sans remise."""
    rng = np.random.default_rng(910)
    bins = rng.integers(0, 25, 3000)
    for k in (30, 250):
        explicite = w_des_listes(
            bins, np.array([rng.choice(3000, k, replace=False)
                            for _ in range(4000)]))
        hyper = R.reference_w(bins, k, np.random.default_rng(911),
                              n_listes=4000)
        em, hm = float(np.median(explicite)), float(np.median(hyper))
        exige(abs(em - hm) < 0.01,
              f"a k={k}, la mediane de W du tirage hypergeometrique ({hm:.4f}) "
              f"s'ecarte de celle du tirage explicite de listes ({em:.4f})")
        exige(abs(float(explicite.mean()) - float(hyper.mean())) < 0.01,
              f"a k={k}, les moyennes des deux tirages s'ecartent")
        exige(hyper.shape == (4000,), f"a k={k}, le tirage ne rend pas 4000 W")

    # La loi elle-meme : SANS REMISE. Une classe de deux genes ne peut pas
    # recevoir trois genes d'une liste. Un tirage avec remise donnerait presque
    # le meme W (k est petit devant le nombre de genes) et passerait les deux
    # epreuves ci-dessus sans etre la bonne loi ; celle-ci le voit.
    petites = np.concatenate([np.zeros(2, int), np.ones(2, int),
                              np.full(996, 2)])
    comptes = R.comptes_de_reference(petites, 200, np.random.default_rng(913),
                                     n_listes=4000)
    effectifs = np.bincount(petites)
    deborde = int((comptes > effectifs).sum())
    exige(deborde == 0,
          f"{deborde} comptes depassent l'effectif de leur classe : le tirage "
          f"de reference n'est pas sans remise")
    exige(int(comptes.sum(axis=1).min()) == 200
          and int(comptes.sum(axis=1).max()) == 200,
          "une liste de reference ne compte pas exactement k genes")


# ------------------------------------------------- reechantillonnage, parts

def reechantillonnage_groupe_par_jeu() -> None:
    """Un seul jeu de genes -> tous les tirages sont identiques.

    Si la fonction reechantillonnait les observations, l'intervalle serait
    large ici. C'est le seul test qui distingue les deux.
    """
    noms = np.array(["A"] * 40)
    v = np.arange(40, dtype=float)
    lo, hi = R.ic_par_groupe(noms, lambda i: float(v[i].mean()), n_boot=200)
    exige(abs(hi - lo) < 1e-9,
          f"un seul groupe doit donner un IC degenere, obtenu [{lo:.4f} ; "
          f"{hi:.4f}] : le reechantillonnage porte sur les observations")
    noms2 = np.array(["A"] * 20 + ["B"] * 20)
    v2 = np.array([0.0] * 20 + [1.0] * 20)
    lo2, hi2 = R.ic_par_groupe(noms2, lambda i: float(v2[i].mean()), n_boot=200)
    exige(hi2 - lo2 > 0.5, "deux groupes opposes doivent donner un IC large")


def parts_ne_coupent_pas_un_jeu() -> None:
    noms = np.array([f"L{i // 7}" for i in range(140)])
    parts = R.parts_par_groupe(noms, n_parts=5)
    for nom in np.unique(noms):
        exige(len(np.unique(parts[noms == nom])) == 1,
              f"{nom} est coupe entre plusieurs parts : il y aurait fuite "
              f"entre l'ajustement et la mesure")
    exige(len(np.unique(parts)) == 5, "les cinq parts doivent etre peuplees")
    tailles = [int((parts == p).sum()) for p in range(5)]
    exige(max(tailles) - min(tailles) <= 7,
          f"les parts sont tres inegales : {tailles}")


# ------------------------------------------------------ chaine de mesure

def le_rapport_vaut_un_quand_le_modele_est_juste() -> None:
    """Si Delta suit vraiment le modele, le rapport observe/predit vaut ~1.

    Sans cette epreuve, la branche `atteinte` de C2 et C4 serait vivante dans
    la fonction de verdict sans l'etre dans la chaine de mesure.
    """
    rng = np.random.default_rng(912)
    n = 200
    w = rng.uniform(0.1, 0.5, n)
    k = rng.integers(30, 500, n).astype(float)
    bruit = rng.normal(0, 0.2, n)
    d = np.exp(-6.0 + 3.0 * w + 0.45 * np.log(k) + bruit)
    coef = R.ajuste(w, d, k)
    exige(abs(coef[1] - 3.0) < 0.4 and abs(coef[2] - 0.45) < 0.1,
          f"l'ajustement ne retrouve pas les coefficients simules : {coef}")
    rapport = float(np.median(d / R.predit(coef, w, k)))
    exige(abs(rapport - 1.0) < 0.1,
          f"le rapport median vaut {rapport:.3f} alors que le modele est juste")
    # et un Delta divise par cinq doit se voir comme un rapport de ~0,2
    rapport_biaise = float(np.median((d / 5) / R.predit(coef, w, k)))
    exige(abs(rapport_biaise - 0.2) < 0.03,
          f"un Delta cinq fois trop petit donne un rapport de "
          f"{rapport_biaise:.3f} au lieu de ~0,2 : l'echelle du rapport est "
          f"fausse")


def les_garde_fous_s_arretent() -> None:
    """Un garde-fou qui ne peut pas verifier echoue ; il ne rend pas un chiffre."""
    exige(s_arrete(lambda: R.w_des_comptes(np.zeros(5))),
          "W sur une liste vide doit s'arreter, pas rendre 0")
    exige(s_arrete(lambda: R.ajuste(np.array([0.2, 0.3, 0.4]),
                                    np.array([1e-3, -1e-3, 2e-3]),
                                    np.array([30.0, 60.0, 90.0]))),
          "un ajustement en log avec un Delta <= 0 doit s'arreter")
    exige(s_arrete(lambda: R.ajuste(np.array([0.2, 0.3]), np.array([1e-3, 2e-3]),
                                    np.array([30.0, 60.0]))),
          "un ajustement de trois parametres sur deux points doit s'arreter")
    exige(s_arrete(lambda: R.reference_w(np.arange(10), 50,
                                         np.random.default_rng(0))),
          "une taille de liste superieure au nombre de genes doit s'arreter")
    exige(s_arrete(lambda: R.ic_par_groupe(np.array(["A", "B"]),
                                           lambda i: float("nan"), n_boot=50)),
          "un intervalle dont les tirages ne rendent pas de nombre doit "
          "s'arreter, pas rendre un IC vide")


# ------------------------------------- severite des regles, lois declarees

def frequences() -> dict:
    """Frequence des trois issues sous des lois LARGES et NON SOURCEES.

    Ce ne sont pas des predictions : ce sont des priors avoues, dont le seul
    role est de dire si une branche est vivante mais rarissime.
    """
    rng = np.random.default_rng(R.GRAINE)
    n = N_TIRAGES_LOIS
    out = {}

    # C1 : rho uniforme sur [-0,8 ; 0,8], demi-largeur de Fisher a 80 jeux
    rho = rng.uniform(-0.8, 0.8, n)
    demi = 1.96 / np.sqrt(80 - 3)
    z = np.arctanh(rho)
    bas, haut = np.tanh(z - demi), np.tanh(z + demi)
    out["C1"] = _compte([R.verdict_c1((b, h)) for b, h in zip(bas, haut)])

    # C2 et C4 : rapport log-normal centre large, demi-largeur log uniforme
    centre = np.exp(rng.normal(0.0, 1.0, n))
    demi_log = rng.uniform(0.10, 0.60, n)
    bas, haut = centre * np.exp(-demi_log), centre * np.exp(demi_log)
    out["C2"] = _compte([R.verdict_bande((b, h), 40)
                         for b, h in zip(bas, haut)])
    out["C4"] = _compte([R.verdict_bande((b, h), 24, R.N_MIN_UNITES)
                         for b, h in zip(bas, haut)])

    # C3 : gain centre en 0, demi-largeur uniforme
    g = rng.normal(0.0, 0.5, n)
    dl = rng.uniform(0.05, 0.50, n)
    out["C3"] = _compte([R.verdict_c3((a, b)) for a, b in zip(g - dl, g + dl)])
    return out


def _compte(verdicts: list) -> dict:
    n = len(verdicts)
    return {v: round(sum(1 for x in verdicts if x == v) / n, 6)
            for v in ("atteinte", "rejetee", "indeterminee")}


def main() -> int:
    for epreuve in (branches_c1, branches_c2_et_c4, branches_c3,
                    w_calcule_a_la_main, deux_voies_de_W,
                    tirage_hypergeometrique_fidele,
                    reechantillonnage_groupe_par_jeu,
                    parts_ne_coupent_pas_un_jeu,
                    le_rapport_vaut_un_quand_le_modele_est_juste,
                    les_garde_fous_s_arretent):
        epreuve()
    if ECHECS:
        print(f"ECHEC : {len(ECHECS)} epreuve(s)")
        for e in ECHECS:
            print(f"  - {e}")
        return 1

    freq = frequences()
    mortes = [f"{q}/{v}" for q, f in freq.items() for v, p in f.items()
              if p == 0.0]
    sortie = {
        "nature": "banc des regles de l'analyse 09, lance avant leur commit",
        "n_tirages_lois": N_TIRAGES_LOIS,
        "graine": R.GRAINE,
        "lois": {
            "C1": "rho uniforme sur [-0,8 ; 0,8], IC de Fisher a 80 jeux de "
                  "genes ; prior large, NON SOURCE",
            "C2 et C4": "rapport log-normal de log-moyenne 0 et d'ecart-type 1, "
                        "demi-largeur en log uniforme sur [0,10 ; 0,60] ; "
                        "prior large, NON SOURCE",
            "C3": "gain normal centre en 0 d'ecart-type 0,5, demi-largeur "
                  "uniforme sur [0,05 ; 0,50] ; prior large, NON SOURCE"},
        "frequences_sous_les_lois_declarees": freq,
        "etat_des_branches": {
            q: {v: ("vivante" if p > 0 else "morte") for v, p in f.items()}
            for q, f in freq.items()},
        "branches_mortes": mortes,
        "epreuves": {
            "branches_des_quatre_regles": "passe",
            "W_sur_un_cas_calcule_a_la_main": "passe",
            "les_deux_voies_de_calcul_de_W_coincident": "passe",
            "tirage_hypergeometrique_fidele_au_tirage_de_listes": "passe",
            "reechantillonnage_groupe_par_jeu_et_non_par_observation": "passe",
            "les_parts_ne_coupent_pas_un_jeu_de_genes": "passe",
            "le_rapport_vaut_un_quand_le_modele_est_juste": "passe",
            "les_garde_fous_s_arretent_au_lieu_de_rendre_un_chiffre": "passe"}}
    SORTIE.parent.mkdir(parents=True, exist_ok=True)
    SORTIE.write_text(__import__("json").dumps(sortie, indent=2,
                                               ensure_ascii=False),
                      encoding="utf-8")
    for q, f in freq.items():
        print(f"{q} : " + ", ".join(f"{v} {100 * p:.1f} %"
                                    for v, p in f.items()))
    if mortes:
        print(f"ECHEC : branche(s) morte(s) : {mortes}")
        return 1
    print("OK : les quatre regles ont leurs trois branches vivantes, les deux "
          "voies de calcul de W coincident, le tirage de reference est fidele, "
          "le reechantillonnage groupe par jeu de genes, et les garde-fous "
          "s'arretent")
    print("ecrit :", SORTIE)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
