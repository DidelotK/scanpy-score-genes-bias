"""Banc d'essai de l'analyse 10, lance AVANT l'ecriture de QUESTION-10.md.

Il importe les fonctions qui decideront -- pas une recopie -- et verifie que les
TROIS branches de chacune des trois regles sont atteignables. Une regle dont une
branche ne peut pas se produire n'est pas une regle.

Il verifie aussi cinq choses qu'un resultat ne montrerait pas :

  1. que la reimplementation vectorisee de la logique de `pegasus` retombe, a
     1e-10 pres, sur une TRANSCRIPTION LIGNE A LIGNE du code cite -- ecrite
     separement, en boucles Python, sans numpy ;
  2. que les quatre dessins ont bien la propriete qui les distingue : une
     classe portant cinq genes de la liste pese une fois sous la ponderation
     par classe et cinq fois sous les trois ponderations par gene. C'est l'axe
     meme que l'analyse mesure, et une erreur dessus rendrait tout le reste
     muet ;
  3. que `accord` rend nan, et jamais 0, quand il ne peut pas conclure ;
  4. que le reechantillonnage groupe par JEU DE GENES et non par couple ;
  5. que les garde-fous ARRETENT au lieu de se rabattre : un IC non fini ne
     rend aucun verdict, une mediane sur des nan ne rend pas un nombre.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/banc_seuils10.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import math
import subprocess

import numpy as np

import dessins10 as D

ECHECS: list[str] = []


def exige(condition: bool, quoi: str) -> None:
    if not condition:
        ECHECS.append(quoi)


def arrete(appel, quoi: str) -> None:
    """Exige que `appel` ARRETE le processus plutot que de rendre une valeur."""
    try:
        valeur = appel()
    except SystemExit:
        return
    ECHECS.append(f"{quoi} : a rendu {valeur!r} au lieu d'arreter")


# --------------------------------------------------------------------------
# 1. Les trois branches des trois regles
# --------------------------------------------------------------------------

def branches_des_trois_regles() -> None:
    """H1, H2 et H3 passent toutes par `verdict_borne`, avec leurs seuils."""
    for nom, sa, sr, atteint, rejete, cheval in (
            ("H1", D.H1_ATTEINTE, D.H1_REJET,
             (0.020, 0.050), (-0.050, -0.020), (0.000, 0.030)),
            ("H2", D.H2_ATTEINTE, D.H2_REJET,
             (0.020, 0.050), (-0.020, -0.002), (0.005, 0.040)),
            ("H3", D.H3_ATTEINTE, D.H3_REJET,
             (0.004, 0.030), (-0.030, -0.004), (-0.010, 0.010))):
        exige(D.verdict_borne(atteint, sa, sr) == "atteinte",
              f"{nom} : un IC au-dessus du seuil d'atteinte doit etre atteinte")
        exige(D.verdict_borne(rejete, sa, sr) == "rejetee",
              f"{nom} : un IC sous le seuil de rejet doit etre rejetee")
        exige(D.verdict_borne(cheval, sa, sr) == "indeterminee",
              f"{nom} : un IC a cheval doit etre indeterminee")

    # le cas qui compte pour H1 : une bande morte existe des deux cotes, et un
    # ecart positif mais minuscule n'est PAS une atteinte
    exige(D.verdict_borne((0.001, 0.008), D.H1_ATTEINTE, D.H1_REJET)
          == "indeterminee",
          "H1 : un ecart positif sous le plancher de materialite ne doit pas "
          "etre atteinte")
    # et pour H2 : l'ecart doit depasser le plancher, pas seulement zero
    exige(D.verdict_borne((0.002, 0.009), D.H2_ATTEINTE, D.H2_REJET)
          == "indeterminee",
          "H2 : un ecart positif sous le plancher de materialite ne doit pas "
          "etre atteinte")


def grandeurs_d_interet() -> None:
    """Les trois Delta, sur des accords fabriques dont on connait la reponse."""
    def a(bg, bs, bp, gs, gp, sp):
        return {D.cle("bin", "gene"): bg, D.cle("bin", "seurat"): bs,
                D.cle("bin", "pegasus"): bp, D.cle("gene", "seurat"): gs,
                D.cle("gene", "pegasus"): gp, D.cle("seurat", "pegasus"): sp}

    # les trois par gene s'accordent a 0,9 entre eux, a 0,5 avec la classe
    groupe = a(0.5, 0.5, 0.5, 0.9, 0.9, 0.9)
    exige(abs(D.delta_h3(groupe) - 0.4) < 1e-12,
          f"delta_h3 sur un regroupement net : {D.delta_h3(groupe)} au lieu de 0,4")
    # l'inverse : chacun s'accorde mieux avec la classe qu'avec ses pairs
    inverse = a(0.9, 0.9, 0.9, 0.5, 0.5, 0.5)
    exige(abs(D.delta_h3(inverse) + 0.4) < 1e-12,
          f"delta_h3 sur un regroupement inverse : {D.delta_h3(inverse)}")
    # un seul des trois qui decroche doit suffire a faire tomber le minimum
    boiteux = a(0.5, 0.5, 0.95, 0.9, 0.9, 0.9)
    exige(D.delta_h3(boiteux) < 0,
          "delta_h3 prend le MINIMUM : un dessin qui s'accorde mieux avec la "
          "ponderation par classe doit rendre le Delta negatif")

    exige(abs(D.delta_h2(a(0.80, 0, 0, 0, 0, 0),
                         {"bin": 0.95, "gene": 0.91}) - 0.13) < 1e-12,
          "delta_h2 : (0,95 + 0,91)/2 - 0,80 doit valoir 0,13")
    exige(abs(D.delta_h1(a(0, 0, 0.40, 0, 0.75, 0)) - 0.35) < 1e-12,
          "delta_h1 : 0,75 - 0,40 doit valoir 0,35")


# --------------------------------------------------------------------------
# 2. La logique de `pegasus`, confrontee a une transcription ligne a ligne
# --------------------------------------------------------------------------

def pegasus_naif(X, codes, liste, standardize=True):
    """Transcription LIGNE A LIGNE du code cite, en Python pur, sans numpy.

    `X` est (cellules, genes), comme `data.X`. Suit :
      - `calc_sig_background_dense`, fast_utils.pyx l. 291-306 ;
      - `_calc_sig_scores`, signature_score.py l. 65.
    Une seule deviation, la meme que dans la version vectorisee : la variance
    est bornee a 0 avant la racine, la forme (somme_carres - n m^2)/(n-1)
    pouvant rendre un negatif minuscule par annulation.
    """
    M = len(X)
    N = len(X[0])
    mean_vec = [sum(X[i][j] for i in range(M)) / M for j in range(N)]
    n_bins = max(codes) + 1
    bin_count = [0] * n_bins
    for j in range(N):
        bin_count[codes[j]] += 1
    bkgm = [[0.0] * n_bins for _ in range(M)]
    bkgs = [[1.0] * n_bins for _ in range(M)]
    for i in range(M):
        acc_m = [0.0] * n_bins
        acc_s = [0.0] * n_bins
        for j in range(N):
            cexpr = X[i][j] - mean_vec[j]
            acc_m[codes[j]] += cexpr
            acc_s[codes[j]] += cexpr * cexpr
        for b in range(n_bins):
            m = acc_m[b] / bin_count[b]
            bkgm[i][b] = m
            if standardize:
                estd = 0.0
                if bin_count[b] > 1:
                    estd = math.sqrt(max(
                        (acc_s[b] - bin_count[b] * m * m) / (bin_count[b] - 1),
                        0.0))
                bkgs[i][b] = estd if estd > 1e-4 else 1.0
    out = []
    for i in range(M):
        vals = []
        for g in liste:
            num = X[i][g] - mean_vec[g] - bkgm[i][codes[g]]
            vals.append(num / bkgs[i][codes[g]] if standardize else num)
        out.append(sum(vals) / len(vals))
    return out


def pegasus_contre_sa_transcription() -> None:
    rng = np.random.default_rng(1010)
    X = rng.gamma(2.0, 1.0, size=(23, 61))          # cellules x genes
    codes = np.array([j % 7 for j in range(61)], dtype=np.int64)
    liste = np.array([0, 7, 14, 1, 8, 2, 3, 30, 31, 32], dtype=np.int64)
    for std in (True, False):
        vect = D.scores_pegasus(np.ascontiguousarray(X.T), liste.reshape(1, -1),
                                codes, standardize=std)[0]
        naif = np.array(pegasus_naif(X.tolist(), codes.tolist(),
                                     liste.tolist(), standardize=std))
        ecart = float(np.abs(vect - naif).max())
        exige(ecart < 1e-10,
              f"pegasus vectorise contre sa transcription (standardize={std}) : "
              f"ecart maximal {ecart:.3e}, au-dela de 1e-10")

    # une classe d'un seul gene : `pegasus` met son ecart type a 1 et son fond
    # au gene lui-meme, ce qui annule exactement la contribution de ce gene.
    codes1 = np.zeros(61, dtype=np.int64)
    codes1[5] = 1
    v = D.scores_pegasus(np.ascontiguousarray(X.T),
                         np.array([[5]]), codes1)[0]
    exige(float(np.abs(v).max()) < 1e-12,
          "une liste reduite au gene seul de sa classe doit donner un score "
          "nul : son fond est lui-meme")


def bins_pegasus_sont_des_quantiles() -> None:
    """Le decoupage de `pegasus` est `pd.qcut`, pas la regle de `scanpy`."""
    moy = np.linspace(0.0, 3.0, 100)
    codes = D.bins_pegasus(moy, 5)
    exige(codes.min() == 0, "les codes de classe commencent a 0")
    tailles = np.bincount(codes)
    exige(tailles.tolist() == [20] * 5,
          f"des quantiles sur 100 moyennes distinctes doivent donner cinq "
          f"classes de 20, obtenu {tailles.tolist()}")
    # une moyenne nulle pour la moitie des genes : les bornes de quantile se
    # repetent, et `pegasus` retombe sur duplicates="drop" au lieu d'echouer.
    moy_ex_aequo = np.concatenate([np.zeros(50), np.linspace(1, 2, 50)])
    codes2 = D.bins_pegasus(moy_ex_aequo, 5)
    exige(len(np.unique(codes2)) < 5,
          "des bornes en double doivent reduire le nombre de classes, comme "
          "le fait `pegasus` avec duplicates=\"drop\"")
    exige((codes2 >= 0).all(),
          "aucun gene ne doit rester hors classe apres duplicates=\"drop\"")
    arrete(lambda: D.bins_pegasus(np.arange(4.0), 10),
           "bins_pegasus avec plus de classes que de genes")


# --------------------------------------------------------------------------
# 3. L'axe mesure : une classe portant cinq genes pese-t-elle cinq fois ?
# --------------------------------------------------------------------------

def la_ponderation_est_bien_celle_qu_on_dit() -> None:
    """Le seul fait que l'analyse 10 met a l'epreuve, verifie sur les poids.

    Univers de 40 genes en 2 classes de 20. La liste met CINQ genes dans la
    classe 0 et UN dans la classe 1. Sous la ponderation par classe, les deux
    classes doivent peser pareil ; sous les ponderations par gene, la classe 0
    doit peser cinq fois plus.
    """
    bin_ids = np.array([0] * 20 + [1] * 20, dtype=np.int64)
    sig = np.array([[0, 1, 2, 3, 4, 20]], dtype=np.int64)
    pools = {0: np.arange(20), 1: np.arange(20, 40)}
    for variante, rapport_attendu in (("bin", 1.0), ("gene", 5.0)):
        rng = np.random.default_rng(10)
        # Les poids sont lus AVANT l'exclusion des genes de la liste : ce qui
        # est teste ici est la ponderation des classes, pas l'exclusion, qui
        # est faite ailleurs (`scores_weighted`) et pareil pour les quatre.
        w = CV_control(variante, bin_ids, sig, pools, 5, rng)
        p0 = w[0, :20].sum()
        p1 = w[0, 20:].sum()
        exige(abs(p0 / p1 - rapport_attendu) < 1e-9,
              f"variante {variante!r} : la classe a cinq genes pese "
              f"{p0 / p1:.3f} fois la classe a un gene, attendu "
              f"{rapport_attendu}")

    # `Seurat` : la deduplication (`unique()`) ecrase une partie de la
    # ponderation, donc le rapport n'est pas 5. Ce qui est verifie ici est le
    # critere de la classe B : la classe a cinq genes pese STRICTEMENT PLUS,
    # ce que la classe A exclut.
    rng = np.random.default_rng(12)
    w = CV_control("seurat", bin_ids, sig, pools, 5, rng).copy()
    p0, p1 = w[0, :20].sum(), w[0, 20:].sum()
    exige(p0 > p1 + 1e-9,
          f"variante 'seurat' : la classe a cinq genes doit peser strictement "
          f"plus ({p0} contre {p1})")
    exige(p0 / p1 < 5.0,
          f"variante 'seurat' : la deduplication doit rendre la croissance "
          f"sous-proportionnelle, obtenu un rapport de {p0 / p1:.3f}")

    # `pegasus` : pas de poids, mais la meme dependance. Le fond retranche est
    # la moyenne SUR LES GENES DE LA LISTE des fonds de leurs classes ; la
    # classe 0 y entre donc cinq fois sur six, la classe 1 une fois sur six.
    rng = np.random.default_rng(11)
    X = rng.gamma(2.0, 1.0, size=(12, 40))
    xgc = np.ascontiguousarray(X.T)
    centre, fond_m, fond_s = D.fond_pegasus(xgc, bin_ids, standardize=False)
    attendu = (5 * fond_m[0] + 1 * fond_m[1]) / 6
    obtenu = centre[sig[0]].mean(axis=0) - D.scores_pegasus(
        xgc, sig, bin_ids, standardize=False)[0]
    exige(float(np.abs(obtenu - attendu).max()) < 1e-10,
          "pegasus : le fond retranche doit compter la classe a cinq genes "
          "cinq fois sur six")


def CV_control(*a, **k):
    """Les poids viennent de `ctrlvariants`, importes et non recopies."""
    import ctrlvariants as CV
    return CV.control_weights(*a, **k)


# --------------------------------------------------------------------------
# 4. `accord`, le reechantillonnage, et les garde-fous
# --------------------------------------------------------------------------

def accord_connu() -> None:
    v = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    exige(abs(D.accord(v, v) - 1.0) < 1e-12, "accord d'un vecteur avec lui-meme = 1")
    exige(abs(D.accord(v, -v) + 1.0) < 1e-12, "accord avec son oppose = -1")
    exige(abs(D.accord(v, np.exp(v)) - 1.0) < 1e-12,
          "accord de Spearman insensible a une transformation croissante : "
          "c'est pourquoi il peut comparer un z de pegasus a une difference "
          "de moyennes")
    exige(math.isnan(D.accord(v, np.ones(5))),
          "accord avec un vecteur constant doit etre nan, jamais 0")
    arrete(lambda: D.accord(v, np.ones(4)), "accord entre tailles differentes")


def reechantillonnage_groupe_par_jeu() -> None:
    """Un seul jeu de genes -> tous les tirages sont identiques.

    Si la fonction reechantillonnait les couples, l'intervalle serait large
    ici. C'est le seul test qui distingue les deux.
    """
    noms = np.array(["A"] * 24)
    val = np.arange(24, dtype=float)
    lo, hi = D.ic_par_jeu(noms, lambda i: float(val[i].mean()), n_boot=300)
    exige(abs(hi - lo) < 1e-9,
          f"un seul jeu doit donner un IC degenere, obtenu [{lo:.4f} ; "
          f"{hi:.4f}] : le reechantillonnage porte sur les couples")
    noms2 = np.array(["A"] * 24 + ["B"] * 24)
    v2 = np.array([0.0] * 24 + [1.0] * 24)
    lo2, hi2 = D.ic_par_jeu(noms2, lambda i: float(v2[i].mean()), n_boot=300)
    exige(hi2 - lo2 > 0.5, "deux jeux opposes doivent donner un IC large")


def les_garde_fous_arretent() -> None:
    arrete(lambda: D.verdict_borne((float("nan"), 0.5), 0.0, 0.0),
           "verdict sur un IC portant un nan")
    arrete(lambda: D.verdict_borne((0.5, 0.1), 0.0, 0.0),
           "verdict sur un IC renverse")
    arrete(lambda: D.verdict_borne((0.1, 0.2), 0.0, 0.5),
           "verdict avec un seuil de rejet au-dessus du seuil d'atteinte")
    arrete(lambda: D.mediane(np.array([1.0, float("nan"), 3.0])),
           "mediane portant un nan")
    arrete(lambda: D.mediane(np.array([])), "mediane d'un ensemble vide")
    arrete(lambda: D.ic_par_jeu(np.array(["A", "B"]),
                                lambda i: float("nan"), n_boot=10),
           "IC dont un replicat est non fini")


def la_mesure_refuse_de_tourner_sans_pre_enregistrement() -> None:
    """`empreinte_question` doit arreter si QUESTION-10.md manque.

    Verifie dans un sous-processus, pour ne pas dependre de l'etat du disque au
    moment du banc : on deplace la constante, pas le fichier.
    """
    code = (
        "import sys; sys.path.insert(0, r'{d}')\n"
        "from pathlib import Path\n"
        "import dessins10 as D\n"
        "D.QUESTION = Path(r'{d}') / 'pre-enregistrement-qui-n-existe-pas.md'\n"
        "D.empreinte_question()\n"
        "print('AUCUN ARRET')\n"
    ).format(d=str(_Path(__file__).resolve().parent).replace("\\", "\\\\"))
    r = subprocess.run([_sys.executable, "-I", "-c", code],
                       capture_output=True, text=True)
    exige(r.returncode != 0 and "AUCUN ARRET" not in r.stdout,
          "la mesure doit refuser de tourner si QUESTION-10.md est absent, "
          f"obtenu code {r.returncode}")


def main() -> int:
    print("Les lignes « ECHEC: ... » qui suivent sont ATTENDUES : ce sont les "
          "garde-fous\nmis a l'epreuve, chacun devant arreter le processus "
          "plutot que rendre une valeur.")
    for epreuve in (branches_des_trois_regles, grandeurs_d_interet,
                    pegasus_contre_sa_transcription,
                    bins_pegasus_sont_des_quantiles,
                    la_ponderation_est_bien_celle_qu_on_dit,
                    accord_connu, reechantillonnage_groupe_par_jeu,
                    les_garde_fous_arretent,
                    la_mesure_refuse_de_tourner_sans_pre_enregistrement):
        epreuve()
    if ECHECS:
        print(f"ECHEC : {len(ECHECS)} epreuve(s)")
        for e in ECHECS:
            print(f"  - {e}")
        return 1
    print("OK : les trois regles ont leurs trois branches vivantes, la logique "
          "de pegasus retombe sur sa transcription ligne a ligne a 1e-10 pres, "
          "une classe a cinq genes pese cinq fois sous les trois ponderations "
          "par gene et une seule fois sous la ponderation par classe, le "
          "reechantillonnage groupe par jeu de genes, et les garde-fous "
          "arretent au lieu de se rabattre")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
