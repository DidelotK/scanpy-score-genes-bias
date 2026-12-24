"""Scorer une liste de genes avec un tirage de temoins PAR GENE, et comparer.

Un seul fichier, a copier tel quel. Il ne depend que de `numpy` et `scipy`
(`pandas` seulement pour lire un CSV en ligne de commande).

POURQUOI CE FICHIER EXISTE
--------------------------
`scanpy.tl.score_genes` tire un groupe de genes temoins par CLASSE D'ABONDANCE
occupee, et non par GENE de la liste (scverse/scanpy#3845). Une classe qui
porte dix genes de la liste pese donc autant qu'une classe qui en porte un.
La PR #4373 propose le tirage par gene ; elle n'est pas fusionnee.

L'analyse 07 de ce depot a cherche a dire D'AVANCE, a partir de la seule
structure d'une liste, si ce choix change une conclusion. **Elle a echoue** :
trois hypotheses pre-enregistrees sur quatre rejetees, la quatrieme
indeterminee. On ne peut pas le deviner. Ce fichier existe pour qu'on puisse le
MESURER a la place, sur ses propres donnees, sans refaire une analyse.

CE QUE C'EST, ET CE QUE CE N'EST PAS
------------------------------------
- Le mode `par_classe` reproduit le comportement actuel de `scanpy`, **tirage
  compris** : `scripts/test_score_par_gene.py` exige l'egalite numerique avec
  `scanpy.tl.score_genes` a 1e-10 pres, sur une matrice reelle. Cette egalite
  vaut pour les versions qui tirent par le RNG global de numpy (verifie sur
  1.10.4) ; la 1.13.1 a change de mecanisme d'alea, donc l'accord y est
  statistique et non plus au bit pres. Le domaine du tirage, lui, est le meme
  dans les deux versions, et c'est lui qui est en cause.
- Le mode `par_gene` est une **reimplementation de la logique** de la PR #4373,
  pas son code. Elle peut differer de ce que la PR fera si elle est fusionnee.
- Ce fichier ne dit pas laquelle des deux facons a raison. Il ne tire aucune
  conclusion biologique ni clinique : c'est un instrument de mesure.
- Il ne porte aucun verdict sur vos donnees. Il vous montre les deux resultats ;
  ce que vous en concluez vous appartient.

EN LIGNE DE COMMANDE
--------------------
    python -I score_par_gene.py --matrice m.csv --liste l.txt
    python -I score_par_gene.py --matrice m.csv --liste l.txt --variable age.txt
    python -I score_par_gene.py --matrice m.csv --liste l.txt --variable age.txt --nul 2000

`--matrice` : CSV ou TSV, genes en premiere colonne, un echantillon (ou une
cellule) par colonne suivante, valeurs deja normalisees et log-transformees,
comme `score_genes` les attend. Un `.npz` portant `x` (echantillons x genes) et
`genes` est lu aussi.
`--liste` : un symbole par ligne.
`--variable` : une valeur par echantillon, dans l'ordre des colonnes de la
matrice, une par ligne. Donne la correlation de Spearman du score avec elle,
des deux facons.
`--nul` : nombre de listes aleatoires APPARIEES SUR L'ABONDANCE pour un
p empirique. C'est le dispositif des analyses de ce depot. Sans cette option, le
p affiche est le p nominal de Spearman, qui ignore ce nul-la.

EN BIBLIOTHEQUE
---------------
    from score_par_gene import scores
    s_gene = scores(x, genes, ma_liste, mode="par_gene")
    s_classe = scores(x, genes, ma_liste, mode="par_classe")

`x` de forme (echantillons, genes). Le resultat a un score par echantillon.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import rankdata, spearmanr

__all__ = ["classes_abondance", "scores", "correlation", "p_par_nul_apparie"]

CTRL_SIZE = 50          # valeur par defaut de scanpy.tl.score_genes
N_CLASSES = 25          # idem


# --------------------------------------------------------------------------
# Les classes d'abondance, exactement comme scanpy les decoupe
# --------------------------------------------------------------------------

def classes_abondance(moyenne: np.ndarray, n_classes: int = N_CLASSES) -> np.ndarray:
    """La classe d'abondance de chaque gene.

    Regle exacte de `scanpy.tl.score_genes` : un rang par la methode "min",
    divise par round(G / (n_classes - 1)) -- et NON des quantiles de meme
    effectif. Reproduit a l'identique pour que les deux modes partagent le meme
    decoupage, et que la seule difference soit le domaine du tirage.
    """
    moyenne = np.asarray(moyenne, dtype=np.float64)
    r = rankdata(moyenne, method="min").astype(np.float64)
    par_classe = int(np.round(len(moyenne) / (n_classes - 1)))
    return (r // max(par_classe, 1)).astype(np.int64)


# --------------------------------------------------------------------------
# Les deux tirages
# --------------------------------------------------------------------------

def _poids_temoins(mode: str, classes: np.ndarray, idx: np.ndarray,
                   ctrl_size: int, rng: np.random.Generator) -> np.ndarray:
    """Le poids de chaque gene de la matrice dans le fond temoin.

    `par_classe` : UNE selection par classe occupee, quel que soit le nombre de
    genes de la liste qu'elle porte. C'est le comportement actuel de `scanpy`.
    `par_gene` : UNE selection par gene de la liste, chaque gene pesant 1,
    reparti sur ses temoins. C'est la logique de la PR #4373.

    Comme `scanpy`, une classe plus petite que `ctrl_size` est prise en entier,
    sans erreur : y ajouter une exception ferait diverger du logiciel qu'on
    reproduit.
    """
    poids = np.zeros(classes.size, dtype=np.float64)
    des_genes = classes[idx]

    if mode == "par_classe":
        raise ValueError("le mode « par_classe » passe par _temoins_scanpy, "
                         "qui reproduit le tirage de scanpy a l'identique")

    if mode == "par_classe_nul":
        # Meme DOMAINE que scanpy -- une selection par classe occupee -- mais
        # tire par le Generator et non par le RNG global. Reserve aux listes du
        # nul : reproduire la suite exacte de scanpy n'a de sens que pour le
        # nombre que l'utilisateur a lui-meme obtenu, pas pour une distribution
        # de reference. Ce choix est declare ici et dans `p_par_nul_apparie`.
        for c in np.unique(des_genes):
            bassin = np.flatnonzero(classes == c)
            pris = min(ctrl_size, bassin.size)
            poids[rng.choice(bassin, size=pris, replace=False)] += 1.0
        return poids

    if mode == "par_gene":
        for c in des_genes:                      # un tirage PAR GENE, non dedoublonne
            bassin = np.flatnonzero(classes == c)
            pris = min(ctrl_size, bassin.size)
            choix = rng.choice(bassin, size=pris, replace=False)
            poids[choix] += 1.0 / pris
        return poids

    raise ValueError(f"mode inconnu : {mode!r} ; attendu « par_gene » ou "
                     f"« par_classe »")


def _temoins_scanpy(x: np.ndarray, genes: list[str], idx: np.ndarray,
                    ctrl_size: int, n_classes: int,
                    random_state: int) -> np.ndarray:
    """Les temoins de `scanpy.tl.score_genes`, tires a l'identique.

    Pourquoi ce chemin separe, et pourquoi il importe `pandas` : scanpy 1.10.4
    tire par le RNG GLOBAL de numpy et par `pandas.Series.sample`. Un
    `Generator.choice`, meme bien seme, ne donne pas la meme suite de genes.
    Pour que la colonne « scanpy actuel » soit le nombre que l'utilisateur a
    reellement obtenu, il faut reproduire ce tirage-la, pas un equivalent.

    L'egalite est eprouvee par `scripts/test_score_par_gene.py` contre scanpy
    lui-meme. Elle vaut pour les versions qui passent par le RNG global ; la
    1.13.1 a change de mecanisme d'alea (sous-generateurs engendres par classe),
    donc l'accord y est statistique et non plus au bit pres. Le domaine du
    tirage, lui, est le meme dans les deux versions : c'est ce que l'analyse
    mesure.
    """
    import pandas as pd

    moyenne = pd.Series(np.asarray(x, dtype=np.float64).mean(axis=0),
                        index=list(genes))
    moyenne = moyenne[np.isfinite(moyenne)]
    par_classe = int(np.round(len(moyenne) / (n_classes - 1)))
    coupe = moyenne.rank(method="min") // max(par_classe, 1)

    gl = pd.Index([genes[i] for i in idx])
    np.random.seed(random_state)
    temoins = pd.Index([], dtype=object)
    for c in np.unique(coupe.loc[gl]):
        de_la_classe = coupe[coupe == c].index
        if ctrl_size < len(de_la_classe):
            de_la_classe = de_la_classe.to_series().sample(ctrl_size).index
        temoins = temoins.union(de_la_classe.difference(gl))
    if len(temoins) == 0:
        raise ValueError("aucun gene temoin dans les classes d'abondance")

    pos = {g: i for i, g in enumerate(genes)}
    poids = np.zeros(len(genes), dtype=np.float64)
    poids[[pos[g] for g in temoins]] = 1.0
    return poids


def scores(x: np.ndarray, genes: list[str], liste: list[str], *,
           mode: str = "par_gene", ctrl_size: int = CTRL_SIZE,
           n_classes: int = N_CLASSES, graine: int = 0,
           exclure_la_liste: bool = True) -> np.ndarray:
    """Un score par echantillon : moyenne(liste) − moyenne ponderee(temoins).

    `x` de forme (echantillons, genes). Leve une erreur si aucun gene de la
    liste n'est dans la matrice : un outil qui ne peut pas mesurer s'arrete, il
    ne rend pas zero.
    """
    x = np.asarray(x, dtype=np.float64)
    if x.ndim != 2:
        raise ValueError(f"x doit etre (echantillons, genes), recu {x.shape}")
    if x.shape[1] != len(genes):
        raise ValueError(f"{x.shape[1]} colonnes pour {len(genes)} noms de genes")

    pos = {g: i for i, g in enumerate(genes)}
    idx = np.array([pos[g] for g in dict.fromkeys(liste) if g in pos], dtype=int)
    if idx.size == 0:
        raise ValueError("aucun gene de la liste n'est dans la matrice : "
                         "rien a mesurer")

    if mode == "par_classe":
        poids = _temoins_scanpy(x, genes, idx, ctrl_size, n_classes, graine)
    else:
        classes = classes_abondance(x.mean(axis=0), n_classes)
        rng = np.random.default_rng(graine)
        poids = _poids_temoins(mode, classes, idx, ctrl_size, rng)
    if exclure_la_liste:
        poids[idx] = 0.0                 # comme scanpy, la liste n'est pas son propre temoin
    total = poids.sum()
    if total == 0:
        raise ValueError("aucun temoin retenu apres exclusion de la liste : "
                         "la liste couvre tout le bassin de ses classes")
    return x[:, idx].mean(axis=1) - x @ (poids / total)


# --------------------------------------------------------------------------
# Confronter le score a une variable
# --------------------------------------------------------------------------

def correlation(s: np.ndarray, variable: np.ndarray, *,
                unilateral: bool = False) -> tuple[float, float]:
    """(rho de Spearman, p nominal).

    Le p est le p NOMINAL de Spearman. Il ignore le nul apparie sur l'abondance,
    qui est le dispositif des analyses de ce depot ; pour celui-la, voir
    `p_par_nul_apparie`. Par defaut le test est bilateral -- les analyses de ce
    depot sont unilaterales et le declarent, mais pour un outil general le
    bilateral est le choix honnete.
    """
    r = spearmanr(s, variable)
    rho, p = float(r.statistic), float(r.pvalue)
    if unilateral:
        p = p / 2 if rho > 0 else 1 - p / 2
    return rho, p


def p_par_nul_apparie(x: np.ndarray, genes: list[str], liste: list[str],
                      variable: np.ndarray, *, mode: str = "par_gene",
                      n_nul: int = 2000, ctrl_size: int = CTRL_SIZE,
                      n_classes: int = N_CLASSES, graine: int = 0,
                      unilateral: bool = False) -> dict:
    """p empirique contre des listes aleatoires APPARIEES SUR L'ABONDANCE.

    Chaque liste du nul remplace chaque gene de la vraie liste par un gene tire
    dans SA classe d'abondance : meme taille, meme profil d'abondance. Les
    scores du nul sont calcules avec le MEME mode, pour que la comparaison ne
    melange pas les deux questions.

    La convention du p est (r + 1) / (n + 1), donc il ne vaut jamais zero : avec
    n_nul tirages, le plus petit p possible est 1 / (n_nul + 1), et il est rendu
    dans `plancher`.
    """
    x = np.asarray(x, dtype=np.float64)
    pos = {g: i for i, g in enumerate(genes)}
    idx = np.array([pos[g] for g in dict.fromkeys(liste) if g in pos], dtype=int)
    if idx.size == 0:
        raise ValueError("aucun gene de la liste n'est dans la matrice")

    classes = classes_abondance(x.mean(axis=0), n_classes)
    bassins = {int(c): np.flatnonzero(classes == c) for c in np.unique(classes)}
    rng = np.random.default_rng(graine)

    observe = scores(x, genes, liste, mode=mode, ctrl_size=ctrl_size,
                     n_classes=n_classes, graine=graine)
    rho_obs, _ = correlation(observe, variable, unilateral=unilateral)

    # Les listes du nul sont scorees avec le meme DOMAINE de tirage que le
    # score observe. Pour « par_classe » on passe par la variante Generator :
    # voir le commentaire de `_poids_temoins`.
    mode_nul = "par_classe_nul" if mode == "par_classe" else mode
    rhos = np.empty(n_nul, dtype=np.float64)
    for i in range(n_nul):
        tiree = np.array([rng.choice(bassins[int(c)]) for c in classes[idx]])
        poids = _poids_temoins(mode_nul, classes, tiree, ctrl_size, rng)
        poids[tiree] = 0.0
        total = poids.sum()
        if total == 0:
            rhos[i] = np.nan
            continue
        s = x[:, tiree].mean(axis=1) - x @ (poids / total)
        rhos[i] = spearmanr(s, variable).statistic

    bons = rhos[np.isfinite(rhos)]
    if bons.size < n_nul // 2:
        raise ValueError(f"{n_nul - bons.size} listes du nul sur {n_nul} sans "
                         f"score : le p ne veut rien dire")
    if unilateral:
        plus_extremes = int((bons >= rho_obs).sum())
    else:
        plus_extremes = int((np.abs(bons) >= abs(rho_obs)).sum())
    return {"rho": rho_obs,
            "p_nul_apparie": (plus_extremes + 1) / (bons.size + 1),
            "plancher": 1 / (bons.size + 1),
            "n_nul_utilisees": int(bons.size),
            "unilateral": unilateral}


# --------------------------------------------------------------------------
# Ligne de commande
# --------------------------------------------------------------------------

def _charge_matrice(chemin):
    from pathlib import Path
    chemin = Path(chemin)
    if chemin.suffix == ".npz":
        z = np.load(chemin, allow_pickle=True)
        if "x" not in z or "genes" not in z:
            raise SystemExit(f"{chemin.name} : il faut les tableaux `x` et "
                             f"`genes`. Trouve : {sorted(z.keys())}")
        return np.asarray(z["x"], dtype=np.float64), [str(g) for g in z["genes"]]
    import pandas as pd
    sep = "\t" if chemin.suffix in (".tsv", ".txt") else ","
    t = pd.read_csv(chemin, sep=sep, index_col=0)
    return t.to_numpy(dtype=np.float64).T, [str(g) for g in t.index]


def main(argv=None) -> int:
    import argparse
    import json
    from pathlib import Path

    ap = argparse.ArgumentParser(
        description="Scorer une liste de genes des deux facons et comparer.")
    ap.add_argument("--matrice", required=True)
    ap.add_argument("--liste", required=True)
    ap.add_argument("--variable", default=None,
                    help="une valeur par echantillon, dans l'ordre des colonnes")
    ap.add_argument("--nul", type=int, default=0,
                    help="listes aleatoires appariees pour un p empirique")
    ap.add_argument("--unilateral", action="store_true")
    ap.add_argument("--ctrl-size", type=int, default=CTRL_SIZE)
    ap.add_argument("--classes", type=int, default=N_CLASSES)
    ap.add_argument("--graine", type=int, default=0)
    ap.add_argument("--tirages", type=int, default=20,
                    help="repetitions pour moyenner l'ecart entre les deux facons")
    ap.add_argument("--json", default=None)
    a = ap.parse_args(argv)

    print("Cet outil ne dit pas laquelle des deux facons a raison, et ne porte")
    print("aucun verdict sur vos donnees. Il montre les deux resultats.")
    print("Le mode « par gene » reimplemente la logique de la PR #4373, pas son")
    print("code. Aucune conclusion biologique ni clinique n'est tiree.\n")

    x, genes = _charge_matrice(a.matrice)
    brut = Path(a.liste).read_text(encoding="utf-8")
    liste = [m.strip() for ligne in brut.splitlines()
             for m in ligne.replace(";", ",").split(",") if m.strip()]
    trouves = [g for g in dict.fromkeys(liste) if g in set(genes)]

    res = {"matrice": a.matrice, "liste": a.liste,
           "n_echantillons": int(x.shape[0]), "n_genes_matrice": int(x.shape[1]),
           "n_genes_demandes": len(set(liste)), "n_genes_trouves": len(trouves),
           "ctrl_size": a.ctrl_size, "n_classes": a.classes, "graine": a.graine}
    print(f"liste   : {len(trouves)} genes trouves sur {len(set(liste))} demandes")
    print(f"matrice : {x.shape[0]} echantillons x {x.shape[1]} genes\n")

    deux = {}
    for mode in ("par_classe", "par_gene"):
        deux[mode] = scores(x, genes, liste, mode=mode, ctrl_size=a.ctrl_size,
                            n_classes=a.classes, graine=a.graine)
    res["score_moyen"] = {m: float(s.mean()) for m, s in deux.items()}
    res["score_ecart_type"] = {m: float(s.std()) for m, s in deux.items()}
    # L'ecart moyenne sur plusieurs tirages : un seul tirage melange l'effet du
    # domaine et le hasard du tirage, et on ne saurait pas lequel on regarde.
    ecarts = []
    for t in range(a.tirages):
        ecarts.append(
            scores(x, genes, liste, mode="par_classe", ctrl_size=a.ctrl_size,
                   n_classes=a.classes, graine=a.graine + t)
            - scores(x, genes, liste, mode="par_gene", ctrl_size=a.ctrl_size,
                     n_classes=a.classes, graine=a.graine + t))
    ecart = np.asarray(ecarts).mean(axis=0)
    res["tirages"] = a.tirages
    res["ecart_par_classe_moins_par_gene"] = {
        "median_absolu": float(np.median(np.abs(ecart))),
        "p10": float(np.quantile(ecart, 0.10)),
        "p90": float(np.quantile(ecart, 0.90))}
    print(f"{'':<12}{'scanpy actuel':>16}{'par gene':>16}")
    print(f"{'score moyen':<12}{deux['par_classe'].mean():>16.4g}"
          f"{deux['par_gene'].mean():>16.4g}")
    print(f"{'ecart-type':<12}{deux['par_classe'].std():>16.4g}"
          f"{deux['par_gene'].std():>16.4g}")
    print(f"\nle score bouge en median de "
          f"{res['ecart_par_classe_moins_par_gene']['median_absolu']:.4g} "
          f"entre les deux facons, moyenne sur {a.tirages} tirages")

    if a.variable:
        v = np.array([float(l) for l in Path(a.variable).read_text(
            encoding="utf-8").split() if l.strip()])
        if v.size != x.shape[0]:
            raise SystemExit(f"{v.size} valeurs pour {x.shape[0]} echantillons")
        res["variable"] = a.variable
        res["correlation"] = {}
        print(f"\n{'':<12}{'rho':>12}{'p nominal':>14}")
        for mode, s in deux.items():
            rho, p = correlation(s, v, unilateral=a.unilateral)
            res["correlation"][mode] = {"rho": rho, "p_nominal": p}
            print(f"{mode:<12}{rho:>12.4f}{p:>14.4g}")
        if a.nul:
            print(f"\nnul apparie sur l'abondance, {a.nul} listes par mode "
                  f"(cela peut etre long)")
            res["nul_apparie"] = {}
            for mode in deux:
                d = p_par_nul_apparie(x, genes, liste, v, mode=mode,
                                      n_nul=a.nul, ctrl_size=a.ctrl_size,
                                      n_classes=a.classes, graine=a.graine,
                                      unilateral=a.unilateral)
                res["nul_apparie"][mode] = d
                print(f"{mode:<12}{d['rho']:>12.4f}"
                      f"{d['p_nul_apparie']:>14.4g}"
                      f"   (plancher {d['plancher']:.4g})")
        print("\nSi les deux colonnes ne tombent pas du meme cote de votre "
              "seuil, votre conclusion depend du choix du tirage.")
        print("Cet outil s'arrete la : il ne vous dit pas quoi en faire.")

    if a.json:
        Path(a.json).write_text(json.dumps(res, indent=1, ensure_ascii=False),
                                encoding="utf-8")
        print(f"\necrit {a.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
