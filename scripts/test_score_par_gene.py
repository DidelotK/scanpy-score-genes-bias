"""Epreuves de `score_par_gene.py`, le fichier autonome.

Ce que ces epreuves etablissent :
  1. le mode `par_classe` est numeriquement IDENTIQUE a `scanpy.tl.score_genes`,
     tirage compris, sur une matrice reelle ;
  2. il est identique aussi a la replique du depot (`analyze.py`), qui sert aux
     analyses -- deux chemins independants qui doivent tomber ensemble ;
  3. le mode `par_gene` fait bien UN tirage PAR GENE : une classe portant m
     genes de la liste recoit m tirages, et le poids total vaut le nombre de
     genes ;
  4. les erreurs d'emploi s'arretent au lieu de rendre un nombre.

Le fichier autonome ne doit RIEN importer du depot : une epreuve le verifie.

Usage :
    .venv\\Scripts\\python.exe -I scripts/test_score_par_gene.py
    .venv-scanpy-test\\Scripts\\python.exe -I scripts/test_score_par_gene.py
Le premier environnement n'a pas scanpy : l'epreuve 1 y est declaree NON
CONCLUANTE, jamais reussie en silence. Le second l'execute.
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_RACINE = _Path(__file__).resolve().parent.parent
_sys.path.insert(0, str(_RACINE))
_sys.path.insert(0, str(_RACINE / "scripts"))

import json

import numpy as np

import score_par_gene as S

TOL = 1e-10
ECHECS: list[str] = []
NON_CONCLUANTES: list[str] = []


def exige(condition: bool, quoi: str) -> None:
    if not condition:
        ECHECS.append(quoi)


def matrice_reelle() -> tuple[np.ndarray, list[str], list[str]]:
    """Une unite de cellules uniques de l'analyse 06, et une liste publiee."""
    f = _RACINE / "results" / "sc06" / "unites" / "Be_cell.npz"
    if not f.exists():
        raise SystemExit(f"{f} absent : relancer l'analyse 06, ou adapter "
                         f"cette epreuve a une autre matrice du depot")
    z = np.load(f, allow_pickle=True)
    x = np.asarray(z["x"], dtype=np.float64)
    genes = [str(g) for g in z["genes"]]
    pop = json.loads((_RACINE / "data" / "msigdb05" / "population05.json")
                     .read_text(encoding="utf-8"))["listes"]
    liste = next(l["genes"] for l in pop if l["nom"] == "WP_IL6_SIGNALING")
    return x, genes, liste


def identique_a_scanpy() -> None:
    try:
        import anndata
        import scanpy as sc
    except Exception as exc:  # noqa: BLE001 -- on veut le message exact
        NON_CONCLUANTES.append(
            f"identite avec scanpy : import indisponible dans cet "
            f"environnement ({type(exc).__name__}: {exc}). Relancer avec "
            f".venv-scanpy-test, qui le porte.")
        return

    x, genes, liste = matrice_reelle()
    ad = anndata.AnnData(X=x.copy(), var={"nom": genes})
    ad.var_names = genes
    sc.tl.score_genes(ad, [g for g in liste if g in set(genes)],
                      score_name="s", ctrl_size=S.CTRL_SIZE,
                      n_bins=S.N_CLASSES, random_state=0)
    attendu = np.asarray(ad.obs["s"], dtype=np.float64)
    obtenu = S.scores(x, genes, liste, mode="par_classe", graine=0)
    ecart = float(np.max(np.abs(attendu - obtenu)))
    exige(ecart < TOL,
          f"identite avec scanpy {sc.__version__} rompue : ecart maximal "
          f"{ecart:.3g} au-dessus de {TOL:g}")
    print(f"  scanpy {sc.__version__} / anndata {anndata.__version__} : "
          f"ecart maximal {ecart:.3g}")


def identique_a_la_replique_du_depot() -> None:
    """Le depot a sa propre replique de scanpy ; les deux doivent coincider."""
    try:
        import pandas as pd

        import analyze as A
    except Exception as exc:  # noqa: BLE001
        NON_CONCLUANTES.append(f"identite avec analyze.py : {exc}")
        return
    x, genes, liste = matrice_reelle()
    expr = pd.DataFrame(x.T, index=genes)          # analyze attend genes x echantillons
    attendu = A.score_control_subtracted(expr, liste, ctrl_size=S.CTRL_SIZE,
                                        n_bins=S.N_CLASSES, random_state=0)
    obtenu = S.scores(x, genes, liste, mode="par_classe", graine=0)
    ecart = float(np.max(np.abs(attendu - obtenu)))
    exige(ecart < TOL,
          f"le fichier autonome et analyze.py divergent : ecart maximal "
          f"{ecart:.3g}")


def un_tirage_par_gene() -> None:
    """Une classe portant m genes de la liste doit recevoir m tirages.

    On le lit sur les poids, pas sur le score : le score melangerait l'effet du
    tirage et celui des valeurs.
    """
    rng = np.random.default_rng(0)
    classes = np.repeat(np.arange(4), 25)          # 4 classes de 25 genes
    # la liste met 3 genes dans la classe 0 et 1 seul dans la classe 1
    idx = np.array([0, 1, 2, 25])
    poids = S._poids_temoins("par_gene", classes, idx, ctrl_size=5, rng=rng)
    somme_c0 = poids[classes == 0].sum()
    somme_c1 = poids[classes == 1].sum()
    exige(abs(somme_c0 - 3.0) < 1e-12,
          f"la classe portant 3 genes pese {somme_c0} au lieu de 3")
    exige(abs(somme_c1 - 1.0) < 1e-12,
          f"la classe portant 1 gene pese {somme_c1} au lieu de 1")
    exige(abs(poids.sum() - len(idx)) < 1e-12,
          f"le poids total vaut {poids.sum()} au lieu de {len(idx)}")

    # et le comportement de scanpy, lui, ne distingue pas les deux classes
    rng2 = np.random.default_rng(0)
    pc = S._poids_temoins("par_classe_nul", classes, idx, ctrl_size=5, rng=rng2)
    exige(abs(pc[classes == 0].sum() - pc[classes == 1].sum()) < 1e-12,
          "le tirage par classe devrait peser pareil sur les deux classes : "
          "c'est exactement le defaut audite, et l'epreuve ne le voit pas")


def classes_comme_scanpy() -> None:
    """Le decoupage est par RANGS, pas par quantiles de meme effectif."""
    moyenne = np.array([0.0, 0.0, 0.0, 1.0, 2.0, 3.0])
    c = S.classes_abondance(moyenne, n_classes=3)
    exige(c[0] == c[1] == c[2],
          "des valeurs egales doivent tomber dans la meme classe (rang « min »)")
    exige(len(np.unique(c)) > 1, "toutes les valeurs dans une seule classe")


def deterministe_et_sensible_a_la_graine() -> None:
    x, genes, liste = matrice_reelle()
    a1 = S.scores(x, genes, liste, mode="par_gene", graine=3)
    a2 = S.scores(x, genes, liste, mode="par_gene", graine=3)
    a3 = S.scores(x, genes, liste, mode="par_gene", graine=4)
    exige(np.array_equal(a1, a2), "deux appels a graine egale different")
    exige(not np.array_equal(a1, a3),
          "deux graines differentes donnent le meme resultat : le tirage n'est "
          "pas aleatoire du tout")


def les_erreurs_s_arretent() -> None:
    x, genes, _ = matrice_reelle()
    for liste, quoi in (([], "liste vide"),
                        (["GENE_QUI_N_EXISTE_PAS"], "liste hors matrice")):
        try:
            S.scores(x, genes, liste)
        except ValueError:
            continue
        ECHECS.append(f"{quoi} : aucune erreur levee, un nombre a ete rendu")
    try:
        S.scores(x, genes, ["TP53"], mode="par_lune")
        ECHECS.append("un mode inconnu n'a pas leve d'erreur")
    except (ValueError, KeyError):
        pass
    try:
        S.scores(x[:, :3], genes, ["TP53"])
        ECHECS.append("une matrice aux dimensions fausses n'a pas leve d'erreur")
    except ValueError:
        pass


def le_p_du_nul_ne_vaut_jamais_zero() -> None:
    x, genes, liste = matrice_reelle()
    v = np.arange(x.shape[0], dtype=float)
    d = S.p_par_nul_apparie(x, genes, liste, v, mode="par_gene", n_nul=40,
                            graine=0)
    exige(d["p_nul_apparie"] >= d["plancher"] - 1e-12,
          f"p {d['p_nul_apparie']} sous son propre plancher {d['plancher']}")
    exige(d["p_nul_apparie"] > 0, "le p empirique vaut zero, ce qui est faux")
    exige(d["n_nul_utilisees"] > 0, "aucune liste du nul utilisee")


def le_fichier_est_autonome() -> None:
    """Aucun import du depot dans le fichier qu'on demande aux gens de copier."""
    code = (_RACINE / "score_par_gene.py").read_text(encoding="utf-8")
    interdits = [l.strip() for l in code.splitlines()
                 if l.strip().startswith(("import ", "from "))
                 and any(m in l for m in ("analyze", "permnull", "common",
                                          "ctrlvariants", "provenance",
                                          "score_signatures"))]
    exige(not interdits,
          f"le fichier autonome importe le depot : {interdits}")


def main() -> int:
    for epreuve in (classes_comme_scanpy, un_tirage_par_gene,
                    deterministe_et_sensible_a_la_graine,
                    les_erreurs_s_arretent, le_p_du_nul_ne_vaut_jamais_zero,
                    le_fichier_est_autonome,
                    identique_a_la_replique_du_depot, identique_a_scanpy):
        print(f"- {epreuve.__name__}")
        epreuve()
    if NON_CONCLUANTES:
        print("\nNON CONCLUANT :")
        for n in NON_CONCLUANTES:
            print(f"  - {n}")
    if ECHECS:
        print(f"\nECHEC : {len(ECHECS)} epreuve(s)")
        for e in ECHECS:
            print(f"  - {e}")
        return 1
    if NON_CONCLUANTES:
        print("\nLe reste passe, mais une epreuve au moins n'a pas pu conclure.")
        return 2
    print("\nOK : toutes les epreuves passent, identite avec scanpy comprise")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
