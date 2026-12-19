"""Verifie que notre score primaire est numeriquement IDENTIQUE a scanpy.

Le pre-enregistrement (QUESTION.md sect. 6.3) fixe comme score primaire
`scanpy.tl.score_genes`. L'analyse ne l'importe pas : sur cette machine, le
controle d'application de Windows bloque par intermittence le chargement des
extensions compilees (scanpy tire scikit-learn, puis torch), et une analyse dont
le resultat depend de la reussite d'un import n'est pas reproductible.

Ce test est la contrepartie : il compare, sur les donnees reelles des trois
jeux, notre reimplementation a scanpy lui-meme. Il echoue si l'equivalence est
rompue. Il est le SEUL endroit du depot qui importe scanpy, et son echec par
import indisponible est signale comme tel, sans faire echouer l'analyse.

Usage : python scripts/test_score_genes.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import json

import numpy as np
import pandas as pd

import analyze as A
from common import DATA, RESULTS

TOL = 1e-10


def main() -> int:
    try:
        import anndata
        import scanpy as sc
    except Exception as exc:  # noqa: BLE001 - on veut le message exact
        print("scanpy indisponible dans ce processus, test NON CONCLUANT :")
        print(f"  {type(exc).__name__}: {exc}")
        print("\nRelancer. Si l'import echoue de maniere repetee, le blocage")
        print("n'est plus intermittent et il faut le signaler dans le rapport.")
        return 2

    print(f"scanpy {sc.__version__} / anndata {anndata.__version__}\n")
    sm = json.loads((DATA / "senmayo" / "senmayo_genes.json").read_text())

    ok = True
    persist = {"tolerance": TOL, "scanpy": sc.__version__,
               "anndata": anndata.__version__, "datasets": {}}
    for gse, cfg in A.DATASETS.items():
        expr_raw = pd.read_parquet(DATA / gse / "expression.parquet")
        meta = pd.read_csv(DATA / gse / "metadata.csv")
        meta = meta[meta["gsm"].isin(expr_raw.columns)]
        expr_raw = expr_raw[meta["gsm"].tolist()]
        expr = A.filter_genes(A.normalise(expr_raw, cfg["norm"]))
        present = [g for g in sm["genes"] if g in expr.index]

        ours = A.score_control_subtracted(expr, present)

        # scanpy attend cellules x genes : on transpose.
        ad = anndata.AnnData(X=expr.T.to_numpy(dtype=np.float64).copy())
        ad.var_names = expr.index.astype(str)
        ad.obs_names = expr.columns.astype(str)
        sc.tl.score_genes(ad, present, score_name="s",
                          ctrl_size=50, n_bins=25, random_state=0)
        theirs = ad.obs["s"].to_numpy()

        delta = float(np.abs(ours - theirs).max())
        status = "OK" if delta <= TOL else "ECART"
        if delta > TOL:
            ok = False
        persist["datasets"][gse] = {"n": len(ours), "max_abs_delta": delta}
        print(f"  {gse:<11} n={len(ours):>4}  max|delta| = {delta:.3e}  [{status}]")

    # Les rapports citent ces ecarts : ils doivent sortir d'un fichier.
    persist["equivalence_ok"] = ok
    RESULTS.mkdir(parents=True, exist_ok=True)
    dest = RESULTS / "tests_equivalence_scanpy.json"
    dest.write_text(json.dumps(persist, indent=2))
    print(f"\nEcrit : {dest}")
    print()
    if not ok:
        print(f"ECHEC : la reimplementation s'ecarte de scanpy de plus de {TOL:.0e}.")
        print("Ne pas publier de chiffre issu du score primaire avant correction.")
        return 1
    print(f"EQUIVALENCE OK — score primaire identique a scanpy.tl.score_genes "
          f"a {TOL:.0e} pres, sur les trois jeux.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
