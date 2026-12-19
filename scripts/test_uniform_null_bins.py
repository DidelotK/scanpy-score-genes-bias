"""Mesure l'effet d'un defaut de specification du nul UNIFORME.

Le probleme
-----------
`scanpy.tl.score_genes` tire ses genes de controle dans les classes d'abondance
**occupees par la liste qu'il score**.

- Nul APPARIE : les listes aleatoires occupent par construction exactement les
  memes classes que SenMayo. Tirer les controles dans les classes de SenMayo est
  donc **exact**.
- Nul UNIFORME : les listes aleatoires couvrent presque toutes les classes
  (124 genes sur 25 classes en touchent ~24,8 en moyenne). Leur faire tirer des
  controles dans les seules classes de SenMayo est **mal specifie**.

Ce script compare, sur les trois jeux de l'analyse 01, le nul uniforme calcule
des deux facons, et chiffre l'ecart sur le p rapporte. Il ne corrige rien : il
mesure, pour que la decision de corriger repose sur un nombre.

Usage : python scripts/test_uniform_null_bins.py [--n-sets 5000] [--device cuda]
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import _torch_first  # noqa: F401  -- doit rester le premier import

import argparse
import json

import numpy as np
import pandas as pd
from scipy import stats

import analyze as A
import permnull
from common import DATA


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-sets", type=int, default=5000)
    ap.add_argument("--device", default="numpy")
    args = ap.parse_args()

    sm = json.loads((DATA / "senmayo" / "senmayo_genes.json").read_text())
    print(f"{args.n_sets:,} listes | backend {args.device}\n")
    print(f"{'jeu':<12} {'rho obs':>8} {'p (classes SenMayo)':>21} "
          f"{'p (toutes classes)':>20} {'ecart':>9}")
    print("-" * 74)

    for gse, cfg in A.DATASETS.items():
        expr_raw = pd.read_parquet(DATA / gse / "expression.parquet")
        meta = pd.read_csv(DATA / gse / "metadata.csv")
        meta = meta[meta["gsm"].isin(expr_raw.columns)]
        expr_raw = expr_raw[meta["gsm"].tolist()]
        age = meta["age"].to_numpy(dtype=float)
        expr = A.filter_genes(A.normalise(expr_raw, cfg["norm"]))
        x = expr.to_numpy(dtype=np.float64)

        bins = permnull.scanpy_bins(expr.mean(axis=1).to_numpy(), A.N_BINS)
        pos = {g: i for i, g in enumerate(expr.index)}
        sig_pos = np.array([pos[g] for g in sm["genes"] if g in pos])
        present = [g for g in sm["genes"] if g in pos]

        rho_obs = stats.spearmanr(A.score_control_subtracted(expr, present), age)[0]

        occ_senmayo = np.unique(bins[sig_pos])
        occ_all = np.unique(bins)

        # Memes listes de genes dans les deux cas : seules changent les classes
        # d'ou proviennent les genes de controle.
        rng = np.random.default_rng(A.SEED + 2)
        idx_u = permnull.sample_uniform_indices(
            x.shape[0], sig_pos, len(present), args.n_sets, rng)

        res = {}
        for label, occ in (("senmayo", occ_senmayo), ("all", occ_all)):
            r2 = np.random.default_rng(A.SEED + 99)
            ctrl = permnull.sample_bin_controls(bins, occ, 50, args.n_sets, r2)
            null = permnull.spearman_null_control_subtracted(
                x, idx_u, ctrl, age, device=args.device)
            res[label] = {
                "p": float((np.sum(null >= rho_obs) + 1) / (args.n_sets + 1)),
                "mean": float(null.mean()), "sd": float(null.std()),
            }

        d = abs(res["senmayo"]["p"] - res["all"]["p"])
        print(f"{gse:<12} {rho_obs:+8.3f} {res['senmayo']['p']:>21.4f} "
              f"{res['all']['p']:>20.4f} {d:>9.4f}")
        print(f"{'':12} {'':8} {'nul: moy ' + format(res['senmayo']['mean'], '+.3f'):>21} "
              f"{'nul: moy ' + format(res['all']['mean'], '+.3f'):>20}")
        print(f"{'':12} {'':8} {'sd ' + format(res['senmayo']['sd'], '.3f'):>21} "
              f"{'sd ' + format(res['all']['sd'], '.3f'):>20}")
        print(f"{'':12} classes : SenMayo en occupe {len(occ_senmayo)}, "
              f"le transcriptome en compte {len(occ_all)}")
        print()


if __name__ == "__main__":
    main()
