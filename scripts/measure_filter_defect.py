"""Mesure ce que le filtre de detection defectueux a change (releve 2026-12-19).

`filter_genes(rule="legacy")` prend pour seuil le minimum GLOBAL de la matrice.
Sur du RNA-seq ce minimum vaut 0 et la regle fonctionne ; sur du microarray
elle ne retire presque rien. Ce script chiffre l'ecart entre les deux regles
sur les trois jeux de l'analyse 01, et persiste le resultat.

Il ne refait PAS l'analyse 01 : il mesure le nombre de genes concernes, leur
place dans les classes d'abondance, et l'effet sur le score observe et son
nul apparie, a nombre de tirages reduit.

Usage : python scripts/measure_filter_defect.py [--n-random 20000] [--device cuda]
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import _torch_first  # noqa: F401

import argparse
import json

import numpy as np
import pandas as pd
from scipy import stats

import permnull
from analyze import (DATASETS, N_BINS, SEED, filter_genes, normalise,
                     score_control_subtracted)
from common import DATA, RESULTS


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-random", type=int, default=20_000)
    ap.add_argument("--device", default="cuda")
    args = ap.parse_args()

    senmayo = json.loads((DATA / "senmayo" / "senmayo_genes.json").read_text())["genes"]
    out = []
    for gse, cfg in DATASETS.items():
        raw = pd.read_parquet(DATA / gse / "expression.parquet")
        meta = pd.read_csv(DATA / gse / "metadata.csv")
        meta = meta[meta["gsm"].isin(raw.columns)]
        raw = raw[meta["gsm"].tolist()]
        age = meta["age"].to_numpy(dtype=float)
        norm = normalise(raw, cfg["norm"])

        row = {"dataset": gse, "n_genes_before": int(norm.shape[0]),
               "matrix_min": float(norm.min().min())}
        for rule in ("legacy", "absolute"):
            expr = filter_genes(norm, rule=rule)
            present = [g for g in senmayo if g in expr.index]
            obs = score_control_subtracted(expr, present)
            rho = float(stats.spearmanr(obs, age)[0])

            bins = permnull.scanpy_bins(expr.mean(axis=1).to_numpy(), N_BINS)
            pos = {g: i for i, g in enumerate(expr.index)}
            sig = np.array([pos[g] for g in present])
            occ = np.unique(bins[sig])
            rng = np.random.default_rng(SEED + 1)
            idx = permnull.sample_matched_indices(bins, sig, args.n_random, rng)
            ctrl = permnull.sample_bin_controls(bins, occ, 50, args.n_random, rng)
            null = permnull.spearman_null_control_subtracted(
                expr.to_numpy(dtype=np.float64), idx, ctrl, age,
                device=args.device)
            row |= {
                f"{rule}__n_genes": int(expr.shape[0]),
                f"{rule}__n_senmayo": len(present),
                f"{rule}__rho": rho,
                f"{rule}__p_matched": float((np.sum(null >= rho) + 1)
                                            / (args.n_random + 1)),
                f"{rule}__null_mean": float(null.mean()),
                f"{rule}__null_sd": float(null.std()),
            }
        row["genes_removed_by_rule"] = row["legacy__n_genes"] - row["absolute__n_genes"]
        out.append(row)
        print(f"{gse:<12} min={row['matrix_min']:.3g}  "
              f"legacy {row['legacy__n_genes']:,} genes -> absolute "
              f"{row['absolute__n_genes']:,} ({row['genes_removed_by_rule']:,} de plus retires)")
        print(f"{'':12} rho {row['legacy__rho']:+.3f} -> {row['absolute__rho']:+.3f} | "
              f"p apparie {row['legacy__p_matched']:.4f} -> {row['absolute__p_matched']:.4f} | "
              f"nul {row['legacy__null_mean']:+.3f} -> {row['absolute__null_mean']:+.3f}")

    RESULTS.mkdir(parents=True, exist_ok=True)
    path = RESULTS / "defaut_filtre.json"
    path.write_text(json.dumps(
        {"note": "mesure du defaut du filtre de detection, releve le 2026-12-19",
         "n_random_sets": args.n_random, "seed": SEED, "datasets": out}, indent=2))
    print(f"\nEcrit : {path}")


if __name__ == "__main__":
    main()
