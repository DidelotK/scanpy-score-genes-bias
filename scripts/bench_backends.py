"""Compare numpy (CPU) et torch CUDA sur le controle negatif : accord et vitesse.

Verifie que les deux backends produisent EXACTEMENT les memes rho (memes seeds,
memes indices) et mesure le temps de chacun, en separant ce qui releve du
tirage des indices (toujours CPU) et du calcul des scores et correlations.

Sert a justifier par la mesure le backend retenu par defaut, plutot que par
supposition.

Usage : python scripts/bench_backends.py [--n-sets 5000]
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
# torch doit etre importe AVANT pyarrow/pandas (voir _torch_first.py).
import _torch_first  # noqa: F401  -- doit rester le premier import

import argparse
import json
import time

import numpy as np
import pandas as pd

import analyze as A
import permnull
from common import DATA


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-sets", type=int, default=5000)
    args = ap.parse_args()
    n_sets = args.n_sets

    try:
        import torch
        has_cuda = torch.cuda.is_available()
    except Exception:  # noqa: BLE001
        torch, has_cuda = None, False

    print(f"{n_sets:,} listes par nul | extrapolation vers "
          f"{A.N_RANDOM:,} = x{A.N_RANDOM / n_sets:.0f}")
    print(f"GPU : {torch.cuda.get_device_name(0) if has_cuda else 'indisponible'}\n")

    sm = json.loads((DATA / "senmayo" / "senmayo_genes.json").read_text())
    rows = []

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
        occupied = np.unique(bins[sig_pos])

        # --- tirage des indices : identique pour les deux backends, CPU ---
        t0 = time.perf_counter()
        rng = np.random.default_rng(A.SEED + 1)
        idx = permnull.sample_matched_indices(bins, sig_pos, n_sets, rng)
        ctrl = permnull.sample_bin_controls(bins, occupied, 50, n_sets, rng)
        t_draw = time.perf_counter() - t0

        # --- calcul : numpy ---
        t0 = time.perf_counter()
        r_cpu = permnull.spearman_null_control_subtracted(
            x, idx, ctrl, age, device="numpy")
        t_cpu = time.perf_counter() - t0

        # --- calcul : cuda ---
        if has_cuda:
            permnull.spearman_null_control_subtracted(
                x, idx[:8], ctrl[:8], age, device="cuda")
            torch.cuda.synchronize()
            t0 = time.perf_counter()
            r_gpu = permnull.spearman_null_control_subtracted(
                x, idx, ctrl, age, device="cuda")
            torch.cuda.synchronize()
            t_gpu = time.perf_counter() - t0
            delta = float(np.abs(r_cpu - r_gpu).max())
        else:
            t_gpu, delta = float("nan"), float("nan")

        print(f"== {gse} ({x.shape[0]:,} genes x {x.shape[1]} echantillons, "
              f"{ctrl.shape[1]} genes de controle par liste)")
        print(f"   tirage des indices (CPU, commun) : {t_draw:7.2f}s")
        print(f"   calcul numpy                     : {t_cpu:7.2f}s")
        print(f"   calcul cuda                      : {t_gpu:7.2f}s"
              f"   accord max|delta| = {delta:.2e}")
        tot_cpu, tot_gpu = t_draw + t_cpu, t_draw + t_gpu
        print(f"   TOTAL numpy {tot_cpu:7.2f}s  |  TOTAL cuda {tot_gpu:7.2f}s"
              f"  -> gain x{tot_cpu / tot_gpu:.2f}" if has_cuda else "")
        print()
        rows.append({"gse": gse, "t_draw": t_draw, "t_cpu": t_cpu,
                     "t_gpu": t_gpu, "max_delta": delta})

    f = A.N_RANDOM / n_sets
    tot_draw = sum(r["t_draw"] for r in rows)
    tot_cpu = sum(r["t_cpu"] for r in rows)
    tot_gpu = sum(r["t_gpu"] for r in rows)
    worst = max((r["max_delta"] for r in rows), default=float("nan"))
    print("=" * 64)
    print(f"Accord numpy/cuda, pire cas : max|delta| = {worst:.2e}")
    print(f"Extrapolation a {A.N_RANDOM:,} listes x 1 nul x 3 jeux :")
    print(f"  tirage des indices (CPU, incompressible) : "
          f"{tot_draw * f / 60:6.1f} min")
    print(f"  calcul numpy                            : "
          f"{tot_cpu * f / 60:6.1f} min   -> total {(tot_draw + tot_cpu) * f / 60:6.1f} min")
    print(f"  calcul cuda                             : "
          f"{tot_gpu * f / 60:6.1f} min   -> total {(tot_draw + tot_gpu) * f / 60:6.1f} min")
    print("=" * 64)


if __name__ == "__main__":
    main()
