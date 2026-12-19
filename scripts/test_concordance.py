"""Test de concordance des backends du controle negatif.

Garde-fou : un portage GPU silencieusement faux est pire qu'un calcul lent.
On compare, sur le meme jeu reduit et avec le MEME seed, quatre chemins de
calcul qui doivent donner le meme resultat :

  1. reference  : boucle naive, scipy.stats.spearmanr liste par liste
  2. numpy      : noyau vectorise CPU (permnull, backend numpy)
  3. torch-cpu  : noyau vectorise torch sur CPU
  4. torch-cuda : noyau vectorise torch sur GPU (RTX 5090, sm_120)

Le test echoue (code de sortie 1) si un backend s'ecarte de la reference de
plus de TOL. On compare aussi float64 et float32 sur GPU pour documenter
pourquoi float64 est impose.

Usage : python scripts/test_concordance.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
# torch doit etre importe AVANT pyarrow/pandas (voir _torch_first.py).
import _torch_first  # noqa: F401  -- doit rester le premier import

import json
import time

import numpy as np
import pandas as pd
from scipy import stats

import analyze as A
import permnull
from common import DATA, RESULTS, die

TOL = 1e-10
N_SETS = 500           # petit cas, suffisant pour detecter un portage faux
GSE = "GSE113957"      # jeu de reference du test


def build_case():
    """Prepare un cas reduit : matrice z-scoree, classes, positions SenMayo."""
    sm = json.loads((DATA / "senmayo" / "senmayo_genes.json").read_text())
    cfg = A.DATASETS[GSE]
    expr_raw = pd.read_parquet(DATA / GSE / "expression.parquet")
    meta = pd.read_csv(DATA / GSE / "metadata.csv")
    meta = meta[meta["gsm"].isin(expr_raw.columns)]
    expr_raw = expr_raw[meta["gsm"].tolist()]
    age = meta["age"].to_numpy(dtype=float)

    expr = A.filter_genes(A.normalise(expr_raw, cfg["norm"]))
    bins = permnull.scanpy_bins(expr.mean(axis=1).to_numpy(), A.N_BINS)
    pos = {g: i for i, g in enumerate(expr.index)}
    sig_pos = np.array([pos[g] for g in sm["genes"] if g in pos])
    x = expr.to_numpy(dtype=np.float64)
    z = permnull.zscore_matrix(x)
    return z, bins, sig_pos, age, x


def main() -> None:
    try:
        import torch
    except ImportError:
        torch = None

    z, bins, sig_pos, age, x = build_case()
    print(f"Cas de test : {GSE} | z = {z.shape} | SenMayo k = {len(sig_pos)} "
          f"| {N_SETS} listes | seed = {A.SEED + 1}\n")

    # Memes indices pour tous les backends : seule la voie de calcul change.
    rng = np.random.default_rng(A.SEED + 1)
    idx = permnull.sample_matched_indices(bins, sig_pos, N_SETS, rng)

    # 1. reference naive
    t0 = time.perf_counter()
    ref = np.array([stats.spearmanr(z[i].mean(axis=0), age)[0] for i in idx])
    t_ref = time.perf_counter() - t0
    print(f"  reference (boucle scipy) : {t_ref:7.3f}s")

    results = {}
    t0 = time.perf_counter()
    results["numpy"] = permnull.spearman_null(z, idx, age, device="numpy")
    print(f"  numpy  (vectorise CPU)   : {time.perf_counter() - t0:7.3f}s")

    if torch is not None:
        t0 = time.perf_counter()
        results["torch-cpu"] = permnull.spearman_null(z, idx, age, device="cpu")
        print(f"  torch-cpu                : {time.perf_counter() - t0:7.3f}s")
        if torch.cuda.is_available():
            # Premier appel : inclut l'initialisation CUDA, on le jette.
            permnull.spearman_null(z, idx[:10], age, device="cuda")
            torch.cuda.synchronize()
            t0 = time.perf_counter()
            results["torch-cuda"] = permnull.spearman_null(z, idx, age, device="cuda")
            torch.cuda.synchronize()
            print(f"  torch-cuda ({torch.cuda.get_device_name(0)})"
                  f" : {time.perf_counter() - t0:7.3f}s")
        else:
            print("  torch-cuda               : INDISPONIBLE (pas de GPU CUDA)")
    else:
        print("  torch                    : NON INSTALLE, backends torch non testes")

    print()
    ok = True
    persist = {"tolerance": TOL, "n_sets": N_SETS, "backends": {}}
    for name, val in results.items():
        delta = float(np.abs(val - ref).max())
        verdict = "OK" if delta <= TOL else "ECART"
        if delta > TOL:
            ok = False
        persist["backends"][name] = delta
        print(f"  {name:<12} vs reference : max|delta| = {delta:.3e}  [{verdict}]")

    # --- pourquoi float64 : demonstration de la perte en float32 ---
    if torch is not None and torch.cuda.is_available():
        import torch as _t
        dev = _t.device("cuda")
        zt32 = _t.as_tensor(z, dtype=_t.float32, device=dev)
        at = _t.as_tensor(stats.rankdata(age), dtype=_t.float32, device=dev)
        at = at - at.mean()
        it = _t.as_tensor(idx, dtype=_t.long, device=dev)
        sc = zt32[it].mean(dim=1)
        order = sc.argsort(dim=1)
        rk = _t.empty_like(order)
        rk.scatter_(1, order, _t.arange(sc.shape[1], device=dev).expand_as(order))
        sr = rk.to(_t.float32)
        sr = sr - sr.mean(dim=1, keepdim=True)
        rho32 = ((sr @ at) / _t.sqrt((sr * sr).sum(dim=1) * (at * at).sum())).cpu().numpy()
        persist["float32_sur_gpu"] = float(np.abs(rho32 - ref).max())
        print(f"\n  (info) meme calcul en float32 sur GPU : "
              f"max|delta| = {persist['float32_sur_gpu']:.3e}"
              f"  -> float64 est impose dans permnull.py")

    # ---- deuxieme test : nul sur le SCORE PRIMAIRE (controle soustrait) ----
    print("\n  -- nul a score primaire (controle soustrait) --")
    occupied = np.unique(bins[sig_pos])
    rng2 = np.random.default_rng(A.SEED + 1)
    idx2 = permnull.sample_matched_indices(bins, sig_pos, N_SETS, rng2)
    ctrl2 = permnull.sample_bin_controls(bins, occupied, 50, N_SETS, rng2)

    cs_ref = permnull.spearman_null_control_subtracted(
        x, idx2, ctrl2, age, device="numpy")
    if torch is not None and torch.cuda.is_available():
        permnull.spearman_null_control_subtracted(
            x, idx2[:8], ctrl2[:8], age, device="cuda")
        torch.cuda.synchronize()
        t0 = time.perf_counter()
        cs_gpu = permnull.spearman_null_control_subtracted(
            x, idx2, ctrl2, age, device="cuda")
        torch.cuda.synchronize()
        dt = time.perf_counter() - t0
        delta = float(np.abs(cs_gpu - cs_ref).max())
        persist["score_primaire_cuda_vs_numpy"] = delta
        v = "OK" if delta <= TOL else "ECART"
        if delta > TOL:
            ok = False
        print(f"  torch-cuda vs numpy       : max|delta| = {delta:.3e}  [{v}]"
              f"  ({dt:.3f}s)")
    else:
        print("  torch-cuda                : INDISPONIBLE")

    print()
    # Les chiffres de ce test sont cites par les rapports : ils doivent sortir
    # d'un fichier, comme tous les autres.
    RESULTS.mkdir(parents=True, exist_ok=True)
    dest = RESULTS / "tests_concordance.json"
    persist["concordance_ok"] = ok
    dest.write_text(json.dumps(persist, indent=2))
    if not ok:
        die(f"concordance ECHOUEE : un backend s'ecarte de plus de {TOL:.0e}")
    print(f"CONCORDANCE OK — tous les backends testes coincident a {TOL:.0e} pres.")
    print(f"Ecrit : {dest}")


if __name__ == "__main__":
    main()
