"""Analyse 02 — le choix du modele nul change-t-il la conclusion sur 49 tissus GTEx ?

Execute le protocole fige dans QUESTION-02.md. Ne modifie aucun critere.

Pour chaque tissu : score SenMayo par echantillon, rho de Spearman avec l'age,
et DEUX p empiriques -- l'un contre des listes aleatoires appariees sur
l'abondance, l'autre contre des listes de meme taille seulement (type markeR).

Sorties (results/gtex/) :
  resultats_gtex.json / .csv   tous les chiffres, source unique du rapport
  fig03_nuls_par_tissu.png     p apparie contre p uniforme, 49 tissus
  fig04_biais_du_nul.png       moyenne du nul apparie par tissu (H2)

Usage : python scripts/analyze_gtex.py [--device cuda] [--n-random 20000]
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

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

import permnull
from analyze import (MIN_DETECTED_FRAC, N_BINS, SEED, filter_genes,
                     min_detectable_rho, score_control_subtracted, score_zmean)
from common import DATA, RESULTS, die

GTEX = DATA / "GTEx_v8"
OUT = RESULTS / "gtex"
N_RANDOM_DEFAULT = 20_000     # QUESTION-02.md sect. 3, justifie avant analyse
CTRL_SIZE = 50


def benjamini_hochberg(p: np.ndarray) -> np.ndarray:
    """q-values BH. Les tissus ne sont PAS independants : voir QUESTION-02 §5."""
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n)
    q[order] = np.clip(ranked, 0, 1)
    return q


def run_tissue(slug: str, tissue: str, samples: pd.DataFrame,
               senmayo: list[str], n_random: int, device: str) -> dict | None:
    path = GTEX / "tissues" / f"{slug}.parquet"
    if not path.exists():
        die(f"{slug} : {path} absent. Lancer scripts/download_gtex.py")

    expr_raw = pd.read_parquet(path)
    sub = samples[samples["tissue_slug"] == slug]
    cols = [c for c in expr_raw.columns if c in set(sub["sampid"])]
    expr_raw = expr_raw[cols]
    age = sub.set_index("sampid").loc[cols, "age"].to_numpy(dtype=float)

    # log2(TPM + 1), puis filtrage des genes, tissu par tissu.
    expr = filter_genes(np.log2(expr_raw.astype(np.float64) + 1.0))
    n_samples = expr.shape[1]
    present = [g for g in senmayo if g in expr.index]
    if len(present) < 50:
        die(f"{slug} : seulement {len(present)} genes SenMayo retrouves")

    mean_expr = expr.mean(axis=1)
    bins_arr = permnull.scanpy_bins(mean_expr.to_numpy(), N_BINS)
    gene_pos = {g: i for i, g in enumerate(expr.index)}
    sig_pos = np.array([gene_pos[g] for g in present])
    occupied = np.unique(bins_arr[sig_pos])

    s_primary = score_control_subtracted(expr, present)
    s_secondary = score_zmean(expr, present)
    rho_p, p_p = stats.spearmanr(s_primary, age)
    rho_s, p_s = stats.spearmanr(s_secondary, age)

    x = expr.to_numpy(dtype=np.float64)

    t0 = time.perf_counter()
    rng_m = np.random.default_rng(SEED + 1)
    idx_m = permnull.sample_matched_indices(bins_arr, sig_pos, n_random, rng_m)
    ctrl_m = permnull.sample_bin_controls(bins_arr, occupied, CTRL_SIZE,
                                          n_random, rng_m)
    null_m = permnull.spearman_null_control_subtracted(
        x, idx_m, ctrl_m, age, device=device)
    p_matched = float((np.sum(null_m >= rho_p) + 1) / (n_random + 1))

    rng_u = np.random.default_rng(SEED + 2)
    idx_u = permnull.sample_uniform_indices(
        x.shape[0], sig_pos, len(present), n_random, rng_u)
    # Controles tires dans les classes occupees par la liste SCOREE : une liste
    # uniforme les couvre quasiment toutes, d'ou np.unique(bins_arr) et non les
    # seules classes de SenMayo. Voir scripts/test_uniform_null_bins.py.
    ctrl_u = permnull.sample_bin_controls(bins_arr, np.unique(bins_arr),
                                          CTRL_SIZE, n_random, rng_u)
    null_u = permnull.spearman_null_control_subtracted(
        x, idx_u, ctrl_u, age, device=device)
    p_uniform = float((np.sum(null_u >= rho_p) + 1) / (n_random + 1))
    secs = time.perf_counter() - t0

    return {
        "tissue": tissue,
        "slug": slug,
        "n_samples": int(n_samples),
        "n_genes": int(expr.shape[0]),
        "n_senmayo_present": len(present),
        "rho_primary": float(rho_p),
        "p_primary_nominal": float(p_p),
        "rho_secondary": float(rho_s),
        "p_secondary_nominal": float(p_s),
        "p_matched_null": p_matched,
        "p_uniform_null": p_uniform,
        "null_matched_mean_rho": float(null_m.mean()),
        "null_matched_sd_rho": float(null_m.std()),
        "null_uniform_mean_rho": float(null_u.mean()),
        "null_uniform_sd_rho": float(null_u.std()),
        "min_detectable_rho": min_detectable_rho(n_samples),
        "seconds": round(secs, 1),
    }


def evaluate(res: list[dict], n_random: int) -> dict:
    """Applique LITTERALEMENT les criteres de QUESTION-02.md sect. 2."""
    pm = np.array([r["p_matched_null"] for r in res])
    pu = np.array([r["p_uniform_null"] for r in res])
    qm = benjamini_hochberg(pm)
    qu = benjamini_hochberg(pu)
    for r, a, b in zip(res, qm, qu):
        r["q_matched_null"] = float(a)
        r["q_uniform_null"] = float(b)

    n = len(res)
    disc_raw = int(np.sum((pm < 0.05) != (pu < 0.05)))
    disc_fdr = int(np.sum((qm < 0.05) != (qu < 0.05)))

    def h1(d: int) -> str:
        if d >= 10:
            return "le choix du nul change materiellement la reponse"
        if d <= 4:
            return "le choix du nul est largement indifferent"
        return "intermediaire"

    m = np.array([r["null_matched_mean_rho"] for r in res])
    frac_biased = float(np.mean(np.abs(m) > 0.05))
    if frac_biased >= 0.25:
        h2 = "SOUTENUE : le nul apparie n'est pas centre sur zero"
    elif frac_biased < 0.10:
        h2 = "REFUTEE : le nul apparie est bien centre sur zero"
    else:
        h2 = "intermediaire"

    f = float(np.mean(pm > pu))
    if f >= 0.90:
        h3 = "l'appariement est systematiquement PLUS SEVERE"
    elif f <= 0.10:
        h3 = "l'appariement est systematiquement PLUS PERMISSIF"
    else:
        h3 = "NON SYSTEMATIQUE : l'appariement change la reponse dans les deux sens"

    return {
        "n_tissues": n,
        "n_random_sets": n_random,
        "H1_discordance_raw": disc_raw,
        "H1_discordance_fdr": disc_fdr,
        "H1_verdict_raw": h1(disc_raw),
        "H1_verdict_fdr": h1(disc_fdr),
        "H2_frac_tissues_biased_null": frac_biased,
        "H2_verdict": h2,
        "H2_null_mean_rho_min": float(m.min()),
        "H2_null_mean_rho_max": float(m.max()),
        "H3_frac_matched_stricter": f,
        "H3_verdict": h3,
        "n_signif_matched_raw": int(np.sum(pm < 0.05)),
        "n_signif_uniform_raw": int(np.sum(pu < 0.05)),
        "n_signif_matched_fdr": int(np.sum(qm < 0.05)),
        "n_signif_uniform_fdr": int(np.sum(qu < 0.05)),
        "n_positive_rho": int(np.sum([r["rho_primary"] > 0 for r in res])),
    }


def make_figures(res: list[dict], ev: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    pm = np.array([r["p_matched_null"] for r in res])
    pu = np.array([r["p_uniform_null"] for r in res])
    flip = (pm < 0.05) != (pu < 0.05)

    fig, ax = plt.subplots(figsize=(7.2, 7))
    lo = max(min(pm.min(), pu.min()) / 2, 1e-5)
    ax.plot([lo, 1], [lo, 1], color="#a0aec0", lw=1, ls="--", zorder=1)
    ax.axhline(0.05, color="#c53030", lw=.9, ls=":", zorder=1)
    ax.axvline(0.05, color="#c53030", lw=.9, ls=":", zorder=1)
    ax.scatter(pu[~flip], pm[~flip], s=34, color="#2b6cb0", alpha=.75,
               edgecolor="none", label="meme conclusion", zorder=3)
    ax.scatter(pu[flip], pm[flip], s=64, color="#c53030", alpha=.9,
               edgecolor="white", linewidth=.6,
               label=f"conclusion inversee (n={int(flip.sum())})", zorder=4)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(lo, 1.2); ax.set_ylim(lo, 1.2)
    ax.set_xlabel("p contre un nul NON apparie (type markeR)")
    ax.set_ylabel("p contre un nul APPARIE sur l'abondance")
    ax.set_title(f"SenMayo et age sur {ev['n_tissues']} tissus GTEx v8\n"
                 f"Un point par tissu. Les lignes rouges marquent le seuil 0,05.",
                 fontsize=10)
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT / "fig03_nuls_par_tissu.png", dpi=150)
    plt.close(fig)

    order = np.argsort([r["null_matched_mean_rho"] for r in res])
    m = np.array([res[i]["null_matched_mean_rho"] for i in order])
    labels = [res[i]["tissue"] for i in order]
    fig, ax = plt.subplots(figsize=(8.5, max(7, .22 * len(res))))
    ax.barh(range(len(m)), m,
            color=["#c53030" if abs(v) > 0.05 else "#2b6cb0" for v in m])
    ax.axvline(0, color="black", lw=.9)
    ax.axvline(0.05, color="#718096", lw=.8, ls=":")
    ax.axvline(-0.05, color="#718096", lw=.8, ls=":")
    ax.set_yticks(range(len(m)))
    ax.set_yticklabels(labels, fontsize=6.5)
    ax.set_xlabel("rho moyen des listes de genes ALEATOIRES appariees, contre l'age")
    ax.set_title("Le nul apparie n'est pas centre sur zero\n"
                 "Des listes de genes tirees au hasard correlent avec l'age, "
                 "dans un sens qui depend du tissu", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / "fig04_biais_du_nul.png", dpi=150)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--device", default="cuda", choices=["numpy", "cpu", "cuda"])
    ap.add_argument("--n-random", type=int, default=N_RANDOM_DEFAULT)
    ap.add_argument("--limit", type=int, default=0,
                    help="n'analyser que les N premiers tissus (mise au point)")
    args = ap.parse_args()

    sm_path = DATA / "senmayo" / "senmayo_genes.json"
    if not sm_path.exists():
        die("signature absente. Lancer scripts/download_senmayo.py")
    senmayo = json.loads(sm_path.read_text())["genes"]

    sp = GTEX / "samples.csv"
    if not sp.exists():
        die(f"{sp} absent. Lancer scripts/download_gtex.py")
    samples = pd.read_csv(sp)
    tissues = (samples[["tissue", "tissue_slug"]].drop_duplicates()
               .sort_values("tissue").values.tolist())
    if args.limit:
        tissues = tissues[: args.limit]

    print(f"GTEx v8 | {len(tissues)} tissus | {args.n_random:,} listes par nul "
          f"| backend {args.device} | seed {SEED}\n")

    res = []
    t_start = time.perf_counter()
    for i, (tissue, slug) in enumerate(tissues, 1):
        r = run_tissue(slug, tissue, samples, senmayo, args.n_random, args.device)
        res.append(r)
        print(f"[{i:2d}/{len(tissues)}] {tissue:<46} n={r['n_samples']:>3} "
              f"rho={r['rho_primary']:+.3f} "
              f"p_app={r['p_matched_null']:.4f} p_uni={r['p_uniform_null']:.4f} "
              f"nul_moy={r['null_matched_mean_rho']:+.3f} ({r['seconds']}s)",
              flush=True)

    ev = evaluate(res, args.n_random)
    print(f"\ntotal {(time.perf_counter() - t_start) / 60:.1f} min")
    print("=" * 74)
    print(f"H1  discordance des deux nuls : {ev['H1_discordance_raw']}/{ev['n_tissues']} "
          f"tissus (p bruts), {ev['H1_discordance_fdr']}/{ev['n_tissues']} (FDR)")
    print(f"    -> {ev['H1_verdict_raw']}")
    print(f"H2  tissus ou |moyenne du nul| > 0,05 : "
          f"{ev['H2_frac_tissues_biased_null'] * 100:.0f} % "
          f"(plage {ev['H2_null_mean_rho_min']:+.3f} a {ev['H2_null_mean_rho_max']:+.3f})")
    print(f"    -> {ev['H2_verdict']}")
    print(f"H3  appariement plus severe dans {ev['H3_frac_matched_stricter'] * 100:.0f} % des tissus")
    print(f"    -> {ev['H3_verdict']}")
    print("-" * 74)
    print(f"Tissus significatifs (p<0,05) : nul apparie {ev['n_signif_matched_raw']}, "
          f"nul uniforme {ev['n_signif_uniform_raw']}")
    print(f"Apres FDR            (q<0,05) : nul apparie {ev['n_signif_matched_fdr']}, "
          f"nul uniforme {ev['n_signif_uniform_fdr']}")
    print("=" * 74)

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "resultats_gtex.json").write_text(json.dumps(
        {"source": "GTEx v8", "parameters": {
            "seed": SEED, "n_random_sets": args.n_random,
            "n_expression_bins": N_BINS, "ctrl_size": CTRL_SIZE,
            "min_detected_fraction": MIN_DETECTED_FRAC, "device": args.device},
         "evaluation": ev, "tissues": res}, indent=2))
    pd.DataFrame(res).to_csv(OUT / "resultats_gtex.csv", index=False)
    make_figures(res, ev)
    print(f"\nEcrit : {OUT / 'resultats_gtex.json'}")
    print(f"        {OUT / 'resultats_gtex.csv'}")
    print(f"        {OUT / 'fig03_nuls_par_tissu.png'}")
    print(f"        {OUT / 'fig04_biais_du_nul.png'}")


if __name__ == "__main__":
    main()
