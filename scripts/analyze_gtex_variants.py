"""Analyse 03 — que survit-il de l'analyse 02 sous la correction de PR #4373 ?

Execute le protocole fige dans QUESTION-03.md. Ne modifie aucun critere.

Rejoue les 49 tissus de GTEx v8 sous les trois variantes de jeu de controles
(voir ctrlvariants.py), avec les memes echantillons, le meme filtrage, la meme
graine et le meme nombre de tirages que l'analyse 02. Seule change la facon de
constituer les controles.

Sorties (results/gtex/) :
  resultats_variantes.json / .csv  tous les chiffres, source unique du rapport
  fig06_variantes.png              p apparie, variante A contre variante B
  fig07_decalage_variantes.png     decalage du nul par variante

Usage : python scripts/analyze_gtex_variants.py [--device cuda] [--n-random 20000]
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import _torch_first  # noqa: F401

import argparse
import hashlib
import json
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

import ctrlvariants as CV
import permnull
from analyze import N_BINS, SEED, filter_genes
from analyze_gtex import GTEX, OUT, benjamini_hochberg
from common import DATA, die

# QUESTION-03.md sect. 2. `exclude_set` suit chaque implementation : scanpy
# retire les genes de la signature de ses controles (l. 252), Seurat non.
VARIANTS = {
    "A_scanpy_bin": dict(variant="bin", ctrl_size=50, n_bins=25, exclude_set=True),
    "B_pr4373_gene": dict(variant="gene", ctrl_size=50, n_bins=25, exclude_set=True),
    "C_seurat": dict(variant="seurat", ctrl_size=100, n_bins=24, exclude_set=False),
}
PRIMARY = "B_pr4373_gene"
# Un fichier par tissu termine : un run de pres de trois heures sans reprise
# possible est un pari inutile. Le calcul d'un tissu ne depend d'aucun autre
# (les generateurs aleatoires sont crees a l'interieur de run_tissue, a partir
# de SEED seul), donc l'ordre et la reprise ne changent aucun chiffre.
CKPT = OUT / "variantes_par_tissu"


def checkpoint_fingerprint(signature, n_random, seed=SEED, variants=None,
                           filter_rule="legacy", device=None):
    """Empreinte de TOUT ce qui determine les chiffres d'un tissu.

    La version precedente ne gardait que `n_random`. C'etait le mauvais
    invariant : il garantissait le determinisme -- deux executions des memes
    parametres donnent les memes chiffres -- et non l'IDENTITE -- ce fichier
    a-t-il ete produit par les memes parametres ? Une seconde signature passee
    dans le meme repertoire y retrouvait les 49 fichiers de la premiere, voyait
    `n_random` concorder, et reprenait ses chiffres sous un nouveau nom.

    La liste de genes entre ici triee, pour qu'un simple reordonnancement ne
    force pas un recalcul de trois heures. Le device en est volontairement
    EXCLU : numpy et CUDA coincident a 0,000e+00 (test_concordance.py), donc
    changer de backend ne doit pas invalider un point de reprise.
    """
    payload = {
        "signature": sorted(signature),
        "n_random": int(n_random),
        "seed": int(seed),
        "variants": {k: dict(sorted(v.items()))
                     for k, v in sorted((variants or VARIANTS).items())},
        "filter_rule": filter_rule,
    }
    blob = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def checkpoint_write(path, row, fingerprint):
    """Ecriture atomique : un fichier .part puis un renommage.

    `Path.write_text` ouvre en mode "w", donc tronque avant d'ecrire : un
    processus tue pendant l'ecriture laissait un JSON incomplet, et la reprise
    echouait sur le tissu precis qu'elle devait sauver. Meme motif que
    common.download.
    """
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_text(json.dumps({**row, "_fingerprint": fingerprint}, indent=2))
    tmp.replace(path)


def checkpoint_load(path, fingerprint):
    """Le resultat sauvegarde, ou None s'il est absent, illisible ou etranger.

    Un fichier tronque est traite comme absent : on recalcule, on n'echoue pas.
    """
    if not path.exists():
        return None
    try:
        saved = json.loads(path.read_text())
    except (json.JSONDecodeError, UnicodeDecodeError, OSError):
        return None
    if not isinstance(saved, dict) or saved.get("_fingerprint") != fingerprint:
        return None
    return {k: v for k, v in saved.items() if not k.startswith("_")}


def tissue_list(samples):
    """Les 49 tissus, dans un ordre stable. Partage avec analyze_gtex_cprime
    pour que les deux pipelines parcourent exactement la meme liste."""
    return (samples[["tissue", "tissue_slug"]].drop_duplicates()
            .sort_values("tissue").values.tolist())


def run_tissue(slug, tissue, samples, senmayo, n_random, device,
               variants=None):
    expr_raw = pd.read_parquet(GTEX / "tissues" / f"{slug}.parquet")
    sub = samples[samples["tissue_slug"] == slug]
    cols = [c for c in expr_raw.columns if c in set(sub["sampid"])]
    age = sub.set_index("sampid").loc[cols, "age"].to_numpy(dtype=float)
    expr = filter_genes(np.log2(expr_raw[cols].astype(np.float64) + 1.0))
    x = expr.to_numpy(dtype=np.float64)
    mean_expr = expr.mean(axis=1).to_numpy()
    gene_pos = {g: i for i, g in enumerate(expr.index)}
    present = [g for g in senmayo if g in gene_pos]
    if len(present) < 50:
        die(f"{slug} : seulement {len(present)} genes SenMayo retrouves")
    sig_pos = np.array([gene_pos[g] for g in present])

    row = {"tissue": tissue, "slug": slug, "n_samples": len(cols),
           "n_genes": int(expr.shape[0]), "n_senmayo_present": len(present)}

    for name, cfg in (variants or VARIANTS).items():
        bins = permnull.scanpy_bins(mean_expr, cfg["n_bins"])
        kw = dict(variant=cfg["variant"], ctrl_size=cfg["ctrl_size"],
                  exclude_set=cfg["exclude_set"])

        # Score observe : moyenne sur 25 tirages de controles, pour que le
        # resultat ne depende pas d'un tirage particulier. Le nul subit
        # exactement le meme traitement (un tirage par liste), donc la
        # comparaison reste valide.
        rng_o = np.random.default_rng(SEED)
        obs = np.mean([CV.observed_score(x, sig_pos, bins, rng=rng_o, **kw)
                       for _ in range(25)], axis=0)
        rho = float(stats.spearmanr(obs, age)[0])

        rng_m = np.random.default_rng(SEED + 1)
        idx_m = permnull.sample_matched_indices(bins, sig_pos, n_random, rng_m)
        null_m = CV.spearman_null_variant(x, idx_m, bins, age, rng=rng_m,
                                          device=device, chunk=64, **kw)
        rng_u = np.random.default_rng(SEED + 2)
        idx_u = permnull.sample_uniform_indices(x.shape[0], sig_pos,
                                                len(present), n_random, rng_u)
        null_u = CV.spearman_null_variant(x, idx_u, bins, age, rng=rng_u,
                                          device=device, chunk=64, **kw)

        row[f"{name}__rho"] = rho
        row[f"{name}__p_nominal"] = float(stats.spearmanr(obs, age)[1])
        row[f"{name}__p_matched"] = float((np.sum(null_m >= rho) + 1) / (n_random + 1))
        row[f"{name}__p_uniform"] = float((np.sum(null_u >= rho) + 1) / (n_random + 1))
        row[f"{name}__null_matched_mean"] = float(null_m.mean())
        row[f"{name}__null_matched_sd"] = float(null_m.std())
        row[f"{name}__null_uniform_mean"] = float(null_u.mean())
    return row


def variants_present(res):
    """Les variantes reellement portees par les lignes, et non celles qui sont
    declarees dans le module.

    evaluate() iterait sur le global VARIANTS au-dessus de lignes relues du
    disque : declarer une quatrieme variante au-dessus de points de reprise a
    trois levait un KeyError a la toute fin de l'agregation, apres des heures
    de calcul. On lit donc ce que les donnees contiennent, et on exige qu'elles
    soient homogenes.
    """
    def noms(row):
        return {k.rsplit("__", 1)[0] for k in row if k.endswith("__p_matched")}

    if not res:
        raise ValueError("aucun tissu a evaluer")
    ref = noms(res[0])
    if not ref:
        raise ValueError(
            f"le tissu {res[0].get('slug', '?')!r} ne porte aucune variante : "
            "point de reprise incomplet ou d'un autre format")
    for row in res[1:]:
        got = noms(row)
        if got != ref:
            manque = sorted(ref - got) or sorted(got - ref)
            raise ValueError(
                f"lignes heterogenes : le tissu {row.get('slug', '?')!r} porte "
                f"{sorted(got)} alors que {res[0].get('slug', '?')!r} porte "
                f"{sorted(ref)} (ecart : {manque}). Supprimer le repertoire de "
                "reprise avant de relancer.")
    declarees = set(VARIANTS)
    if not ref <= declarees:
        raise ValueError(
            f"variantes inconnues dans les resultats : {sorted(ref - declarees)}")
    if ref != declarees:
        print(f"  (note) {len(ref)} variante(s) sur {len(declarees)} declarees "
              f"evaluees : {sorted(ref)}")
    # Ordre stable : celui de VARIANTS, restreint a ce qui est present.
    return [v for v in VARIANTS if v in ref]


def evaluate(res, n_random, expected=None):
    """Applique LITTERALEMENT les criteres de QUESTION-03.md sect. 3.

    `expected` : les variantes que l'appelant a DEMANDEES. Si elles ne sont pas
    toutes presentes, on echoue plutot que d'evaluer silencieusement un
    sous-ensemble -- c'est le cas d'une variante ajoutee au-dessus de points de
    reprise plus anciens. Omis, un sous-ensemble coherent est accepte : c'est
    l'usage legitime d'un run restreint a une variante.
    """
    noms = variants_present(res)
    if expected is not None and set(noms) != set(expected):
        raise ValueError(
            f"variantes demandees {sorted(expected)} mais les resultats "
            f"portent {sorted(noms)}. Supprimer le repertoire de reprise avant "
            "de relancer, ou relancer avec --no-resume.")
    ev = {"n_tissues": len(res), "n_random_sets": n_random,
          "primary_variant": PRIMARY, "variantes_evaluees": noms}
    for name in noms:
        pm = np.array([r[f"{name}__p_matched"] for r in res])
        pu = np.array([r[f"{name}__p_uniform"] for r in res])
        qm, qu = benjamini_hochberg(pm), benjamini_hochberg(pu)
        for r, a, b in zip(res, qm, qu):
            r[f"{name}__q_matched"] = float(a)
            r[f"{name}__q_uniform"] = float(b)
        nm = np.array([r[f"{name}__null_matched_mean"] for r in res])
        rho = np.array([r[f"{name}__rho"] for r in res])
        ev[name] = {
            "discordance_raw": int(np.sum((pm < 0.05) != (pu < 0.05))),
            "discordance_fdr": int(np.sum((qm < 0.05) != (qu < 0.05))),
            "frac_null_biased": float(np.mean(np.abs(nm) > 0.05)),
            "null_mean_min": float(nm.min()), "null_mean_max": float(nm.max()),
            "n_signif_matched_raw": int(np.sum(pm < 0.05)),
            "n_signif_matched_fdr": int(np.sum(qm < 0.05)),
            "n_signif_uniform_fdr": int(np.sum(qu < 0.05)),
            "median_rho": float(np.median(rho)),
            "n_positive_rho": int(np.sum(rho > 0)),
        }

    if PRIMARY not in ev:
        print(f"  (note) H1-H3 non evaluees : la variante primaire {PRIMARY} "
              "est absente de ce run")
        return ev
    d = ev[PRIMARY]["discordance_raw"]
    f = ev[PRIMARY]["frac_null_biased"]
    ev["H1_D_B"] = d
    ev["H1_verdict"] = (
        "la discordance S'EFFONDRE : l'analyse 02 decrivait l'artefact logiciel"
        if d <= 5 else
        "la discordance PERSISTE : l'appariement sur l'abondance pose un "
        "probleme propre" if d >= 12 else
        "intermediaire : les deux causes contribuent")
    ev["H2_F_B"] = f
    ev["H2_verdict"] = (
        "le decalage du nul etait CAUSE par le defaut de ponderation"
        if f < 0.15 else
        "le decalage N'EST PAS un artefact de ponderation" if f >= 0.35 else
        "intermediaire")
    ev["H3_S_B"] = ev[PRIMARY]["n_signif_matched_fdr"]
    return ev


def make_figures(res, ev):
    OUT.mkdir(parents=True, exist_ok=True)
    if ("A_scanpy_bin__p_matched" not in res[0]
            or f"{PRIMARY}__p_matched" not in res[0]):
        print("  (note) figure 6 sautee : elle compare A et B, absentes de ce run")
        return
    pa = np.array([r["A_scanpy_bin__p_matched"] for r in res])
    pb = np.array([r[f"{PRIMARY}__p_matched"] for r in res])
    flip = (pa < 0.05) != (pb < 0.05)
    fig, ax = plt.subplots(figsize=(7.2, 6.8))
    lo = max(min(pa.min(), pb.min()) / 2, 1e-5)
    ax.plot([lo, 1], [lo, 1], ls="--", lw=1, color="#cbd5e0", zorder=1)
    ax.axhline(0.05, color="#c53030", lw=.9, ls=":")
    ax.axvline(0.05, color="#c53030", lw=.9, ls=":")
    ax.scatter(pa[~flip], pb[~flip], s=36, color="#2b6cb0", alpha=.75,
               edgecolor="none", label="meme conclusion", zorder=3)
    ax.scatter(pa[flip], pb[flip], s=64, color="#c53030", alpha=.9,
               edgecolor="white", linewidth=.6,
               label=f"conclusion changee (n={int(flip.sum())})", zorder=4)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(lo, 1.3); ax.set_ylim(lo, 1.3)
    ax.set_xlabel("p contre nul apparie — scanpy actuel (variante A)")
    ax.set_ylabel("p contre nul apparie — correction PR #4373 (variante B)")
    ax.set_title("Ce que la correction de scanpy change, sur 49 tissus GTEx\n"
                 "Un point par tissu ; lignes rouges au seuil 0,05", fontsize=10)
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout(); fig.savefig(OUT / "fig06_variantes.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8.6, max(7, .22 * len(res))))
    order = np.argsort([r["A_scanpy_bin__null_matched_mean"] for r in res])
    y = np.arange(len(res))
    for name, color, lab in (("A_scanpy_bin", "#c53030", "A — scanpy actuel"),
                             (PRIMARY, "#2b6cb0", "B — correction PR #4373"),
                             ("C_seurat", "#2f855a", "C — Seurat")):
        if f"{name}__null_matched_mean" not in res[0]:
            continue          # variante absente de ce run : on ne la trace pas
        v = np.array([res[i][f"{name}__null_matched_mean"] for i in order])
        ax.scatter(v, y, s=22, color=color, label=lab, alpha=.85, edgecolor="none")
    ax.axvline(0, color="black", lw=.9)
    for s in (-0.05, 0.05):
        ax.axvline(s, color="#718096", lw=.8, ls=":")
    ax.set_yticks(y); ax.set_yticklabels([res[i]["tissue"] for i in order], fontsize=6.5)
    ax.set_xlabel("rho moyen des listes de genes aleatoires appariees, contre l'age")
    ax.set_title("Le decalage du nul survit-il a la correction ?\n"
                 "Chaque tissu sous les trois facons de constituer les controles",
                 fontsize=10)
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout(); fig.savefig(OUT / "fig07_decalage_variantes.png", dpi=150)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--device", default="cuda", choices=["numpy", "cpu", "cuda"])
    ap.add_argument("--n-random", type=int, default=20_000)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--no-resume", action="store_true",
                    help="recalculer meme les tissus deja sauvegardes")
    args = ap.parse_args()

    senmayo = json.loads((DATA / "senmayo" / "senmayo_genes.json").read_text())["genes"]
    samples = pd.read_csv(GTEX / "samples.csv")
    tissues = tissue_list(samples)
    if args.limit:
        tissues = tissues[: args.limit]

    CKPT.mkdir(parents=True, exist_ok=True)
    fingerprint = checkpoint_fingerprint(senmayo, args.n_random)
    print(f"empreinte des parametres : {fingerprint[:16]}")
    print(f"GTEx v8 | {len(tissues)} tissus | {len(VARIANTS)} variantes | "
          f"{args.n_random:,} listes par nul | {args.device} | graine {SEED}")
    print(f"reprise : {CKPT}\n")
    res, t0 = [], time.perf_counter()
    for i, (tissue, slug) in enumerate(tissues, 1):
        t = time.perf_counter()
        ck = CKPT / f"{slug}.json"
        saved = None if args.no_resume else checkpoint_load(ck, fingerprint)
        if saved is not None:
            res.append(saved)
            print(f"[{i:2d}/{len(tissues)}] {tissue:<44} repris du disque",
                  flush=True)
            continue
        r = run_tissue(slug, tissue, samples, senmayo, args.n_random, args.device)
        checkpoint_write(ck, r, fingerprint)
        res.append(r)
        print(f"[{i:2d}/{len(tissues)}] {tissue:<44} n={r['n_samples']:>3}  "
              f"A p={r['A_scanpy_bin__p_matched']:.4f} nul={r['A_scanpy_bin__null_matched_mean']:+.3f} | "
              f"B p={r[f'{PRIMARY}__p_matched']:.4f} nul={r[f'{PRIMARY}__null_matched_mean']:+.3f} | "
              f"C p={r['C_seurat__p_matched']:.4f} nul={r['C_seurat__null_matched_mean']:+.3f} "
              f"({time.perf_counter() - t:.0f}s)", flush=True)

    ev = evaluate(res, args.n_random, expected=VARIANTS)
    print(f"\ntotal {(time.perf_counter() - t0) / 60:.1f} min")
    print("=" * 76)
    for name in VARIANTS:
        e = ev[name]
        print(f"{name:<16} discordance {e['discordance_raw']:>2}/49 brute, "
              f"{e['discordance_fdr']:>2}/49 FDR | nul decale "
              f"{e['frac_null_biased'] * 100:>3.0f}% "
              f"({e['null_mean_min']:+.3f} a {e['null_mean_max']:+.3f}) | "
              f"signif FDR {e['n_signif_matched_fdr']:>2}")
    print("-" * 76)
    print(f"H1  D_B = {ev['H1_D_B']}/49  -> {ev['H1_verdict']}")
    print(f"H2  F_B = {ev['H2_F_B'] * 100:.0f} %  -> {ev['H2_verdict']}")
    print(f"H3  S_B = {ev['H3_S_B']}/49 tissus significatifs (variante A : "
          f"{ev['A_scanpy_bin']['n_signif_matched_fdr']}/49)")
    print("=" * 76)

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "resultats_variantes.json").write_text(json.dumps(
        {"source": "GTEx v8", "variants": VARIANTS,
         "parameters": {"seed": SEED, "n_random_sets": args.n_random,
                        "device": args.device},
         "evaluation": ev, "tissues": res}, indent=2))
    pd.DataFrame(res).to_csv(OUT / "resultats_variantes.csv", index=False)
    make_figures(res, ev)
    print(f"\nEcrit : {OUT / 'resultats_variantes.json'}")


if __name__ == "__main__":
    main()
