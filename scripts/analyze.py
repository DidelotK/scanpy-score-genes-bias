"""Analyse 01 — SenMayo contre l'age, avec nul apparie sur l'expression.

Execute le protocole fige dans QUESTION.md. Ne modifie aucun critere.

Sorties (dans results/) :
  - resultats.json        : tous les chiffres, source unique du rapport
  - resultats.csv         : tableau de synthese par jeu de donnees
  - fig01_scores_age.png  : score SenMayo vs age, un panneau par jeu
  - fig02_nul_apparie.png : distribution nulle appariee vs rho observe

Usage : python scripts/analyze.py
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
from common import DATA, RESULTS, die

# ---------------------------------------------------------------- parametres
SEED = 0                 # fige dans QUESTION.md sect. 6
N_RANDOM = 100_000       # listes aleatoires appariees.
                         # 100 000 et non 1 000 : avec 1 000 tirages le plus
                         # petit p resoluble est 1e-3. Seule la RESOLUTION
                         # change ; le test et le seuil de decision (0,05)
                         # sont ceux du pre-enregistrement.
N_BINS = 25              # classes d'abondance (meme valeur que scanpy par defaut)
MIN_DETECTED_FRAC = 0.20
# Seuil de la regle "absolute" de filter_genes, sur des valeurs log2(x+1) :
# 1 correspond a une unite d'expression, en-dessous de quoi un gene est
# tenu pour non detecte. Non utilise par les analyses 01 a 03.
DETECTION_THRESHOLD = 1.0  # un gene doit etre detecte dans >= 20 % des echantillons
                          # (QUESTION.md : "retire les genes non detectes dans
                          #  plus de 80 % des echantillons")

DATASETS = {
    "GSE113957": {
        "tissue": "Fibroblastes dermiques (peau, en culture)",
        "platform": "RNA-seq (FPKM)",
        "norm": "log2_fpkm",
        "citation": "Fleischer et al., Genome Biol 19:221 (2018)",
    },
    "GSE164471": {
        "tissue": "Muscle squelettique (vastus lateralis)",
        "platform": "RNA-seq (comptages bruts)",
        "norm": "cpm_log2",
        "citation": "Tumasian et al., Nat Commun 12:2014 (2021)",
    },
    "GSE53890": {
        "tissue": "Cortex frontal (cerveau)",
        "platform": "Microarray Affymetrix GPL570",
        "norm": "as_deposited",
        "citation": "Lu et al., Nature 507:448-454 (2014)",
    },
}


# ---------------------------------------------------------------- traitement
def normalise(expr: pd.DataFrame, how: str) -> pd.DataFrame:
    """Normalisation figee dans QUESTION.md sect. 6."""
    x = expr.astype(float)
    if how == "log2_fpkm":
        return np.log2(x + 1.0)
    if how == "cpm_log2":
        cpm = x.div(x.sum(axis=0), axis=1) * 1e6
        return np.log2(cpm + 1.0)
    if how == "as_deposited":
        return x  # microarray deja normalise et en echelle log par le depot
    raise ValueError(f"normalisation inconnue : {how}")


def filter_genes(expr: pd.DataFrame, rule: str = "legacy") -> pd.DataFrame:
    """Retire les genes detectes dans moins de MIN_DETECTED_FRAC des echantillons.

    DEFAUT CONNU de la regle "legacy", releve le 2026-12-19 : elle prend pour
    seuil de detection le minimum GLOBAL de la matrice. Sur du RNA-seq ce
    minimum vaut 0 et la regle fait ce qu'on attend (38 % des cellules de
    GSE113957 et 28 % de celles de GSE164471 sont a zero). Sur du microarray,
    ou le minimum est une valeur de fond quelconque, elle ne retire
    pratiquement rien : GSE53890 n'a QU'UNE SEULE cellule a son minimum
    (2,333) sur 887 855, donc le filtre y est un no-op et les sondes de bruit
    de fond peuplent les classes d'abondance basses.

    La regle "legacy" reste le defaut parce que c'est elle qu'ont employee les
    analyses 01, 02 et 03 : la changer silencieusement rendrait leurs resultats
    irreproductibles a partir du code publie.

    Ampleur mesuree, et non supposee (scripts/measure_filter_defect.py,
    results/defaut_filtre.json, 20 000 tirages) :

      GSE113957  18 401 -> 12 471 genes   nul apparie -0,140 -> -0,108
      GSE164471  52 661 -> 15 748 genes   nul apparie +0,124 -> +0,002
      GSE53890   21 655 -> 21 655 genes   aucun changement

    Le muscle est le cas grave : la regle "legacy" y laissait 36 913 genes non
    detectes, qui peuplaient les classes d'abondance basses. Le decalage du nul
    de +0,124, mis en avant par l'analyse 01 et qui a motive l'analyse 02,
    tombe a +0,002 avec un vrai seuil. C'etait donc en grande partie un
    artefact de filtrage.

    GTEx n'est PAS concerne : ses matrices sont des TPM, de minimum 0, ou la
    regle "legacy" equivaut exactement a "exprime dans au moins
    MIN_DETECTED_FRAC des echantillons" et retire environ 40 % des genes
    (33 855 gardes sur 54 592 dans l'amygdale). Les analyses 02 et 03 sont donc
    saines sur ce point.

    LIMITE DE LA REGLE "absolute" : un seuil absolu sur des log2(x+1) n'a pas
    de sens sur du microarray, dont les intensites sont deja sur une autre
    echelle. GSE53890 a pour minimum 2,333, donc tout y passe le seuil et la
    regle "absolute" y est elle aussi un no-op. Ce jeu demanderait un critere
    de detection propre a sa plateforme (appels presence/absence, ou un
    quantile), qui n'est pas implemente ici.
    """
    if rule == "legacy":
        detected = (expr > expr.min().min()).mean(axis=1)
    elif rule == "absolute":
        detected = (expr > DETECTION_THRESHOLD).mean(axis=1)
    else:
        raise ValueError(f"regle de filtrage inconnue : {rule!r}")
    return expr.loc[detected >= MIN_DETECTED_FRAC]


def score_zmean(expr: pd.DataFrame, genes: list[str]) -> np.ndarray:
    """Score secondaire : moyenne des expressions z-scorees par gene."""
    sub = expr.loc[expr.index.intersection(genes)]
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0)
    return z.mean(axis=0, skipna=True).to_numpy()


def score_control_subtracted(
    expr: pd.DataFrame, genes: list[str], *,
    ctrl_size: int = 50, n_bins: int = 25, random_state: int = 0,
) -> np.ndarray:
    """Score primaire : REPLIQUE EXACTE de scanpy.tl.score_genes (scanpy 1.10.4).

    Moyenne d'expression de la signature MOINS la moyenne d'un jeu de genes de
    controle tires dans les memes classes d'abondance.

    Pourquoi reimplemente et non importe : sur cette machine, le controle
    d'application de Windows bloque par intermittence le chargement des
    extensions compilees, et scanpy tire scikit-learn puis torch. Une analyse
    dont le resultat depend de la reussite d'un import n'est pas reproductible.
    L'ALGORITHME est celui du pre-enregistrement, a l'identique -- seule
    l'implementation est locale. L'equivalence numerique avec scanpy est
    verifiee par scripts/test_score_genes.py, qui echoue si elle est rompue.

    Detail de l'algorithme scanpy reproduit ici :
      - classes d'abondance : rank(method="min") // round(G / (n_bins - 1))
        (et NON des quantiles de meme effectif) ;
      - pour chaque classe contenant des genes de la signature, on tire
        ctrl_size=50 genes DANS LA CLASSE (par classe, pas par gene) ;
      - les genes de controle sont unionnes (donc dedupliques) puis moyennes
        en une seule fois, sans ponderation par classe ;
      - np.random.seed(random_state) est pose avant les tirages.
    """
    np.random.seed(random_state)

    obs_avg = expr.mean(axis=1)
    obs_avg = obs_avg[np.isfinite(obs_avg)]
    n_items = int(np.round(len(obs_avg) / (n_bins - 1)))
    obs_cut = obs_avg.rank(method="min") // n_items

    gl = pd.Index([g for g in genes if g in obs_cut.index])
    control = pd.Index([], dtype=object)
    for cut in np.unique(obs_cut.loc[gl]):
        r_genes = obs_cut[obs_cut == cut].index
        if ctrl_size < len(r_genes):
            r_genes = r_genes.to_series().sample(ctrl_size).index
        control = control.union(r_genes.difference(gl))

    if len(control) == 0:
        die("aucun gene de controle trouve dans les classes d'abondance")
    return (expr.loc[gl].mean(axis=0) - expr.loc[control].mean(axis=0)).to_numpy()


def min_detectable_rho(n: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """|rho| minimal detectable (approximation de Fisher)."""
    za = stats.norm.ppf(1 - alpha / 2)
    zb = stats.norm.ppf(power)
    return float(np.tanh((za + zb) / np.sqrt(max(n - 3, 1))))


# ---------------------------------------------------------------- par jeu
def run_dataset(gse: str, cfg: dict, senmayo: dict, device: str = "numpy") -> dict:
    d = DATA / gse
    if not (d / "expression.parquet").exists():
        die(f"{gse} : expression.parquet absent. Lancer scripts/download_{gse.lower()}.py")

    expr_raw = pd.read_parquet(d / "expression.parquet")
    meta = pd.read_csv(d / "metadata.csv")
    meta = meta[meta["gsm"].isin(expr_raw.columns)]
    expr_raw = expr_raw[meta["gsm"].tolist()]
    age = meta["age"].to_numpy(dtype=float)

    expr = filter_genes(normalise(expr_raw, cfg["norm"]))
    n_samples, n_genes = expr.shape[1], expr.shape[0]

    # Classes d'abondance : MEME decoupage que le score primaire (regle de
    # scanpy), pour que le nul et la statistique observee soient commensurables.
    mean_expr = expr.mean(axis=1)
    bins_arr = permnull.scanpy_bins(mean_expr.to_numpy(), N_BINS)
    bin_ids = pd.Series(bins_arr, index=expr.index)

    genes_all = senmayo["genes"]
    present = [g for g in genes_all if g in expr.index]
    missing = sorted(set(genes_all) - set(present))
    if len(present) < 50:
        die(f"{gse} : seulement {len(present)}/{len(genes_all)} genes SenMayo "
            f"retrouves, trop peu pour scorer")

    # --- scores observes ---
    s_primary = score_control_subtracted(expr, present)
    s_secondary = score_zmean(expr, present)

    rho_p, p_p = stats.spearmanr(s_primary, age)
    rho_s, p_s = stats.spearmanr(s_secondary, age)

    # --- nuls vectorises (voir permnull.py) ---
    x = expr.to_numpy(dtype=np.float64)
    z = permnull.zscore_matrix(x)
    gene_pos = {g: i for i, g in enumerate(expr.index)}
    sig_pos = np.array([gene_pos[g] for g in present])
    occupied = np.unique(bins_arr[sig_pos])

    # NUL APPARIE sur l'abondance, score PRIMAIRE (controle soustrait).
    # C'est le test de decision : chaque liste aleatoire est scoree exactement
    # comme SenMayo l'est, pour que le nul soit commensurable a l'observe.
    t0 = time.perf_counter()
    rng_m = np.random.default_rng(SEED + 1)
    idx_m = permnull.sample_matched_indices(bins_arr, sig_pos, N_RANDOM, rng_m)
    ctrl_m = permnull.sample_bin_controls(bins_arr, occupied, 50, N_RANDOM, rng_m)
    null_rho = permnull.spearman_null_control_subtracted(
        x, idx_m, ctrl_m, age, device=device)
    t_matched = time.perf_counter() - t0

    # p unilateral : part des listes aleatoires qui font AU MOINS aussi bien.
    # (+1 au numerateur et au denominateur : estimateur non biaise, p jamais nul)
    p_matched = float((np.sum(null_rho >= rho_p) + 1) / (N_RANDOM + 1))

    # Nul NON apparie (tirage uniforme), meme score : quantifie l'ecart avec le
    # nul de markeR, qui n'apparie que sur le NOMBRE de genes.
    t0 = time.perf_counter()
    rng_u = np.random.default_rng(SEED + 2)
    idx_u = permnull.sample_uniform_indices(
        x.shape[0], sig_pos, len(present), N_RANDOM, rng_u)
    # Les genes de controle doivent provenir des classes d'abondance occupees
    # par la liste SCOREE, comme le fait scanpy. Une liste tiree uniformement
    # couvre quasiment toutes les classes (124 genes sur 25 classes en touchent
    # ~24,8), d'ou TOUTES les classes ici -- et non celles de SenMayo, qui
    # n'en occupe qu'une partie. Voir scripts/test_uniform_null_bins.py.
    occupied_all = np.unique(bins_arr)
    ctrl_u = permnull.sample_bin_controls(bins_arr, occupied_all, 50,
                                          N_RANDOM, rng_u)
    unif_rho = permnull.spearman_null_control_subtracted(
        x, idx_u, ctrl_u, age, device=device)
    t_uniform = time.perf_counter() - t0
    p_uniform = float((np.sum(unif_rho >= rho_p) + 1) / (N_RANDOM + 1))

    # Robustesse : meme nul apparie, mais sur le score SECONDAIRE (z-moyen),
    # pour verifier que le verdict ne tient pas au choix de la methode de score.
    rng_m2 = np.random.default_rng(SEED + 1)
    idx_m2 = permnull.sample_matched_indices(bins_arr, sig_pos, N_RANDOM, rng_m2)
    null_rho_sec = permnull.spearman_null(z, idx_m2, age, device=device)
    p_matched_sec = float((np.sum(null_rho_sec >= rho_s) + 1) / (N_RANDOM + 1))

    # --- controle descriptif : sous-ensemble cytokines/chimiokines ---
    cyto = [g for g in senmayo["inflammatory"] if g in expr.index]
    noncyto = [g for g in senmayo["non_inflammatory"] if g in expr.index]
    rho_cyto = float(stats.spearmanr(score_zmean(expr, cyto), age)[0]) if len(cyto) >= 10 else None
    rho_noncyto = float(stats.spearmanr(score_zmean(expr, noncyto), age)[0]) if len(noncyto) >= 10 else None

    return {
        "gse": gse,
        "tissue": cfg["tissue"],
        "platform": cfg["platform"],
        "citation": cfg["citation"],
        "n_samples": int(n_samples),
        "age_min": float(age.min()),
        "age_max": float(age.max()),
        "n_genes_analysed": int(n_genes),
        "n_senmayo_present": len(present),
        "n_senmayo_missing": len(missing),
        "senmayo_missing": missing,
        "rho_primary": float(rho_p),
        "p_primary_nominal": float(p_p),
        "rho_secondary": float(rho_s),
        "p_secondary_nominal": float(p_s),
        "p_matched_null": p_matched,
        "p_uniform_null": p_uniform,
        "p_matched_null_secondary": p_matched_sec,
        "null_matched_sec_mean_rho": float(null_rho_sec.mean()),
        "null_matched_mean_rho": float(null_rho.mean()),
        "null_matched_sd_rho": float(null_rho.std()),
        "null_uniform_mean_rho": float(unif_rho.mean()),
        "null_uniform_sd_rho": float(unif_rho.std()),
        "null_matched_q": {q: float(np.quantile(null_rho, q))
                           for q in (0.01, 0.05, 0.5, 0.95, 0.99)},
        "null_uniform_q": {q: float(np.quantile(unif_rho, q))
                           for q in (0.01, 0.05, 0.5, 0.95, 0.99)},
        "device": device,
        "seconds_matched_null": round(t_matched, 2),
        "seconds_uniform_null": round(t_uniform, 2),
        "min_detectable_rho": min_detectable_rho(n_samples),
        # Ecart-type que le test de Spearman suppose implicitement, convention
        # de Fisher (QUESTION.md sect. 5). Compare a null_matched_sd_rho, il
        # dit de combien le p nominal se trompe.
        "spearman_assumed_sd": float(1.0 / np.sqrt(n_samples - 3)),
        "rho_cytokines": rho_cyto,
        "rho_non_cytokines": rho_noncyto,
        "n_cytokines": len(cyto),
        "n_non_cytokines": len(noncyto),
        "_scores_primary": s_primary.tolist(),
        "_scores_secondary": s_secondary.tolist(),
        "_age": age.tolist(),
        "_null_matched_rho": null_rho.tolist(),
        "_null_uniform_rho": unif_rho.tolist(),
    }


# ---------------------------------------------------------------- verdict
def verdict(results: list[dict]) -> dict:
    """Applique LITTERALEMENT les criteres de QUESTION.md sect. 3."""
    def _apply(rho_key: str, pnom_key: str, pmatch_key: str) -> dict:
        rep, fail = [], []
        for r in results:
            if (r[rho_key] > 0 and r[pnom_key] < 0.05 and r[pmatch_key] < 0.05):
                rep.append(r["gse"])
            if r[rho_key] <= 0 or r[pmatch_key] >= 0.05:
                fail.append(r["gse"])
        if len(rep) >= 2:
            label = "REPLIQUE"
        elif len(fail) >= 2:
            label = "NE REPLIQUE PAS"
        else:
            label = "INDECIDABLE"
        return {"verdict": label, "datasets_replicating": rep,
                "datasets_failing": fail}

    # Critere de decision : score PRIMAIRE (QUESTION.md sect. 6.3).
    primary = _apply("rho_primary", "p_primary_nominal", "p_matched_null")
    # Controle de robustesse promis en sect. 6.4 : le meme critere applique au
    # score secondaire doit donner le MEME verdict. S'il differe, la pretendue
    # replication ne tient qu'au choix de la methode de score.
    secondary = _apply("rho_secondary", "p_secondary_nominal",
                       "p_matched_null_secondary")

    robust = primary["verdict"] == secondary["verdict"]
    return {
        "verdict": primary["verdict"],
        "datasets_replicating": primary["datasets_replicating"],
        "datasets_failing": primary["datasets_failing"],
        "verdict_secondary_score": secondary["verdict"],
        "robustness_check_passed": robust,
        # Verdict a rapporter : le pre-enregistrement exigeait que le verdict ne
        # depende pas de la methode de score. S'il en depend, le resultat
        # honnete est INDECIDABLE, quelle que soit la valeur du critere primaire.
        "verdict_reported": primary["verdict"] if robust else "INDECIDABLE",
        "n_datasets": len(results),
    }


# ---------------------------------------------------------------- figures
def make_figures(results: list[dict]) -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(1, len(results), figsize=(5 * len(results), 4.2))
    axes = np.atleast_1d(axes)
    for ax, r in zip(axes, results):
        ax.scatter(r["_age"], r["_scores_primary"], s=22, alpha=.75,
                   edgecolor="none", color="#2b6cb0")
        a = np.array(r["_age"]); s = np.array(r["_scores_primary"])
        if len(a) > 2:
            b, c = np.polyfit(a, s, 1)
            xs = np.linspace(a.min(), a.max(), 50)
            ax.plot(xs, b * xs + c, color="#c53030", lw=1.8)
        ax.set_title(f"{r['gse']}\n{r['tissue']}", fontsize=9)
        ax.set_xlabel("Age du donneur (ans)")
        ax.set_ylabel("Score SenMayo (controle soustrait)")
        ax.annotate(f"rho = {r['rho_primary']:+.3f}\n"
                    f"p nominal = {r['p_primary_nominal']:.3g}\n"
                    f"p apparie = {r['p_matched_null']:.5f}",
                    xy=(.03, .97), xycoords="axes fraction", va="top",
                    fontsize=8, family="monospace")
    fig.suptitle("Score SenMayo et age chronologique — 3 cohortes independantes",
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(RESULTS / "fig01_scores_age.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(1, len(results), figsize=(5 * len(results), 4.2))
    axes = np.atleast_1d(axes)
    for ax, r in zip(axes, results):
        ax.hist(r["_null_uniform_rho"], bins=40, alpha=.55, color="#a0aec0",
                label="nul uniforme (type markeR)")
        ax.hist(r["_null_matched_rho"], bins=40, alpha=.75, color="#2f855a",
                label="nul apparie sur l'expression")
        ax.axvline(r["rho_primary"], color="#c53030", lw=2.2, label="SenMayo observe")
        ax.set_title(f"{r['gse']} — {r['tissue']}", fontsize=9)
        ax.set_xlabel("rho(score, age)")
        ax.set_ylabel("Nombre de listes aleatoires")
        ax.legend(fontsize=7)
        ax.annotate(f"p apparie = {r['p_matched_null']:.5f}\n"
                    f"p uniforme = {r['p_uniform_null']:.5f}",
                    xy=(.03, .72), xycoords="axes fraction", fontsize=8,
                    family="monospace")
    fig.suptitle(f"Controle negatif : SenMayo contre {N_RANDOM:,} listes de genes "
                 f"aleatoires, appariees ou non sur l'abondance", fontsize=11)
    fig.tight_layout()
    fig.savefig(RESULTS / "fig02_nul_apparie.png", dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- main
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--device", default="numpy",
                    choices=["numpy", "cpu", "cuda"],
                    help="backend du controle negatif : numpy (CPU), "
                         "cpu/cuda (torch). Resultats identiques.")
    args = ap.parse_args()
    device = args.device

    sm_path = DATA / "senmayo" / "senmayo_genes.json"
    if not sm_path.exists():
        die("signature absente. Lancer scripts/download_senmayo.py")
    senmayo = json.loads(sm_path.read_text())

    print(f"SenMayo : {senmayo['n_genes']} genes "
          f"(publication : {senmayo['n_genes_claimed_in_paper']})")
    print(f"Seed = {SEED} | {N_RANDOM:,} listes aleatoires | {N_BINS} classes "
          f"| backend = {device}\n")

    results = []
    for gse, cfg in DATASETS.items():
        print(f"== {gse} — {cfg['tissue']}")
        r = run_dataset(gse, cfg, senmayo, device=device)
        results.append(r)
        print(f"   n = {r['n_samples']} ({r['age_min']:.0f}-{r['age_max']:.0f} ans), "
              f"{r['n_genes_analysed']:,} genes, "
              f"SenMayo {r['n_senmayo_present']}/{senmayo['n_genes']} presents")
        print(f"   rho (primaire, controle soustrait) = {r['rho_primary']:+.3f} "
              f"(p nominal {r['p_primary_nominal']:.3g})")
        print(f"   rho (secondaire, z-moyen)          = {r['rho_secondary']:+.3f} "
              f"(p nominal {r['p_secondary_nominal']:.3g})")
        print(f"   p NUL APPARIE sur l'expression     = {r['p_matched_null']:.5f}"
              f"   (nul : moyenne {r['null_matched_mean_rho']:+.3f}, "
              f"ecart-type {r['null_matched_sd_rho']:.3f})")
        print(f"   p nul uniforme (type markeR)       = {r['p_uniform_null']:.5f}"
              f"   (nul : moyenne {r['null_uniform_mean_rho']:+.3f}, "
              f"ecart-type {r['null_uniform_sd_rho']:.3f})")
        print(f"   |rho| min detectable (n={r['n_samples']})        = "
              f"{r['min_detectable_rho']:.3f}")
        print(f"   temps nuls : apparie {r['seconds_matched_null']}s, "
              f"uniforme {r['seconds_uniform_null']}s ({device})\n")

    v = verdict(results)
    print("=" * 66)
    print(f"Critere primaire (pre-enregistre) : {v['verdict']}")
    print(f"  replique dans : {v['datasets_replicating'] or 'aucun jeu'}")
    print(f"  echoue dans   : {v['datasets_failing'] or 'aucun jeu'}")
    print(f"Meme critere sur le score secondaire : {v['verdict_secondary_score']}")
    print(f"Controle de robustesse (sect. 6.4) : "
          f"{'REUSSI' if v['robustness_check_passed'] else 'ECHOUE'}")
    print("-" * 66)
    print(f"VERDICT RAPPORTE : {v['verdict_reported']}")
    if not v["robustness_check_passed"]:
        print("  (le verdict depend de la methode de score : "
              "le pre-enregistrement exigeait qu'il n'en depende pas)")
    print("=" * 66)

    RESULTS.mkdir(parents=True, exist_ok=True)
    # Les 100 000 rho de chaque nul restent en memoire pour les figures mais ne
    # sont pas serialises (ils peseraient ~12 Mo) : seuls leurs resumes et
    # quantiles sont conserves dans resultats.json.
    slim = [{k: val for k, val in r.items() if not k.startswith("_null")}
            for r in results]
    payload = {
        "senmayo": {k: senmayo[k] for k in
                    ("name", "systematic_name", "pmid", "n_genes",
                     "n_genes_claimed_in_paper", "citation")},
        "parameters": {"seed": SEED, "n_random_sets": N_RANDOM,
                       "n_expression_bins": N_BINS,
                       "min_detected_fraction": MIN_DETECTED_FRAC,
                       "device": device},
        "datasets": slim,
        **v,
    }
    (RESULTS / "resultats.json").write_text(json.dumps(payload, indent=2))

    cols = ["gse", "tissue", "platform", "n_samples", "age_min", "age_max",
            "n_senmayo_present", "rho_primary", "p_primary_nominal",
            "rho_secondary", "p_secondary_nominal", "p_matched_null",
            "p_uniform_null", "null_matched_mean_rho", "null_uniform_mean_rho",
            "min_detectable_rho", "rho_cytokines", "rho_non_cytokines"]
    pd.DataFrame([{c: r[c] for c in cols} for r in results]).to_csv(
        RESULTS / "resultats.csv", index=False)

    make_figures(results)
    print(f"\nEcrit : {RESULTS / 'resultats.json'}")
    print(f"        {RESULTS / 'resultats.csv'}")
    print(f"        {RESULTS / 'fig01_scores_age.png'}")
    print(f"        {RESULTS / 'fig02_nul_apparie.png'}")


if __name__ == "__main__":
    main()
