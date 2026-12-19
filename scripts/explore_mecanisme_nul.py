"""EXPLORATOIRE (non pre-enregistre) : d'ou vient le decalage du nul apparie ?

Hypothese mecanique
-------------------
Le score vaut : moyenne(liste) - moyenne(controles). Les deux proviennent des
memes classes d'abondance, mais pas avec le meme POIDS :
  - la liste suit la repartition de SenMayo sur les classes (tres inegale) ;
  - les controles prennent 50 genes PAR classe, donc une repartition uniforme.

Si la tendance avec l'age varie d'une classe d'abondance a l'autre, cette
difference de ponderation suffit a decaler le nul, sans aucune biologie propre
a SenMayo.

Prediction testable :
  decalage attendu = somme_k w_k * rho_k  -  moyenne_k(rho_k)
ou rho_k est la correlation avec l'age de la moyenne d'expression de la classe
k, w_k le poids de la classe k dans SenMayo, et les deux termes ne portent que
sur les classes occupees par SenMayo.

Ce script confronte ce decalage attendu au decalage observe sur les 49 tissus.
Il est EXPLORATOIRE : ecrit apres avoir vu les resultats, il ne figure pas dans
QUESTION-02.md et ne sert a trancher aucune hypothese pre-enregistree.

Usage : python scripts/explore_mecanisme_nul.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import _torch_first  # noqa: F401

import json

import numpy as np
import pandas as pd
from scipy import stats

import permnull
from analyze import N_BINS, filter_genes
from common import DATA, RESULTS

OUT = RESULTS / "gtex"


def main() -> None:
    senmayo = json.loads((DATA / "senmayo" / "senmayo_genes.json").read_text())["genes"]
    samples = pd.read_csv(DATA / "GTEx_v8" / "samples.csv")
    observed = {r["slug"]: r["null_matched_mean_rho"]
                for r in json.loads((OUT / "resultats_gtex.json").read_text())["tissues"]}

    rows = []
    for slug, obs in observed.items():
        e = pd.read_parquet(DATA / "GTEx_v8" / "tissues" / f"{slug}.parquet")
        sub = samples[samples["tissue_slug"] == slug]
        cols = [c for c in e.columns if c in set(sub["sampid"])]
        age = sub.set_index("sampid").loc[cols, "age"].to_numpy(dtype=float)
        x = filter_genes(np.log2(e[cols].astype(np.float64) + 1.0))
        bins = permnull.scanpy_bins(x.mean(axis=1).to_numpy(), N_BINS)
        xv = x.to_numpy()

        pos = {g: i for i, g in enumerate(x.index)}
        sig = np.array([pos[g] for g in senmayo if g in pos])
        occ = np.unique(bins[sig])

        rho_k = np.array([stats.spearmanr(xv[bins == k].mean(axis=0), age)[0] for k in occ])
        w = np.array([(bins[sig] == k).sum() for k in occ], dtype=float)
        w /= w.sum()
        rows.append({"slug": slug, "attendu": float(w @ rho_k - rho_k.mean()),
                     "observe": float(obs)})
        print(f"  {slug:<44} attendu {rows[-1]['attendu']:+.3f}  "
              f"observe {obs:+.3f}", flush=True)

    df = pd.DataFrame(rows)
    r, p = stats.spearmanr(df["attendu"], df["observe"])
    rp, _ = stats.pearsonr(df["attendu"], df["observe"])
    print("\n" + "=" * 70)
    print(f"Decalage attendu par le mecanisme contre decalage observe, {len(df)} tissus")
    print(f"  Spearman rho = {r:.3f}  (p = {p:.2e})")
    print(f"  Pearson   r  = {rp:.3f}")
    print(f"  ecart median |attendu - observe| = "
          f"{(df['attendu'] - df['observe']).abs().median():.3f}")
    print("=" * 70)
    df.to_csv(OUT / "mecanisme_nul.csv", index=False)
    (OUT / "mecanisme_nul.json").write_text(json.dumps(
        {"exploratoire": True, "non_preenregistre": True,
         "spearman_rho": float(r), "spearman_p": float(p),
         "pearson_r": float(rp),
         "ecart_median_absolu": float((df["attendu"] - df["observe"]).abs().median()),
         "n_tissues": len(df)}, indent=2))
    print(f"\nEcrit : {OUT / 'mecanisme_nul.csv'}")


if __name__ == "__main__":
    main()


def tendance_globale() -> None:
    """Second essai : le decalage suit-il la tendance d'age globale du tissu ?

    Observation qui motive ce test : dans l'amygdale, rho(moyenne de TOUS les
    genes, age) vaut -0,191 et le nul apparie vaut -0,208. Peut-etre le nul ne
    fait-il que refleter la derive d'ensemble du transcriptome avec l'age.
    """
    samples = pd.read_csv(DATA / "GTEx_v8" / "samples.csv")
    obs = {r["slug"]: (r["null_matched_mean_rho"], r["tissue"])
           for r in json.loads((OUT / "resultats_gtex.json").read_text())["tissues"]}
    rows = []
    for slug, (null_mean, tissue) in obs.items():
        e = pd.read_parquet(DATA / "GTEx_v8" / "tissues" / f"{slug}.parquet")
        sub = samples[samples["tissue_slug"] == slug]
        cols = [c for c in e.columns if c in set(sub["sampid"])]
        age = sub.set_index("sampid").loc[cols, "age"].to_numpy(dtype=float)
        x = filter_genes(np.log2(e[cols].astype(np.float64) + 1.0))
        glob = float(stats.spearmanr(x.to_numpy().mean(axis=0), age)[0])
        rows.append({"slug": slug, "tissue": tissue,
                     "rho_global": glob, "null_matched_mean": null_mean})
        print(f"  {tissue:<44} global {glob:+.3f}  nul {null_mean:+.3f}", flush=True)

    df = pd.DataFrame(rows)
    r, p = stats.spearmanr(df["rho_global"], df["null_matched_mean"])
    rp, pp = stats.pearsonr(df["rho_global"], df["null_matched_mean"])
    print("\n" + "=" * 70)
    print(f"Tendance d'age globale du tissu contre decalage du nul, {len(df)} tissus")
    print(f"  Spearman rho = {r:.3f}  (p = {p:.2e})")
    print(f"  Pearson   r  = {rp:.3f}  (p = {pp:.2e})")
    print("=" * 70)
    df.to_csv(OUT / "tendance_globale.csv", index=False)
    (OUT / "tendance_globale.json").write_text(json.dumps(
        {"exploratoire": True, "non_preenregistre": True, "n_tissues": len(df),
         "spearman_rho": float(r), "spearman_p": float(p),
         "pearson_r": float(rp), "pearson_p": float(pp)}, indent=2))


if __name__ == "__main__" and "--tendance" in _sys.argv:
    tendance_globale()
