"""Le defaut 5 etait-il ACTIF sur GTEx ? Mesure, pas deduction.

Le defaut : une classe d'abondance dont le pool est epuise faisait produire
des listes nulles plus petites que la signature, en silence. On a montre qu'il
se declenche sur une matrice construite pour cela. Reste a savoir s'il s'est
declenche sur les 49 tissus reels -- c'est ce qui decide si les rapports 02 et
03 tiennent.

On ne relance pas le calcul : il suffit de mesurer, par tissu, le pool
disponible dans chaque classe occupee par la signature.

Usage : python scripts/verifie_nul_apparie.py
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import _torch_first  # noqa: F401

import json

import numpy as np
import pandas as pd

import permnull
from analyze_gtex import GTEX, OUT, filter_genes
from analyze_gtex_variants import VARIANTS, tissue_list
from common import DATA, RESULTS

_sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def main() -> int:
    samples = pd.read_csv(GTEX / "samples.csv")
    senmayo = json.loads(
        (DATA / "senmayo" / "senmayo_genes.json").read_text())["genes"]
    out, pire = [], None
    for i, (tissue, slug) in enumerate(tissue_list(samples), 1):
        expr_raw = pd.read_parquet(GTEX / "tissues" / f"{slug}.parquet")
        sub = samples[samples["tissue_slug"] == slug]
        cols = [c for c in expr_raw.columns if c in set(sub["sampid"])]
        expr = filter_genes(np.log2(expr_raw[cols].astype(np.float64) + 1.0))
        mean_expr = expr.mean(axis=1).to_numpy()
        pos = {g: j for j, g in enumerate(expr.index)}
        sig = np.array([pos[g] for g in senmayo if g in pos])
        row = {"tissue": tissue, "slug": slug, "n_genes": int(expr.shape[0]),
               "n_signature": int(sig.size)}
        for nb in sorted({c["n_bins"] for c in VARIANTS.values()}):
            bins = permnull.scanpy_bins(mean_expr, nb)
            b, k = np.unique(bins[sig], return_counts=True)
            sig_set = set(sig.tolist())
            marges = []
            for bb, kk in zip(b, k):
                pool = sum(1 for j in np.flatnonzero(bins == bb)
                           if j not in sig_set)
                marges.append(pool - int(kk))
            row[f"marge_min_{nb}bins"] = int(min(marges))
            row[f"classes_occupees_{nb}bins"] = int(len(b))
        m = min(row[f"marge_min_{nb}bins"]
                for nb in sorted({c["n_bins"] for c in VARIANTS.values()}))
        if pire is None or m < pire[1]:
            pire = (tissue, m)
        out.append(row)
        print(f"[{i:2d}/49] {tissue:<44} marge minimale = {m:+d}", flush=True)

    marges = [min(r[k] for k in r if k.startswith("marge_min_")) for r in out]
    actif = sum(1 for m in marges if m < 0)
    doc = {"n_tissus": len(out), "n_tissus_defaut_actif": actif,
           "marge_minimale_globale": int(min(marges)),
           "tissu_le_plus_serre": pire[0], "tissus": out}
    dest = RESULTS / "gtex" / "verif_nul_apparie.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(doc, indent=2))
    print("=" * 74)
    print(f"Tissus ou le defaut 5 se serait declenche : {actif}/49")
    print(f"Marge minimale sur les 49 tissus et toutes les classes : "
          f"{min(marges):+d} ({pire[0]})")
    print("Une marge positive signifie que chaque classe offrait plus de genes")
    print("hors signature qu'il n'en fallait : les listes nulles faisaient")
    print("bien la taille de la signature.")
    print(f"\nEcrit : {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
