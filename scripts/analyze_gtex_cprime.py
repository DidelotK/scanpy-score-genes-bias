"""Variante C' : la deduplication de Seurat, isolee de ses autres differences.

Amendement A1 de QUESTION-03.md, ecrit avant cette ligne de code. C' vaut la
variante B dont on a remplace la ponderation par une deduplication :
ctrl = 50, n_bins = 25, exclusion de la signature activee. Seule la facon de
combiner les controles change.

La grille de decision -- M sur le decalage du nul, R sur sa largeur -- est
fixee dans l'amendement et n'est PAS recopiee ici en dur au hasard : elle est
lue plus bas sous les memes noms, et toute divergence avec le document serait
une faute. Equivalence si M < 0,005 ET 0,95 <= R <= 1,05 ; non-equivalence si
M >= 0,020 OU R hors [0,90 ; 1,10] ; indetermine sinon.

Usage : python scripts/analyze_gtex_cprime.py --device cuda --n-random 20000
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import _torch_first  # noqa: F401  -- doit rester le premier import
import argparse
import json
import time

import numpy as np
import pandas as pd

from analyze_gtex import GTEX, OUT
from analyze_gtex_variants import (SEED, checkpoint_fingerprint,
                                   checkpoint_load, checkpoint_write,
                                   run_tissue, tissue_list)
from common import DATA, die

NAME = "Cp_dedup_seule"
CFG = {NAME: dict(variant="seurat", ctrl_size=50, n_bins=25, exclude_set=True)}
REF = "B_pr4373_gene"
CKPT = OUT / "cprime_par_tissu"

# Seuils de l'amendement A1. Ne pas les modifier : les changer apres avoir vu
# un resultat invaliderait l'amendement, qui le dit explicitement.
M_EQ, M_NEQ = 0.005, 0.020
R_LO_EQ, R_HI_EQ = 0.95, 1.05
R_LO_NEQ, R_HI_NEQ = 0.90, 1.10


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--n-random", type=int, default=20000)
    ap.add_argument("--no-resume", action="store_true")
    args = ap.parse_args()

    ref_path = OUT / "resultats_variantes.json"
    if not ref_path.exists():
        die(f"absent : {ref_path}. Lancer d'abord analyze_gtex_variants.py")
    ref_doc = json.loads(ref_path.read_text(encoding="utf-8"))
    if ref_doc["parameters"]["n_random_sets"] != args.n_random:
        die(f"la reference a ete calculee a "
            f"{ref_doc['parameters']['n_random_sets']} tirages, pas {args.n_random}")
    ref = {r["slug"]: r for r in ref_doc["tissues"]}

    samples = pd.read_csv(GTEX / "samples.csv")
    senmayo = json.loads(
        (DATA / "senmayo" / "senmayo_genes.json").read_text())["genes"]
    tissues = tissue_list(samples)
    CKPT.mkdir(parents=True, exist_ok=True)
    fingerprint = checkpoint_fingerprint(senmayo, args.n_random, variants=CFG)
    print(f"empreinte des parametres : {fingerprint[:16]}")
    print(f"Variante C' | {len(tissues)} tissus | {args.n_random:,} tirages | "
          f"{args.device} | graine {SEED}\nreprise : {CKPT}\n")

    res, t0 = [], time.perf_counter()
    for i, (tissue, slug) in enumerate(tissues, 1):
        t = time.perf_counter()
        ck = CKPT / f"{slug}.json"
        saved = None if args.no_resume else checkpoint_load(ck, fingerprint)
        if saved is not None:
            res.append(saved)
            print(f"[{i:2d}/{len(tissues)}] {tissue:<44} repris", flush=True)
            continue
        r = run_tissue(slug, tissue, samples, senmayo, args.n_random,
                       args.device, variants=CFG)
        checkpoint_write(ck, r, fingerprint)
        res.append(r)
        dm = r[f"{NAME}__null_matched_mean"] - ref[slug][f"{REF}__null_matched_mean"]
        rr = r[f"{NAME}__null_matched_sd"] / ref[slug][f"{REF}__null_matched_sd"]
        print(f"[{i:2d}/{len(tissues)}] {tissue:<44} n={r['n_samples']:>3}  "
              f"rho={r[f'{NAME}__rho']:+.3f}  nul={r[f'{NAME}__null_matched_mean']:+.4f}  "
              f"ecart/B={dm:+.4f}  largeur/B={rr:.4f}  "
              f"({time.perf_counter() - t:.0f}s)", flush=True)

    print(f"\ntotal {(time.perf_counter() - t0) / 60:.1f} min")

    dmean = np.array([r[f"{NAME}__null_matched_mean"]
                      - ref[r["slug"]][f"{REF}__null_matched_mean"] for r in res])
    ratio = np.array([r[f"{NAME}__null_matched_sd"]
                      / ref[r["slug"]][f"{REF}__null_matched_sd"] for r in res])
    M, R = float(np.median(np.abs(dmean))), float(np.median(ratio))
    eq = (M < M_EQ) and (R_LO_EQ <= R <= R_HI_EQ)
    neq = (M >= M_NEQ) or (R < R_LO_NEQ) or (R > R_HI_NEQ)
    verdict = ("EQUIVALENT" if eq else
               "NON EQUIVALENT" if neq else "INDETERMINE")

    print("=" * 76)
    print(f"M = {M:.4f}   (equivalence : < {M_EQ} | non-equivalence : >= {M_NEQ})")
    print(f"R = {R:.4f}   (equivalence : {R_LO_EQ}-{R_HI_EQ} | "
          f"non-equivalence : hors {R_LO_NEQ}-{R_HI_NEQ})")
    print(f"VERDICT DE LA GRILLE PRE-ENREGISTREE : {verdict}")
    print("=" * 76)

    doc = {
        "source": "GTEx v8", "variante": CFG[NAME], "reference": REF,
        "parameters": {"seed": SEED, "n_random_sets": args.n_random,
                       "device": args.device},
        "grille": {"M_equivalence": M_EQ, "M_non_equivalence": M_NEQ,
                   "R_equivalence": [R_LO_EQ, R_HI_EQ],
                   "R_non_equivalence_hors": [R_LO_NEQ, R_HI_NEQ]},
        "evaluation": {
            "M": M, "R": R, "verdict": verdict,
            "n_tissus": len(res),
            "ecart_moyenne_min": float(dmean.min()),
            "ecart_moyenne_max": float(dmean.max()),
            "ratio_sd_min": float(ratio.min()),
            "ratio_sd_max": float(ratio.max()),
            "n_tissus_plus_etroit_que_B": int((ratio < 1).sum()),
        },
        "tissues": res,
    }
    dest = OUT / "resultats_cprime.json"
    dest.write_text(json.dumps(doc, indent=2))
    pd.DataFrame(res).to_csv(OUT / "resultats_cprime.csv", index=False)
    print(f"\nEcrit : {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
