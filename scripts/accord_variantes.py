"""Accord entre les trois variantes de controle, sur les 49 tissus.

Le rapport 03 cite la correlation des rho entre variantes et l'ecart median
des moyennes de nul. Ces chiffres doivent sortir d'un script rejouable, pas
d'un calcul jetable : ce fichier les recalcule depuis resultats_variantes.json
et les ecrit dans results/gtex/accord_variantes.json.

Usage : python scripts/accord_variantes.py
"""
import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import _torch_first  # noqa: F401  -- doit rester le premier import
import json
import itertools

import numpy as np
from scipy import stats

from analyze_gtex import OUT

V = ["A_scanpy_bin", "B_pr4373_gene", "C_seurat"]


def main() -> int:
    src = OUT / "resultats_variantes.json"
    if not src.exists():
        print(f"absent : {src}\nLancer d'abord scripts/analyze_gtex_variants.py")
        return 2
    rows = json.loads(src.read_text(encoding="utf-8"))["tissues"]
    out = {"n_tissues": len(rows), "paires": {}, "erreur_type_moyenne_nul": {}}

    for a, b in itertools.combinations(V, 2):
        ra = np.array([r[f"{a}__rho"] for r in rows])
        rb = np.array([r[f"{b}__rho"] for r in rows])
        na = np.array([r[f"{a}__null_matched_mean"] for r in rows])
        nb = np.array([r[f"{b}__null_matched_mean"] for r in rows])
        sa = np.array([r[f"{a}__null_matched_sd"] for r in rows])
        sb = np.array([r[f"{b}__null_matched_sd"] for r in rows])
        out["paires"][f"{a}_vs_{b}"] = {
            "spearman_des_rho": float(stats.spearmanr(ra, rb).statistic),
            "ecart_median_rho": float(np.median(np.abs(ra - rb))),
            "spearman_des_moyennes_de_nul": float(stats.spearmanr(na, nb).statistic),
            "ecart_median_moyennes_de_nul": float(np.median(np.abs(na - nb))),
            "ecart_q90_moyennes_de_nul": float(np.quantile(np.abs(na - nb), 0.9)),
            "ecart_max_moyennes_de_nul": float(np.abs(na - nb).max()),
            # Ce champ s'appelait "n_tissus_nul_b_plus_ample" et comptait les tissus
            # ou le nul de b est plus DECALE, pas plus AMPLE : il est calcule sur les
            # moyennes. Le rapport 03 a lu le nom et ecrit l'inverse de la verite.
            # Les deux grandeurs sont desormais calculees, et nommees pour ce
            # qu'elles sont.
            "n_tissus_nul_b_plus_decale": int((np.abs(nb) > np.abs(na)).sum()),
            "n_tissus_nul_b_plus_ample": int((sb > sa).sum()),
            "n_tissus_nul_b_plus_etroit": int((sb < sa).sum()),
            "ratio_sd_b_sur_a_median": float(np.median(sb / sa)),
            "ratio_sd_b_sur_a_min": float((sb / sa).min()),
            "ratio_sd_b_sur_a_max": float((sb / sa).max()),
        }
        print(f"{a:<14} vs {b:<14} rho des rho = "
              f"{out['paires'][f'{a}_vs_{b}']['spearman_des_rho']:+.4f}  "
              f"ecart median rho = "
              f"{out['paires'][f'{a}_vs_{b}']['ecart_median_rho']:.4f}")

    # Plancher de bruit : erreur-type de la MOYENNE du nul. C'est l'echelle
    # sous laquelle aucun ecart entre variantes n'est interpretable.
    n_draws = json.loads(src.read_text(encoding="utf-8"))["parameters"]["n_random_sets"]
    for v in V:
        sd = np.array([r[f"{v}__null_matched_sd"] for r in rows])
        out["erreur_type_moyenne_nul"][v] = {
            "sd_median": float(np.median(sd)),
            "erreur_type_median": float(np.median(sd) / np.sqrt(n_draws)),
        }
        print(f"{v:<14} sd du nul median = {np.median(sd):.4f}  -> erreur-type de "
              f"la moyenne = {np.median(sd) / np.sqrt(n_draws):.5f}")

    # Les deux defauts du nul se composent : decalage ET etroitesse. On les
    # mesure separement, parce que rien ne garantit qu'une variante les
    # corrige dans la meme proportion -- et de fait, Seurat ne le fait pas.
    comp = {}
    ref = "B_pr4373_gene"
    sb = np.array([r[f"{ref}__null_matched_sd"] for r in rows])
    mb = np.abs([r[f"{ref}__null_matched_mean"] for r in rows])
    for v in V:
        if v == ref:
            continue
        sv = np.array([r[f"{v}__null_matched_sd"] for r in rows])
        mv = np.abs([r[f"{v}__null_matched_mean"] for r in rows])
        comp[v] = {
            "n_tissus_plus_etroit_que_B": int((sv < sb).sum()),
            "rapport_sd_median": float(np.median(sv / sb)),
            "rapport_sd_max": float((sv / sb).max()),
            "n_tissus_plus_decale_que_B": int((mv > mb).sum()),
            "decalage_absolu_median": float(np.median(mv)),
            "facteur_decalage_median_vs_B": float(np.median(mv) / np.median(mb)),
        }
        print(f"{v:<14} plus etroit que B dans "
              f"{comp[v]['n_tissus_plus_etroit_que_B']}/{len(rows)} tissus "
              f"(rapport median {comp[v]['rapport_sd_median']:.4f}) | "
              f"|decalage| median {comp[v]['decalage_absolu_median']:.4f} "
              f"(x{comp[v]['facteur_decalage_median_vs_B']:.1f})")
    comp["B_pr4373_gene_reference"] = {
        "sd_median": float(np.median(sb)),
        "decalage_absolu_median": float(np.median(mb)),
    }
    out["composition_des_defauts"] = comp

    dest = OUT / "accord_variantes.json"
    dest.write_text(json.dumps(out, indent=2))
    print(f"\nEcrit : {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
