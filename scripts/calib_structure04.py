"""Analyse 04, calibration 1/2 : la distribution de W sur des listes aleatoires.

QUESTION-04.md section 5, etape 1. Statistique purement STRUCTURELLE : aucun
score, aucun age, aucun tirage de controles. On caracterise la distribution de
W avant de fixer le moindre seuil, et avant de telecharger la moindre signature.

W, defini en section 1 du pre-enregistrement, est la distance de variation
totale entre la ponderation par classe d'abondance de scanpy (poids 1/B a
chaque classe occupee) et la ponderation par gene correcte (poids n_b/k a la
classe b) :

    W(L, tissu) = (1/2) * somme_b | n_b/k - 1/B |

W depend du tissu, puisque les classes d'abondance sont recalculees tissu par
tissu. L'agregation primaire est la MEDIANE sur les 49 tissus ; la mediane sur
les 29 grappes anatomiques est calculee aussi, comme l'exige la section 7.

Les listes sont tirees dans les genes presents dans LES 49 TISSUS, pour qu'une
meme liste ait un W dans chaque tissu. Ce choix restreint l'univers de tirage
et il est compte dans la sortie.

SenMayo est mesuree ici aussi, et marquee NON AVEUGLE : ses chiffres me sont
connus depuis l'analyse 03 (QUESTION-04.md section 5).

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/calib_structure04.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import json
import time

import numpy as np
import pandas as pd

import permnull
from analyze import N_BINS, filter_genes
from analyze_gtex import GTEX, OUT
from common import DATA, die

GRAINE = 0
N_LISTES = 2000
TAILLES = [30, 60, 124, 250, 500]


def grappe(nom: str) -> str:
    """Meme regroupement anatomique que ic_grille_cprime.py."""
    for prefixe in ("Brain", "Skin", "Artery", "Esophagus", "Colon",
                    "Heart", "Cervix", "Adipose"):
        if nom.startswith(prefixe):
            return prefixe
    return nom


def w_des_listes(bin_ids: np.ndarray, listes: np.ndarray) -> np.ndarray:
    """W pour chaque ligne de `listes` (indices de genes), dans un tissu.

    Vectorise : un bincount sur (numero de liste, classe) plutot qu'une boucle.
    """
    n_l, k = listes.shape
    n_b = int(bin_ids.max()) + 1
    plat = np.arange(n_l)[:, None] * n_b + bin_ids[listes]
    compte = np.bincount(plat.ravel(), minlength=n_l * n_b).reshape(n_l, n_b)
    occupees = (compte > 0).sum(axis=1, keepdims=True)
    part_correcte = compte / k                       # n_b / k
    part_scanpy = (compte > 0) / occupees            # 1 / B sur les occupees
    return 0.5 * np.abs(part_correcte - part_scanpy).sum(axis=1)


def main() -> int:
    t0 = time.perf_counter()
    samples = pd.read_csv(GTEX / "samples.csv")
    slugs = sorted(samples["tissue_slug"].unique())
    noms = {s: samples[samples["tissue_slug"] == s]["tissue"].iloc[0] for s in slugs}
    if len(slugs) != 49:
        die(f"{len(slugs)} tissus au lieu de 49 : le perimetre de l'analyse 02 a change")

    senmayo = json.loads((DATA / "senmayo" / "senmayo_genes.json")
                         .read_text(encoding="utf-8"))["genes"]

    # 1. classes d'abondance de chaque tissu, et univers commun
    bins_par_tissu: dict[str, pd.Series] = {}
    for i, slug in enumerate(slugs, 1):
        chemin = GTEX / "tissues" / f"{slug}.parquet"
        if not chemin.exists():
            die(f"{slug} : {chemin} absent. Lancer scripts/download_gtex.py")
        brut = pd.read_parquet(chemin)
        cols = [c for c in brut.columns
                if c in set(samples[samples["tissue_slug"] == slug]["sampid"])]
        expr = filter_genes(np.log2(brut[cols].astype(np.float64) + 1.0))
        b = permnull.scanpy_bins(expr.mean(axis=1).to_numpy(), N_BINS)
        bins_par_tissu[slug] = pd.Series(b, index=expr.index)
        print(f"[{i:2d}/49] {noms[slug]:<44} {expr.shape[0]:>6} genes retenus",
              flush=True)

    commun = sorted(set.intersection(*(set(s.index) for s in bins_par_tissu.values())))
    print(f"\ngenes presents dans les 49 tissus : {len(commun)}")
    pos = {g: i for i, g in enumerate(commun)}
    bins_mat = np.stack([bins_par_tissu[s].loc[commun].to_numpy() for s in slugs])

    sen_commun = [g for g in senmayo if g in pos]
    print(f"SenMayo : {len(sen_commun)} de ses {len(senmayo)} genes dans cet univers")

    grappes = np.array([grappe(noms[s]) for s in slugs])
    cles_grappes = sorted(set(grappes))

    def agrege(w_par_tissu: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(mediane sur les 49 tissus, mediane des medianes par grappe)."""
        par_t = np.median(w_par_tissu, axis=0)
        par_g = np.median(np.stack([np.median(w_par_tissu[grappes == c], axis=0)
                                    for c in cles_grappes]), axis=0)
        return par_t, par_g

    rng = np.random.default_rng(GRAINE)
    sortie = {
        "graine": GRAINE, "n_listes_par_taille": N_LISTES, "tailles": TAILLES,
        "n_bins": N_BINS, "n_tissus": len(slugs), "n_grappes": len(cles_grappes),
        "n_genes_univers_commun": len(commun),
        "definition_W": "(1/2) * somme_b |n_b/k - 1/B|, par tissu, puis mediane",
        "nature": "calibration STRUCTURELLE : aucun score, aucun age, aucun seuil",
        "par_taille": {},
    }

    for k in TAILLES:
        listes = np.stack([rng.choice(len(commun), size=k, replace=False)
                           for _ in range(N_LISTES)])
        w = np.stack([w_des_listes(bins_mat[i], listes) for i in range(len(slugs))])
        par_t, par_g = agrege(w)
        q = [0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99]
        sortie["par_taille"][str(k)] = {
            "mediane_par_tissu": {
                "moyenne": float(par_t.mean()), "ecart_type": float(par_t.std()),
                "min": float(par_t.min()), "max": float(par_t.max()),
                "quantiles": {str(x): float(np.quantile(par_t, x)) for x in q},
            },
            "mediane_par_grappe": {
                "moyenne": float(par_g.mean()),
                "quantiles": {str(x): float(np.quantile(par_g, x)) for x in q},
            },
            "n_classes_occupees_mediane": float(np.median(
                [(np.bincount(bins_mat[i][listes[j]]) > 0).sum()
                 for i in range(0, len(slugs), 7) for j in range(0, N_LISTES, 50)])),
        }
        print(f"  k={k:>3} : W median {np.median(par_t):.4f}  "
              f"[{np.quantile(par_t, 0.05):.4f} ; {np.quantile(par_t, 0.95):.4f}]  "
              f"etendue {par_t.min():.4f}-{par_t.max():.4f}")

    # SenMayo, NON AVEUGLE, pour situer un point connu dans ces distributions.
    sen_idx = np.array([[pos[g] for g in sen_commun]])
    w_sen = np.stack([w_des_listes(bins_mat[i], sen_idx) for i in range(len(slugs))])
    sen_t, sen_g = agrege(w_sen)
    proche = min(TAILLES, key=lambda x: abs(x - len(sen_commun)))
    ref = sortie["par_taille"][str(proche)]["mediane_par_tissu"]["quantiles"]
    sortie["senmayo_non_aveugle"] = {
        "avertissement": "chiffres connus de moi depuis l'analyse 03 : repere, pas test",
        "n_genes_dans_univers_commun": len(sen_commun),
        "W_median_par_tissu": float(sen_t[0]),
        "W_median_par_grappe": float(sen_g[0]),
        "taille_de_reference_la_plus_proche": proche,
        "quantiles_de_reference": ref,
    }
    print(f"\nSenMayo ({len(sen_commun)} genes) : W = {sen_t[0]:.4f} "
          f"(listes aleatoires de {proche} genes : "
          f"{ref['0.05']:.4f} a {ref['0.95']:.4f}) — NON AVEUGLE")

    (OUT / "calib_structure04.json").write_text(
        json.dumps(sortie, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n{(time.perf_counter() - t0) / 60:.1f} min")
    print(f"Ecrit : {OUT / 'calib_structure04.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
