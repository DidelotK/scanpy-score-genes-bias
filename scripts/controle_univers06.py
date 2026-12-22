"""Analyse 06, contrôle post hoc : d'où vient l'écart de `W` entre les deux régimes ?

**Ce script est POST HOC et DESCRIPTIF.** Il a été écrit après avoir vu le
résultat de S1, il ne porte aucun verdict, et il ne modifie pas celui de S1, qui
reste celui de la règle pré-enregistrée. Son existence est déclarée par
l'amendement 1 de `QUESTION-06.md`.

POURQUOI IL EXISTE
------------------
S1 compare le `W` de listes aléatoires sur cellules uniques au `W` du bulk lu
dans `calib_structure04.json`. Les deux chiffres ne sont pas construits de la
même façon, et c'est un défaut de la comparaison, pas un résultat :

  - sur **bulk**, les classes d'abondance sont calculées tissu par tissu sur
    TOUS les gènes retenus par le filtre de ce tissu (environ 33 000), puis les
    listes sont tirées dans l'intersection des 49 tissus (25 474 gènes). Les
    classes sont donc découpées sur un ensemble, et les listes tirées dans un
    autre, plus petit : les effectifs par classe y deviennent inégaux ;
  - sur **cellules uniques**, l'univers de tirage EST l'ensemble sur lequel les
    classes sont découpées (11 225 gènes), donc les 24 classes y ont le même
    effectif à une unité près.

Un écart de `W` peut donc venir de trois choses, et le dire sans les séparer
serait attribuer à la matrice creuse ce qui vient de la plomberie :

  A → B  la **convention de découpage** (classer avant ou après la restriction) ;
  B → C  la **taille de l'univers** (25 474 contre 11 225 gènes) ;
  C → sc ce qui **reste**, et qui seul peut être porté au compte du régime.

Les trois variantes sont calculées sur les mêmes 49 tissus GTEx, purement
structurellement : aucun score, aucun âge, aucun tirage de contrôle.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/controle_univers06.py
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
from analyze_gtex import GTEX, OUT as GTEX_OUT
from calib_structure04 import grappe, w_des_listes
from common import die
from sc06 import OUT, TAILLES_GRILLE, N_LISTES_STRUCTURE, GRAINE

# Taille de l'univers cellules uniques, pour la variante C. Lue dans le fichier
# et non recopiee : si l'univers change, le controle change avec lui.
def _taille_univers_sc() -> int:
    return int(json.loads((OUT / "unites06.json").read_text(
        encoding="utf-8"))["n_genes_univers"])


def moyennes_gtex() -> tuple[list[str], dict[str, str], dict[str, pd.Series]]:
    """Moyenne d'expression par gene et par tissu, apres le MEME filtre que les
    analyses 02 a 05. C'est tout ce dont W a besoin.

    Extrait de `main` pour que `controle_s5_06.py` lise les memes chiffres par le
    meme code plutot que par une copie.
    """
    samples = pd.read_csv(GTEX / "samples.csv")
    slugs = sorted(samples["tissue_slug"].unique())
    noms = {s: samples[samples["tissue_slug"] == s]["tissue"].iloc[0] for s in slugs}
    if len(slugs) != 49:
        die(f"{len(slugs)} tissus au lieu de 49 : le perimetre a change")
    moyennes: dict[str, pd.Series] = {}
    for i, slug in enumerate(slugs, 1):
        chemin = GTEX / "tissues" / f"{slug}.parquet"
        if not chemin.exists():
            die(f"{slug} : {chemin} absent. Lancer scripts/download_gtex.py")
        brut = pd.read_parquet(chemin)
        cols = [c for c in brut.columns
                if c in set(samples[samples["tissue_slug"] == slug]["sampid"])]
        expr = filter_genes(np.log2(brut[cols].astype(np.float64) + 1.0))
        moyennes[slug] = expr.mean(axis=1)
        print(f"[{i:2d}/49] {noms[slug]:<44} {len(expr):>6} genes", flush=True)
        del brut, expr
    return slugs, noms, moyennes


def main() -> int:
    t0 = time.perf_counter()
    n_sc = _taille_univers_sc()
    slugs, noms, moyennes = moyennes_gtex()

    commun = sorted(set.intersection(*(set(s.index) for s in moyennes.values())))
    if len(commun) < n_sc:
        die(f"l'univers commun GTEx ({len(commun)}) est plus petit que celui des "
            f"cellules uniques ({n_sc}) : la variante C n'aurait pas de sens")
    print(f"\nunivers commun GTEx : {len(commun)} genes ; cellules uniques : {n_sc}")

    # Variante C : sous-ensemble de l'univers commun, a la taille des cellules
    # uniques. Tirage unique, graine 6, le meme pour les 49 tissus.
    rng_sub = np.random.default_rng(GRAINE)
    sous = sorted(rng_sub.choice(len(commun), size=n_sc, replace=False).tolist())
    commun_c = [commun[j] for j in sous]

    grappes = np.array([grappe(noms[s]) for s in slugs])
    cles = sorted(set(grappes))

    def w_par_variante(bins_mat: np.ndarray, n_genes: int) -> dict:
        rng = np.random.default_rng(GRAINE)
        par_taille = {}
        for k in TAILLES_GRILLE:
            listes = np.stack([rng.choice(n_genes, size=k, replace=False)
                               for _ in range(N_LISTES_STRUCTURE)])
            w = np.stack([w_des_listes(bins_mat[i], listes)
                          for i in range(bins_mat.shape[0])])
            par_grappe = np.median(np.stack(
                [np.median(w[grappes == c], axis=0) for c in cles]), axis=0)
            occ = np.median([(np.bincount(bins_mat[i][listes[j]]) > 0).sum()
                             for i in range(0, bins_mat.shape[0], 7)
                             for j in range(0, N_LISTES_STRUCTURE, 50)])
            par_taille[str(k)] = {
                "W_median_par_grappe": float(np.median(par_grappe)),
                "classes_occupees_mediane": float(occ),
                "effectif_classe_min_max": [
                    int(np.bincount(bins_mat[0]).min()),
                    int(np.bincount(bins_mat[0]).max())]}
        return par_taille

    sortie = {
        "nature": "controle POST HOC et DESCRIPTIF ; aucun verdict, S1 reste "
                  "tranchee par la regle pre-enregistree",
        "declare_par": "amendement 1 de QUESTION-06.md",
        "n_genes": {"gtex_par_tissu_median": int(np.median(
            [len(s) for s in moyennes.values()])),
            "gtex_commun": len(commun), "cellules_uniques": n_sc},
        "variantes": {},
    }

    # A : la convention des analyses 02 a 05. Classes calculees sur tous les genes
    # du tissu, listes tirees dans l'intersection. C'est celle de
    # calib_structure04.json ; on la recalcule ici pour que les trois variantes
    # sortent du meme code, et on verifie qu'elle reproduit le fichier commite.
    bins_a = []
    for s in slugs:
        b = permnull.scanpy_bins(moyennes[s].to_numpy(), N_BINS)
        # `get_indexer` et non `searchsorted` : l'index n'est pas trie, et
        # searchsorted y rendrait des positions fausses en silence.
        pos = moyennes[s].index.get_indexer(commun)
        if (pos < 0).any():
            die(f"{s} : {(pos < 0).sum()} genes de l'univers commun introuvables")
        bins_a.append(b[pos])
    bins_a = np.stack(bins_a)
    sortie["variantes"]["A_convention_du_depot"] = w_par_variante(
        bins_a, len(commun))

    # B : classes calculees SUR l'univers commun lui-meme, comme en cellules
    # uniques. Seule la convention change.
    bins_b = np.stack([
        permnull.scanpy_bins(moyennes[s].loc[commun].to_numpy(), N_BINS)
        for s in slugs])
    sortie["variantes"]["B_classes_sur_univers_de_tirage"] = w_par_variante(
        bins_b, len(commun))

    # C : idem B, mais sur un univers ramene a la taille de celui des cellules
    # uniques. Seule la taille change par rapport a B.
    bins_c = np.stack([
        permnull.scanpy_bins(moyennes[s].loc[commun_c].to_numpy(), N_BINS)
        for s in slugs])
    sortie["variantes"]["C_meme_convention_meme_taille"] = w_par_variante(
        bins_c, n_sc)

    # Garde-fou : la variante A doit reproduire le fichier commite. Si elle ne le
    # fait pas, le controle ne compare pas ce qu'il annonce et il echoue.
    calib = json.loads((GTEX_OUT / "calib_structure04.json").read_text(
        encoding="utf-8"))
    ecarts = {}
    for k in TAILLES_GRILLE:
        attendu = calib["par_taille"][str(k)]["mediane_par_grappe"]["quantiles"]["0.5"]
        obtenu = sortie["variantes"]["A_convention_du_depot"][str(k)]["W_median_par_grappe"]
        ecarts[str(k)] = abs(obtenu - attendu)
    sortie["garde_reproduction_de_A"] = {
        "tolerance": 0.005, "ecarts": ecarts,
        "lecture": "A est recalculee ici avec un autre tirage de listes que "
                   "calib_structure04 ; on exige qu'elle retombe sur le meme W "
                   "a 0,005 pres, pas a l'identique"}
    if max(ecarts.values()) > 0.005:
        die(f"la variante A ne reproduit pas calib_structure04.json (ecart max "
            f"{max(ecarts.values()):.4f} > 0,005) : le controle ne compare pas "
            f"ce qu'il annonce")

    # Decomposition, pour lecture directe.
    sc = json.loads((OUT / "structure06.json").read_text(encoding="utf-8"))["unites"]
    deco = {}
    for k in TAILLES_GRILLE:
        a = sortie["variantes"]["A_convention_du_depot"][str(k)]["W_median_par_grappe"]
        b = sortie["variantes"]["B_classes_sur_univers_de_tirage"][str(k)]["W_median_par_grappe"]
        c = sortie["variantes"]["C_meme_convention_meme_taille"][str(k)]["W_median_par_grappe"]
        s = float(np.median([v["par_taille"][str(k)]["W_median"] for v in sc.values()]))
        deco[str(k)] = {"A_bulk_convention_du_depot": a,
                        "B_convention_alignee": b,
                        "C_convention_et_taille_alignees": c,
                        "cellules_uniques": s,
                        "part_convention_A_vers_B": b - a,
                        "part_taille_B_vers_C": c - b,
                        "reste_attribuable_au_regime_C_vers_sc": s - c,
                        "ecart_total_A_vers_sc": s - a}
    sortie["decomposition"] = deco

    (OUT / "controle_univers06.json").write_text(
        json.dumps(sortie, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n{'k':>5} {'A dépôt':>9} {'B conv':>9} {'C taille':>9} {'sc':>9} "
          f"{'reste':>9}")
    for k in TAILLES_GRILLE:
        d = deco[str(k)]
        print(f"{k:>5} {d['A_bulk_convention_du_depot']:9.4f} "
              f"{d['B_convention_alignee']:9.4f} "
              f"{d['C_convention_et_taille_alignees']:9.4f} "
              f"{d['cellules_uniques']:9.4f} "
              f"{d['reste_attribuable_au_regime_C_vers_sc']:+9.4f}")
    print(f"\n{(time.perf_counter() - t0) / 60:.1f} min")
    print("Ecrit :", OUT / "controle_univers06.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
