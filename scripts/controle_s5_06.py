"""Controle POST HOC et DESCRIPTIF de S5 : le W du modele bulk et le W des
cellules uniques sont-ils sur la meme echelle ?

Pourquoi ce controle existe
---------------------------
S5 ajuste `log(Delta) ~ 1 + W + log(k)` sur les 397 listes bulk de l'analyse 05,
puis predit le Delta des cellules uniques a partir de leur W. Le controle declare
par l'amendement 1 (`controle_univers06.py`) a montre que W n'est pas une
propriete de la seule liste de genes : il depend aussi de la CONVENTION de
construction des classes. En bulk, les analyses 02 a 05 coupent les classes sur
tous les genes du tissu puis tirent les listes dans l'intersection des 49 tissus ;
en cellules uniques, les classes sont coupees sur l'univers de tirage lui-meme.
A k = 500, cet ecart de convention deplace le W median de 0,187 a 0,086 -- plus
que tout le reste reuni.

Autrement dit, S5 pourrait echouer non parce que le lien W -> Delta ne se
transporte pas du bulk aux cellules uniques, mais simplement parce qu'elle
compare un W de cellules uniques a un modele ajuste sur des W d'une autre
convention. Ce script mesure cette part : il recalcule le W des 397 listes bulk
sous la convention des cellules uniques, reajuste le modele, et refait la
comparaison.

Ce que ce script ne fait PAS
---------------------------
Il ne rend aucun verdict et ne remplace pas S5. Le verdict de S5 reste celui de
la regle pre-enregistree, tranchee par `verdicts06.py`. Ce fichier sert a dire,
dans le rapport, ce que ce verdict mesure vraiment.

Il ne corrige pas non plus le Delta bulk : seuls les W sont recalcules. Les
Delta bulk restent ceux de l'analyse 05, produits sous la convention A. Un
controle complet demanderait de recalculer les 397 Delta bulk sous la convention
B, c'est-a-dire une reprise entiere des calculs GPU de l'analyse 05. La limite
est dite telle quelle dans le rapport.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/controle_s5_06.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import _torch_first  # noqa: F401

import numpy as np

from analyze import N_BINS
from calib_structure04 import grappe
from common import die
from controle_univers06 import moyennes_gtex
import permnull
import sc06 as S
import score_signatures04 as S4

GRAINE = 6
N_BOOT = 10_000
TOL_GARDE = 0.01            # ecart median tolere sur la reproduction de W_A


def main() -> int:
    t0 = time.perf_counter()
    v6 = S.lit(S.OUT / "verdicts06.json")
    if "S5" not in v6:
        die("verdicts06.json n'a pas de bloc S5 : lancer d'abord --phase verdicts")
    v5 = S.lit(S.GTEX_OUT / "verdicts05.json")
    pop = S.lit(S.DOSSIER.parent / "msigdb05" / "population05.json")
    par_nom = {x["nom"]: x for x in pop["listes"]}

    slugs, noms, moyennes = moyennes_gtex()
    commun = sorted(set.intersection(*(set(s.index) for s in moyennes.values())))
    pos = {g: i for i, g in enumerate(commun)}
    grappes = np.array([grappe(noms[s]) for s in slugs])

    # Convention A : classes coupees sur tous les genes du tissu, puis restreintes
    # a l'univers de tirage. C'est celle des analyses 02 a 05.
    bins_a = []
    for s in slugs:
        b = permnull.scanpy_bins(moyennes[s].to_numpy(), N_BINS)
        p = moyennes[s].index.get_indexer(commun)
        if (p < 0).any():
            die(f"{s} : {(p < 0).sum()} genes de l'univers commun introuvables")
        bins_a.append(b[p])
    bins_a = np.stack(bins_a)
    # Convention B : classes coupees sur l'univers de tirage lui-meme, comme en
    # cellules uniques. Seule la convention change.
    bins_b = np.stack([
        permnull.scanpy_bins(moyennes[s].loc[commun].to_numpy(), N_BINS)
        for s in slugs])

    lignes, ecarts_garde = [], []
    for x in v5["K3"]["listes"]:
        src = par_nom.get(x["nom"])
        if src is None:
            die(f"{x['nom']} : absent de population05.json")
        idx = np.array(sorted(pos[g] for g in src["genes"] if g in pos))
        if len(idx) != x["k"]:
            die(f"{x['nom']} : {len(idx)} genes retrouves dans l'univers commun "
                f"contre k = {x['k']} dans verdicts05.json. L'univers de "
                f"l'analyse 05 n'est pas celui-ci ; le controle comparerait "
                f"autre chose que ce qu'il annonce.")
        w_a = S4.mediane_par_grappe(S4.w_d_une_liste(bins_a, idx), grappes)
        w_b = S4.mediane_par_grappe(S4.w_d_une_liste(bins_b, idx), grappes)
        ecarts_garde.append(abs(w_a - x["W"]))
        lignes.append({"nom": x["nom"], "k": x["k"], "delta": x["delta"],
                       "W_publie": x["W"], "W_A_recalcule": w_a, "W_B": w_b})
        if len(lignes) % 50 == 0:
            print(f"  {len(lignes)} listes bulk", flush=True)

    # GARDE : si le W recalcule sous la convention A ne reproduit pas le W
    # commite par l'analyse 05, ce script ne lit pas ce qu'il croit lire.
    med = float(np.median(ecarts_garde))
    if med > TOL_GARDE:
        die(f"W_A recalcule s'ecarte de verdicts05.json de {med:.4f} en median "
            f"(tolerance {TOL_GARDE}) : la convention A n'est pas reproduite")

    k = np.array([l["k"] for l in lignes], dtype=float)
    d = np.array([l["delta"] for l in lignes])
    wa = np.array([l["W_A_recalcule"] for l in lignes])
    wb = np.array([l["W_B"] for l in lignes])

    def ajuste(w):
        X = np.column_stack([np.ones(len(w)), w, np.log(k)])
        coef, *_ = np.linalg.lstsq(X, np.log(d), rcond=None)
        r2 = float(1 - np.var(np.log(d) - X @ coef) / np.var(np.log(d)))
        return coef, r2

    coef_a, r2_a = ajuste(wa)
    coef_b, r2_b = ajuste(wb)

    # Les jeux de genes des cellules uniques, juges ou non par S5.
    jeux = [{"nom": j["nom"], "k": j["k"], "W_sc": j["W_sc"],
             "delta_sc": j["delta_sc"]} for j in v6["S5"]["jeux"]]
    jeux += [{"nom": j["nom"], "k": j["k"], "W_sc": j["W_sc"],
              "delta_sc": j["delta_sc"]} for j in v6["S5"]["jeux_hors_plage"]]
    if not jeux:
        die("aucun jeu de genes de cellules uniques dans le bloc S5")

    rng = np.random.default_rng(GRAINE)

    def compare(coef, w_lo, w_hi, etiquette):
        rapports, hors = [], []
        for j in jeux:
            if not (w_lo <= j["W_sc"] <= w_hi):
                hors.append(j["nom"])
                continue
            pred = float(np.exp(coef @ [1.0, j["W_sc"], np.log(j["k"])]))
            if j["delta_sc"] <= 0:
                # log(Delta) n'existe pas pour un Delta negatif ; le modele ne
                # peut rien en dire et on le compte plutot que de le cacher.
                hors.append(j["nom"])
                continue
            rapports.append(j["delta_sc"] / pred)
        r = np.array(rapports)
        if len(r) >= 2:
            tirs = np.median(r[rng.integers(0, len(r), (N_BOOT, len(r)))], axis=1)
            b, h = S.ic(tirs)
        else:
            b, h = float("nan"), float("nan")
        return {"etiquette": etiquette, "W_min_max": [float(w_lo), float(w_hi)],
                "n_jugeables": len(r), "n_hors_plage_ou_delta_negatif": len(hors),
                "noms_hors_plage_ou_delta_negatif": hors,
                "rapport_median": float(np.median(r)) if len(r) else float("nan"),
                "ic95": [b, h]}

    w_sc = np.array([j["W_sc"] for j in jeux])
    sortie = {
        "nature": "controle POST HOC et DESCRIPTIF ; aucun verdict. Le verdict "
                  "de S5 reste celui de la regle pre-enregistree.",
        "declare_par": "amendement 2 de QUESTION-06.md",
        "n_listes_bulk": len(lignes),
        "garde_reproduction_de_W_A": {"tolerance": TOL_GARDE,
                                      "ecart_median": med,
                                      "ecart_max": float(np.max(ecarts_garde))},
        "W_bulk": {
            "A_convention_du_depot": {"median": float(np.median(wa)),
                                      "min_max": [float(wa.min()), float(wa.max())]},
            "B_convention_des_cellules_uniques": {
                "median": float(np.median(wb)),
                "min_max": [float(wb.min()), float(wb.max())]},
            "correlation_de_spearman_A_B": float(
                S.stats.spearmanr(wa, wb).statistic),
            "ecart_median_A_moins_B": float(np.median(wa - wb))},
        "W_cellules_uniques": {"median": float(np.median(w_sc)),
                               "min_max": [float(w_sc.min()), float(w_sc.max())]},
        "ajustements": {
            "A_convention_du_depot": {
                "coefficients": {"constante": float(coef_a[0]),
                                 "W": float(coef_a[1]),
                                 "log_k": float(coef_a[2])}, "r2": r2_a},
            "B_convention_des_cellules_uniques": {
                "coefficients": {"constante": float(coef_b[0]),
                                 "W": float(coef_b[1]),
                                 "log_k": float(coef_b[2])}, "r2": r2_b}},
        "comparaisons": [
            compare(coef_a, wa.min(), wa.max(),
                    "modele ajuste sur W de convention A (ce que fait S5)"),
            compare(coef_b, wb.min(), wb.max(),
                    "modele ajuste sur W de convention B (meme convention que "
                    "les cellules uniques)")],
        "listes_bulk": lignes,
        "secondes": round(time.perf_counter() - t0),
    }
    S.ecrit(S.OUT / "controle_s5_06.json", sortie)
    print(json.dumps({k2: sortie[k2] for k2 in
                      ("W_bulk", "W_cellules_uniques", "ajustements")},
                     indent=1, ensure_ascii=False))
    for c in sortie["comparaisons"]:
        print(f"\n{c['etiquette']}\n  rapport median {c['rapport_median']:.4f} "
              f"IC95 [{c['ic95'][0]:.4f} ; {c['ic95'][1]:.4f}] "
              f"sur {c['n_jugeables']} jeux")
    print(f"\necrit en {sortie['secondes']} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
