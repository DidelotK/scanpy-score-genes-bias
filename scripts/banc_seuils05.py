"""Banc d'essai des regles de l'analyse 05, lance AVANT leur commit (obligation C2.4).

Les verdicts sont importes de msigdb05.py : le banc eprouve le code qui decidera,
pas une recopie. Meme plancher de branche que l'analyse 04.
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import json

import numpy as np

import msigdb05 as M
from banc_seuils import Loi, Regle, examine

U = lambda a, b: (lambda g, n: g.uniform(a, b, n))   # noqa: E731
NS = "non_sourcee"


def moyenne(g, n):
    return np.clip(g.uniform(.2, .95, n) + g.normal(0, .25 / 3, n), .01, .99)


# Demi-largeurs d'IC : plan de 160 listes, D_B de l'ordre de 17/13 par liste
# (analyse 04), effet de grappe de 2 a 4. Priors larges sur les valeurs vraies.
REGLES = [
    Regle("K1", "rang moyen des signatures parmi leurs comparables",
          {"moy": Loi(moyenne, "rang vrai uniforme sur 0,2-0,95, bruit de 9 unites", NS, (0, 1)),
           "sd": Loi(U(.12, .32), "0,289 pour un rang uniforme", NS, (.01, .5))},
          lambda d: M.verdict_k1(d["moy"], d["sd"], 9)),
    Regle("K2", "proportion au-dessus du q95 uniforme, dans les 4 collections",
          {"centre": Loi(U(.1, .95), "prior large", NS, (0, 1)),
           "ecart": Loi(U(0, .3), "heterogeneite entre collections", NS, (0, 1))},
          lambda d: M.verdict_k2(np.stack([d["centre"] + e * d["ecart"]
                                           for e in (-.5, -.2, .2, .5)], -1))),
    Regle("K3", "correlation partielle W-Delta sur des listes reelles",
          {"rho": Loi(U(-.1, .9), "prior large ; 0,661 et 0,728 mesures en 04 sur "
                      "des listes construites", NS, (-1, 1)),
           "demi": Loi(U(.06, .14), "bootstrap attendu pour n proche de 400", NS, (0, .5))},
          lambda d: M.verdict_k3(d["rho"], d["rho"] - d["demi"])),
    Regle("K4", "rapport D_B / D_A",
          {"r": Loi(U(.05, 1.1), "prior large ; 0,195 mesure en 04", NS, (0, 2)),
           "demi": Loi(U(.05, .2), "bootstrap par liste", NS, (0, 1))},
          lambda d: M.verdict_intervalle(d["r"] - d["demi"], d["r"] + d["demi"], .5, -1)),
    Regle("K5", "part des desaccords residuels ou les deux p different de moins de 0,05",
          {"f": Loi(U(.6, 1), "prior large ; 17 sur 17 en 04, lecture post hoc", NS, (0, 1)),
           "neff": Loi(U(40, 200), "environ 200 desaccords, effet de grappe", NS, (10, 500))},
          lambda d: M.verdict_intervalle(
              d["f"] - 1.96 * np.sqrt(d["f"] * (1 - d["f"]) / d["neff"]),
              d["f"] + 1.96 * np.sqrt(d["f"] * (1 - d["f"]) / d["neff"]), .9, +1)),
]

if __name__ == "__main__":
    rap = [examine(r, 0) for r in REGLES]
    for r in rap:
        print(r["nom"], r["verdict_du_banc"], r["etat_des_branches"],
              {k: round(v, 3) for k, v in r["frequences_sous_les_lois_declarees"].items()})
    M.ecrit(_Path(__file__).resolve().parent.parent / "results" / "banc_seuils05.json",
            {"nature": "banc des regles de l'analyse 05, lance avant leur commit",
             "regles": rap})
    raise SystemExit(any(r["verdict_du_banc"] != "passe" for r in rap))
