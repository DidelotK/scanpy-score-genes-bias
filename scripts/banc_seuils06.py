"""Banc d'essai des regles de l'analyse 06, lance AVANT leur commit (obligation C2.4).

Les verdicts sont importes de `sc06.py` : le banc eprouve le code qui decidera,
pas une recopie. Meme plancher de branche que les analyses 04 et 05.

Les lois sont des priors larges, pas des mesures. Trois d'entre elles s'appuient
sur des fichiers commites AVANT ce pre-enregistrement -- le rapport D_B/D_A de
l'analyse 05 (0,094) et les Delta de ses 397 listes -- et sont marquees
`anterieure` ; les autres sont `non_sourcee`, parce que rien dans le depot ne dit
ce que donne une matrice creuse. Un banc vert n'est pas une validation.
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import json

import numpy as np

import sc06 as S
from banc_seuils import Loi, Regle, examine

U = lambda a, b: (lambda g, n: g.uniform(a, b, n))   # noqa: E731
NS = "non_sourcee"
ANT = "anterieure"


def _cinq(centre, spread, demi):
    """Cinq tailles de grille : un ecart central, une dispersion entre tailles."""
    ec = np.stack([centre + e * spread for e in (-1, -.5, 0, .5, 1)], -1)
    d = demi[..., None]
    return ec - d, ec + d


def _s1(d):
    return S.verdict_s1(*_cinq(d["centre"], d["spread"], d["demi"]))


def _s4(d):
    """p et IC derives de rho et n, comme le ferait Spearman sur n unites."""
    rho, n = d["rho"], d["n"]
    t = rho * np.sqrt(np.maximum(n - 2, 1) / np.maximum(1 - rho ** 2, 1e-9))
    # Approximation normale du p bilateral ; le script reel emploie une
    # permutation, plus conservatrice pour les petits n.
    from scipy import stats as st
    p = 2 * st.norm.sf(np.abs(t))
    z = np.arctanh(np.clip(rho, -.999, .999))
    demi = 1.96 / np.sqrt(np.maximum(n - 3, 1))
    return S.verdict_s4(rho, p, np.tanh(z - demi), np.tanh(z + demi))


REGLES = [
    Regle("S1", "ecart de W entre cellules uniques et bulk, aux cinq tailles",
          {"centre": Loi(U(-.15, .35), "prior large : rien dans le depot ne dit "
                         "le signe de cet ecart sur matrice creuse", NS, (-1, 1)),
           "spread": Loi(U(0, .08), "dispersion entre tailles de liste", NS, (0, .5)),
           "demi": Loi(U(.005, .06), "bootstrap sur une vingtaine d'unites", NS,
                       (0, .5))},
          _s1),
    Regle("S2", "difference appariee de Delta, cellules uniques moins bulk",
          {"bas": Loi(U(-.04, .05), "prior large ; Delta bulk vaut 0,006 a 0,090 "
                      "sur les 397 listes de l'analyse 05", ANT, (-.2, .2)),
           "demi": Loi(U(.002, .03), "bootstrap par jeu de genes", NS, (0, .2))},
          lambda d: S.verdict_s2(d["bas"] - d["demi"], d["bas"] + d["demi"])),
    Regle("S3", "rapport D_B / D_A sur cellules uniques",
          {"r": Loi(U(.02, 1.2), "prior large ; 0,094 mesure sur bulk par "
                    "l'analyse 05, rien ne dit qu'il se transporte", ANT, (0, 2)),
           "demi": Loi(U(.02, .3), "bootstrap par jeu de genes, 40 jeux", NS,
                       (0, 1))},
          lambda d: S.verdict_s3(d["r"] - d["demi"], d["r"] + d["demi"])),
    Regle("S4", "lien entre classes d'abondance occupees et biais, par unite",
          {"rho": Loi(U(-.95, .45), "prior large, dissymetrique parce que le "
                      "mecanisme predit un signe negatif", NS, (-1, 1)),
           "n": Loi(U(12, 32), "nombre d'unites attendu", NS, (5, 60))},
          _s4),
    Regle("S5", "rapport Delta observe / Delta predit par la relation bulk",
          {"r": Loi(U(.3, 2.6), "prior large : un transport parfait vaut 1, un "
                    "changement de regime peut donner 0,5 comme 2", NS, (.05, 5)),
           "demi": Loi(U(.04, .45), "bootstrap par jeu de genes", NS, (0, 2)),
           "n": Loi(U(5, 70), "jeux de genes dont le W tombe dans la plage bulk",
                    NS, (0, 100))},
          lambda d: S.verdict_s5(d["r"] - d["demi"], d["r"] + d["demi"], d["n"])),
]

if __name__ == "__main__":
    rap = [examine(r, 0) for r in REGLES]
    for r in rap:
        print(r["nom"], r["verdict_du_banc"], r["etat_des_branches"],
              {k: round(v, 3) for k, v in
               r["frequences_sous_les_lois_declarees"].items()})
    f = _Path(__file__).resolve().parent.parent / "results" / "banc_seuils06.json"
    f.write_text(json.dumps(
        {"nature": "banc des regles de l'analyse 06, lance avant leur commit",
         "regles": rap}, indent=2, ensure_ascii=False), encoding="utf-8")
    raise SystemExit(any(r["verdict_du_banc"] != "passe" for r in rap))
