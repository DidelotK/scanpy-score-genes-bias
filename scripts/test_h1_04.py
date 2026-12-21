"""H1 : la correlation entre W et Delta, sur la calibration et sur sa replication.

Le seuil applique ici est celui de l'amendement 1 du pre-enregistrement, fixe le
2026-12-20 avant que ce calcul existe : correlation partielle de Spearman
>= 0,40 avec p de permutation < 0,01 sur le tirage de graine 1, rejet sous 0,20
ou p >= 0,05, indetermine entre les deux.

CE QUE CE SCRIPT NE FAIT PAS PASSER POUR UNE CONFIRMATION. L'amendement 1 l'a
ecrit : la calibration de graine 0 a execute le test de H1 avant que son seuil
puisse etre fixe. Le chiffre de graine 0 est donc rapporte comme **mesure**, pas
comme verdict, et le verdict de graine 1 ne teste que la reproductibilite du
tirage. Les deux sont ecrits cote a cote, avec cette distinction, dans le JSON de
sortie et non seulement dans la prose.

Usage : .venv/Scripts/python.exe -I scripts/test_h1_04.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import json

import numpy as np
from scipy import stats

from analyze_gtex import OUT
from common import die

# Seuils de l'amendement 1. Ne pas toucher : les deplacer apres avoir vu un
# resultat est le premier point de la section 10 du pre-enregistrement.
RHO_ATTEINTE, P_ATTEINTE = 0.40, 0.01
RHO_REJET, P_REJET = 0.20, 0.05
N_PERM = 10_000
CHAMP = "delta_median_par_grappe"      # le chiffre a citer (section 7)


def partielle(w: np.ndarray, d: np.ndarray, k: np.ndarray) -> float:
    """Spearman entre W et Delta, residus apres regression sur log k.

    Sans ce controle la correlation brute melange deux effets : Delta croit
    fortement avec la taille, et W decroit legerement avec elle.
    """
    lk = np.log(k)
    rw = w - np.polyval(np.polyfit(lk, w, 1), lk)
    rd = d - np.polyval(np.polyfit(lk, d, 1), lk)
    return float(stats.spearmanr(rw, rd).statistic), rw, rd


def un_tirage(fichier: _Path, graine_perm: int) -> dict:
    if not fichier.exists():
        die(f"{fichier.name} absent : le tirage n'a pas tourne, et un test qui "
            f"ne peut pas verifier doit echouer, pas passer")
    d = json.loads(fichier.read_text(encoding="utf-8"))

    retenues = [x for x in d["listes"]
                if "senmayo" not in x["id"] and not x.get("ecartee")]
    ecartees = [x for x in d["listes"] if x.get("ecartee")]
    if len(retenues) < 20:
        die(f"{len(retenues)} listes retenues : trop peu pour une correlation")

    k = np.array([x["k"] for x in retenues], float)
    w = np.array([x["W"] for x in retenues])
    delta = np.array([x[CHAMP] for x in retenues])

    rho, rw, rd = partielle(w, delta, k)
    rng = np.random.default_rng(graine_perm)
    nul = np.array([stats.spearmanr(rng.permutation(rw), rd).statistic
                    for _ in range(N_PERM)])
    p = float((np.abs(nul) >= abs(rho)).mean())

    # Les listes ecartees le sont parce que le nul apparie n'existe pas dans
    # plus de 4 tissus sur 49 -- et ce sont les listes les PLUS concentrees.
    # L'ecartement tronque donc le haut de la plage de W, ce qui rapproche la
    # correlation de zero : la regle joue contre H1, pas pour elle.
    return {
        "fichier": fichier.name,
        "graine_du_tirage": d["graine"],
        "empreinte": d["empreinte"],
        "n_listes_retenues": len(retenues),
        "n_listes_ecartees": len(ecartees),
        "W_des_listes_ecartees": [x["W"] for x in ecartees],
        "W_min": float(w.min()), "W_max": float(w.max()),
        "k_min": int(k.min()), "k_max": int(k.max()),
        "delta_min": float(delta.min()), "delta_max": float(delta.max()),
        "delta_tous_positifs": bool((delta > 0).all()),
        "rho_partiel": rho,
        "rho_brut_tailles_confondues":
            float(stats.spearmanr(w, delta).statistic),
        "rho_taille_contre_delta": float(stats.spearmanr(k, delta).statistic),
        "p_permutation": p,
        "n_permutations": N_PERM,
        "graine_permutation": graine_perm,
    }


def verdict(bloc: dict) -> str:
    rho, p = bloc["rho_partiel"], bloc["p_permutation"]
    if rho >= RHO_ATTEINTE and p < P_ATTEINTE:
        return "atteinte"
    if rho < RHO_REJET or p >= P_REJET:
        return "rejetee"
    return "indeterminee"


def main() -> int:
    mesure = un_tirage(OUT / "calib_artefact04.json", 0)
    replication = un_tirage(OUT / "calib_artefact04_g1.json", 1)

    if mesure["empreinte"] == replication["empreinte"]:
        die("les deux tirages portent la meme empreinte : ce n'est pas une "
            "replication, c'est le meme calcul deux fois")

    sortie = {
        "seuils_de_l_amendement_1": {
            "atteinte": f"rho >= {RHO_ATTEINTE} et p < {P_ATTEINTE}",
            "rejetee": f"rho < {RHO_REJET} ou p >= {P_REJET}",
            "fixes_le": "2026-12-20, avant que ce calcul existe",
        },
        "definition": ("Spearman entre W et Delta par grappe anatomique, "
                       "residus apres regression sur log k, p par permutation"),
        "graine_0_mesure_non_un_verdict": {
            **mesure,
            "statut": "MESURE, pas verdict : la calibration a execute le test "
                      "de H1 avant que son seuil puisse etre fixe (amendement 1, "
                      "section A1.2). Aucun seuil ne lui est applique.",
        },
        "graine_1_replication": {
            **replication,
            "verdict": verdict(replication),
            "portee": "ne teste que la reproductibilite du tirage, pas "
                      "l'hypothese : le seuil a ete fixe en connaissant la "
                      "mesure de graine 0.",
        },
        "ecart_entre_les_deux_rho": abs(mesure["rho_partiel"]
                                        - replication["rho_partiel"]),
    }
    dest = OUT / "test_h1_04.json"
    dest.write_text(json.dumps(sortie, indent=2, ensure_ascii=False),
                    encoding="utf-8")

    for cle in ("graine_0_mesure_non_un_verdict", "graine_1_replication"):
        b = sortie[cle]
        print(f"{cle:<34} rho_partiel {b['rho_partiel']:+.4f}  "
              f"p {b['p_permutation']:.5f}  "
              f"brut {b['rho_brut_tailles_confondues']:+.3f}  "
              f"n={b['n_listes_retenues']} ecartees={b['n_listes_ecartees']}")
    print(f"\nverdict de la replication (graine 1) : "
          f"{sortie['graine_1_replication']['verdict'].upper()}")
    print(f"ecart entre les deux rho : {sortie['ecart_entre_les_deux_rho']:.4f}")
    print(f"Ecrit : {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
