"""Le W par grappe anatomique des listes de la calibration 04.

POURQUOI CE SCRIPT EXISTE. La section 7 du pre-enregistrement dit que toute
statistique agregee sur les 49 tissus doit etre accompagnee des deux niveaux --
par tissu et par grappe -- et que **le second est le chiffre a citer**. H2 et H3
s'y conforment. H1 non : `test_h1_04.py` correlait le W **par tissu** avec le
Delta **par grappe**, et son JSON annoncait pourtant « par grappe anatomique ».
Une relecture adverse l'a trouve ; verifie ensuite sur les fichiers (SenMayo vaut
0,2767 par tissu et 0,2838 par grappe).

Le W par grappe des listes deja calculees n'etait nulle part : la ligne
persistee par `calib_artefact04.py` retire `genes`, donc la composition des
listes n'est pas sur disque. Elle est en revanche **deterministe**, fixee par la
graine. Ce script regenere les listes des deux tirages, recalcule leur W aux
deux niveaux, et ne rescore rien -- aucun GPU, aucun nul, aucun age.

LA GARDE QUI REND CE TRAVAIL VERIFIABLE. Si la regeneration ne reproduit pas,
liste par liste et au dernier chiffre, le W par tissu deja commite, alors elle ne
porte pas sur les memes listes et tout ce qui en sortirait serait faux. Le script
echoue alors, au lieu de publier un W par grappe qui ne correspondrait a rien.

Usage : .venv/Scripts/python.exe -I scripts/w_par_grappe_calib04.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import _torch_first  # noqa: F401

import json

import numpy as np
import pandas as pd

from analyze_gtex import GTEX, OUT
from calib_artefact04 import charge_tissus, listes_a_calculer
from calib_structure04 import grappe, w_des_listes
from common import die

TIRAGES = {0: "calib_artefact04.json", 1: "calib_artefact04_g1.json"}
TOLERANCE = 1e-12          # egalite au dernier chiffre, pas « a peu pres »


def main() -> int:
    samples = pd.read_csv(GTEX / "samples.csv")
    slugs = sorted(samples["tissue_slug"].unique())
    noms = {s: samples[samples["tissue_slug"] == s]["tissue"].iloc[0] for s in slugs}
    if len(slugs) != 49:
        die(f"{len(slugs)} tissus au lieu de 49 : le perimetre a change")

    tissus = charge_tissus(samples, slugs)
    commun = sorted(set.intersection(*(set(t["pos"]) for t in tissus.values())))
    pos_commun = {g: i for i, g in enumerate(commun)}
    bins_mat = np.stack([
        np.array([tissus[s]["bins"][tissus[s]["pos"][g]] for g in commun])
        for s in slugs])
    grappes = np.array([grappe(noms[s]) for s in slugs])
    cles = sorted(set(grappes))
    print(f"\nunivers commun : {len(commun)} genes, {len(cles)} grappes")

    sortie = {
        "nature": "W aux deux niveaux d'agregation ; aucun score, aucun age, "
                  "aucun seuil. Les listes sont regenerees depuis la graine, "
                  "pas relues : leur composition n'est pas persistee.",
        "garde": "echoue si le W par tissu regenere ne reproduit pas celui des "
                 "fichiers commites, liste par liste",
        "tolerance_de_reproduction": TOLERANCE,
        "tirages": {},
    }

    for graine, fichier in TIRAGES.items():
        chemin = OUT / fichier
        if not chemin.exists():
            die(f"{fichier} absent : rien a confronter, et un controle qui ne "
                f"peut pas verifier echoue")
        deja = json.loads(chemin.read_text(encoding="utf-8"))
        par_id = {x["id"]: x for x in deja["listes"]}

        regenerees = listes_a_calculer(commun, bins_mat, slugs, pos_commun, graine)
        if len(regenerees) != len(par_id):
            die(f"graine {graine} : {len(regenerees)} listes regenerees contre "
                f"{len(par_id)} commitees")

        lignes, ecarts = [], []
        for d in regenerees:
            if d["id"] not in par_id:
                die(f"graine {graine} : la liste {d['id']} regeneree n'existe "
                    f"pas dans {fichier}")
            idx = np.array([pos_commun[g] for g in d["genes"]])
            w_t = np.array([w_des_listes(bins_mat[i], idx.reshape(1, -1))[0]
                            for i in range(len(slugs))])
            par_grappe = [float(np.median(w_t[grappes == c])) for c in cles]

            ecart = abs(float(np.median(w_t)) - par_id[d["id"]]["W"])
            ecarts.append(ecart)
            lignes.append({
                "id": d["id"], "k": d["k"],
                "W_median_par_tissu": float(np.median(w_t)),
                "W_median_par_grappe": float(np.median(par_grappe)),
                "W_commite": par_id[d["id"]]["W"],
                "ecart_a_la_valeur_commitee": ecart,
                "non_aveugle": bool(d.get("non_aveugle")),
            })

        pire = max(ecarts)
        if pire > TOLERANCE:
            coupable = lignes[int(np.argmax(ecarts))]
            die(f"graine {graine} : la regeneration ne reproduit PAS les listes "
                f"commitees (pire ecart {pire:.3e} sur {coupable['id']}, "
                f"regenere {coupable['W_median_par_tissu']:.12f} contre "
                f"{coupable['W_commite']:.12f}). Le W par grappe qui en "
                f"sortirait ne porterait pas sur les memes listes.")

        sortie["tirages"][str(graine)] = {
            "fichier_confronte": fichier,
            "empreinte_du_tirage": deja["empreinte"],
            "n_listes": len(lignes),
            "pire_ecart_de_reproduction": pire,
            "listes": lignes,
        }
        testees = [l for l in lignes if not l["non_aveugle"]]
        wt = np.array([l["W_median_par_tissu"] for l in testees])
        wg = np.array([l["W_median_par_grappe"] for l in testees])
        print(f"graine {graine} : {len(lignes)} listes reproduites "
              f"(pire ecart {pire:.1e})")
        print(f"   W par tissu  {wt.min():.4f} a {wt.max():.4f}")
        print(f"   W par grappe {wg.min():.4f} a {wg.max():.4f}  "
              f"ecart median {np.median(wg - wt):+.4f}")

    dest = OUT / "w_par_grappe_calib04.json"
    dest.write_text(json.dumps(sortie, indent=2, ensure_ascii=False),
                    encoding="utf-8")
    print(f"\nEcrit : {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
