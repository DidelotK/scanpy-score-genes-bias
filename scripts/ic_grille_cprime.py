"""Intervalles de confiance sur M et R, et sur l'ecart entre C et C'.

POURQUOI, ET CE QUE CE SCRIPT N'EST PAS. La grille d'equivalence du rapport 03
(M < 0,005 et R dans [0,95 ; 1,05] ; non-equivalence si M >= 0,020 ou R hors
[0,90 ; 1,10]) est appliquee a des estimations PONCTUELLES : M et R sont des
medianes sur 49 tissus comparees a des seuils fixes, sans intervalle. Un test
d'equivalence en bonne et due forme compare une BORNE d'intervalle a la marge.
Le rapport justifiait l'absence d'intervalle par un plancher de bruit de
Monte-Carlo (0,00086), qui est l'incertitude de la moyenne d'UN nul sur UN
tissu : ce n'est pas l'incertitude d'une mediane sur 49 tissus.

Ce script ne refait donc pas le test pre-enregistre et ne change aucun verdict :
la grille a ete fixee d'avance sur des points, elle reste jugee sur des points.
Il mesure ce qui n'avait pas ete mesure, pour qu'on sache si l'« indetermine »
publie est un constat ou un defaut de precision non declare. C'est un calcul
POST HOC, et il est declare comme tel dans le rapport.

TROIS QUANTITES, toutes par reechantillonnage des tissus (10 000 tirages,
graine 0) :
  - M et R de C' contre B, et de C contre B ;
  - la difference des M entre C et C', appariee tissu par tissu — c'est la
    comparaison sur laquelle le rapport concluait « une partie de l'ecart de
    Seurat tient a ses autres reglages », sans intervalle, alors qu'il
    s'interdisait de conclure sur un ecart plus grand deux paragraphes plus
    haut.

LIMITE QUI NE PEUT PAS ETRE LEVEE ICI. Les 49 tissus ne sont pas independants :
ils partagent les 948 memes sujets, et 13 sont des regions cerebrales. Un
reechantillonnage des tissus les traite comme echangeables, ce qui sous-estime
l'incertitude. Le second bloc regroupe donc les regions cerebrales, les sites
de peau et les arteres en grappes uniques, et retire ainsi la part la plus
visible de la dependance — pas toute.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/ic_grille_cprime.py
"""
import json
from pathlib import Path

import numpy as np

RACINE = Path(__file__).resolve().parent.parent
GTEX = RACINE / "results" / "gtex"
N_BOOT, GRAINE = 10_000, 0

VAR = json.loads((GTEX / "resultats_variantes.json").read_text(encoding="utf-8"))
CP = json.loads((GTEX / "resultats_cprime.json").read_text(encoding="utf-8"))
GRILLE = CP["grille"]
ref = {r["slug"]: r for r in VAR["tissues"]}


def grappe(nom: str) -> str:
    """Regroupe ce qui partage une anatomie, donc les sujets ET le profil."""
    for prefixe in ("Brain", "Skin", "Artery", "Esophagus", "Colon",
                    "Heart", "Cervix", "Adipose"):
        if nom.startswith(prefixe):
            return prefixe
    return nom


def paires(lignes, champ):
    """(ecart de moyenne de nul, rapport de largeur) contre B, par tissu."""
    d, r, noms = [], [], []
    for x in lignes:
        b = ref[x["slug"]]
        d.append(x[f"{champ}__null_matched_mean"] - b["B_pr4373_gene__null_matched_mean"])
        r.append(x[f"{champ}__null_matched_sd"] / b["B_pr4373_gene__null_matched_sd"])
        noms.append(x["tissue"])
    return np.array(d), np.array(r), noms


def ic(valeurs):
    return [float(np.quantile(valeurs, 0.025)), float(np.quantile(valeurs, 0.975))]


def tire(n, groupes, rng):
    """Un tirage : par tissu si groupes est None, sinon par grappe."""
    if groupes is None:
        return rng.integers(0, n, n)
    cles = sorted(set(groupes))
    pris = rng.integers(0, len(cles), len(cles))
    idx = []
    for i in pris:
        idx.extend(np.flatnonzero(np.array(groupes) == cles[i]))
    return np.array(idx, dtype=int)


dC, rC, noms = paires([t for t in VAR["tissues"]], "C_seurat")
dP, rP, nomsP = paires(CP["tissues"], "Cp_dedup_seule")
assert noms == nomsP, "les deux jeux ne couvrent pas les memes tissus dans le meme ordre"
groupes = [grappe(x) for x in noms]

sortie = {
    "n_bootstrap": N_BOOT, "graine": GRAINE, "n_tissus": len(noms),
    "n_grappes_anatomiques": len(set(groupes)),
    "grille": GRILLE,
    "nature": "calcul POST HOC, non pre-enregistre : il ne rejuge aucune hypothese",
    "blocs": {},
}

for libelle, groupage in (("par_tissu", None), ("par_grappe_anatomique", groupes)):
    rng = np.random.default_rng(GRAINE)
    bM_C, bR_C, bM_P, bR_P, bDiff = [], [], [], [], []
    for _ in range(N_BOOT):
        i = tire(len(noms), groupage, rng)
        bM_C.append(np.median(np.abs(dC[i])))
        bR_C.append(np.median(rC[i]))
        bM_P.append(np.median(np.abs(dP[i])))
        bR_P.append(np.median(rP[i]))
        bDiff.append(np.median(np.abs(dC[i])) - np.median(np.abs(dP[i])))
    bloc = {
        "C_seurat": {"M": float(np.median(np.abs(dC))), "M_ic95": ic(bM_C),
                     "R": float(np.median(rC)), "R_ic95": ic(bR_C)},
        "Cp_dedup_seule": {"M": float(np.median(np.abs(dP))), "M_ic95": ic(bM_P),
                           "R": float(np.median(rP)), "R_ic95": ic(bR_P)},
        "difference_M_C_moins_Cp": {
            "difference": float(np.median(np.abs(dC)) - np.median(np.abs(dP))),
            "ic95": ic(bDiff),
            "ic_contient_zero": bool(np.quantile(bDiff, 0.025) <= 0 <= np.quantile(bDiff, 0.975)),
        },
    }
    # Ce que l'intervalle dit de la grille, sans la rejuger : l'« indetermine »
    # est-il tranche par la precision, ou l'intervalle enjambe-t-il les seuils ?
    for cle in ("C_seurat", "Cp_dedup_seule"):
        b = bloc[cle]
        b["M_ic_sous_la_borne_d_equivalence"] = bool(b["M_ic95"][1] < GRILLE["M_equivalence"])
        b["M_ic_au_dessus_de_la_borne_de_non_equivalence"] = bool(
            b["M_ic95"][0] >= GRILLE["M_non_equivalence"])
        # Cas informatif que la grille ponctuelle ne sait pas exprimer : l'IC est
        # entierement AU-DESSUS de la borne d'equivalence et entierement SOUS celle
        # de non-equivalence. L'equivalence est alors exclue par les donnees, sans
        # que la non-equivalence soit atteinte.
        b["M_ic_exclut_l_equivalence"] = bool(b["M_ic95"][0] > GRILLE["M_equivalence"])
        b["R_ic_dans_la_bande_d_equivalence"] = bool(
            GRILLE["R_equivalence"][0] <= b["R_ic95"][0]
            and b["R_ic95"][1] <= GRILLE["R_equivalence"][1])
        b["M_ic_enjambe_un_seuil"] = not (b["M_ic_sous_la_borne_d_equivalence"]
                                          or b["M_ic_au_dessus_de_la_borne_de_non_equivalence"])
    sortie["blocs"][libelle] = bloc

    print(f"\n--- {libelle} ({len(set(groupage)) if groupage else len(noms)} unites)")
    for cle in ("C_seurat", "Cp_dedup_seule"):
        b = bloc[cle]
        print(f"  {cle:<16} M {b['M']:.4f} IC [{b['M_ic95'][0]:.4f} ; {b['M_ic95'][1]:.4f}]"
              f"   R {b['R']:.4f} IC [{b['R_ic95'][0]:.4f} ; {b['R_ic95'][1]:.4f}]"
              f"   {'enjambe un seuil' if b['M_ic_enjambe_un_seuil'] else 'tranche'}")
    d = bloc["difference_M_C_moins_Cp"]
    print(f"  M(C) - M(C') = {d['difference']:+.4f} IC [{d['ic95'][0]:+.4f} ; "
          f"{d['ic95'][1]:+.4f}] -> "
          f"{'NON etablie' if d['ic_contient_zero'] else 'etablie'}")

(GTEX / "ic_grille_cprime.json").write_text(
    json.dumps(sortie, indent=2, ensure_ascii=False), encoding="utf-8")
print(f"\nEcrit : {GTEX / 'ic_grille_cprime.json'}")
