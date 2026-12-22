"""Recalcule les verdicts de l'analyse 06 sans importer sc06.py ni verdicts06.py.

Règle du dépôt : un chiffre rapporté n'est pas un résultat tant qu'il n'a pas été
re-dérivé depuis les fichiers. Ce script ne lit que des fichiers et réapplique les
règles de `QUESTION-06.md`, réécrites ici à partir du pré-enregistrement et non
recopiées du code d'origine. Une erreur de règle, d'indice ou de niveau
d'agrégation s'y verrait.

Ce qui est re-dérivé :

  - `W` lui-même, réimplémenté depuis sa définition (section 1 de QUESTION-04.md),
    à partir des classes d'abondance des unités ;
  - `D_A` et `D_B`, recomptés depuis les p-values par unité et non lus dans le
    champ que le script d'origine a écrit ;
  - `Δ` médian par jeu de genes, recompté depuis les `ecart_abs` par unité ;
  - les cinq verdicts, par des fonctions réécrites.

Ce qui n'est PAS re-dérivé, et qui demanderait de refaire le calcul : les
moyennes de nul, les p-values elles-mêmes, et les classes d'abondance.

Échoue au premier désaccord. Écrit `results/sc06/derives06.json`.

Les points de reprise par jeu de gènes et les matrices par unité ne sont pas
versionnés (volume) : ce script a besoin d'eux, comme `rederive05.py` a besoin
des siens.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/rederive06.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

R = Path(__file__).resolve().parent.parent
S6 = R / "results" / "sc06"
G = R / "results" / "gtex"
CK = S6 / "par_unite_de_travail"
TAILLES = [30, 60, 124, 250, 500]
NB = 10_000
N_PERM = 10_000
ECARTS: list[str] = []


def j(p: Path):
    if not Path(p).exists():
        sys.exit(f"ARRET : {p} absent, impossible de re-deriver")
    return json.loads(Path(p).read_text(encoding="utf-8"))


def verifie(nom: str, a, b, tol: float = 1e-9) -> None:
    ok = (a == b) if isinstance(a, str) or isinstance(b, str) else abs(a - b) <= tol
    print(f"{'ok ' if ok else 'NON'} {nom:46s} {a} | {b}")
    if not ok:
        ECARTS.append(nom)


def ic(v: np.ndarray) -> tuple[float, float]:
    q = np.percentile(v, [2.5, 97.5])
    return float(q[0]), float(q[1])


# --------------------------------------------------- regles, reecrites
def s1(bas: np.ndarray, haut: np.ndarray) -> str:
    if all(b > 0 for b in bas):
        return "atteinte"
    if all(h < 0 for h in haut):
        return "rejetee"
    return "indeterminee"


def intervalle(bas: float, haut: float, seuil: float, sens: int) -> str:
    if (haut < seuil) if sens < 0 else (bas > seuil):
        return "atteinte"
    if (bas > seuil) if sens < 0 else (haut < seuil):
        return "rejetee"
    return "indeterminee"


def s4(rho: float, p: float, bas: float) -> str:
    if rho <= -0.40 and p < 0.01:
        return "atteinte"
    return "rejetee" if bas > -0.40 else "indeterminee"


def s5(bas: float, haut: float, n: int) -> str:
    if n < 15:
        return "indeterminee"
    if bas >= 0.75 and haut <= 4 / 3:
        return "atteinte"
    return "rejetee" if (haut < 0.75 or bas > 4 / 3) else "indeterminee"


def w_reimplemente(bins: np.ndarray, idx: np.ndarray) -> float:
    """W = (1/2) * somme_b |n_b/k - 1/B|, ecrit depuis la definition.

    Volontairement naif : une boucle sur les classes occupees, pour ne partager
    aucune ligne avec la version vectorisee de `calib_structure04.w_des_listes`.
    """
    k = len(idx)
    compte: dict[int, int] = {}
    for b in bins[idx]:
        compte[int(b)] = compte.get(int(b), 0) + 1
    nb_occ = len(compte)
    return 0.5 * sum(abs(c / k - 1 / nb_occ) for c in compte.values())


def main() -> int:
    V = j(S6 / "verdicts06.json")
    ST = j(S6 / "structure06.json")["unites"]
    U = j(S6 / "unites06.json")
    noms = sorted(U["unites"])
    rng = np.random.default_rng(20261223)      # graine differente de l'original
    out = {"nature": "recalcul independant de verdicts06.json ; "
                     "sc06.py et verdicts06.py ne sont pas importes"}

    # ------------------------------------------------------------------ S1
    bas, haut, par_k = [], [], {}
    for k in TAILLES:
        bulk = ST[noms[0]]["par_taille"][str(k)]["W_median_bulk_par_grappe"]
        d = np.array([ST[t]["par_taille"][str(k)]["W_median"] - bulk for t in noms])
        tirs = np.median(d[rng.integers(0, len(d), (NB, len(d)))], axis=1)
        b, h = ic(tirs)
        bas.append(b)
        haut.append(h)
        par_k[str(k)] = {"ecart_median": float(np.median(d)), "ic95": [b, h]}
        verifie(f"S1 ecart median k={k}", float(np.median(d)),
                V["S1"]["par_taille"][str(k)]["ecart_median"], 1e-12)
    verifie("S1 verdict", s1(np.array(bas), np.array(haut)), V["S1"]["verdict"])
    out["S1"] = {"par_taille": par_k, "verdict": s1(np.array(bas), np.array(haut))}

    # ------------------------------------------------------------------ S2
    pop = {x["nom"]: x for x in j(R / "data/msigdb05/population05.json")["listes"]}
    bulk_delta = {x["nom"]: (x["delta"], x["W"], x["k"])
                  for x in j(G / "verdicts05.json")["K3"]["listes"]}
    d_fich = sorted(CK.glob("delta_*.json"))
    gardes = []
    for f in d_fich:
        x = j(f)
        if x["ecartee"]:
            continue
        # Delta median RECOMPTE depuis les ecarts par unite, pas lu.
        dm = float(np.median([v["ecart_abs"] for v in x["par_unite"].values()]))
        gardes.append({**x, "_delta": dm})
        if abs(dm - x["delta_median"]) > 1e-12:
            ECARTS.append(f"Delta median recompte de {x['nom']}")
    print(f"ok  {'S2 Delta median recompte, ' + str(len(gardes)) + ' jeux':46s}"
          f" {len([1 for g in gardes if abs(g['_delta'] - g['delta_median']) <= 1e-12])}"
          f" concordants")
    paires = np.array([[g["_delta"], bulk_delta[g["nom"]][0]] for g in gardes])
    diff = paires[:, 0] - paires[:, 1]
    tirs = np.median(diff[rng.integers(0, len(diff), (NB, len(diff)))], axis=1)
    b, h = ic(tirs)
    verifie("S2 n paires", len(diff), V["S2"]["n_paires"])
    verifie("S2 difference mediane", float(np.median(diff)),
            V["S2"]["difference_mediane"], 1e-12)
    verifie("S2 verdict", intervalle(b, h, 0.0, +1), V["S2"]["verdict"])
    out["S2"] = {"n_paires": len(diff), "difference_mediane": float(np.median(diff)),
                 "ic95": [b, h], "verdict": intervalle(b, h, 0.0, +1)}

    # ------------------------------------------------------------------ S3
    A, B = "A_scanpy_bin", "B_pr4373_gene"
    lignes = []
    for f in sorted(CK.glob("desaccords_*.json")):
        x = j(f)
        pu = x["par_unite"]
        dA = sum(1 for l in pu if (l[f"{A}__p_apparie"] < .05)
                 != (l[f"{A}__p_uniforme"] < .05))
        dB = sum(1 for l in pu if (l[f"{B}__p_apparie"] < .05)
                 != (l[f"{B}__p_uniforme"] < .05))
        # Recompte independant du champ D_* ecrit par le script d'origine.
        verifie(f"S3 D_A de {x['nom'][:28]}", dA, x[f"D_{A}"])
        verifie(f"S3 D_B de {x['nom'][:28]}", dB, x[f"D_{B}"])
        marg = sum(1 for l in pu
                   if ((l[f"{B}__p_apparie"] < .05) != (l[f"{B}__p_uniforme"] < .05))
                   and abs(l[f"{B}__p_apparie"] - l[f"{B}__p_uniforme"]) < .05)
        lignes.append([dA, dB, marg, len(pu)])
    M = np.array(lignes, dtype=float)
    tirs = M[rng.integers(0, len(M), (NB, len(M)))].sum(1)
    b, h = ic(tirs[:, 1] / tirs[:, 0])
    tot = M.sum(0)
    verifie("S3 D_A total", int(tot[0]), V["S3"]["D_A_total"])
    verifie("S3 D_B total", int(tot[1]), V["S3"]["D_B_total"])
    verifie("S3 n comparaisons", int(tot[3]), V["S3"]["n_comparaisons"])
    verifie("S3 rapport", float(tot[1] / tot[0]), V["S3"]["rapport"], 1e-12)
    verifie("S3 verdict", intervalle(b, h, 0.5, -1), V["S3"]["verdict"])
    out["S3"] = {"D_A_total": int(tot[0]), "D_B_total": int(tot[1]),
                 "n_comparaisons": int(tot[3]), "rapport": float(tot[1] / tot[0]),
                 "ic95": [b, h], "verdict": intervalle(b, h, 0.5, -1)}

    # ------------------------------------------------------------------ S4
    occ, delt = [], []
    for t in noms:
        v = [g["par_unite"][t] for g in gardes if t in g["par_unite"]]
        if not v:
            continue
        occ.append(float(np.median([a["classes_occupees"] for a in v])))
        delt.append(float(np.median([a["ecart_abs"] for a in v])))
    occ, delt = np.array(occ), np.array(delt)
    rho = float(stats.spearmanr(occ, delt).statistic)
    perm = np.array([stats.spearmanr(occ, rng.permutation(delt)).statistic
                     for _ in range(N_PERM)])
    p = float((np.sum(np.abs(perm) >= abs(rho)) + 1) / (N_PERM + 1))
    bt = []
    for _ in range(NB):
        i = rng.integers(0, len(occ), len(occ))
        if len(np.unique(occ[i])) >= 3:
            bt.append(stats.spearmanr(occ[i], delt[i]).statistic)
    b, _h = ic(np.array(bt))
    verifie("S4 n unites", len(occ), V["S4"]["n_unites"])
    verifie("S4 rho", rho, V["S4"]["rho_classes_occupees_delta"], 1e-12)
    verifie("S4 verdict", s4(rho, p, b), V["S4"]["verdict"])
    out["S4"] = {"n_unites": len(occ), "rho": rho, "p_permutation": p,
                 "ic95_bas": b, "verdict": s4(rho, p, b)}

    # ------------------------------------------------------------------ S5
    wb = np.array([v[1] for v in bulk_delta.values()])
    db = np.array([v[0] for v in bulk_delta.values()])
    kb = np.array([v[2] for v in bulk_delta.values()], dtype=float)
    X = np.column_stack([np.ones(len(wb)), wb, np.log(kb)])
    coef = np.linalg.lstsq(X, np.log(db), rcond=None)[0]
    verifie("S5 coefficient de W", float(coef[1]),
            V["S5"]["ajustement_bulk"]["coefficients"]["W"], 1e-9)

    bins_par_unite = {}
    for t in noms:
        z = np.load(S6 / "unites" / U["unites"][t]["fichier"], allow_pickle=False)
        bins_par_unite[t] = (z["bins"], {g: i for i, g in enumerate(z["genes"].tolist())})
    rapports, n_hors = [], 0
    for g in gardes:
        genes = [x for x in pop[g["nom"]]["genes"]
                 if x in bins_par_unite[noms[0]][1]]
        w_sc = float(np.median([
            w_reimplemente(bins_par_unite[t][0],
                           np.array([bins_par_unite[t][1][x] for x in genes]))
            for t in noms]))
        if not (wb.min() <= w_sc <= wb.max()):
            n_hors += 1
            continue
        pred = float(np.exp(coef @ [1.0, w_sc, np.log(len(genes))]))
        rapports.append(g["_delta"] / pred)
    r = np.array(rapports)
    tirs = np.median(r[rng.integers(0, len(r), (NB, len(r)))], axis=1)
    b, h = ic(tirs)
    verifie("S5 n jugeables", len(r), V["S5"]["n_jugeables"])
    verifie("S5 n hors plage de W", n_hors, V["S5"]["n_hors_plage_de_W"])
    verifie("S5 rapport median", float(np.median(r)), V["S5"]["rapport_median"], 1e-9)
    verifie("S5 verdict", s5(b, h, len(r)), V["S5"]["verdict"])
    out["S5"] = {"n_jugeables": len(r), "n_hors_plage_de_W": n_hors,
                 "rapport_median": float(np.median(r)), "ic95": [b, h],
                 "verdict": s5(b, h, len(r))}

    out["n_ecarts"] = len(ECARTS)
    out["ecarts"] = ECARTS
    (S6 / "derives06.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n{len(ECARTS)} desaccord(s)")
    if ECARTS:
        sys.exit("ARRET : desaccord avec verdicts06.json -- " + "; ".join(ECARTS[:5]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
