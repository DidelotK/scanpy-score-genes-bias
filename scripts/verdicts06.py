"""Analyse 06, phase verdicts : applique les regles de QUESTION-06.md aux fichiers.

Separe de `sc06.py` pour une raison pratique : les phases de calcul tournent sur
le PC Linux et n'ont pas besoin de ce code, et le banc d'essai importe les
fonctions de verdict de `sc06.py` sans charger les resultats.

Aucun verdict partiel : chaque chargement echoue s'il manque une unite de
travail, comme l'exige la section 7 de QUESTION-05.md reprise ici.
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import numpy as np
from scipy import stats

import sc06 as S
from calib_structure04 import w_des_listes
from common import die


def _w_par_unite(noms, unites, genes) -> np.ndarray:
    """W de la liste dans chaque unite. Purement structurel."""
    return np.array([
        w_des_listes(unites[t]["bins"],
                     np.array([[unites[t]["pos"][g] for g in genes]]))[0]
        for t in noms])


def _charge(phase: str, retenus: list[dict]) -> list[dict]:
    n = S.N_DELTA if phase == "delta" else S.N_DESACCORDS
    attendus = [x["nom"] for x in retenus[:n]]
    manque = [x for x in attendus
              if not (S.CKPT / f"{phase}_{x}.json").exists()]
    if manque:
        die(f"{phase} : {len(manque)} jeux de genes manquants "
            f"({manque[:3]}...) ; aucun verdict partiel")
    return [S.lit(S.CKPT / f"{phase}_{x}.json") for x in attendus]


def _delta_bulk() -> dict[str, float]:
    """Delta par jeu de genes mesure sur GTEx par l'analyse 05, deja commite."""
    v = S.lit(S.GTEX_OUT / "verdicts05.json")
    return {x["nom"]: (x["delta"], x["W"], x["k"]) for x in v["K3"]["listes"]}


def phase_verdicts(noms, unites, retenus, ecartes) -> None:
    rng = np.random.default_rng(S.GRAINE + 1)
    struct = S.lit(S.OUT / "structure06.json")["unites"]
    sortie = {"nature": "analyse 06 ; regles de QUESTION-06.md",
              "n_unites": len(noms), "unites": noms,
              "n_jeux_retenus": len(retenus), "n_jeux_ecartes": len(ecartes),
              "jeux_ecartes": ecartes}

    # ------------------------------------------------------------------ S1
    ecarts, lignes_s1 = {}, {}
    for k in S.TAILLES_GRILLE:
        bulk = struct[noms[0]]["par_taille"][str(k)]["W_median_bulk_par_grappe"]
        d = np.array([struct[t]["par_taille"][str(k)]["W_median"] - bulk
                      for t in noms])
        tirs = np.median(d[rng.integers(0, len(d), (S.N_BOOT, len(d)))], axis=1)
        b, h = S.ic(tirs)
        ecarts[k] = (b, h)
        lignes_s1[str(k)] = {
            "W_median_bulk": bulk,
            "W_median_sc_median_des_unites": float(np.median(
                [struct[t]["par_taille"][str(k)]["W_median"] for t in noms])),
            "ecart_median": float(np.median(d)), "ic95": [b, h],
            "classes_occupees_mediane_sc": float(np.median(
                [struct[t]["par_taille"][str(k)]["classes_occupees_mediane"]
                 for t in noms]))}
    bas = np.array([ecarts[k][0] for k in S.TAILLES_GRILLE])
    haut = np.array([ecarts[k][1] for k in S.TAILLES_GRILLE])
    sortie["S1"] = {"par_taille": lignes_s1,
                    "verdict": str(S.verdict_s1(bas, haut))}

    # ------------------------------------------------------------------ S2
    bulk = _delta_bulk()
    d_sc = _charge("delta", retenus)
    gardes = [x for x in d_sc if not x["ecartee"]]
    absents = [x["nom"] for x in gardes if x["nom"] not in bulk]
    if absents:
        die(f"{len(absents)} jeux de genes sans Delta bulk dans verdicts05.json "
            f"({absents[:3]}...) : l'appariement de S2 serait incomplet")
    paires = np.array([[x["delta_median"], bulk[x["nom"]][0]] for x in gardes])
    diff = paires[:, 0] - paires[:, 1]
    tirs = np.median(diff[rng.integers(0, len(diff), (S.N_BOOT, len(diff)))], axis=1)
    b, h = S.ic(tirs)
    sortie["S2"] = {
        "n_paires": len(diff), "n_ecartes_faute_de_nul_apparie":
            len(d_sc) - len(gardes),
        "delta_median_sc": float(np.median(paires[:, 0])),
        "delta_median_bulk": float(np.median(paires[:, 1])),
        "difference_mediane": float(np.median(diff)), "ic95": [b, h],
        "rapport_median": float(np.median(paires[:, 0] / paires[:, 1])),
        "n_sc_superieur": int((diff > 0).sum()),
        "verdict": str(S.verdict_s2(b, h))}

    # ------------------------------------------------------------------ S3
    des = _charge("desaccords", retenus)
    A, B = "A_scanpy_bin", "B_pr4373_gene"
    lignes = []
    for x in des:
        p = {(w, n): np.array([l[f"{w}__p_{n}"] for l in x["par_unite"]])
             for w in (A, B) for n in ("apparie", "uniforme")}
        dA, dB = ((p[w, "apparie"] < .05) != (p[w, "uniforme"] < .05)
                  for w in (A, B))
        eA, eB = (np.abs(p[w, "apparie"] - p[w, "uniforme"]) for w in (A, B))
        lignes.append({
            "nom": x["nom"], "collection": x["collection"], "k": x["k"],
            "n_unites": len(dA), "D_A": int(dA.sum()), "D_B": int(dB.sum()),
            "D_A_marginales": int((dA & (eA < S.MARGE_P)).sum()),
            "D_B_marginales": int((dB & (eB < S.MARGE_P)).sum())})
    M = np.array([[l["D_A"], l["D_B"], l["D_B_marginales"]] for l in lignes],
                 dtype=float)
    tirs = M[rng.integers(0, len(M), (S.N_BOOT, len(M)))].sum(1)
    if (tirs[:, 0] == 0).any():
        die("un reechantillon sans D_A : le rapport de S3 serait indefini")
    b, h = S.ic(tirs[:, 1] / tirs[:, 0])
    tot = M.sum(0)
    bulk_k4 = S.lit(S.GTEX_OUT / "verdicts05.json")["K4"]
    sortie["S3"] = {
        "n_jeux": len(M), "D_A_total": int(tot[0]), "D_B_total": int(tot[1]),
        "n_comparaisons": int(sum(l["n_unites"] for l in lignes)),
        "rapport": float(tot[1] / tot[0]), "ic95": [b, h],
        "bulk_analyse_05": {"D_A_total": bulk_k4["D_A_total"],
                            "D_B_total": bulk_k4["D_B_total"],
                            "n_comparaisons": bulk_k4["n_comparaisons"],
                            "rapport": bulk_k4["rapport"],
                            "ic95": bulk_k4["ic95"]},
        "D_B_marginales": int(tot[2]),
        "verdict": str(S.verdict_s3(b, h)), "jeux": lignes}

    # Bras secondaire par donneur, sans verdict : le nul uniforme par donneur
    # n'est pas calcule, donc on rapporte l'accord des p appariees entre les deux
    # niveaux d'agregation, pas un D.
    agr = []
    for x in des:
        for w in (A, B):
            pc = np.array([l[f"{w}__p_apparie"] for l in x["par_unite"]])
            pd_ = np.array([l[f"{w}__p_apparie_donneur"] for l in x["par_unite"]])
            agr.append({"nom": x["nom"], "ponderation": w,
                        "n_unites": len(pc),
                        "n_conclusions_differentes": int(
                            ((pc < .05) != (pd_ < .05)).sum())})
    sortie["bras_par_donneur_sans_verdict"] = {
        "lecture": "nombre d'unites ou la conclusion a 0,05 differe entre "
                   "l'agregation par cellule et par donneur, nul apparie",
        "total_par_ponderation": {
            w: int(sum(a["n_conclusions_differentes"]
                       for a in agr if a["ponderation"] == w))
            for w in (A, B)},
        "n_comparaisons": int(sum(a["n_unites"] for a in agr) // 2),
        "detail": agr}

    # ------------------------------------------------------------------ S4
    occ, delt, zero = [], [], []
    for i, t in enumerate(noms):
        v = [x["par_unite"][t] for x in gardes if t in x["par_unite"]]
        if not v:
            continue
        occ.append(float(np.median([a["classes_occupees"] for a in v])))
        delt.append(float(np.median([a["ecart_abs"] for a in v])))
        zero.append(struct[t]["taux_de_zeros"])
    occ, delt, zero = (np.array(a) for a in (occ, delt, zero))
    rho = float(stats.spearmanr(occ, delt).statistic)
    perm = np.array([stats.spearmanr(occ, rng.permutation(delt)).statistic
                     for _ in range(S.N_PERM)])
    p = float((np.sum(np.abs(perm) >= abs(rho)) + 1) / (S.N_PERM + 1))
    bt = []
    for _ in range(S.N_BOOT):
        i = rng.integers(0, len(occ), len(occ))
        if len(np.unique(occ[i])) < 3:
            continue
        bt.append(stats.spearmanr(occ[i], delt[i]).statistic)
    b, h = S.ic(np.array(bt))
    sortie["S4"] = {
        "n_unites": len(occ), "rho_classes_occupees_delta": rho,
        "p_permutation": p, "ic95": [b, h],
        "rho_taux_de_zeros_delta_sans_verdict":
            float(stats.spearmanr(zero, delt).statistic),
        "classes_occupees_min_max": [float(occ.min()), float(occ.max())],
        "taux_de_zeros_min_max": [float(zero.min()), float(zero.max())],
        "verdict": str(S.verdict_s4(np.array(rho), np.array(p),
                                    np.array(b), np.array(h)))}

    # ------------------------------------------------------------------ S5
    tous = _delta_bulk()
    wb = np.array([v[1] for v in tous.values()])
    db = np.array([v[0] for v in tous.values()])
    kb = np.array([v[2] for v in tous.values()], dtype=float)
    X = np.column_stack([np.ones(len(wb)), wb, np.log(kb)])
    coef, *_ = np.linalg.lstsq(X, np.log(db), rcond=None)
    pred_bulk = X @ coef
    r2 = float(1 - np.var(np.log(db) - pred_bulk) / np.var(np.log(db)))

    w_lo, w_hi = float(wb.min()), float(wb.max())
    # Les points de reprise ne stockent pas la composition des listes, seulement
    # son empreinte : les genes se relisent dans `retenus`, d'ou ils viennent.
    genes_par_nom = {x["nom"]: x["genes"] for x in retenus}
    rapports, hors, detail = [], [], []
    for x in gardes:
        if x["nom"] not in genes_par_nom:
            die(f"{x['nom']} : point de reprise sans liste correspondante dans "
                f"les jeux retenus ; W ne peut pas etre recalcule")
        w_sc = float(np.median(_w_par_unite(noms, unites,
                                            genes_par_nom[x["nom"]])))
        if not (w_lo <= w_sc <= w_hi):
            # On publie aussi k et Delta des jeux hors plage : la regle ne les
            # juge pas, mais `controle_s5_06.py` en a besoin et les taire
            # obligerait a recharger les matrices pour les retrouver.
            hors.append({"nom": x["nom"], "W_sc": w_sc, "k": x["k"],
                         "delta_sc": x["delta_median"]})
            continue
        pred = float(np.exp(coef @ [1.0, w_sc, np.log(x["k"])]))
        rapports.append(x["delta_median"] / pred)
        detail.append({"nom": x["nom"], "k": x["k"], "W_sc": w_sc,
                       "delta_sc": x["delta_median"], "delta_predit": pred,
                       "rapport": x["delta_median"] / pred})
    r = np.array(rapports)
    if len(r) >= 2:
        tirs = np.median(r[rng.integers(0, len(r), (S.N_BOOT, len(r)))], axis=1)
        b, h = S.ic(tirs)
    else:
        b, h = float("nan"), float("nan")
    sortie["S5"] = {
        "ajustement_bulk": {
            "source": "les 397 listes publiees de l'analyse 05, deja commitees",
            "modele": "log(Delta) ~ 1 + W + log(k), moindres carres",
            "coefficients": {"constante": float(coef[0]), "W": float(coef[1]),
                             "log_k": float(coef[2])},
            "r2": r2, "W_min_max": [w_lo, w_hi]},
        "n_jugeables": len(r), "n_hors_plage_de_W": len(hors),
        "jeux_hors_plage": hors,
        "rapport_median": float(np.median(r)) if len(r) else float("nan"),
        "ic95": [b, h], "bande": [S.S5_BAS, S.S5_HAUT],
        "verdict": str(S.verdict_s5(np.array(b), np.array(h),
                                    np.array(len(r)))),
        "jeux": detail}

    S.ecrit(S.OUT / "verdicts06.json", sortie)
    for q in ("S1", "S2", "S3", "S4", "S5"):
        print(q, {a: v for a, v in sortie[q].items()
                  if a not in ("jeux", "par_taille", "jeux_hors_plage",
                               "ajustement_bulk")})
