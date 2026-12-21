"""Analyse 05 : le defaut de score_genes sur un tirage au sort de listes publiees.

Regles et seuils : QUESTION-05.md, commite seul avant tout calcul de ce script.

  --phase population   telecharge les collections, applique les exclusions, tire l'echantillon
  --phase structure    W de TOUTE la population (recensement, processeur seul)
  --phase delta        Delta des listes de l'echantillon      [--part i/n]
  --phase desaccords   D_A et D_B du sous-echantillon         [--part i/n]
  --phase verdicts     applique les regles aux fichiers

Les calculs unitaires sont ceux de l'analyse 04, importes et non recopies.
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import argparse
import json
import re
import time

import numpy as np
from scipy import stats

import score_signatures04 as S4
from calib_artefact04 import decalages_d_une_liste
from calib_structure04 import w_des_listes
from common import DATA, die, download, sha256
from test_h1_04 import partielle

VERSION = "2026.2.Hs"
BASE = f"https://data.broadinstitute.org/gsea-msigdb/msigdb/release/{VERSION}/"
COLLECTIONS = {"CGP": "c2.cgp", "REACTOME": "c2.cp.reactome",
               "WIKIPATHWAYS": "c2.cp.wikipathways", "GOBP": "c5.go.bp"}
EXCLUS = re.compile(r"SENESC|AGING|AGEING|_AGED|SASP|SEN_MAYO|TELOMER|LONGEVITY|PROGERI")
K_MIN_W, K_MIN, K_MAX = 20, 30, 500
GRAINE = 5
N_DELTA, N_DESACCORDS = 100, 40       # listes par collection ; le second est inclus dans le premier
N_NUL = 5_000                          # listes par nul pour les p empiriques
N_BOOT = 10_000
MARGE_P = 0.05

OUT = S4.OUT
CKPT = OUT / "msigdb05_par_liste"
POP, STRUCT = DATA / "msigdb05" / "population05.json", OUT / "structure05.json"


def ecrit(f, o):
    f.write_text(json.dumps(o, indent=2, ensure_ascii=False), encoding="utf-8")


def lit(f):
    if not f.exists():
        die(f"{f.name} absent : une phase precedente n'a pas tourne")
    return json.loads(f.read_text(encoding="utf-8"))


def phase_population(pos):
    (DATA / "msigdb05").mkdir(parents=True, exist_ok=True)
    connues = {s["nom"] for s in S4.signatures_retenues(pos)[0]}
    listes, sommes, comptes = [], {}, {}
    for col, code in COLLECTIONS.items():
        nom = f"{code}.v{VERSION}.symbols.gmt"
        f = download(BASE + nom, DATA / "msigdb05" / nom)
        sommes[nom] = sha256(f)
        c = {"lues": 0, "exclues_par_nom": 0, "hors_taille": 0, "gardees": 0}
        for ligne in f.read_text(encoding="utf-8").splitlines():
            nom_l, _, *genes = ligne.split("\t")
            c["lues"] += 1
            if EXCLUS.search(nom_l) or nom_l in connues:
                c["exclues_par_nom"] += 1
                continue
            g = sorted({x for x in genes if x in pos})
            if not K_MIN_W <= len(g) <= K_MAX:
                c["hors_taille"] += 1
                continue
            c["gardees"] += 1
            listes.append({"nom": nom_l, "collection": col, "k": len(g), "genes": g})
        comptes[col] = c
    rng = np.random.default_rng(GRAINE)
    ech = {}
    for col in COLLECTIONS:
        eligibles = sorted(x["nom"] for x in listes
                           if x["collection"] == col and x["k"] >= K_MIN)
        ech[col] = [eligibles[i] for i in
                    rng.permutation(len(eligibles))[:N_DELTA]]
    ecrit(POP, {"version": VERSION, "sha256": sommes, "comptes": comptes,
                "echantillon": ech, "listes": listes})
    ecrit(OUT / "echantillon05.json",
          {"version_msigdb": VERSION, "graine": GRAINE, "sha256": sommes,
           "comptes": comptes, "echantillon": ech,
           "regle_desaccords": f"les {N_DESACCORDS} premieres de chaque collection"})
    print(json.dumps(comptes, indent=1))


def phase_structure(pos, bins_mat, grappes):
    pop = lit(POP)["listes"]
    par_k = {}
    for x in pop:
        par_k.setdefault(x["k"], []).append(x)
    lignes = []
    for k, xs in sorted(par_k.items()):
        w = S4.w_par_grappe_lot(bins_mat, grappes,
                                np.array([[pos[g] for g in x["genes"]] for x in xs]))
        lignes += [{"nom": x["nom"], "collection": x["collection"], "k": k,
                    "W": float(v)} for x, v in zip(xs, w)]
    ecrit(STRUCT, {"nature": "W par grappe de toute la population ; ni age ni score",
                   "listes": lignes})
    print(len(lignes), "listes")


def travaux(phase, part):
    pop = lit(POP)
    genes = {x["nom"]: x for x in pop["listes"]}
    n = N_DELTA if phase == "delta" else N_DESACCORDS
    # Alterne les collections : un arret laisse un sous-ensemble equilibre.
    noms = [pop["echantillon"][c][i] for i in range(n) for c in COLLECTIONS]
    i, m = (int(v) for v in part.split("/"))
    return [genes[x] for x in noms[i::m]]


def phase_calcul(phase, part, tissus, slugs, commun, grappes, device):
    CKPT.mkdir(parents=True, exist_ok=True)
    su = S4.signature_de_l_univers(commun)
    for x in travaux(phase, part):
        f = CKPT / f"{phase}_{x['nom']}.json"
        emp = S4.empreinte(phase, x["nom"], x["genes"], su, S4.PONDERATIONS,
                           S4.N_NULL_DELTA if phase == "delta" else N_NUL)
        if f.exists() and json.loads(f.read_text(encoding="utf-8"))["empreinte"] == emp:
            continue
        t0 = time.perf_counter()
        base = {"nom": x["nom"], "collection": x["collection"], "k": x["k"],
                "empreinte": emp}
        if phase == "delta":
            dec, imp = decalages_d_une_liste(tissus, slugs, x["genes"],
                                             S4.N_NULL_DELTA, device, S4.SEED)
            base.update(ecartee=len(imp) > len(slugs) // 10,
                        tissus_sans_nul_apparie=imp, par_tissu=dec)
            if not base["ecartee"]:
                u = [s for s in slugs if s in dec]
                base["delta_median_par_grappe"] = S4.mediane_par_grappe(
                    np.array([dec[s]["ecart_abs"] for s in u]),
                    grappes[[slugs.index(s) for s in u]])
        else:
            base.update(S4.d_d_une_signature(tissus, slugs, x["genes"], device, N_NUL))
        base["secondes"] = round(time.perf_counter() - t0)
        ecrit(f, base)
        print(phase, x["nom"], x["k"], base["secondes"], "s", flush=True)


# ------------------------------------------------------------------ regles
def verdict_k1(moy, sd, n):
    """Rang moyen des signatures parmi leurs comparables."""
    et = sd / np.sqrt(n)
    b95, h95 = moy - stats.t.ppf(.975, n - 1) * et, moy + stats.t.ppf(.975, n - 1) * et
    b90, h90 = moy - stats.t.ppf(.95, n - 1) * et, moy + stats.t.ppf(.95, n - 1) * et
    return np.where(b95 > .5, "atteinte", np.where(
        (h95 < .5) | ((b90 >= .25) & (h90 <= .75)), "rejetee", "indeterminee"))


def verdict_k2(parts):
    """parts : (..., 4) proportion au-dessus du q95 uniforme, par collection."""
    return np.where((parts > .5).all(-1), "atteinte",
                    np.where((parts <= .5).all(-1), "rejetee", "indeterminee"))


def verdict_k3(rho, bas):
    return np.where((rho >= .40) & (bas > .20), "atteinte",
                    np.where(rho < .20, "rejetee", "indeterminee"))


def verdict_intervalle(bas, haut, seuil, sens):
    """sens=-1 : atteinte si tout l'IC est sous le seuil ; +1 : au-dessus."""
    sous, dessus = haut < seuil, bas > seuil
    a, r = (sous, dessus) if sens < 0 else (dessus, sous)
    return np.where(a, "atteinte", np.where(r, "rejetee", "indeterminee"))


def ic(v):
    return [float(q) for q in np.percentile(v, [2.5, 97.5])]


def phase_verdicts(pos, bins_mat, grappes):
    pop, struct = lit(POP), lit(STRUCT)["listes"]
    calib = lit(OUT / "calib_structure04.json")
    rng = np.random.default_rng(GRAINE + 1)
    sortie = {"nature": "analyse 05 ; regles de QUESTION-05.md"}

    # K1
    ret, _ = S4.signatures_retenues(pos)
    prov = {s["nom"]: set(s["genes"]) for s in
            lit(DATA / "signatures04" / "provenance04.json")["signatures"]}
    prefixes = {"REACTOME": "REACTOME", "GOBP": "GOBP", "WP": "WIKIPATHWAYS"}
    sig = []
    for s in ret:
        idx = np.array([pos[g] for g in s["genes"]])
        w = S4.mediane_par_grappe(S4.w_d_une_liste(bins_mat, idx), grappes)
        col, k = prefixes.get(s["nom"].split("_")[0], "CGP"), len(idx)
        comp = np.array([x["W"] for x in struct if x["collection"] == col
                         and abs(x["k"] - k) <= .10 * k])
        if len(comp) < 20:
            die(f"{s['nom']} : {len(comp)} comparables, 20 exiges")
        contenue = any(o["nom"] != s["nom"] and prov[s["nom"]] <= prov[o["nom"]]
                       for o in ret)
        sig.append({"nom": s["nom"], "collection": col, "k": k, "W": w,
                    "n_comparables": len(comp), "contenue_dans_une_autre": contenue,
                    "rang": float(np.mean(comp < w) + np.mean(comp == w) / 2),
                    "W_median_comparables": float(np.median(comp))})
    r = np.array([x["rang"] for x in sig if not x["contenue_dans_une_autre"]])
    sortie["K1"] = {"n_unites": len(r), "rang_moyen": float(r.mean()),
                    "ecart_type": float(r.std(ddof=1)),
                    "rang_moyen_des_13": float(np.mean([x["rang"] for x in sig])),
                    "verdict": str(verdict_k1(r.mean(), r.std(ddof=1), len(r))),
                    "signatures": sig}
    # K2
    parts = {}
    for c in COLLECTIONS:
        xs = [x for x in struct if x["collection"] == c and x["k"] >= K_MIN]
        au = [x["W"] > S4.quantile_interpole(calib, x["k"], .95, "mediane_par_grappe")
              for x in xs]
        parts[c] = {"n": len(xs), "n_au_dessus": int(sum(au)),
                    "proportion": float(np.mean(au))}
    sortie["K2"] = {"par_collection": parts, "verdict": str(verdict_k2(
        np.array([p["proportion"] for p in parts.values()])))}

    def charge(phase):
        n = N_DELTA if phase == "delta" else N_DESACCORDS
        noms = [x for c in COLLECTIONS for x in pop["echantillon"][c][:n]]
        manque = [x for x in noms if not (CKPT / f"{phase}_{x}.json").exists()]
        if manque:
            die(f"{phase} : {len(manque)} listes manquantes ; aucun verdict partiel")
        return [lit(CKPT / f"{phase}_{x}.json") for x in noms]

    # K3
    W = {x["nom"]: x["W"] for x in struct}
    tous = charge("delta")
    d = [x for x in tous if not x["ecartee"]]
    w, dl, k = (np.array(v, float) for v in zip(*[
        (W[x["nom"]], x["delta_median_par_grappe"], x["k"]) for x in d]))
    rho = partielle(w, dl, k)[0]
    bt = []
    for _ in range(N_BOOT):
        i = rng.integers(0, len(d), len(d))
        bt.append(partielle(w[i], dl[i], k[i])[0])
    b, h = ic(bt)
    sortie["K3"] = {"n_listes": len(d), "n_ecartees": len(tous) - len(d),
                    "rho_partiel": rho, "ic95": [b, h],
                    "rho_brut_sans_controle_de_taille":
                        float(stats.spearmanr(w, dl).statistic),
                    "n_delta_positifs": int((dl > 0).sum()),
                    "delta_quantiles": {str(q): float(np.quantile(dl, q))
                                        for q in (0, .05, .25, .5, .75, .95, 1)},
                    "W_min_max": [float(w.min()), float(w.max())],
                    "verdict": str(verdict_k3(rho, b)),
                    "listes": [{"nom": x["nom"], "collection": x["collection"],
                                "k": x["k"], "W": W[x["nom"]],
                                "delta": x["delta_median_par_grappe"]} for x in d]}

    # K4, K5 : reechantillonnage par LISTE, les tissus d'une liste restant solidaires
    A, B = "A_scanpy_bin", "B_pr4373_gene"
    lignes = []
    for x in charge("desaccords"):
        p = {(w_, n_): np.array([l[f"{w_}__p_{n_}"] for l in x["par_tissu"]])
             for w_ in (A, B) for n_ in ("apparie", "uniforme")}
        dA, dB = ((p[w_, "apparie"] < .05) != (p[w_, "uniforme"] < .05) for w_ in (A, B))
        chg = (p[A, "apparie"] < .05) != (p[B, "apparie"] < .05)
        chg_u = (p[A, "uniforme"] < .05) != (p[B, "uniforme"] < .05)
        eA, eB = (np.abs(p[w_, "apparie"] - p[w_, "uniforme"]) for w_ in (A, B))
        lignes.append({
            "nom": x["nom"], "collection": x["collection"], "k": x["k"],
            "n_tissus": len(dA), "D_A": int(dA.sum()), "D_B": int(dB.sum()),
            "D_A_marginales": int((dA & (eA < MARGE_P)).sum()),
            "D_B_marginales": int((dB & (eB < MARGE_P)).sum()),
            "D_B_uniforme_seul": int((dB & (p[B, "uniforme"] < .05)).sum()),
            "D_A_uniforme_seul": int((dA & (p[A, "uniforme"] < .05)).sum()),
            "n_changements_scanpy_vs_corrige_nul_apparie": int(chg.sum()),
            "n_changements_scanpy_vs_corrige_nul_uniforme": int(chg_u.sum())})
    M = np.array([[l["D_A"], l["D_B"], l["D_B_marginales"]] for l in lignes], float)
    tirs = M[rng.integers(0, len(M), (N_BOOT, len(M)))].sum(1)
    if (tirs[:, 0] == 0).any():
        die("un reechantillon sans D_A : rapport K4 indefini")
    b, h = ic(tirs[:, 1] / tirs[:, 0])
    tot = M.sum(0)
    sortie["K4"] = {"n_listes": len(M), "D_A_total": int(tot[0]), "D_B_total": int(tot[1]),
                    "n_comparaisons": int(sum(l["n_tissus"] for l in lignes)),
                    "rapport": float(tot[1] / tot[0]), "ic95": [b, h],
                    "verdict": str(verdict_intervalle(b, h, .5, -1))}
    if tot[1] < 30:
        sortie["K5"] = {"D_B_total": int(tot[1]), "verdict": "indeterminee",
                        "motif": "moins de 30 desaccords residuels"}
    else:
        ok = tirs[:, 1] > 0
        b, h = ic(tirs[ok, 2] / tirs[ok, 1])
        sortie["K5"] = {"D_B_total": int(tot[1]), "D_B_marginales": int(tot[2]),
                        "part": float(tot[2] / tot[1]), "ic95": [b, h],
                        "verdict": str(verdict_intervalle(b, h, .9, +1))}
    sortie["descriptif_sans_verdict"] = {
        "n_listes_avec_D_A": int((M[:, 0] > 0).sum()),
        "n_listes_avec_D_B": int((M[:, 1] > 0).sum()),
        **{c: int(sum(l[c] for l in lignes)) for c in
           ("D_A_marginales", "D_A_uniforme_seul", "D_B_uniforme_seul",
            "n_changements_scanpy_vs_corrige_nul_apparie",
            "n_changements_scanpy_vs_corrige_nul_uniforme")},
        "n_listes_dont_un_tissu_change_nul_apparie": int(sum(
            l["n_changements_scanpy_vs_corrige_nul_apparie"] > 0 for l in lignes)),
        "listes": lignes}
    ecrit(OUT / "verdicts05.json", sortie)
    for q in ("K1", "K2", "K3", "K4", "K5"):
        print(q, {a: v for a, v in sortie[q].items() if a not in ("signatures", "listes")})


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", required=True, choices=[
        "population", "structure", "delta", "desaccords", "verdicts"])
    ap.add_argument("--part", default="0/1")
    ap.add_argument("--device", default="cuda")
    a = ap.parse_args()
    (_, slugs, _, tissus, commun, pos, bins_mat, grappes) = S4.univers_et_tissus()
    if a.phase == "population":
        phase_population(pos)
    elif a.phase == "structure":
        phase_structure(pos, bins_mat, grappes)
    elif a.phase == "verdicts":
        phase_verdicts(pos, bins_mat, grappes)
    else:
        phase_calcul(a.phase, a.part, tissus, slugs, commun, grappes, a.device)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
