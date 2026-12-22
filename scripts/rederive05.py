"""Recalcule les verdicts de l'analyse 05 sans importer msigdb05.py, et les compare.

Entrees : les points de reprise par liste, structure05.json, la calibration de W, la
provenance des signatures. Rien n'est importe du script d'origine : une erreur de regle ou
d'indice y serait vue. Ce qui n'est PAS recalcule : W, Delta et les p-values eux-memes.

Ajoute `apres_coup` : des lectures decidees APRES avoir vu les verdicts, sans verdict.
Ecrit results/gtex/derives05.json. Echoue au premier desaccord.
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

R = Path(__file__).resolve().parent.parent
G = R / "results" / "gtex"
C = ["CGP", "REACTOME", "WIKIPATHWAYS", "GOBP"]


def j(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def verifie(nom, a, b, tol=1e-9):
    if isinstance(a, str) or isinstance(b, str):
        ok = a == b
    else:
        ok = abs(a - b) <= tol
    print(f"{'ok ' if ok else 'NON'} {nom:34s} {a} | {b}")
    if not ok:
        sys.exit("ARRET : desaccord avec verdicts05.json")


V, S = j(G / "verdicts05.json"), j(G / "structure05.json")["listes"]
E = j(G / "echantillon05.json")["echantillon"]
cal = j(G / "calib_structure04.json")["par_taille"]
rng = np.random.default_rng(20261222)          # graine differente de l'original
NB = 10_000
out = {"nature": "recalcul independant de verdicts05.json ; `apres_coup` est sans verdict"}

# ---- K1 : W des signatures lu dans H3, inclusions relues dans la provenance
prov = {s["nom"]: frozenset(s["genes"]) for s in
        j(R / "data/signatures04/provenance04.json")["signatures"] if s.get("genes")}
sig = j(G / "signatures04_H3.json")["signatures"]
noms = [s["nom"] for s in sig]
rangs, k1 = [], []
for s in sig:
    pre = s["nom"].split("_")[0]
    col = {"WP": "WIKIPATHWAYS"}.get(pre, pre if pre in C else "CGP")
    comp = [x["W"] for x in S if x["collection"] == col
            and 9 * s["k"] <= 10 * x["k"] <= 11 * s["k"]]
    r = stats.percentileofscore(comp, s["W_median_par_grappe"], kind="mean") / 100
    incluse = any(prov[s["nom"]] <= prov[n] for n in noms if n != s["nom"])
    k1.append((s["nom"], r, incluse, len(comp)))
    if not incluse:
        rangs.append(r)
m, n = np.mean(rangs), len(rangs)
i95 = stats.t.interval(.95, n - 1, m, stats.sem(rangs))
i90 = stats.t.interval(.90, n - 1, m, stats.sem(rangs))
v = ("atteinte" if i95[0] > .5 else "rejetee"
     if i95[1] < .5 or (i90[0] >= .25 and i90[1] <= .75) else "indeterminee")
verifie("K1 rang moyen", float(m), V["K1"]["rang_moyen"])
verifie("K1 unites", n, V["K1"]["n_unites"])
verifie("K1 verdict", v, V["K1"]["verdict"])
out["K1"] = {"ic95": list(map(float, i95)), "ic90": list(map(float, i90)),
             "n_unites_au_dessus_de_la_mediane": int(sum(r > .5 for r in rangs)),
             "rang_min": float(min(rangs)), "rang_max": float(max(rangs)),
             "p_wilcoxon_post_hoc": float(stats.wilcoxon(np.array(rangs) - .5).pvalue)}

# ---- K2
gr = sorted(map(int, cal))
q95 = [cal[str(t)]["mediane_par_grappe"]["quantiles"]["0.95"] for t in gr]
props = {}
for c in C:
    x = [(e["k"], e["W"]) for e in S if e["collection"] == c and e["k"] >= 30]
    au = [w > np.interp(k, gr, q95) for k, w in x]
    props[c] = float(np.mean(au))
    verifie(f"K2 {c}", props[c], V["K2"]["par_collection"][c]["proportion"])
verifie("K2 verdict", "atteinte" if min(props.values()) > .5 else "autre", V["K2"]["verdict"])
tot = sum(V["K2"]["par_collection"][c]["n"] for c in C)
out["K2"] = {"n_total": tot, "n_au_dessus_total":
             sum(V["K2"]["par_collection"][c]["n_au_dessus"] for c in C)}
out["K2"]["proportion_totale"] = out["K2"]["n_au_dessus_total"] / tot

# ---- K3
W = {e["nom"]: e["W"] for e in S}


def rpart(w, d, k):
    X = np.c_[np.ones(len(k)), np.log(k)]
    r = [y - X @ np.linalg.lstsq(X, y, rcond=None)[0] for y in (w, d)]
    a, b = (stats.rankdata(np.round(z, 13)) for z in r)
    return float(np.corrcoef(a, b)[0, 1])


L, ecart = [], []
for c in C:
    for nom in E[c][:100]:
        f = j(G / f"msigdb05_par_liste/delta_{nom}.json")
        if len(f["tissus_sans_nul_apparie"]) > 4:
            ecart.append({"nom": nom, "collection": c, "k": f["k"], "W": W[nom],
                          "n_tissus_sans_nul_apparie": len(f["tissus_sans_nul_apparie"])})
        else:
            L.append((c, W[nom], f["delta_median_par_grappe"], f["k"], f))
w, d, k = (np.array([x[i] for x in L], float) for i in (1, 2, 3))
rho = rpart(w, d, k)
boot = [rpart(w[i], d[i], k[i]) for i in rng.integers(0, len(L), (NB, len(L)))]
lo, hi = np.percentile(boot, [2.5, 97.5])
verifie("K3 rho partiel", rho, V["K3"]["rho_partiel"], 1e-3)
verifie("K3 borne basse", float(lo), V["K3"]["ic95"][0], .01)
verifie("K3 borne haute", float(hi), V["K3"]["ic95"][1], .01)
verifie("K3 verdict", "atteinte" if rho >= .4 and lo > .2 else
        "rejetee" if rho < .2 else "indeterminee", V["K3"]["verdict"])
sens = [np.mean([t["A_scanpy_bin"]["moyenne"] > 0 for t in x[4]["par_tissu"].values()]) for x in L]
out["K3"] = {"ecartees": ecart,
             "rho_partiel_par_collection": {
                 c: rpart(*(v[[x[0] == c for x in L]] for v in (w, d, k))) for c in C},
             "delta_median_par_collection": {
                 c: float(np.median(d[[x[0] == c for x in L]])) for c in C},
             "rho_taille_delta": float(stats.spearmanr(k, d).statistic),
             "rho_taille_W": float(stats.spearmanr(k, w).statistic),
             "part_tissus_decalage_A_positif_min": float(min(sens)),
             "part_tissus_decalage_A_positif_max": float(max(sens)),
             "part_tissus_decalage_A_positif_mediane": float(np.median(sens))}

# ---- K4, K5
A, B = "A_scanpy_bin", "B_pr4373_gene"
lig = []                                        # une ligne par comparaison
for c in C:
    for nom in E[c][:40]:
        f = j(G / f"msigdb05_par_liste/desaccords_{nom}.json")
        for t in f["par_tissu"]:
            lig.append((nom, c, f["k"], t["slug"], *(t[f"{v}__p_{u}"] for v in (A, B)
                                              for u in ("apparie", "uniforme"))))
P = np.array([x[4:] for x in lig])
nomL = np.array([x[0] for x in lig])
colL = np.array([x[1] for x in lig])
tisL = np.array([x[3] for x in lig])
s = P < .05
dA, dB = s[:, 0] ^ s[:, 1], s[:, 2] ^ s[:, 3]
gA, gB = abs(P[:, 0] - P[:, 1]), abs(P[:, 2] - P[:, 3])
mA, mB = dA & (gA < .05), dB & (gB < .05)


def boot_groupes(g, num, den):
    u, i = np.unique(g, return_inverse=True)
    N, D = np.bincount(i, num, len(u)), np.bincount(i, den, len(u))
    t = rng.integers(0, len(u), (NB, len(u)))
    a, b = N[t].sum(1), D[t].sum(1)
    return [float(z) for z in np.percentile(a[b > 0] / b[b > 0], [2.5, 97.5])]


verifie("K4 comparaisons", len(P), V["K4"]["n_comparaisons"])
verifie("K4 D_A", int(dA.sum()), V["K4"]["D_A_total"])
verifie("K4 D_B", int(dB.sum()), V["K4"]["D_B_total"])
i4 = boot_groupes(nomL, dB, dA)
verifie("K4 borne haute", i4[1], V["K4"]["ic95"][1], .005)
verifie("K4 verdict", "atteinte" if i4[1] < .5 else "autre", V["K4"]["verdict"])
verifie("K5 marginales", int(mB.sum()), V["K5"]["D_B_marginales"])
i5 = boot_groupes(nomL, mB, dB)
verifie("K5 borne basse", i5[0], V["K5"]["ic95"][0], .01)
verifie("K5 verdict", "atteinte" if i5[0] > .9 else "autre", V["K5"]["verdict"])

# ---- apres coup
q = lambda v: {str(z): float(np.quantile(v, z)) for z in (0, .25, .5, .75, .95, 1)}
par_l = defaultdict(lambda: [0, 0])
for a, b, nm in zip(dA, dB, nomL):
    par_l[nm][0] += int(a); par_l[nm][1] += int(b)
PL = np.array(list(par_l.values()))


def bh(p):
    o = np.argsort(p); r = np.empty(len(p))
    r[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return r


Q = np.empty_like(P)
for nm in np.unique(nomL):                      # famille : les tissus d'une liste
    for c_ in range(4):
        Q[nomL == nm, c_] = bh(P[nomL == nm, c_])
sq = Q < .05
# Desaccords attendus du seul hasard de tirage de deux nuls de 5000 listes, si les deux
# p vraies etaient egales a leur moyenne : borne indicative de ce que D_B vaut sans biais.
pm = (P[:, 2] + P[:, 3]) / 2
z = stats.binom.cdf(np.ceil(.05 * 5001) - 2, 5000, pm)
out["apres_coup"] = {
    "D_A_marginales": int(mA.sum()), "part_D_A_marginales": float(mA.sum() / dA.sum()),
    "ecart_p_median_desaccords_A": float(np.median(gA[dA])),
    "ecart_p_median_desaccords_B": float(np.median(gB[dB])),
    "ecart_p_max_desaccords_B": float(gB[dB].max()),
    "ecart_p_max_desaccords_A": float(gA[dA].max()),
    "ecart_p_quantiles_toutes_A": q(gA), "ecart_p_quantiles_toutes_B": q(gB),
    "part_toutes_comparaisons_B_ecart_sous_0.05": float((gB < .05).mean()),
    "p_min_desaccords_B": float(P[dB][:, 2:].min()), "p_max_desaccords_B": float(P[dB][:, 2:].max()),
    "desaccords_B_non_marginaux": [
        {"liste": lig[i][0], "tissu": lig[i][3], "p_apparie": float(P[i, 2]),
         "p_uniforme": float(P[i, 3])} for i in np.flatnonzero(dB & ~mB)],
    "D_A_apparie_seul": int((dA & s[:, 0]).sum()), "D_A_uniforme_seul": int((dA & s[:, 1]).sum()),
    "D_B_apparie_seul": int((dB & s[:, 2]).sum()), "D_B_uniforme_seul": int((dB & s[:, 3]).sum()),
    "D_B_attendus_du_seul_hasard_des_nuls": float((2 * z * (1 - z)).sum()),
    "p_apparie_superieur_a_uniforme_B": int((P[:, 2] > P[:, 3]).sum()),
    "p_apparie_inferieur_a_uniforme_B": int((P[:, 2] < P[:, 3]).sum()),
    "significatifs": {f"{v}_{u}": int(s[:, i].sum()) for i, (v, u) in enumerate(
        (v, u) for v in "AB" for u in ("apparie", "uniforme"))},
    "n_attendu_sous_0.05_si_rien": .05 * len(P),
    "changements_A_vers_B_nul_apparie": int((s[:, 0] ^ s[:, 2]).sum()),
    "dont_perdus_nul_apparie": int((s[:, 0] & ~s[:, 2]).sum()),
    "dont_gagnes_nul_apparie": int((~s[:, 0] & s[:, 2]).sum()),
    "changements_A_vers_B_nul_uniforme": int((s[:, 1] ^ s[:, 3]).sum()),
    "listes_avec_D_A": int((PL[:, 0] > 0).sum()), "listes_avec_D_B": int((PL[:, 1] > 0).sum()),
    "listes_D_B_superieur_a_D_A": int((PL[:, 1] > PL[:, 0]).sum()),
    "D_A_max_par_liste": int(PL[:, 0].max()), "D_B_max_par_liste": int(PL[:, 1].max()),
    "part_D_A_des_16_listes_les_plus_touchees": float(np.sort(PL[:, 0])[-16:].sum() / dA.sum()),
    "ic95_K4_par_tissu": boot_groupes(tisL, dB, dA),
    "ic95_K5_par_tissu": boot_groupes(tisL, mB, dB),
    "par_collection": {c: {"D_A": int(dA[colL == c].sum()), "D_B": int(dB[colL == c].sum()),
                           "n": int((colL == c).sum())} for c in C},
    "BH_par_liste": {"D_A": int((sq[:, 0] ^ sq[:, 1]).sum()), "D_B": int((sq[:, 2] ^ sq[:, 3]).sum()),
                     "significatifs": {f"{v}_{u}": int(sq[:, i].sum()) for i, (v, u) in enumerate(
                         (v, u) for v in "AB" for u in ("apparie", "uniforme"))}},
    "tissus_absents": [{"liste": nm, "n_tissus": int((nomL == nm).sum())}
                       for nm in np.unique(nomL) if (nomL == nm).sum() < 49],
}
(G / "derives05.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print(json.dumps(out, indent=1, ensure_ascii=False))
