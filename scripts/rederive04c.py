"""Recalcul independant de complements04.json : aucun import des scripts de calcul.

Relit les points de reprise, refait comptes, q de Benjamini-Hochberg, intervalles (autre
graine, autre code) et regle de H2, puis compare. Une valeur absente ou un ecart arrete.
  python -I scripts/rederive04c.py
"""
from __future__ import annotations
import json, statistics as st, sys
from pathlib import Path
import numpy as np
from scipy.stats import false_discovery_control

O = Path(__file__).resolve().parent.parent / "results" / "gtex"
U = O / "complements04_par_unite"
lire = lambda p: json.loads(Path(p).read_text(encoding="utf-8"))
R = lire(O / "complements04.json")
dt = lire(O / "complements04_delta_tissus.json")
gr = dt["grappes"]
W = {"A": "A_scanpy_bin", "B": "B_pr4373_gene"}
n_ok, bad = 0, []


def egal(nom, x, y, tol=1e-9):
    global n_ok
    if x is None or y is None or abs(x - y) > tol:
        bad.append((nom, x, y))
    else:
        n_ok += 1


def famille(unites, res, nom):
    noms = [u["nom"] for u in unites]
    if len(set(noms)) != 13:
        sys.exit(f"ARRET : {nom} a {len(set(noms))} listes")
    tissus = sorted(gr)
    for c, w in W.items():
        D = np.zeros((13, 49)); q_tot = 0; na = nu = 0; ecarts = []; plus = moins = 0
        for i, u in enumerate(unites):
            a = [t[w + "__p_apparie"] for t in u["par_tissu"]]
            b = [t[w + "__p_uniforme"] for t in u["par_tissu"]]
            if len(a) != 49 or not all(0 < p <= 1 for p in a + b):
                sys.exit(f"ARRET : {nom} {u['nom']} p absents ou hors bornes")
            qa, qb = false_discovery_control(a), false_discovery_control(b)
            for t, x, y, r, s in zip(u["par_tissu"], a, b, qa, qb):
                d = (x < .05) ^ (y < .05)
                D[i, tissus.index(t["slug"])] = d
                q_tot += (r < .05) ^ (s < .05)
                na += x < .05; nu += y < .05; plus += x > y; moins += x < y
                if d: ecarts.append(abs(x - y))
            egal(f"{nom} {c} {u['nom']}", D[i].sum(), res[c]["D_par_liste"][u["nom"]])
            cle = f"D_{w}"
            if cle in u: egal(f"{nom} {cle} unite", D[i].sum(), u[cle])
        for k, v in (("D_total", D.sum()), ("D_total_sur_q", q_tot),
                     ("n_significatif_apparie", na), ("n_significatif_uniforme", nu),
                     ("n_p_apparie_plus_grand", plus), ("n_p_apparie_plus_petit", moins),
                     ("n_listes_avec_discordance", sum(D.sum(1) > 0))):
            egal(f"{nom} {c} {k}", v, res[c][k])
        if ecarts:
            egal(f"{nom} {c} ecart", st.median(ecarts), res[c]["ecart_median_des_discordances"])
        if c == "A": DA = D
        else: DB = D
    # intervalles : autre generateur, poids multinomiaux au lieu d'indices
    rng = np.random.default_rng(987)
    g = np.array([gr[t] for t in tissus]); ug = sorted(set(g))
    par = {"par_tissu": np.eye(49), "par_grappe": np.array([g == x for x in ug], float)}
    for niv, M in par.items():
        w = rng.multinomial(len(M), np.ones(len(M)) / len(M), 10000) @ M
        num, den = w @ DB.sum(0), w @ DA.sum(0)
        ic = np.percentile(num[den > 0] / den[den > 0], [2.5, 97.5])
        egal(f"{nom} ic {niv}", ic[0], res[f"ic95_{niv}"]["rapport_B_sur_A"][0], .03)
        egal(f"{nom} ic {niv}", ic[1], res[f"ic95_{niv}"]["rapport_B_sur_A"][1], .08)


famille(lire(O / "signatures04_H4.json")["signatures"], R["h4_publiees"], "publiees")
for s in ("uniforme", "appariee"):
    us = [lire(f) for f in sorted(U.glob(f"h4_{s}_*.json"))]
    famille(us, R[f"h4_{s}"], s)

H2 = {x["nom"]: x for x in lire(O / "signatures04_H2.json")["signatures"]}
sous = 0
for r in R["h2_taille_exacte"]["signatures"]:
    u = lire(U / f"h2exact_{r['nom']}.json")
    d = [a["delta"] for a in u["appariees"] if a["delta"] is not None]
    if len(d) != 40 or any(a["k"] != H2[r["nom"]]["k"] or abs(a["W"] - H2[r["nom"]]["W"]) > .02 + 1e-12
                           for a in u["appariees"]):
        sys.exit(f"ARRET : {r['nom']} appariees hors regle")
    s = H2[r["nom"]]["delta_signature"]; m = st.median(d)
    bande = np.quantile(d, .05) <= s <= np.quantile(d, .95)
    marge = abs(s - m) <= 1.5 * st.stdev(d)
    v = "atteinte" if bande and marge else "rejetee" if not bande and not marge else "indeterminee"
    if v != r["resultat_de_la_regle"]: bad.append((r["nom"], v, r["resultat_de_la_regle"]))
    egal(r["nom"], s / m, r["rapport_a_la_mediane"]); sous += s < m
egal("n sous", sous, R["h2_taille_exacte"]["n_sous_la_mediane"])
for r in R["delta_signatures"]:
    t = next(x for x in dt["signatures"] if x["nom"] == r["nom"])["par_tissu"]
    gg = {}
    for k, v in t.items():
        egal("delta", abs(v["A"]) - abs(v["B"]), v["delta"]); gg.setdefault(gr[k], []).append(v["delta"])
    egal(r["nom"], st.median(st.median(x) for x in gg.values()), r["delta_par_grappe"])
    egal(r["nom"] + " H2", r["delta_par_grappe"], H2[r["nom"]]["delta_signature"])
print(f"{n_ok} comparaisons identiques, {len(bad)} ecarts")
for b in bad: print("  ECART", b)
sys.exit(bool(bad))
