"""Complements de l'analyse 04 (amendement 2 de QUESTION-04). Descriptif, aucun verdict.

Phases : composition, signatures, h4alea, h2exact, synthese.
`--part i/n` repartit h4alea et h2exact entre processus. Chaque unite a son point de
reprise, avec une empreinte qui couvre la liste, les graines et les parametres.

  python -I scripts/complements04.py --phase composition
  python -I scripts/complements04.py --phase signatures --device cuda
  python -I scripts/complements04.py --phase h4alea --part 0/4 --device cuda
  python -I scripts/complements04.py --phase h2exact --part 0/4 --device cuda
  python -I scripts/complements04.py --phase synthese
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _torch_first                                                   # noqa: E402,F401
import numpy as np                                                    # noqa: E402

import score_signatures04 as S4                                       # noqa: E402

OUT = S4.OUT
CKPT = OUT / "complements04_par_unite"
G_H4, G_EXACT, N_BOOT = 41, 42, 10_000
A, B = "A_scanpy_bin", "B_pr4373_gene"


def graine(base: int, nom: str) -> list:
    return [base, int.from_bytes(hashlib.sha256(nom.encode()).digest()[:8], "big")]


def lire(p: Path):
    return json.loads(p.read_text(encoding="utf-8"))


def ecrire(p: Path, o) -> None:
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(o, indent=1, ensure_ascii=False), encoding="utf-8")
    tmp.replace(p)


def reprise(p: Path, emp: str):
    if p.exists():
        o = lire(p)
        if o["empreinte"] == emp:
            return o
    return None


def vivier_trace(commun, bins_mat, grappes, k_c, w_c, rng, lot=600, n_max=24_000):
    """Copie de `vivier_apparie` qui garde l'origine. L'identite est verifiee ensuite."""
    k_min = max(1, int(round(k_c * (1 - S4.H2_TOLERANCE_K))))
    k_max = int(round(k_c * (1 + S4.H2_TOLERANCE_K)))
    tr, essais, vus = [], 0, []
    while len(tr) < S4.H2_N_APPARIEES_CIBLE and essais < n_max:
        k = int(rng.integers(k_min, k_max + 1))
        listes = S4.candidates_structurees(commun, bins_mat, k, lot, rng)
        w = S4.w_par_grappe_lot(bins_mat, grappes, listes)
        vus.append([float(w.min()), float(w.max())])
        for j in np.flatnonzero(np.abs(w - w_c) <= S4.H2_BANDE_W):
            tr.append({"k": k, "W": float(w[j]), "uniforme": bool(j < lot - lot // 2)})
            if len(tr) >= S4.H2_N_APPARIEES_CIBLE:
                break
        essais += lot
    return tr, essais, vus


def a_k_exact(commun, bins_mat, grappes, k, w_c, n_voulu, rng, lot=600, n_max=60_000):
    """Listes a la taille exacte et a W pres, prises dans un ordre melange."""
    tr, essais = [], 0
    while len(tr) < n_voulu and essais < n_max:
        listes = S4.candidates_structurees(commun, bins_mat, k, lot, rng)
        w = S4.w_par_grappe_lot(bins_mat, grappes, listes)
        for j in rng.permutation(np.flatnonzero(np.abs(w - w_c) <= S4.H2_BANDE_W)):
            tr.append({"k": k, "W": float(w[j]), "uniforme": bool(j < lot - lot // 2),
                       "genes": [commun[i] for i in listes[j]]})
            if len(tr) >= n_voulu:
                break
        essais += lot
    return tr, essais


def composition(ctx) -> None:
    sorties = []
    for s in ctx["ret"]:
        o = lire(S4.CKPT / f"H2_{s['nom']}.json")
        rng = np.random.default_rng(graine(S4.H2_GRAINE_APPARIEES, s["nom"]))
        tr, essais, vus = vivier_trace(ctx["commun"], ctx["bins"], ctx["grappes"],
                                       len(s["genes"]), o["W"], rng)
        if (essais != o["n_listes_candidates_tirees"] or len(tr) != len(o["deltas_appariees"])
                or not np.allclose(vus, o["W_min_max_des_candidates"], rtol=0, atol=1e-12)):
            S4.die(f"{s['nom']} : le vivier regenere n'est pas celui du calcul")
        sorties.append({"nom": s["nom"], "k": o["k"], "W": o["W"],
                        "appariees": [{**t, "delta": d}
                                      for t, d in zip(tr, o["deltas_appariees"])]})
        print(s["nom"], len(tr), sum(t["uniforme"] for t in tr), flush=True)
    ecrire(OUT / "complements04_composition.json", {"signatures": sorties})


def signatures(ctx) -> None:
    sorties = []
    for s in ctx["ret"]:
        dec, imp = S4.decalages_d_une_liste(ctx["tissus"], ctx["slugs"], s["genes"],
                                            S4.N_NULL_DELTA, ctx["device"], S4.SEED)
        ref = lire(S4.CKPT / f"H2_{s['nom']}.json")["delta_signature"]
        ec = np.array([dec[t]["ecart_abs"] for t in ctx["slugs"] if t in dec])
        g = np.array([c for t, c in zip(ctx["slugs"], ctx["grappes"]) if t in dec])
        d = S4.mediane_par_grappe(ec, g)
        if abs(d - ref) > 1e-9:
            S4.die(f"{s['nom']} : Delta {d} au lieu de {ref}")
        sorties.append({"nom": s["nom"], "tissus_impossibles": imp, "par_tissu": {
            t: {"A": dec[t][A]["moyenne"], "B": dec[t][B]["moyenne"],
                "delta": dec[t]["ecart_abs"]} for t in ctx["slugs"] if t in dec}})
        print(s["nom"], d, flush=True)
    ecrire(OUT / "complements04_delta_tissus.json", {"grappes": dict(zip(
        ctx["slugs"], map(str, ctx["grappes"]))), "signatures": sorties})


def h4alea(ctx, part) -> None:
    taches = []
    for s in ctx["ret"]:
        k, w = len(s["genes"]), lire(S4.CKPT / f"H2_{s['nom']}.json")["W"]
        rng = np.random.default_rng(graine(G_H4, s["nom"]))
        idx = rng.choice(len(ctx["commun"]), size=k, replace=False)
        u = [ctx["commun"][i] for i in idx]
        taches.append((s["nom"], "uniforme", u,
                       float(S4.mediane_par_grappe(S4.w_d_une_liste(ctx["bins"], idx),
                                                   ctx["grappes"]))))
        m, _ = a_k_exact(ctx["commun"], ctx["bins"], ctx["grappes"], k, w, 1, rng)
        if not m:
            S4.die(f"{s['nom']} : aucune liste a W voulu")
        taches.append((s["nom"], "appariee", m[0]["genes"], m[0]["W"]))
    for nom, sorte, genes, w in taches[part[0]::part[1]]:
        p = CKPT / f"h4_{sorte}_{nom}.json"
        emp = S4.empreinte("h4alea", sorted(genes), S4.N_ALEATOIRES, S4.PONDERATIONS,
                           S4.SEED, ctx["univers"])
        if reprise(p, emp):
            continue
        t0 = time.perf_counter()
        r = S4.d_d_une_signature(ctx["tissus"], ctx["slugs"], genes, ctx["device"],
                                 S4.N_ALEATOIRES)
        ecrire(p, {"nom": nom, "sorte": sorte, "empreinte": emp, "k": len(genes), "W": w,
                   "secondes": round(time.perf_counter() - t0), **r})
        print("h4", sorte, nom, r[f"D_{A}"], r[f"D_{B}"],
              round(time.perf_counter() - t0), "s", flush=True)


def h2exact(ctx, part) -> None:
    for s in ctx["ret"][part[0]::part[1]]:
        p, k = CKPT / f"h2exact_{s['nom']}.json", len(s["genes"])
        o = lire(S4.CKPT / f"H2_{s['nom']}.json")
        ls, essais = a_k_exact(ctx["commun"], ctx["bins"], ctx["grappes"], k, o["W"],
                               S4.H2_N_APPARIEES_CIBLE,
                               np.random.default_rng(graine(G_EXACT, s["nom"])))
        emp = S4.empreinte("h2exact", [sorted(x["genes"]) for x in ls], S4.N_NULL_DELTA,
                           S4.PONDERATIONS, S4.SEED, ctx["univers"])
        if reprise(p, emp):
            continue
        t0, fait = time.perf_counter(), []
        for x in ls:
            r = S4.delta_d_une_liste(ctx["tissus"], ctx["slugs"], x["genes"],
                                     ctx["grappes"], ctx["device"], S4.SEED)
            fait.append({"k": x["k"], "W": x["W"], "uniforme": x["uniforme"],
                         "delta": None if r["ecartee"] else r["delta_median_par_grappe"]})
        d = np.array([f["delta"] for f in fait if f["delta"] is not None])
        v, detail = (S4.verdict_h2(o["delta_signature"], d)
                     if len(d) >= S4.H2_N_APPARIEES_MIN else ("indeterminee", {}))
        ecrire(p, {"nom": s["nom"], "empreinte": emp, "k": k, "W": o["W"],
                   "delta_signature": o["delta_signature"], "n_candidates": essais,
                   "n_utilisables": len(d), "resultat_de_la_regle": v, **detail,
                   "secondes": round(time.perf_counter() - t0), "appariees": fait})
        print("h2exact", s["nom"], v, len(d), round(time.perf_counter() - t0), "s",
              flush=True)


# ------------------------------------------------------------------ synthese
def bh(p: np.ndarray) -> np.ndarray:
    o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    r = np.empty_like(q)
    r[o] = np.minimum(q, 1)
    return r


def ic(v) -> list:
    return [float(x) for x in np.percentile(v, [2.5, 97.5])]


def bilan_h4(unites: list, grappe_de: dict) -> dict:
    """Discordances, sur p et sur q, avec intervalles par tissu et par grappe."""
    sl = sorted(grappe_de)
    M = {n: np.zeros((len(unites), len(sl)), int) for n in (A, B)}
    Mq = {n: np.zeros((len(unites), len(sl)), int) for n in (A, B)}
    res = {"n_listes": len(unites), "n_comparaisons": 0}
    pa_, pu_ = {A: [], B: []}, {A: [], B: []}
    for i, u in enumerate(unites):
        L = u["par_tissu"]
        j = [sl.index(x["slug"]) for x in L]
        res["n_comparaisons"] += len(L)
        for n in (A, B):
            pa = np.array([x[f"{n}__p_apparie"] for x in L])
            pu = np.array([x[f"{n}__p_uniforme"] for x in L])
            M[n][i, j] = (pa < .05) != (pu < .05)
            Mq[n][i, j] = (bh(pa) < .05) != (bh(pu) < .05)
            pa_[n] += list(pa)
            pu_[n] += list(pu)
    for n, c in ((A, "A"), (B, "B")):
        pa, pu = np.array(pa_[n]), np.array(pu_[n])
        disc = (pa < .05) != (pu < .05)
        res[c] = {"D_total": int(M[n].sum()), "D_total_sur_q": int(Mq[n].sum()),
                  "D_par_liste": {u["nom"]: int(x) for u, x in zip(unites, M[n].sum(1))},
                  "n_listes_avec_discordance": int((M[n].sum(1) > 0).sum()),
                  "n_significatif_apparie": int((pa < .05).sum()),
                  "n_significatif_uniforme": int((pu < .05).sum()),
                  "n_p_apparie_plus_grand": int((pa > pu).sum()),
                  "n_p_apparie_plus_petit": int((pa < pu).sum()),
                  "n_p_uniforme_sous_0_1": int((pu < .1).sum()),
                  "n_p_apparie_plus_grand_si_p_uniforme_sous_0_1":
                      int(((pa > pu) & (pu < .1)).sum()),
                  "ecart_median_des_discordances":
                      float(np.median(np.abs(pa - pu)[disc])) if disc.any() else None,
                  "ecart_max_des_discordances":
                      float(np.abs(pa - pu)[disc].max()) if disc.any() else None}
    rng = np.random.default_rng(0)
    gs = sorted(set(grappe_de.values()))
    col = {g: [k for k, x in enumerate(sl) if grappe_de[x] == g] for g in gs}
    tirages = {
        "par_tissu": lambda: (slice(None), rng.integers(0, len(sl), len(sl))),
        "par_grappe": lambda: (slice(None), np.concatenate(
            [col[gs[x]] for x in rng.integers(0, len(gs), len(gs))])),
        "par_liste": lambda: (rng.integers(0, len(unites), len(unites)), slice(None))}
    for niveau, f in tirages.items():
        a, b, n = [], [], []
        for _ in range(N_BOOT):
            t = f()
            a.append(M[A][t].mean())
            b.append(M[B][t].mean())
        a, b = np.array(a), np.array(b)
        ok = a > 0
        res[f"ic95_{niveau}"] = {"part_A": ic(a), "part_B": ic(b),
                                 "rapport_B_sur_A": ic(b[ok] / a[ok]),
                                 "n_tirages_sans_discordance_A": int((~ok).sum())}
    return res


def synthese() -> None:
    dt = lire(OUT / "complements04_delta_tissus.json")
    gr = dt["grappes"]
    out = {"nature": "amendement 2 de QUESTION-04 ; descriptif, posterieur aux resultats",
           "n_bootstrap": N_BOOT}
    rng = np.random.default_rng(0)
    out["delta_signatures"] = []
    for s in dt["signatures"]:
        t = sorted(s["par_tissu"])
        d = np.array([s["par_tissu"][x]["delta"] for x in t])
        g = np.array([gr[x] for x in t])
        meds = np.array([np.median(d[g == c]) for c in sorted(set(g))])
        out["delta_signatures"].append({
            "nom": s["nom"], "delta_par_tissu": float(np.median(d)),
            "delta_par_grappe": float(np.median(meds)),
            "ic95_par_tissu": ic(np.median(d[rng.integers(0, len(d), (N_BOOT, len(d)))], 1)),
            "ic95_par_grappe": ic(np.median(
                meds[rng.integers(0, len(meds), (N_BOOT, len(meds)))], 1)),
            "n_tissus_decalage_A_positif": sum(v["A"] > 0 for v in s["par_tissu"].values()),
            "n_tissus": len(t)})
    out["composition_h2"] = []
    for s in lire(OUT / "complements04_composition.json")["signatures"]:
        ap = s["appariees"]
        d = np.array([x["delta"] for x in ap])
        sig = lire(S4.CKPT / f"H2_{s['nom']}.json")["delta_signature"]
        fac = {f: S4.verdict_h2(f * float(np.median(d)), d)[0] for f in (0.5, 2.0)}
        out["composition_h2"].append({
            "nom": s["nom"], "k": s["k"], "k_moyen_appariees": float(np.mean([x["k"] for x in ap])),
            "k_min_appariees": min(x["k"] for x in ap),
            "k_max_appariees": max(x["k"] for x in ap),
            "W_moyen_appariees": float(np.mean([x["W"] for x in ap])),
            "n_uniformes": sum(x["uniforme"] for x in ap),
            "rapport_a_la_mediane": sig / float(np.median(d)),
            "regle_si_moitie_de_la_mediane": fac[0.5], "regle_si_double_de_la_mediane": fac[2.0]})
    from scipy.stats import spearmanr
    c = out["composition_h2"]
    r = spearmanr([x["k_moyen_appariees"] / x["k"] for x in c],
                  [x["rapport_a_la_mediane"] for x in c])
    out["rho_decalage_de_k_contre_rapport"] = {"rho": float(r[0]), "p": float(r[1]), "n": len(c)}
    for f, cle in ((0.5, "regle_si_moitie_de_la_mediane"), (2.0, "regle_si_double_de_la_mediane")):
        out[f"n_{cle}_rejetee"] = sum(x[cle] == "rejetee" for x in c)
    out["h4_publiees"] = bilan_h4(lire(OUT / "signatures04_H4.json")["signatures"], gr)
    for sorte in ("uniforme", "appariee"):
        fs = sorted(CKPT.glob(f"h4_{sorte}_*.json"))
        if len(fs) != 13:
            out[f"h4_{sorte}"] = {"incomplet": f"{len(fs)} listes sur 13"}
            continue
        out[f"h4_{sorte}"] = bilan_h4([lire(f) for f in fs], gr)
    fs = sorted(CKPT.glob("h2exact_*.json"))
    if len(fs) != 13:
        out["h2_taille_exacte"] = {"incomplet": f"{len(fs)} signatures sur 13"}
    else:
        ex = [lire(f) for f in fs]
        out["h2_taille_exacte"] = {
            "signatures": [{**{k: v for k, v in x.items()
                               if k not in ("appariees", "empreinte", "secondes")},
                            "n_uniformes": sum(a["uniforme"] for a in x["appariees"]),
                            "rapport_a_la_mediane": x["delta_signature"] / x["mediane_appariees"]
                            if "mediane_appariees" in x else None} for x in ex],
            "n_sous_la_mediane": sum(x["delta_signature"] < x["mediane_appariees"]
                                     for x in ex if "mediane_appariees" in x)}
    ecrire(OUT / "complements04.json", out)
    print("ecrit", OUT / "complements04.json",
          [k for k, v in out.items() if isinstance(v, dict) and "incomplet" in v])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", required=True, choices=["composition", "signatures", "h4alea",
                                                       "h2exact", "synthese"])
    ap.add_argument("--part", default="0/1")
    ap.add_argument("--device", default="cuda")
    a = ap.parse_args()
    if a.phase == "synthese":
        synthese()
        return 0
    CKPT.mkdir(parents=True, exist_ok=True)
    _, slugs, _, tissus, commun, pos, bins_mat, grappes = S4.univers_et_tissus()
    ret, _ = S4.signatures_retenues(pos)
    ctx = dict(slugs=slugs, tissus=tissus, commun=commun, bins=bins_mat, grappes=grappes,
               ret=ret, device=a.device, univers=S4.signature_de_l_univers(commun))
    part = tuple(int(x) for x in a.part.split("/"))
    if a.phase in ("composition", "signatures"):
        globals()[a.phase](ctx)
    else:
        globals()[a.phase](ctx, part)
    print("FINI", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
