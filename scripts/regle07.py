"""Analyse 07 : la structure d'une liste predit-elle qu'un verdict va changer ?

QUESTION-07.md. Le predicteur est W, purement STRUCTUREL : aucun score, aucun
age, aucun tirage de temoins. L'etiquette est lue dans
`results/gtex/p_par_tissu05.csv`, commite avant le pre-enregistrement, donc
elle ne peut pas deriver pendant le travail.

Unite : une comparaison, c'est-a-dire un couple (jeu de genes, tissu). Les
comparaisons ne sont pas independantes -- une meme liste revient dans 49 tissus.
Tout intervalle vient donc d'un reechantillonnage des JEUX DE GENES, et tout
decoupage en parts se fait par JEU DE GENES. Rien ici ne reechantillonne une
comparaison.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/regle07.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import json
import time

import numpy as np
import pandas as pd

import score_signatures04 as S4
from analyze_gtex import OUT
from common import DATA, die

GRAINE = 7
N_BOOT = 10_000
N_PARTS = 5
SENSIBILITE_CIBLE = 0.90        # QUESTION-07.md section 5, H2
SEUIL_P = 0.05

# Seuils de decision, fixes dans QUESTION-07.md section 5 et nulle part ailleurs.
H1_HAUT, H1_BAS = 0.70, 0.60
H2_SENSIBILITE, H2_PART = 0.80, 0.50
H4_SENSIBILITE = 0.80

POP = DATA / "msigdb05" / "population05.json"
SORTIE = OUT / "regle07.json"


# --------------------------------------------------------------------------
# W, et les fonctions que le banc d'essai eprouve
# --------------------------------------------------------------------------

def w_d_une_liste(bin_ids: np.ndarray, idx: np.ndarray) -> float:
    """W(L, t) = (1/2) * somme_b |n_b/k - 1/B|, pour une liste dans un tissu.

    `bin_ids` : la classe d'abondance de chaque gene de l'univers, dans ce
    tissu. `idx` : les indices des genes de la liste dans cet univers.
    B est le nombre de classes OCCUPEES PAR LA LISTE, parce que c'est sur
    celles-la que `scanpy` itere.
    """
    k = len(idx)
    if k == 0:
        die("W demande sur une liste vide : un garde-fou qui ne peut pas "
            "verifier echoue, il ne renvoie pas 0")
    compte = np.bincount(bin_ids[idx], minlength=int(bin_ids.max()) + 1)
    occupees = int((compte > 0).sum())
    part_correcte = compte / k
    part_scanpy = (compte > 0) / occupees
    return float(0.5 * np.abs(part_correcte - part_scanpy).sum())


def classes_occupees(bin_ids: np.ndarray, idx: np.ndarray) -> int:
    """B : le nombre de classes d'abondance que la liste occupe."""
    return int(len(np.unique(bin_ids[idx])))


def auroc(y: np.ndarray, score: np.ndarray) -> float:
    """Aire sous la courbe ROC, par les rangs, egalites traitees a la moyenne.

    Renvoie nan quand une des deux classes est absente : sans positif ou sans
    negatif l'aire n'est pas definie, et renvoyer 0,5 serait une invention.
    """
    y = np.asarray(y).astype(bool)
    n1, n0 = int(y.sum()), int((~y).sum())
    if n1 == 0 or n0 == 0:
        return float("nan")
    rangs = pd.Series(score).rank(method="average").to_numpy()
    return float((rangs[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def seuil_par_sensibilite(w: np.ndarray, y: np.ndarray,
                          cible: float = SENSIBILITE_CIBLE) -> float:
    """Le plus GRAND W observe dont la sensibilite atteint au moins `cible`.

    Le plus grand, donc celui qui signale le moins a sensibilite donnee
    (QUESTION-07.md section 5). Les candidats sont les W observes. Si aucun
    seuil n'atteint la cible, on renvoie le plus petit W observe, qui signale
    tout : c'est la branche la plus genereuse, et elle sera visible dans la
    part signalee.
    """
    w = np.asarray(w, dtype=float)
    y = np.asarray(y).astype(bool)
    if not y.any():
        die("seuil demande sur une part d'apprentissage sans aucun positif : "
            "le decoupage par jeu de genes est a revoir")
    positifs = np.sort(w[y])
    # sensibilite au seuil s = part des positifs avec W >= s ; elle decroit
    # quand s monte. Le plus grand s acceptable est donc un quantile des
    # positifs : celui qui laisse au plus (1 - cible) des positifs en dessous.
    rang = int(np.floor((1.0 - cible) * len(positifs)))
    rang = min(rang, len(positifs) - 1)
    s = positifs[rang]
    candidats = np.unique(w[w <= s])
    return float(candidats.max()) if len(candidats) else float(w.min())


def sensibilite_et_part(w: np.ndarray, y: np.ndarray, seuil: float) -> tuple:
    """(sensibilite, part signalee) au seuil donne. nan si pas de positif."""
    w = np.asarray(w, dtype=float)
    y = np.asarray(y).astype(bool)
    signale = w >= seuil
    sens = float(signale[y].mean()) if y.any() else float("nan")
    return sens, float(signale.mean())


def verdict_borne_haute(ic: tuple, haut: float, bas: float) -> str:
    """Trois issues : au-dessus de `haut`, au-dessous de `bas`, sinon."""
    lo, hi = ic
    if lo > haut:
        return "atteinte"
    if hi < bas:
        return "rejetee"
    return "indeterminee"


def verdict_h2(ic_sens: tuple, ic_part: tuple) -> str:
    """H2 : il faut les DEUX. Signaler tout attrape tout et ne sert a rien."""
    sens_ok = ic_sens[0] > H2_SENSIBILITE
    part_ok = ic_part[1] < H2_PART
    if sens_ok and part_ok:
        return "atteinte"
    if ic_sens[1] < H2_SENSIBILITE or ic_part[0] > H2_PART:
        return "rejetee"
    return "indeterminee"


# --------------------------------------------------------------------------
# Reechantillonnage, groupe par jeu de genes et jamais par comparaison
# --------------------------------------------------------------------------

def ic_par_jeu(noms: np.ndarray, calcule, n_boot: int = N_BOOT,
               graine: int = GRAINE) -> tuple:
    """IC a 95 % par reechantillonnage des JEUX DE GENES.

    `noms` : le jeu de genes de chaque comparaison. `calcule(masque)` recoit
    les INDICES des comparaisons tirees et rend la statistique.
    """
    uniques = np.unique(noms)
    par_nom = {n: np.flatnonzero(noms == n) for n in uniques}
    rng = np.random.default_rng(graine)
    tirages = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        pris = rng.integers(0, len(uniques), len(uniques))
        idx = np.concatenate([par_nom[uniques[i]] for i in pris])
        tirages[b] = calcule(idx)
    fini = tirages[np.isfinite(tirages)]
    if len(fini) < n_boot // 2:
        die(f"{n_boot - len(fini)} tirages sur {n_boot} sans statistique "
            f"definie : l'IC ne veut rien dire, on s'arrete")
    return float(np.quantile(fini, 0.025)), float(np.quantile(fini, 0.975))


def parts_par_jeu(noms: np.ndarray, n_parts: int = N_PARTS,
                  graine: int = GRAINE) -> np.ndarray:
    """Numero de part de chaque comparaison, decoupe PAR JEU DE GENES."""
    uniques = np.unique(noms)
    rng = np.random.default_rng(graine)
    melange = rng.permutation(len(uniques))
    part_du_nom = {uniques[melange[i]]: i % n_parts for i in range(len(uniques))}
    return np.array([part_du_nom[n] for n in noms])


# --------------------------------------------------------------------------
# Donnees
# --------------------------------------------------------------------------

def listes_des_desaccords(pos: dict) -> list:
    """Les 160 jeux de genes de l'analyse 05 : 40 par collection, dans l'ordre."""
    ech = json.loads((OUT / "echantillon05.json").read_text(encoding="utf-8"))
    if not POP.exists():
        die(f"{POP} absent : lancer scripts/msigdb05.py --phase population")
    pop = {x["nom"]: x for x in
           json.loads(POP.read_text(encoding="utf-8"))["listes"]}
    n = int(ech["regle_desaccords"].split()[1])
    retenues = []
    for col, noms in ech["echantillon"].items():
        for nom in noms[:n]:
            x = pop[nom]
            retenues.append({"nom": nom, "collection": col,
                             "idx": np.array([pos[g] for g in x["genes"]]),
                             "k": x["k"]})
    return retenues


def table_bulk() -> pd.DataFrame:
    """Une ligne par comparaison : W, B, k, et les deux etiquettes."""
    _, slugs, _, _, commun, pos, bins_mat, _ = S4.univers_et_tissus()
    listes = listes_des_desaccords(pos)

    lignes = []
    for x in listes:
        for i, slug in enumerate(slugs):
            b = bins_mat[i]
            lignes.append({
                "liste": x["nom"], "collection": x["collection"], "k": x["k"],
                "tissu": slug,
                "W": w_d_une_liste(b, x["idx"]),
                "classes_occupees": classes_occupees(b, x["idx"]),
            })
    structure = pd.DataFrame(lignes)

    p = pd.read_csv(OUT / "p_par_tissu05.csv")
    fusion = structure.merge(p, on=["liste", "collection", "k", "tissu"],
                             how="inner", validate="one_to_one")
    if len(fusion) != len(p):
        die(f"la fusion rend {len(fusion)} lignes pour {len(p)} mesures : une "
            f"comparaison mesuree par l'analyse 05 n'a pas de structure, on "
            f"s'arrete")
    # Les comparaisons sans mesure sont celles ou l'analyse 05 n'a pas pu
    # construire de nul apparie : une classe du nul manquait de genes. Elles
    # sont comptees et NOMMEES, jamais oubliees -- et leur motif vient du
    # fichier de l'analyse 05, pas d'une supposition d'ici.
    manquantes = structure.merge(p[["liste", "tissu"]].assign(_m=1),
                                 on=["liste", "tissu"], how="left")
    manquantes = manquantes[manquantes["_m"].isna()]
    sans_mesure = []
    for r in manquantes.itertuples():
        f = OUT / "msigdb05_par_liste" / f"desaccords_{r.liste}.json"
        motif = "fichier de l'analyse 05 absent"
        if f.exists():
            d = json.loads(f.read_text(encoding="utf-8"))
            motif = d.get("tissus_sans_nul_apparie", {}).get(r.tissu, motif)
        sans_mesure.append({"liste": r.liste, "tissu": r.tissu,
                            "W": float(r.W), "motif": motif})
    fusion.attrs["sans_mesure"] = sans_mesure

    fusion["Y1"] = ((fusion["scanpy_p_apparie"] < SEUIL_P)
                    != (fusion["corrige_p_apparie"] < SEUIL_P))
    fusion["Y2"] = ((fusion["scanpy_p_apparie"] < SEUIL_P)
                    != (fusion["scanpy_p_uniforme"] < SEUIL_P))
    return fusion


def table_cellules_uniques() -> pd.DataFrame:
    """Les 960 comparaisons de l'analyse 06, avec leur W par unite."""
    dossier = OUT.parent / "sc06"
    unites = {}
    for f in sorted((dossier / "unites").glob("*.npz")):
        z = np.load(f, allow_pickle=True)
        genes = [str(g) for g in z["genes"]]
        unites[f.stem] = (np.asarray(z["bins"]), {g: i for i, g in enumerate(genes)})
    if not unites:
        die(f"aucune unite sous {dossier / 'unites'} : relancer l'analyse 06")

    pop = {x["nom"]: x for x in
           json.loads(POP.read_text(encoding="utf-8"))["listes"]}
    lignes, ignorees = [], []
    for f in sorted((dossier / "par_unite_de_travail").glob("desaccords_*.json")):
        d = json.loads(f.read_text(encoding="utf-8"))
        nom = d["nom"]
        if nom not in pop:
            die(f"{nom} mesure par l'analyse 06 mais absent de "
                f"population05.json : sa liste de genes est introuvable, "
                f"donc son W aussi, et on ne devine pas")
        genes = pop[nom]["genes"]
        for v in d["par_unite"]:
            unite = v["unite"]
            cle = unite.replace(" ", "_").replace("/", "_")
            if cle not in unites:
                ignorees.append({"liste": nom, "unite": unite,
                                 "motif": "matrice de l'unite non retrouvee "
                                          "sous results/sc06/unites"})
                continue
            bin_ids, pos_u = unites[cle]
            idx = np.array([pos_u[g] for g in genes if g in pos_u])
            if len(idx) == 0:
                ignorees.append({"liste": nom, "unite": unite,
                                 "motif": "aucun gene de la liste dans "
                                          "l'univers de cette unite"})
                continue
            lignes.append({
                "liste": nom, "unite": unite, "k": int(len(idx)),
                "W": w_d_une_liste(bin_ids, idx),
                "classes_occupees": classes_occupees(bin_ids, idx),
                "scanpy_p_apparie": v["A_scanpy_bin__p_apparie"],
                "corrige_p_apparie": v["B_pr4373_gene__p_apparie"],
            })
    t = pd.DataFrame(lignes)
    if t.empty:
        die("aucune comparaison de cellules uniques reconstruite : H4 ne peut "
            "pas etre jugee, et un garde-fou ne passe pas en silence")
    t["Y1"] = ((t["scanpy_p_apparie"] < SEUIL_P)
               != (t["corrige_p_apparie"] < SEUIL_P))
    t.attrs["ignorees"] = ignorees
    return t


# --------------------------------------------------------------------------

def main() -> int:
    t0 = time.perf_counter()
    bulk = table_bulk()
    noms = bulk["liste"].to_numpy()
    w = bulk["W"].to_numpy()
    k = bulk["k"].to_numpy(dtype=float)
    sortie = {"nature": "analyse 07 ; regles de QUESTION-07.md",
              "graine": GRAINE, "n_boot": N_BOOT, "n_parts": N_PARTS,
              "n_comparaisons": int(len(bulk)),
              "n_jeux": int(bulk["liste"].nunique()),
              "n_tissus": int(bulk["tissu"].nunique()),
              "comparaisons_sans_mesure": bulk.attrs.get("sans_mesure", [])}

    for etiq in ("Y1", "Y2"):
        y = bulk[etiq].to_numpy()
        bloc = {"n_positifs": int(y.sum()),
                "part_positifs": float(y.mean()),
                "auroc_W": auroc(y, w),
                "auroc_k": auroc(y, k),
                "auroc_W_moins_k": auroc(y, w) - auroc(y, k)}
        bloc["ic95_auroc_W"] = list(ic_par_jeu(
            noms, lambda i, y=y: auroc(y[i], w[i])))
        bloc["ic95_auroc_W_moins_k"] = list(ic_par_jeu(
            noms, lambda i, y=y: auroc(y[i], w[i]) - auroc(y[i], k[i])))

        # H2 : cinq parts, seuil appris sur quatre, mesure sur la cinquieme
        parts = parts_par_jeu(noms)
        seuils, hors = {}, np.zeros(len(bulk), dtype=float)
        for p in range(N_PARTS):
            app, test = parts != p, parts == p
            s = seuil_par_sensibilite(w[app], y[app])
            seuils[str(p)] = s
            hors[test] = s
        signale = w >= hors
        bloc["seuils_par_part"] = seuils
        bloc["sensibilite_hors_part"] = (float(signale[y].mean())
                                         if y.any() else float("nan"))
        bloc["part_signalee_hors_part"] = float(signale.mean())
        bloc["ic95_sensibilite"] = list(ic_par_jeu(
            noms, lambda i, y=y, s=signale: (s[i][y[i]].mean()
                                             if y[i].any() else float("nan"))))
        bloc["ic95_part_signalee"] = list(ic_par_jeu(
            noms, lambda i, s=signale: s[i].mean()))
        bloc["seuil_sur_tout"] = seuil_par_sensibilite(w, y)
        sortie[etiq] = bloc

    y1 = bulk["Y1"].to_numpy()
    sortie["H1"] = {"statistique": "AUROC de W pour Y1",
                    "valeur": sortie["Y1"]["auroc_W"],
                    "ic95": sortie["Y1"]["ic95_auroc_W"],
                    "verdict": verdict_borne_haute(
                        tuple(sortie["Y1"]["ic95_auroc_W"]), H1_HAUT, H1_BAS)}
    sortie["H2"] = {"statistique": "sensibilite et part signalee hors part",
                    "sensibilite": sortie["Y1"]["sensibilite_hors_part"],
                    "ic95_sensibilite": sortie["Y1"]["ic95_sensibilite"],
                    "part_signalee": sortie["Y1"]["part_signalee_hors_part"],
                    "ic95_part_signalee": sortie["Y1"]["ic95_part_signalee"],
                    "verdict": verdict_h2(
                        tuple(sortie["Y1"]["ic95_sensibilite"]),
                        tuple(sortie["Y1"]["ic95_part_signalee"]))}
    sortie["H3"] = {"statistique": "AUROC(W) - AUROC(k) pour Y1",
                    "valeur": sortie["Y1"]["auroc_W_moins_k"],
                    "ic95": sortie["Y1"]["ic95_auroc_W_moins_k"],
                    "verdict": verdict_borne_haute(
                        tuple(sortie["Y1"]["ic95_auroc_W_moins_k"]), 0.0, 0.0)}

    # H4 : le seuil appris sur TOUT le bulk, applique tel quel aux cellules uniques
    sc = table_cellules_uniques()
    s_etoile = sortie["Y1"]["seuil_sur_tout"]
    w_min, w_max = float(w.min()), float(w.max())
    dans = (sc["W"] >= w_min) & (sc["W"] <= w_max)
    ecartees = sc[~dans]
    jugeables = sc[dans]
    sens_sc, part_sc = sensibilite_et_part(
        jugeables["W"].to_numpy(), jugeables["Y1"].to_numpy(), s_etoile)
    ic_sc = ic_par_jeu(
        jugeables["liste"].to_numpy(),
        lambda i, jw=jugeables["W"].to_numpy(), jy=jugeables["Y1"].to_numpy():
            (jw[i] >= s_etoile)[jy[i]].mean() if jy[i].any() else float("nan"))
    sortie["H4"] = {
        "seuil_bulk": s_etoile,
        "plage_W_bulk": [w_min, w_max],
        "n_comparaisons": int(len(sc)),
        "comparaisons_ignorees": sc.attrs.get("ignorees", []),
        "n_jugeables": int(len(jugeables)),
        "n_hors_plage_de_W": int(len(ecartees)),
        "hors_plage": sorted({f"{r.liste} / {r.unite}"
                              for r in ecartees.itertuples()}),
        "n_positifs": int(jugeables["Y1"].sum()),
        "sensibilite": sens_sc,
        "ic95_sensibilite": list(ic_sc),
        "part_signalee": part_sc,
        "attente_declaree": "rejetee (QUESTION-07.md section 2)",
        "verdict": verdict_borne_haute(ic_sc, H4_SENSIBILITE, H4_SENSIBILITE),
    }

    # Modele a deux variables, PUBLIE SANS VERDICT (QUESTION-07.md, H3). Mesure
    # hors part, avec le meme decoupage par jeu de genes : un ajustement juge
    # sur ses propres donnees se flatte toujours.
    from sklearn.linear_model import LogisticRegression
    parts1 = parts_par_jeu(noms)
    X = np.column_stack([w, np.log(k)])
    p_hors = np.empty(len(bulk), dtype=float)
    for p in range(N_PARTS):
        app, test = parts1 != p, parts1 == p
        mod = LogisticRegression(max_iter=1000).fit(X[app], y1[app])
        p_hors[test] = mod.predict_proba(X[test])[:, 1]
    auroc_deux = auroc(y1, p_hors)

    sortie["descriptif_sans_verdict"] = {
        "auroc_classes_occupees_Y1": auroc(
            y1, bulk["classes_occupees"].to_numpy(dtype=float)),
        "auroc_modele_W_et_log_k_hors_part_Y1": auroc_deux,
        "ic95_auroc_modele_hors_part": list(ic_par_jeu(
            noms, lambda i: auroc(y1[i], p_hors[i]))),
        "note_modele": ("ajuste sur quatre cinquiemes des jeux de genes et "
                        "evalue sur le cinquieme restant, meme decoupage que "
                        "H2 ; publie sans verdict, le dossier promettait un "
                        "seuil lisible et non un ajustement"),
        "W_quantiles": {str(q): float(np.quantile(w, q))
                        for q in (0, 0.05, 0.25, 0.5, 0.75, 0.95, 1)},
        "classes_occupees_quantiles": {
            str(q): float(np.quantile(bulk["classes_occupees"], q))
            for q in (0, 0.5, 1)},
        "par_collection": {
            col: {"n_comparaisons": int(len(g)),
                  "n_positifs_Y1": int(g["Y1"].sum()),
                  "auroc_W_Y1": auroc(g["Y1"].to_numpy(), g["W"].to_numpy())}
            for col, g in bulk.groupby("collection")},
        "part_marginale_des_positifs": float(np.mean(
            np.minimum(np.abs(bulk.loc[y1, "scanpy_p_apparie"] - SEUIL_P),
                       np.abs(bulk.loc[y1, "corrige_p_apparie"] - SEUIL_P))
            < 0.01)) if y1.any() else float("nan"),
        "cellules_uniques": {
            "n_comparaisons": int(len(sc)),
            "n_positifs_Y1": int(sc["Y1"].sum()),
            "W_median": float(sc["W"].median()),
            "W_median_bulk": float(np.median(w)),
        },
    }
    sortie["secondes"] = round(time.perf_counter() - t0, 1)

    SORTIE.write_text(json.dumps(sortie, indent=1, ensure_ascii=False),
                      encoding="utf-8")
    bulk.to_csv(OUT / "comparaisons07.csv", index=False)
    for h in ("H1", "H2", "H3", "H4"):
        print(f"{h} : {sortie[h]['verdict']}")
    print(f"ecrit {SORTIE.name} en {sortie['secondes']} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
