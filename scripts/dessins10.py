"""Analyse 10 : ce que donnent quatre ponderations de temoins sur les memes donnees.

QUESTION-10.md. Quatre facons de constituer un fond APPARIE SUR L'ABONDANCE,
mesurees sur les memes matrices et les memes listes :

  bin      `scanpy.tl.score_genes` : un groupe de temoins par CLASSE occupee
  gene     PR scverse/scanpy#4373 `ctrl_per_gene` : un groupe par GENE
  seurat   `Seurat::AddModuleScore` : un groupe par gene, mis en commun et dedup.
  pegasus  `pegasus.calc_signature_score` : AUCUN tirage, le fond d'une classe
           est la moyenne sur TOUS ses genes, appliquee GENE PAR GENE

Les trois premieres sont IMPORTEES de `ctrlvariants.control_weights`
(variantes "bin", "gene", "seurat") et non recopiees. La quatrieme est une
REIMPLEMENTATION DE LA LOGIQUE DE `pegasus`, ecrite ici, et NON son code : voir
`scores_pegasus` pour les lignes de source citees.

Les outils de classe D de l'audit -- `UCell`, `AUCell`, `singscore` -- sont hors
perimetre : ils ne constituent aucun ensemble de temoins, donc la question de la
ponderation d'un fond apparie ne se pose pas pour eux. Ce n'est pas un merite
qu'on leur attribue, et ce fichier ne compare aucune qualite de logiciel.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/dessins10.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import hashlib
import json
import time

import numpy as np
import pandas as pd
from scipy.stats import rankdata

import ctrlvariants as CV
import permnull
from common import die
from regle07 import classes_occupees, w_d_une_liste

ROOT = _Path(__file__).resolve().parent.parent
CACHE = ROOT / "results" / "sc06" / "unites"
GTEX_OUT = ROOT / "results" / "gtex"
POP = ROOT / "data" / "msigdb05" / "population05.json"
QUESTION = ROOT / "QUESTION-10.md"
SORTIE = ROOT / "results" / "dessins10.json"

# --------------------------------------------------------------- QUESTION-10
# Recopie des reglages du pre-enregistrement. Tout ecart entre ce fichier et
# QUESTION-10.md est un bug, pas une mise a jour.
GRAINE = 10
GRAINE_A, GRAINE_B = 101, 102   # les deux graines du controle de bruit
N_BOOT = 10_000
N_JEUX = 40                     # les 40 jeux de l'analyse 06, meme ordre
TAILLE_MIN, TAILLE_MAX = 30, 500
PART_ECARTEE_MAX = 0.05         # au-dela, l'analyse s'arrete

# Seuils de decision, fixes dans QUESTION-10.md section 5 et nulle part ailleurs.
H1_ATTEINTE, H1_REJET = 0.01, -0.01
H2_ATTEINTE, H2_REJET = 0.01, 0.0
H3_ATTEINTE, H3_REJET = 0.0, 0.0

# Reglages par defaut de chaque outil, repris sans modification de
# `calib_artefact04.PONDERATIONS` et `analyze_gtex_variants` pour les trois
# premiers, et du code de `pegasus` pour le quatrieme.
DESSINS = {
    "bin":     dict(variant="bin", ctrl_size=50, n_bins=25, exclude_set=True),
    "gene":    dict(variant="gene", ctrl_size=50, n_bins=25, exclude_set=True),
    "seurat":  dict(variant="seurat", ctrl_size=100, n_bins=24, exclude_set=False),
}
PEGASUS_N_BINS = 50             # defaut de `calc_signature_score`
TIRANTS = ("bin", "gene", "seurat")          # ceux qui tirent au sort
PAR_GENE = ("gene", "seurat", "pegasus")     # classe B de l'audit
PAIRES = [("bin", "gene"), ("bin", "seurat"), ("bin", "pegasus"),
          ("gene", "seurat"), ("gene", "pegasus"), ("seurat", "pegasus")]


# ==========================================================================
# 1. Le quatrieme dessin : la logique de `pegasus`, reimplementee
# ==========================================================================

def bins_pegasus(mean_vec: np.ndarray, n_bins: int = PEGASUS_N_BINS) -> np.ndarray:
    """Classes d'abondance de `pegasus` : des QUANTILES, et non des rangs.

    Reimplementation de la logique de
    `pegasuspy-1.10.2/pegasus/tools/signature_score.py`,
    `_check_and_calc_sig_background`, lignes 27 a 32 :

        bins = pd.qcut(mean_vec, n_bins)
        except ValueError: bins = pd.qcut(mean_vec, n_bins, duplicates="drop")

    Ce n'est pas le decoupage de `scanpy` (`rank // n_items`, cf.
    `permnull.scanpy_bins`) : c'est une difference de reglage entre les deux
    outils, declaree comme telle dans QUESTION-10.md.
    """
    if mean_vec.size <= n_bins:
        die(f"pegasus refuse n_bins={n_bins} >= {mean_vec.size} genes ; "
            "un garde-fou qui ne peut pas verifier echoue")
    try:
        cat = pd.qcut(mean_vec, n_bins)
    except ValueError:
        cat = pd.qcut(mean_vec, n_bins, duplicates="drop")
    return np.asarray(cat.codes, dtype=np.int64)


def fond_pegasus(xgc: np.ndarray, codes: np.ndarray,
                 standardize: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(centre, fond_moyen, fond_ecart_type) : le fond par classe, par cellule.

    Reimplementation de la logique de
    `pegasuspy-1.10.2/ext_modules/fast_utils.pyx`,
    `calc_sig_background_dense`, lignes 291 a 306 :

        cexpr = X[i, j] - mean_vec[j]
        sig_bkgm_view[i, codes[j]] += cexpr
        sig_bkgs_view[i, codes[j]] += cexpr * cexpr
        ...
        sig_bkgm_view[i, j] /= bin_count[j]
        estd = sqrt((sumsq - n * m * m) / (n - 1))   si bin_count > 1
        sig_bkgs_view[i, j] = estd if estd > 1e-4 else 1.0

    AUCUN TIRAGE : le fond d'une classe est la moyenne sur TOUS ses genes,
    genes de la liste compris -- `pegasus` ne les exclut pas. `xgc` est
    (genes, cellules), le centrage etant fait sur la moyenne par gene.
    """
    moy_gene = xgc.mean(axis=1)
    centre = xgc - moy_gene[:, None]
    n_classes = int(codes.max()) + 1
    n_cell = xgc.shape[1]
    fond_m = np.zeros((n_classes, n_cell), dtype=np.float64)
    fond_s = np.ones((n_classes, n_cell), dtype=np.float64)
    for b in range(n_classes):
        pos = np.flatnonzero(codes == b)
        nb = pos.size
        if nb == 0:
            die(f"classe d'abondance {b} vide : `pegasus` divise par "
                "bin_count, le fond serait indefini")
        bloc = centre[pos]
        m = bloc.sum(axis=0) / nb
        fond_m[b] = m
        if standardize:
            if nb > 1:
                var = (np.square(bloc).sum(axis=0) - nb * m * m) / (nb - 1)
                ecart = np.sqrt(np.maximum(var, 0.0))
            else:
                ecart = np.zeros(n_cell)
            fond_s[b] = np.where(ecart > 1e-4, ecart, 1.0)
    return centre, fond_m, fond_s


def scores_pegasus(xgc: np.ndarray, sig_idx: np.ndarray, codes: np.ndarray, *,
                   standardize: bool = True) -> np.ndarray:
    """(c, cellules) scores de `pegasus`, une ligne par liste de genes.

    REIMPLEMENTATION DE LA LOGIQUE DE `pegasus`, PAS SON CODE. La ligne de
    source qui fixe la regle est la ligne 65 de
    `pegasuspy-1.10.2/pegasus/tools/signature_score.py`, citee par la section 3
    du rapport 01 d'`audit-scoring` :

        data.obs[key] = ((X - data.var.loc[idx, "mean"].values
                          - data.obsm["sig_bkg_mean"][:, data.var["bins"].cat.codes[idx]])
                         / data.obsm["sig_bkg_std"][:, data.var["bins"].cat.codes[idx]]
                        ).mean(axis = 1).astype(np.float32)

    L'indexation `cat.codes[idx]` porte sur LES GENES DE LA LISTE, puis la
    moyenne est prise sur ces genes : une classe qui porte cinq genes de la
    liste voit son fond compter cinq fois. C'est ce point-la qui est mesure.
    """
    centre, fond_m, fond_s = fond_pegasus(xgc, codes, standardize)
    c, _ = sig_idx.shape
    out = np.empty((c, xgc.shape[1]), dtype=np.float64)
    for r in range(c):
        g = sig_idx[r]
        b = codes[g]
        out[r] = ((centre[g] - fond_m[b]) / fond_s[b]).mean(axis=0)
    return out


# ==========================================================================
# 2. Les trois dessins qui tirent au sort, importes et non recopies
# ==========================================================================

def scores_tirage(xgc: np.ndarray, sig_idx: np.ndarray, bin_ids: np.ndarray,
                  nom: str, graine: int) -> np.ndarray:
    """(c, cellules) scores d'un dessin a tirage, via `ctrlvariants`."""
    cfg = DESSINS[nom]
    rng = np.random.default_rng(graine)
    pools = CV.bin_pools(bin_ids)
    w = CV.control_weights(cfg["variant"], bin_ids, sig_idx, pools,
                           cfg["ctrl_size"], rng)
    return CV.scores_weighted(xgc, sig_idx, w, exclude_set=cfg["exclude_set"])


# ==========================================================================
# 3. L'accord entre deux dessins, et les fonctions de verdict
# ==========================================================================

def accord(s1: np.ndarray, s2: np.ndarray) -> float:
    """rho de Spearman entre deux vecteurs de scores par cellule.

    Sans echelle : `pegasus` rend un z, les trois autres une difference de
    moyennes, et les comparer en valeur n'aurait aucun sens. Renvoie nan quand
    un des deux vecteurs est constant -- jamais 0, qui serait une invention.
    """
    s1 = np.asarray(s1, dtype=np.float64)
    s2 = np.asarray(s2, dtype=np.float64)
    if s1.shape != s2.shape:
        die(f"accord entre vecteurs de tailles differentes : {s1.shape} et {s2.shape}")
    if np.ptp(s1) == 0 or np.ptp(s2) == 0:
        return float("nan")
    r1 = rankdata(s1).astype(np.float64)
    r2 = rankdata(s2).astype(np.float64)
    r1 -= r1.mean()
    r2 -= r2.mean()
    d = np.sqrt((r1 * r1).sum() * (r2 * r2).sum())
    if d == 0:
        return float("nan")
    return float((r1 * r2).sum() / d)


def verdict_borne(ic: tuple, seuil_atteinte: float, seuil_rejet: float) -> str:
    """Trois issues, et aucune autre.

    `atteinte`    l'IC est entierement au-dessus de `seuil_atteinte`
    `rejetee`     l'IC est entierement au-dessous de `seuil_rejet`
    `indeterminee` sinon

    Un IC qui porte un nan ARRETE : un garde-fou qui ne peut pas verifier
    echoue, il ne se rabat pas sur une issue plus facile.
    """
    bas, haut = float(ic[0]), float(ic[1])
    if not np.isfinite(bas) or not np.isfinite(haut):
        die(f"IC non fini : [{bas} ; {haut}] ; aucun verdict n'est rendu")
    if bas > haut:
        die(f"IC renverse : [{bas} ; {haut}]")
    if seuil_rejet > seuil_atteinte:
        die(f"seuils incoherents : rejet {seuil_rejet} > atteinte {seuil_atteinte}")
    if bas > seuil_atteinte:
        return "atteinte"
    if haut < seuil_rejet:
        return "rejetee"
    return "indeterminee"


def ic_par_jeu(noms: np.ndarray, stat, n_boot: int = N_BOOT,
               graine: int = GRAINE) -> tuple[float, float]:
    """IC a 95 % par reechantillonnage des JEUX DE GENES, jamais des couples.

    Une meme liste revient dans les 24 unites : reechantillonner les couples
    donnerait des intervalles faussement etroits. `stat` recoit les indices des
    couples du tirage et rend un scalaire.
    """
    noms = np.asarray(noms)
    uniques, inv = np.unique(noms, return_inverse=True)
    par_jeu = [np.flatnonzero(inv == j) for j in range(len(uniques))]
    rng = np.random.default_rng(graine)
    vals = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        tir = rng.integers(0, len(uniques), len(uniques))
        idx = np.concatenate([par_jeu[j] for j in tir])
        vals[b] = stat(idx)
    if not np.isfinite(vals).all():
        die("un replicat de reechantillonnage est non fini : l'IC serait faux")
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def mediane(valeurs: np.ndarray):
    """Mediane qui refuse les nan au lieu de les ignorer."""
    v = np.asarray(valeurs, dtype=np.float64)
    if v.size == 0:
        die("mediane d'un ensemble vide")
    if not np.isfinite(v).all():
        die(f"{int((~np.isfinite(v)).sum())} valeur(s) non finie(s) dans la "
            "mediane : elles doivent etre ecartees et nommees en amont")
    return float(np.median(v))


# -------------------------------------------------- les trois grandeurs d'interet

def delta_h1(a: dict) -> float:
    """H1 : `pegasus`, qui ne tire rien, se range-t-il du cote du tirage par gene ?"""
    return float(a[cle("gene", "pegasus")] - a[cle("bin", "pegasus")])


def delta_h2(a: dict, bruit: dict) -> float:
    """H2 : l'ecart entre les deux ponderations depasse-t-il le bruit du tirage ?"""
    return float((bruit["bin"] + bruit["gene"]) / 2 - a[cle("bin", "gene")])


def delta_h3(a: dict) -> float:
    """H3 : les trois ponderations par gene se regroupent-elles ?

    Pour chaque dessin `d` de la classe B, `a_in` est son accord moyen avec les
    deux autres de la classe B, `a_out` son accord avec la ponderation par
    classe. On prend le MINIMUM sur les trois : la prediction de l'audit porte
    sur les trois, pas sur le meilleur.
    """
    ecarts = []
    for d in PAR_GENE:
        autres = [x for x in PAR_GENE if x != d]
        a_in = np.mean([a[cle(d, x)] for x in autres])
        ecarts.append(a_in - a[cle("bin", d)])
    return float(min(ecarts))


def cle(d1: str, d2: str) -> str:
    """Nom canonique d'une paire de dessins, ordre indifferent."""
    return "__".join(sorted((d1, d2)))


# ==========================================================================
# 4. La mesure
# ==========================================================================

def lit(p: _Path):
    if not p.exists():
        die(f"{p} absent")
    return json.loads(p.read_text(encoding="utf-8"))


def empreinte_question() -> str:
    """sha256 de QUESTION-10.md : ce qui faisait regle au moment de la mesure.

    Le pre-enregistrement est ecrit avant tout calcul ; l'agent n'ayant pas le
    droit de commiter, c'est cette empreinte, relue par le verificateur, qui
    atteste que les seuils n'ont pas bouge entre la mesure et le rapport.
    """
    if not QUESTION.exists():
        die("QUESTION-10.md absent : aucune mesure ne se lance avant son "
            "pre-enregistrement")
    return hashlib.sha256(QUESTION.read_bytes()).hexdigest()[:16]


def jeux_de_genes(pos: dict) -> tuple[list, list]:
    """Les 40 jeux de l'analyse 06, meme source, meme ordre, aucune selection neuve."""
    pop = lit(POP)
    ech = lit(GTEX_OUT / "echantillon05.json")["echantillon"]
    par_nom = {x["nom"]: x for x in pop["listes"]}
    cols = sorted(ech)
    ordre = [ech[c][i] for i in range(max(len(ech[c]) for c in cols))
             for c in cols if i < len(ech[c])]
    retenus, ecartes = [], []
    for nom in ordre:
        if len(retenus) == N_JEUX:
            break
        src = par_nom[nom]
        g = sorted(x for x in src["genes"] if x in pos)
        fiche = {"nom": nom, "collection": src["collection"], "k": len(g)}
        if not (TAILLE_MIN <= len(g) <= TAILLE_MAX):
            fiche["motif_exclusion"] = (
                f"{len(g)} genes dans l'univers cellules uniques, hors de "
                f"{TAILLE_MIN}-{TAILLE_MAX} (regle d'inclusion de l'analyse 05)")
            ecartes.append(fiche)
            continue
        fiche["genes"] = g
        retenus.append(fiche)
    if len(retenus) != N_JEUX:
        die(f"{len(retenus)} jeux retenus au lieu de {N_JEUX}")
    return retenus, ecartes


def mesure_une_unite(nom: str, jeux: list) -> list:
    """Les dix accords de chaque couple (jeu, unite), pour une unite."""
    z = np.load(CACHE / f"{nom}.npz", allow_pickle=True)
    xgc = np.ascontiguousarray(z["x"].T.astype(np.float64))     # (genes, cellules)
    genes = z["genes"].tolist()
    pos = {g: i for i, g in enumerate(genes)}
    moy = xgc.mean(axis=1)

    # Les listes n'ont pas la meme taille : on traite chaque liste seule, pour
    # ne pas avoir a tronquer ni a completer une matrice (c, k).
    bins_par_dessin = {d: permnull.scanpy_bins(moy, DESSINS[d]["n_bins"])
                       for d in TIRANTS}
    codes_peg = bins_pegasus(moy, PEGASUS_N_BINS)
    codes_peg_reglages_scanpy = permnull.scanpy_bins(moy, 25)

    lignes = []
    for j in jeux:
        idx = np.array([[pos[g] for g in j["genes"]]], dtype=np.int64)
        sc = {}
        for d in TIRANTS:
            sc[(d, "A")] = scores_tirage(xgc, idx, bins_par_dessin[d], d, GRAINE_A)[0]
            sc[(d, "B")] = scores_tirage(xgc, idx, bins_par_dessin[d], d, GRAINE_B)[0]
        sc[("pegasus", "A")] = scores_pegasus(xgc, idx, codes_peg)[0]
        sc[("pegasus", "B")] = sc[("pegasus", "A")]   # deterministe : aucun tirage
        sc[("pegasus_reglages_scanpy", "A")] = scores_pegasus(
            xgc, idx, codes_peg_reglages_scanpy, standardize=False)[0]

        a = {cle(d1, d2): accord(sc[(d1, "A")], sc[(d2, "A")])
             for d1, d2 in PAIRES}
        bruit = {d: accord(sc[(d, "A")], sc[(d, "B")])
                 for d in (*TIRANTS, "pegasus")}
        hors = {f"pegasus_reglages_scanpy__{d}":
                accord(sc[("pegasus_reglages_scanpy", "A")], sc[(d, "A")])
                for d in ("bin", "gene", "pegasus")}

        lignes.append({
            "unite": nom, "jeu": j["nom"], "collection": j["collection"],
            "k": len(j["genes"]),
            "W": w_d_une_liste(bins_par_dessin["bin"], idx[0]),
            "classes_occupees": classes_occupees(bins_par_dessin["bin"], idx[0]),
            "accords": a, "bruit": bruit, "hors_verdict": hors,
        })
    del xgc
    return lignes


def main() -> int:
    t0 = time.time()
    emp = empreinte_question()
    noms = sorted(p.stem for p in CACHE.glob("*.npz"))
    if not noms:
        die(f"aucune unite dans {CACHE}")
    z0 = np.load(CACHE / f"{noms[0]}.npz", allow_pickle=True)
    pos0 = {g: i for i, g in enumerate(z0["genes"].tolist())}
    jeux, ecartes = jeux_de_genes(pos0)
    print(f"{len(noms)} unites x {len(jeux)} jeux = {len(noms) * len(jeux)} couples")

    lignes = []
    for i, nom in enumerate(noms, 1):
        t = time.time()
        lignes += mesure_une_unite(nom, jeux)
        print(f"  [{i:>2}/{len(noms)}] {nom:<52} {time.time() - t:5.1f} s",
              flush=True)

    # --- couples dont un accord est indefini : ecartes, comptes et nommes
    def complet(l):
        return all(np.isfinite(v) for v in (*l["accords"].values(),
                                            *l["bruit"].values(),
                                            *l["hors_verdict"].values()))
    sans_accord = [{"unite": l["unite"], "jeu": l["jeu"],
                    "motif": "au moins un des dix accords est indefini "
                             "(vecteur de scores constant)"}
                   for l in lignes if not complet(l)]
    gardes = [l for l in lignes if complet(l)]
    part = len(sans_accord) / len(lignes)
    if part > PART_ECARTEE_MAX:
        die(f"{part:.1%} des couples sans accord defini, au-dela de "
            f"{PART_ECARTEE_MAX:.0%} : l'analyse s'arrete (QUESTION-10 sect. 3)")

    noms_jeux = np.array([l["jeu"] for l in gardes])
    A = {k: np.array([l["accords"][k] for l in gardes]) for k in
         (cle(d1, d2) for d1, d2 in PAIRES)}
    BR = {d: np.array([l["bruit"][d] for l in gardes])
          for d in (*TIRANTS, "pegasus")}
    HV = {k: np.array([l["hors_verdict"][k] for l in gardes])
          for k in gardes[0]["hors_verdict"]}

    def par_couple(f):
        return np.array([f({k: l["accords"][k] for k in l["accords"]},
                           l["bruit"]) for l in gardes])

    d1 = par_couple(lambda a, b: delta_h1(a))
    d2 = par_couple(lambda a, b: delta_h2(a, b))
    d3 = par_couple(lambda a, b: delta_h3(a))

    res = {}
    for nom_h, serie, sa, sr in (("H1", d1, H1_ATTEINTE, H1_REJET),
                                 ("H2", d2, H2_ATTEINTE, H2_REJET),
                                 ("H3", d3, H3_ATTEINTE, H3_REJET)):
        ic = ic_par_jeu(noms_jeux, lambda i, s=serie: float(np.median(s[i])))
        res[nom_h] = {"valeur": mediane(serie), "ic": list(ic),
                      "seuil_atteinte": sa, "seuil_rejet": sr,
                      "verdict": verdict_borne(ic, sa, sr),
                      "part_positive": float((serie > 0).mean())}
        print(f"  {nom_h} : mediane {res[nom_h]['valeur']:+.4f} "
              f"IC [{ic[0]:+.4f} ; {ic[1]:+.4f}] -> {res[nom_h]['verdict']}")

    sortie = {
        "empreinte_question": emp,
        "graine": GRAINE, "graines_bruit": [GRAINE_A, GRAINE_B],
        "n_boot": N_BOOT,
        "dessins": {**{d: DESSINS[d] for d in TIRANTS},
                    "pegasus": {"variant": "pegasus", "n_bins": PEGASUS_N_BINS,
                                "decoupage": "quantiles (pd.qcut)",
                                "tirage": "aucun", "standardize": True,
                                "exclude_set": False}},
        "unites": noms, "n_unites": len(noms),
        "jeux": [{k: v for k, v in j.items() if k != "genes"} for j in jeux],
        "n_jeux": len(jeux), "n_couples": len(lignes),
        "n_couples_retenus": len(gardes),
        "couples_sans_accord": sans_accord,
        "jeux_ecartes": ecartes,
        "accords": {k: {"mediane": mediane(v), "min": float(v.min()),
                        "max": float(v.max())} for k, v in A.items()},
        "bruit": {k: {"mediane": mediane(v), "min": float(v.min()),
                      "max": float(v.max())} for k, v in BR.items()},
        "hors_verdict": {k: {"mediane": mediane(v), "min": float(v.min()),
                             "max": float(v.max())} for k, v in HV.items()},
        "H1": res["H1"], "H2": res["H2"], "H3": res["H3"],
        # Le detail de H3 : lequel des trois dessins de la classe B fait
        # tomber le minimum. Publie sans verdict, le verdict portant sur le
        # minimum et sur lui seul.
        "H3_par_dessin": {
            d: mediane(np.array([
                float(np.mean([l["accords"][cle(d, x)]
                               for x in PAR_GENE if x != d])
                      - l["accords"][cle("bin", d)]) for l in gardes]))
            for d in PAR_GENE},
        # Le detail de H2 : sur quelle part des couples le changement de
        # ponderation deplace-t-il MOINS le score que ne le fait le hasard du
        # tirage de `scanpy` avec une autre graine. Publie sans verdict.
        "H2_part_sous_son_propre_bruit": float(np.mean(
            [l["accords"][cle("bin", "gene")] > l["bruit"]["bin"]
             for l in gardes])),
        "par_unite": [{"unite": u,
                       "accord_bin_gene": mediane(np.array(
                           [l["accords"][cle("bin", "gene")]
                            for l in gardes if l["unite"] == u])),
                       "accord_gene_pegasus": mediane(np.array(
                           [l["accords"][cle("gene", "pegasus")]
                            for l in gardes if l["unite"] == u])),
                       "accord_bin_pegasus": mediane(np.array(
                           [l["accords"][cle("bin", "pegasus")]
                            for l in gardes if l["unite"] == u]))}
                      for u in noms],
        "W": {"mediane": mediane(np.array([l["W"] for l in gardes])),
              "min": float(min(l["W"] for l in gardes)),
              "max": float(max(l["W"] for l in gardes))},
        "duree_s": round(time.time() - t0, 1),
    }
    SORTIE.parent.mkdir(parents=True, exist_ok=True)
    SORTIE.write_text(json.dumps(sortie, indent=1, ensure_ascii=False),
                      encoding="utf-8")
    print(f"ecrit : {SORTIE.name} ({sortie['duree_s']} s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
