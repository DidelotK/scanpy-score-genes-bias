"""Analyse 09 : calibrer W DANS le regime cellules uniques, au lieu d'importer
les seuils du bulk.

QUESTION-09.md. L'analyse 06 a rejete S5 : la relation log(Delta) ~ 1 + W +
log(k) ajustee sur 397 listes bulk predit mal le Delta des memes jeux de genes
mesure sur cellules uniques (rapport median observe/predit 0,219 pour une bande
[0,75 ; 1,333]). Le rapport 06 s'arrete la et appelle une calibration propre.
Ce fichier la fait : il reajuste la relation DANS le regime, hors echantillon,
et mesure ce que cette recalibration repare et ce qu'elle ne repare pas.

Rien n'est recalcule de lourd : les 24 unites de travail, leurs classes
d'abondance et les Delta par unite sont lus dans le cache de l'analyse 06. La
seule nouveaute calculee ici est la distribution de reference de W aux TAILLES
REELLEMENT OBSERVEES des jeux de genes (la grille 06 n'en a que cinq), et les
ajustements hors echantillon.

Ce qui est IMPORTE et non recopie :
  - `calib_structure04.w_des_listes`  : W d'une liste dans une matrice ;
  - `test_h1_04.partielle`            : Spearman partiel W/Delta a taille controlee,
                                        la statistique meme de K3 (bulk) ;
  - `sc06.verdict_s5`                 : la regle de bande [0,75 ; 1,333], celle
                                        qui a rejete S5. C2 et C4 la reemploient
                                        telle quelle pour que la comparaison avec
                                        l'import du bulk soit directe ;
  - `sc06.ic`, `sc06.lit`, `sc06.ecrit`, `sc06.CACHE`, `sc06.CKPT`.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/regle09.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import json
import time

import numpy as np

import sc06 as S
from calib_structure04 import w_des_listes
from common import DATA, die
from test_h1_04 import partielle

ROOT = _Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "sc09"
SORTIE = OUT / "regle09.json"
POP = DATA / "msigdb05" / "population05.json"

# ----------------------------------------------------------- QUESTION-09.md
# Recopie des regles. Tout ecart entre ce fichier et le pre-enregistrement est
# un bug, pas une mise a jour.
GRAINE = 9
N_BOOT = 10_000
N_PARTS = 5                      # parts du decoupage, par JEU DE GENES
N_LISTES_REFERENCE = 2000        # listes uniformes par (unite, taille)
QUANTILES_REFERENCE = (0.05, 0.25, 0.50, 0.75, 0.95)
TOLERANCE_REPRISE = 0.02         # ecart max tolere au W median de structure06.json

# Seuils de decision, fixes dans QUESTION-09.md section 5 et nulle part ailleurs.
C1_HAUT, C1_BAS = 0.30, 0.10     # Spearman partiel de W avec Delta, en regime
C3_RIEN = 0.0                    # C3 : gain de la recalibration sur l'import
N_MIN_JEUX_PAR_UNITE = 10        # C4 : une unite en-deca n'est pas jugee
N_MIN_UNITES = 15                # C4 : moins d'unites jugeables -> indeterminee
# La bande d'equivalence et le nombre minimal de jeux jugeables ne sont PAS
# redefinis ici : ce sont ceux de S5, importes, pour que « recalibre » et
# « importe du bulk » soient juges a la meme aune.
BANDE_BAS, BANDE_HAUT = S.S5_BAS, S.S5_HAUT
N_MIN_JUGEABLES = S.S5_N_MIN


# --------------------------------------------------------------------------
# W : la quantite du depot, et une SECONDE voie de calcul que le banc confronte
# --------------------------------------------------------------------------

def w_des_comptes(compte: np.ndarray) -> np.ndarray:
    """W a partir des comptes par classe d'abondance, et non des indices.

    `compte` : (..., n_classes), nombre de genes de la liste par classe.
    C'est la meme formule que `calib_structure04.w_des_listes`, prise par
    l'autre bout : on part du vecteur de comptes. Le banc exige que les deux
    voies coincident sur des listes tirees au hasard -- sans quoi la
    distribution de reference ci-dessous ne mesurerait pas la meme chose que
    le W des jeux de genes.
    """
    compte = np.asarray(compte, dtype=float)
    k = compte.sum(axis=-1, keepdims=True)
    if np.any(k == 0):
        die("W demande sur une liste vide : un garde-fou qui ne peut pas "
            "verifier echoue, il ne renvoie pas 0")
    occupees = (compte > 0).sum(axis=-1, keepdims=True)
    return 0.5 * np.abs(compte / k - (compte > 0) / occupees).sum(axis=-1)


def comptes_de_reference(bins: np.ndarray, k: int, rng: np.random.Generator,
                         n_listes: int = N_LISTES_REFERENCE) -> np.ndarray:
    """Comptes par classe de `n_listes` listes uniformes de taille k.

    Une liste uniforme de k genes tires SANS REMISE parmi les genes de la
    matrice donne des comptes par classe d'abondance qui suivent exactement une
    loi hypergeometrique multivariee de parametres (effectifs des classes, k).
    On tire donc les comptes directement : c'est la meme loi que le tirage de
    listes de `calib_structure04`, pour un cout sans commune mesure.

    Les comptes sont rendus plutot que W, pour que le banc puisse verifier la
    LOI elle-meme : un tirage avec remise donne presque le meme W quand k est
    petit devant le nombre de genes, et ne se distinguerait pas sur W seul,
    mais il peut mettre dans une classe plus de genes qu'elle n'en contient.
    """
    effectifs = np.bincount(bins, minlength=int(bins.max()) + 1)
    if k > effectifs.sum():
        die(f"taille {k} demandee dans une matrice de {effectifs.sum()} genes")
    return rng.multivariate_hypergeometric(effectifs, int(k), size=n_listes)


def reference_w(bins: np.ndarray, k: int, rng: np.random.Generator,
                n_listes: int = N_LISTES_REFERENCE) -> np.ndarray:
    """Distribution de W de `n_listes` listes uniformes de taille k dans l'unite."""
    return w_des_comptes(comptes_de_reference(bins, k, rng, n_listes))


def rang_quantile(reference: np.ndarray, w: float) -> float:
    """Part des listes uniformes dont le W est <= celui observe."""
    return float((np.asarray(reference) <= w).mean())


# --------------------------------------------------------------------------
# L'ajustement, identique de forme a celui de S5, et sa prediction
# --------------------------------------------------------------------------

def ajuste(w: np.ndarray, delta: np.ndarray, k: np.ndarray) -> np.ndarray:
    """log(Delta) ~ 1 + W + log(k), moindres carres. Delta doit etre > 0.

    Un Delta negatif ou nul n'a pas de logarithme : il est ECARTE en amont,
    compte et nomme. On ne le remplace pas par une petite valeur, et on ne
    bascule pas sur une regression sans log : ce serait un repli sur un critere
    plus faible.
    """
    w, delta, k = (np.asarray(x, dtype=float) for x in (w, delta, k))
    if len(w) < 3:
        die(f"ajustement demande sur {len(w)} points pour trois parametres")
    if np.any(delta <= 0):
        die("ajustement demande sur un Delta <= 0 : le filtre en amont a saute")
    X = np.column_stack([np.ones(len(w)), w, np.log(k)])
    coef, *_ = np.linalg.lstsq(X, np.log(delta), rcond=None)
    return coef


def r2(coef: np.ndarray, w: np.ndarray, delta: np.ndarray,
       k: np.ndarray) -> float:
    y = np.log(np.asarray(delta, dtype=float))
    return float(1 - np.var(y - np.log(predit(coef, w, k))) / np.var(y))


def predit(coef: np.ndarray, w: np.ndarray, k: np.ndarray) -> np.ndarray:
    """Delta predit, sur l'echelle d'origine."""
    w, k = (np.asarray(x, dtype=float) for x in (w, k))
    return np.exp(coef[0] + coef[1] * w + coef[2] * np.log(k))


# --------------------------------------------------------------------------
# Verdicts : trois issues partout, et aucune branche morte (banc_seuils09.py)
# --------------------------------------------------------------------------

def verdict_borne_haute(ic: tuple, haut: float, bas: float) -> str:
    """Au-dessus de `haut` : atteinte. Au-dessous de `bas` : rejetee. Sinon."""
    lo, hi = float(ic[0]), float(ic[1])
    if lo > haut:
        return "atteinte"
    if hi < bas:
        return "rejetee"
    return "indeterminee"


def verdict_c1(ic: tuple) -> str:
    """C1 : W garde-t-il, en regime, un lien avec Delta a taille controlee ?"""
    return verdict_borne_haute(ic, C1_HAUT, C1_BAS)


def verdict_c3(ic: tuple) -> str:
    """C3 : recalibrer fait-il mieux qu'importer ? Zero des deux cotes."""
    return verdict_borne_haute(ic, C3_RIEN, C3_RIEN)


def verdict_bande(ic: tuple, n: int, n_min: int = N_MIN_JUGEABLES) -> str:
    """C2 et C4 : la regle de bande de S5, IMPORTEE de sc06 et non recopiee.

    Elle juge un rapport observe/predit : `atteinte` si l'IC tient dans
    [0,75 ; 1,333], `rejetee` s'il est entierement hors de la bande,
    `indeterminee` sinon ou s'il reste moins de `n_min` elements jugeables.

    Le plancher d'effectif est le seul parametre qui change entre C2 (jeux de
    genes, plancher de S5) et C4 (unites, plancher declare en section 5) ; la
    bande, elle, ne change pas. On juge donc l'effectif ici, puis on passe la
    main a la fonction importee avec un effectif qu'elle accepte, pour que ce
    soit bien ELLE qui tranche la bande.
    """
    if int(n) < int(n_min):
        return "indeterminee"
    return str(S.verdict_s5(np.array(float(ic[0])), np.array(float(ic[1])),
                            np.array(N_MIN_JUGEABLES)))


# --------------------------------------------------------------------------
# Reechantillonnage : par GROUPE (jeu de genes, ou unite), jamais par couple
# --------------------------------------------------------------------------

def ic_par_groupe(noms: np.ndarray, calcule, n_boot: int = N_BOOT,
                  graine: int = GRAINE) -> tuple:
    """IC a 95 % par reechantillonnage des GROUPES.

    `noms` : le groupe de chaque observation (le jeu de genes, ou l'unite).
    `calcule(indices)` recoit les INDICES des observations tirees et rend la
    statistique. Tirer les observations au lieu des groupes fabriquerait des
    intervalles faussement etroits : le banc le verifie.
    """
    noms = np.asarray(noms)
    uniques = np.unique(noms)
    par_nom = {n: np.flatnonzero(noms == n) for n in uniques}
    rng = np.random.default_rng(graine)
    tirages = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        choix = uniques[rng.integers(0, len(uniques), len(uniques))]
        idx = np.concatenate([par_nom[n] for n in choix])
        tirages[b] = calcule(idx)
    fini = tirages[np.isfinite(tirages)]
    if len(fini) < 0.9 * n_boot:
        die(f"{n_boot - len(fini)} tirages sur {n_boot} ne rendent pas un "
            f"nombre : l'intervalle ne peut pas etre forme sur ce qui reste")
    return tuple(S.ic(fini))


def parts_par_groupe(noms: np.ndarray, n_parts: int = N_PARTS,
                     graine: int = GRAINE) -> np.ndarray:
    """Numero de part de chaque observation, decoupage par GROUPE.

    Un meme jeu de genes ne peut pas se trouver des deux cotes du decoupage :
    il y aurait fuite entre l'ajustement et la mesure.
    """
    noms = np.asarray(noms)
    uniques = np.unique(noms)
    rng = np.random.default_rng(graine)
    ordre = rng.permutation(len(uniques))
    part_du_nom = {uniques[j]: int(i % n_parts) for i, j in enumerate(ordre)}
    return np.array([part_du_nom[n] for n in noms], dtype=int)


# --------------------------------------------------------------------------
# Chargement du cache de l'analyse 06
# --------------------------------------------------------------------------

def charge_unites() -> tuple[list[str], dict]:
    """Les 24 unites de travail : classes d'abondance et position des genes."""
    fichiers = sorted(S.CACHE.glob("*.npz"))
    if not fichiers:
        die(f"{S.CACHE} vide : le cache de l'analyse 06 est requis")
    unites = {}
    for f in fichiers:
        z = np.load(f, allow_pickle=False)
        genes = [str(g) for g in z["genes"]]
        unites[str(f.stem).replace("_", " ")] = {
            "bins": z["bins"].astype(np.int64),
            "pos": {g: i for i, g in enumerate(genes)},
            "n_genes": len(genes),
            "empreinte": str(z["empreinte"])}
    noms = sorted(unites)
    return noms, unites


def charge_delta(noms_unites: list[str]) -> list[dict]:
    """Les 80 jeux de genes dont Delta est en cache, avec leur Delta par unite."""
    fichiers = sorted(S.CKPT.glob("delta_*.json"))
    if not fichiers:
        die(f"{S.CKPT} ne contient aucun delta_*.json")
    jeux = []
    for f in fichiers:
        x = S.lit(f)
        if x.get("ecartee"):
            die(f"{f.name} : jeu de genes marque ecarte dans le cache 06 ; "
                f"l'analyse 09 ne juge que ce que l'analyse 06 a retenu")
        manque = [t for t in noms_unites if t not in x["par_unite"]]
        if manque:
            die(f"{x['nom']} : {len(manque)} unite(s) sans Delta "
                f"({manque[:2]}) ; aucun verdict partiel")
        jeux.append(x)
    return jeux


def genes_des_jeux(jeux: list[dict]) -> dict:
    """La composition des listes, relue dans la population de l'analyse 05."""
    pop = S.lit(POP)
    par_nom = {x["nom"]: x["genes"] for x in pop["listes"]}
    absents = [x["nom"] for x in jeux if x["nom"] not in par_nom]
    if absents:
        die(f"{len(absents)} jeux de genes absents de population05.json "
            f"({absents[:2]}) : W ne peut pas etre recalcule")
    return par_nom


# --------------------------------------------------------------------------
# La mesure
# --------------------------------------------------------------------------

def main() -> int:
    t0 = time.perf_counter()
    rng = np.random.default_rng(GRAINE)
    noms_u, unites = charge_unites()
    jeux = charge_delta(noms_u)
    compo = genes_des_jeux(jeux)
    n_u, n_j = len(noms_u), len(jeux)
    print(f"{n_u} unites, {n_j} jeux de genes")

    # --- W par couple (jeu de genes, unite), purement structurel ------------
    noms_j = [x["nom"] for x in jeux]
    k_par_jeu = {}
    W = np.empty((n_j, n_u), dtype=float)
    B = np.empty((n_j, n_u), dtype=int)
    for i, x in enumerate(jeux):
        for j, t in enumerate(noms_u):
            pos = unites[t]["pos"]
            idx = np.array(sorted(pos[g] for g in compo[x["nom"]] if g in pos))
            if j == 0:
                if len(idx) != x["k"]:
                    die(f"{x['nom']} : {len(idx)} genes dans l'univers contre "
                        f"{x['k']} dans le cache 06 ; l'univers de genes a "
                        f"change, W ne mesurerait pas la meme chose")
                k_par_jeu[x["nom"]] = len(idx)
            W[i, j] = float(w_des_listes(unites[t]["bins"], idx[None, :])[0])
            B[i, j] = int(len(np.unique(unites[t]["bins"][idx])))

    # --- Delta par couple, et son agregation par jeu de genes ---------------
    D = np.array([[x["par_unite"][t]["ecart_abs"] for t in noms_u]
                  for x in jeux], dtype=float)
    d_jeu = np.array([x["delta_median"] for x in jeux], dtype=float)
    recalcul = np.median(D, axis=1)
    if np.max(np.abs(recalcul - d_jeu)) > 1e-12:
        die("le Delta median du cache 06 ne se retrouve pas en remedianant ses "
            "propres valeurs par unite : les deux ne mesurent pas la meme chose")
    w_jeu = np.median(W, axis=1)
    k_jeu = np.array([k_par_jeu[n] for n in noms_j], dtype=float)

    # --- Controle de reprise 1 : mon W retombe-t-il sur celui de l'analyse 06 ?
    s5 = S.lit(S.OUT / "verdicts06.json")["S5"]
    w06 = {x["nom"]: x["W_sc"] for x in s5["jeux"]}
    w06.update({x["nom"]: x["W_sc"] for x in s5["jeux_hors_plage"]})
    communs = [n for n in noms_j if n in w06]
    if len(communs) < n_j:
        die(f"{n_j - len(communs)} jeux de genes sans W_sc dans verdicts06.json : "
            f"le controle de reprise ne peut pas etre fait, donc il echoue")
    ecart_w06 = float(max(abs(w06[n] - w_jeu[noms_j.index(n)]) for n in communs))
    if ecart_w06 > 1e-9:
        die(f"mon W median par jeu de genes s'ecarte de celui de l'analyse 06 "
            f"de {ecart_w06:.2e} : l'un des deux est faux, et ce n'est pas a "
            f"l'analyse 09 de trancher en silence")

    # --- Distribution de reference de W, aux tailles REELLEMENT observees ---
    tailles = sorted({int(k) for k in k_jeu})
    echantillons, reference, seuils_struct = {}, {}, {}
    for t in noms_u:
        bins = unites[t]["bins"]
        echantillons[t], reference[t] = {}, {}
        for k in tailles:
            ech = reference_w(bins, k, rng)
            echantillons[t][k] = ech
            reference[t][k] = {
                "quantiles": {str(q): float(np.quantile(ech, q))
                              for q in QUANTILES_REFERENCE},
                "moyenne": float(ech.mean())}
    for k in tailles:
        seuils_struct[str(k)] = {
            str(x): float(np.median([reference[t][k]["quantiles"][str(x)]
                                     for t in noms_u]))
            for x in QUANTILES_REFERENCE}

    # --- Controle de reprise 2 : la grille de l'analyse 06 se reproduit-elle ?
    struct06 = S.lit(S.OUT / "structure06.json")["unites"]
    ecarts_grille, grille = [], {str(k): {} for k in S.TAILLES_GRILLE}
    for t in noms_u:
        for k in S.TAILLES_GRILLE:
            attendu = struct06[t]["par_taille"][str(k)]["W_median"]
            ech = reference_w(unites[t]["bins"], k, rng)
            grille[str(k)][t] = {str(q): float(np.quantile(ech, q))
                                 for q in QUANTILES_REFERENCE}
            ecarts_grille.append(abs(float(np.median(ech)) - attendu))
    pire = float(max(ecarts_grille))
    if pire > TOLERANCE_REPRISE:
        die(f"le tirage hypergeometrique s'ecarte du tirage de listes de "
            f"l'analyse 06 de {pire:.4f} au pire, au-dela de la tolerance "
            f"{TOLERANCE_REPRISE} : la distribution de reference ne mesure pas "
            f"ce que la grille 06 mesure")

    # rang de chaque couple observe dans la reference de son unite et sa taille
    rangs = np.array([[rang_quantile(echantillons[t][int(k_jeu[i])], W[i, j])
                       for j, t in enumerate(noms_u)] for i in range(n_j)])

    sortie = {
        "nature": "analyse 09 ; regles de QUESTION-09.md",
        "graine": GRAINE, "n_boot": N_BOOT, "n_parts": N_PARTS,
        "n_listes_reference": N_LISTES_REFERENCE,
        "n_unites": n_u, "n_jeux": n_j, "n_couples": n_j * n_u,
        "unites": noms_u,
        "controle_reprise": {
            "ecart_max_W_jeu_analyse_06": ecart_w06,
            "ecart_max_mediane_grille_structure06": pire,
            "tolerance": TOLERANCE_REPRISE},
        "distribution_de_W": {
            "tailles_observees": tailles,
            "seuils_par_taille_mediane_des_unites": seuils_struct,
            # Les cinq tailles de la grille de calibration de l'analyse 04,
            # pour que le lecteur confronte ce tableau a celui du bulk. Ce sont
            # les tirages du controle de reprise 2, pas de nouveaux tirages.
            "seuils_aux_tailles_de_la_grille_04": {
                k: {str(q): float(np.median([grille[k][t][str(q)]
                                             for t in noms_u]))
                    for q in QUANTILES_REFERENCE}
                for k in grille},
            "seuils_grille_04_par_unite": grille,
            "W_observe_quantiles": {
                str(q): float(np.quantile(W, q)) for q in
                (0.0, 0.05, 0.25, 0.5, 0.75, 0.95, 1.0)},
            # Alias plats des memes valeurs : les cles du rapport sont lues par
            # un chemin decoupe sur le point, qu'un « 0.95 » couperait en deux.
            "W_observe_median": float(np.median(W)),
            "W_observe_centile_5": float(np.quantile(W, 0.05)),
            "W_observe_centile_95": float(np.quantile(W, 0.95)),
            "W_observe_min": float(W.min()),
            "W_observe_max": float(W.max()),
            "rang_median_des_jeux_dans_la_reference": float(np.median(rangs)),
            "part_des_couples_au_dessus_du_95e_centile": float(np.mean(
                rangs > 0.95)),
            "classes_occupees_min_max": [int(B.min()), int(B.max())]},
    }

    # ---------------------------------------------------------------- C1 ----
    # Le comparateur bulk n'est pas tape : c'est le rho partiel de K3, lu dans
    # verdicts05.json, commite le 2026-12-21.
    v05 = S.lit(S.GTEX_OUT / "verdicts05.json")
    rho = partielle(w_jeu, d_jeu, k_jeu)[0]
    ic_c1 = ic_par_groupe(
        np.array(noms_j),
        lambda i: partielle(w_jeu[i], d_jeu[i], k_jeu[i])[0])
    # publie sans verdict : la meme chose par couple, groupee par jeu de genes
    noms_couple = np.repeat(noms_j, n_u)
    wc, dc, kc = W.ravel(), D.ravel(), np.repeat(k_jeu, n_u)
    rho_couple = partielle(wc, dc, kc)[0]
    ic_couple = ic_par_groupe(
        noms_couple, lambda i: partielle(wc[i], dc[i], kc[i])[0])
    sortie["C1"] = {
        "statistique": "Spearman partiel de W avec Delta, a log(k) controle, "
                       "par jeu de genes (mediane sur les 24 unites)",
        "n_jeux": n_j, "rho": float(rho), "ic95": list(ic_c1),
        "seuils": [C1_HAUT, C1_BAS],
        "comparateur_bulk_K3_analyse_05": v05["K3"]["rho_partiel"],
        "verdict": verdict_c1(ic_c1),
        "sans_verdict_par_couple": {
            "n_couples": n_j * n_u, "rho": float(rho_couple),
            "ic95": list(ic_couple)}}

    # ---------------------------------------------------------------- C2 ----
    # Ajustement dans le regime, hors echantillon : cinq parts par jeu de genes.
    positif = d_jeu > 0
    ecartes_delta = [{"nom": noms_j[i], "delta": float(d_jeu[i]),
                      "motif": "Delta median <= 0 : pas de logarithme"}
                     for i in np.flatnonzero(~positif)]
    parts = parts_par_groupe(np.array(noms_j))
    ratio_sc = np.full(n_j, np.nan)
    coef_par_part = {}
    for p in range(N_PARTS):
        app = positif & (parts != p)
        mes = positif & (parts == p)
        if app.sum() < 3 or mes.sum() == 0:
            die(f"part {p} : {int(app.sum())} points d'apprentissage et "
                f"{int(mes.sum())} de mesure ; le decoupage par jeu de genes "
                f"est a revoir, il n'est pas rattrape en silence")
        coef = ajuste(w_jeu[app], d_jeu[app], k_jeu[app])
        coef_par_part[str(p)] = {"constante": float(coef[0]),
                                 "W": float(coef[1]), "log_k": float(coef[2])}
        ratio_sc[mes] = d_jeu[mes] / predit(coef, w_jeu[mes], k_jeu[mes])
    jugeables = np.flatnonzero(np.isfinite(ratio_sc))
    # Le rapport est deja UN nombre par jeu de genes : reechantillonner les
    # jeux revient a reechantillonner ce vecteur-la, et on passe quand meme par
    # `ic_par_groupe` pour que le groupement soit lisible et eprouve au banc.
    r = ratio_sc[jugeables]
    ic_c2 = ic_par_groupe(np.array(noms_j)[jugeables],
                          lambda i: float(np.median(r[i])))
    coef_tout = ajuste(w_jeu[positif], d_jeu[positif], k_jeu[positif])
    sortie["C2"] = {
        "statistique": "mediane du rapport Delta observe / Delta predit, "
                       "ajustement fait DANS le regime, hors echantillon "
                       "(cinq parts par jeu de genes)",
        "n_jugeables": int(len(r)), "n_ecartes_delta_non_positif":
            int((~positif).sum()), "jeux_ecartes": ecartes_delta,
        "rapport_median": float(np.median(r)), "ic95": list(ic_c2),
        "bande": [BANDE_BAS, BANDE_HAUT],
        "coefficients_par_part": coef_par_part,
        "ajustement_sur_tout_le_regime": {
            "constante": float(coef_tout[0]), "W": float(coef_tout[1]),
            "log_k": float(coef_tout[2]),
            "r2": r2(coef_tout, w_jeu[positif], d_jeu[positif], k_jeu[positif])},
        "verdict": verdict_bande(ic_c2, len(r))}

    # ---------------------------------------------------------------- C3 ----
    # L'ajustement bulk de S5, REFAIT ici a partir des memes 397 listes
    # commitees, pour que le comparateur ne soit pas un chiffre recopie.
    k3 = v05["K3"]["listes"]
    wb = np.array([x["W"] for x in k3], dtype=float)
    db = np.array([x["delta"] for x in k3], dtype=float)
    kb = np.array([x["k"] for x in k3], dtype=float)
    garde_b = db > 0
    coef_bulk = ajuste(wb[garde_b], db[garde_b], kb[garde_b])
    w_lo, w_hi = float(wb.min()), float(wb.max())
    dans_plage = (w_jeu >= w_lo) & (w_jeu <= w_hi)
    hors = [{"nom": noms_j[i], "W_sc": float(w_jeu[i]), "k": int(k_jeu[i])}
            for i in np.flatnonzero(~dans_plage)]
    apparie = np.array([i for i in jugeables if dans_plage[i]])
    if len(apparie) < 2:
        die(f"{len(apparie)} jeux de genes comparables entre les deux "
            f"calibrations : C3 ne peut pas etre mesuree")
    r_bulk = d_jeu[apparie] / predit(coef_bulk, w_jeu[apparie], k_jeu[apparie])
    r_sc = ratio_sc[apparie]
    gain = np.abs(np.log(r_bulk)) - np.abs(np.log(r_sc))
    ic_c3 = ic_par_groupe(np.array(noms_j)[apparie],
                          lambda i: float(np.median(gain[i])))
    sortie["C3"] = {
        "statistique": "mediane de |log(rapport importe du bulk)| moins "
                       "|log(rapport recalibre en regime)|, appariee par jeu "
                       "de genes",
        "n_apparies": int(len(apparie)),
        "n_hors_plage_de_W_bulk": int((~dans_plage).sum()),
        "jeux_hors_plage": hors,
        "coefficients_bulk": {"constante": float(coef_bulk[0]),
                              "W": float(coef_bulk[1]),
                              "log_k": float(coef_bulk[2]),
                              "n_listes": int(garde_b.sum()),
                              "plage_W": [w_lo, w_hi]},
        "rapport_median_importe": float(np.median(r_bulk)),
        "rapport_median_recalibre": float(np.median(r_sc)),
        "gain_median": float(np.median(gain)), "ic95": list(ic_c3),
        "verdict": verdict_c3(ic_c3)}

    # ---------------------------------------------------------------- C4 ----
    # Transfert a une unite non vue : ajustement sur 23 unites, mesure sur la 24e.
    par_unite, ratios_u, noms_ok, unites_ecartees = {}, [], [], []
    for j, t in enumerate(noms_u):
        autres = [x for x in range(n_u) if x != j]
        w_app = np.median(W[:, autres], axis=1)
        d_app = np.median(D[:, autres], axis=1)
        app = d_app > 0
        if app.sum() < 3:
            die(f"{t} : {int(app.sum())} jeux de genes a Delta positif hors de "
                f"cette unite ; l'ajustement ne peut pas etre fait")
        coef = ajuste(w_app[app], d_app[app], k_jeu[app])
        cible = D[:, j] > 0
        n_cible = int(cible.sum())
        if n_cible < N_MIN_JEUX_PAR_UNITE:
            unites_ecartees.append({
                "unite": t, "n_jeux_a_delta_positif": n_cible,
                "motif": f"moins de {N_MIN_JEUX_PAR_UNITE} jeux de genes a "
                         f"Delta positif dans cette unite"})
            par_unite[t] = {"n_jeux_a_delta_positif": n_cible,
                            "rapport_median": None, "juge": False}
            continue
        rr = D[cible, j] / predit(coef, W[cible, j], k_jeu[cible])
        med = float(np.median(rr))
        par_unite[t] = {"n_jeux_a_delta_positif": n_cible,
                        "rapport_median": med, "juge": True}
        ratios_u.append(med)
        noms_ok.append(t)
    ratios_u = np.array(ratios_u, dtype=float)
    if len(ratios_u) >= 2:
        ic_c4 = ic_par_groupe(np.array(noms_ok),
                              lambda i: float(np.median(ratios_u[i])))
    else:
        ic_c4 = (float("nan"), float("nan"))
    sortie["C4"] = {
        "statistique": "mediane, sur les unites, du rapport median Delta "
                       "observe / Delta predit par un ajustement fait sur les "
                       "23 AUTRES unites",
        "n_unites_jugeables": int(len(ratios_u)),
        "n_unites_ecartees": len(unites_ecartees),
        "unites_ecartees": unites_ecartees,
        "n_min_jeux_par_unite": N_MIN_JEUX_PAR_UNITE,
        "n_min_unites": N_MIN_UNITES,
        "rapport_median": float(np.median(ratios_u)) if len(ratios_u) else
            float("nan"),
        "ic95": list(ic_c4), "bande": [BANDE_BAS, BANDE_HAUT],
        "unite_la_plus_surestimee": (
            {"unite": noms_ok[int(np.argmin(ratios_u))],
             "rapport_median": float(ratios_u.min())} if len(ratios_u) else None),
        "unite_la_plus_sousestimee": (
            {"unite": noms_ok[int(np.argmax(ratios_u))],
             "rapport_median": float(ratios_u.max())} if len(ratios_u) else None),
        "etendue_des_rapports_par_unite": (
            float(ratios_u.max() / ratios_u.min()) if len(ratios_u) else None),
        "par_unite": par_unite,
        "verdict": verdict_bande(ic_c4, len(ratios_u), N_MIN_UNITES)}

    # ------------------------------------------------- publie sans verdict --
    collections = sorted({x["collection"] for x in jeux})
    sortie["sans_verdict"] = {
        "par_collection": {
            c: {"n_jeux": int(sum(1 for x in jeux if x["collection"] == c)),
                "rapport_median_recalibre": float(np.median(
                    [ratio_sc[i] for i, x in enumerate(jeux)
                     if x["collection"] == c and np.isfinite(ratio_sc[i])])),
                "W_median": float(np.median(
                    [w_jeu[i] for i, x in enumerate(jeux)
                     if x["collection"] == c]))}
            for c in collections},
        "delta_quantiles_par_couple": {
            str(q): float(np.quantile(D, q))
            for q in (0.0, 0.05, 0.25, 0.5, 0.75, 0.95, 1.0)},
        "part_des_couples_a_delta_positif": float(np.mean(D > 0)),
        "delta_median_par_couple": float(np.median(D)),
        "delta_centile_95_par_couple": float(np.quantile(D, 0.95)),
        "secondes": round(time.perf_counter() - t0, 1)}
    sortie["jeux"] = [
        {"nom": noms_j[i], "collection": jeux[i]["collection"],
         "k": int(k_jeu[i]), "W_sc": float(w_jeu[i]),
         "delta_sc": float(d_jeu[i]),
         "rapport_recalibre": (float(ratio_sc[i])
                               if np.isfinite(ratio_sc[i]) else None),
         "rang_median_dans_la_reference": float(np.median(rangs[i]))}
        for i in range(n_j)]

    S.ecrit(SORTIE, sortie)
    for q in ("C1", "C2", "C3", "C4"):
        print(q, {a: v for a, v in sortie[q].items()
                  if a not in ("jeux_ecartes", "jeux_hors_plage", "par_unite",
                               "unites_ecartees", "coefficients_par_part")})
    print(f"ecrit : {SORTIE} en {time.perf_counter() - t0:.1f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
