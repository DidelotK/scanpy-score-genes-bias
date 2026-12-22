"""Analyse 06 : le defaut de score_genes sur des matrices de cellules uniques.

Regles et seuils : QUESTION-06.md, commite seul avant tout calcul de ce script.

  --phase unites       construit les matrices par type cellulaire (cache .npz)
  --phase structure    W de listes aleatoires par unite, classes occupees, zeros
  --phase delta        Delta des jeux de genes de l'analyse 05   [--part i/n]
  --phase desaccords   D_A et D_B                                [--part i/n]
  --phase sonde        mesure le COUT d'une unite de travail, n'ecrit aucun Delta
  --phase verdicts     applique les regles aux fichiers

Les calculs unitaires -- les trois ponderations, les deux nuls, W, Delta -- sont
ceux des analyses 03 a 05, IMPORTES et non recopies :
`ctrlvariants.control_weights` / `scores_weighted`, `permnull.scanpy_bins` /
`sample_matched_indices` / `sample_uniform_indices`, `calib_structure04.w_des_listes`.
Ce qui est nouveau ici est la CONSTRUCTION DES UNITES (une matrice creuse de
cellules au lieu d'un tissu entier) et l'agregation par donneur, pas la mesure.

POURQUOI L'AGREGATION PAR DONNEUR EXISTE
----------------------------------------
Sur bulk, un echantillon = un donneur, et Spearman(score, age) porte sur des
unites independantes. Sur cellules uniques, l'age est celui du DONNEUR, porte
par chacune de ses cellules : correler sur les cellules est de la
pseudo-replication. Le bras par cellule est conserve comme primaire parce que
c'est ce que fait un utilisateur de `score_genes` sur un AnnData, et parce que
les deux nuls subissent exactement la meme pseudo-replication -- ce qui laisse
D_A/D_B comparable. Le bras par donneur, declare secondaire, l'enleve : les
scores par cellule sont moyennes par donneur avant correlation, sur les ~108
ages distincts. Les deux sont rapportes cote a cote.
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import _torch_first  # noqa: F401  (torch avant pyarrow : voir README)

import argparse
import hashlib
import json
import time

import h5py
import numpy as np
from scipy import stats
from scipy.stats import rankdata

import ctrlvariants as CV
import permnull
from analyze import N_BINS, SEED
from calib_artefact04 import PONDERATIONS
from calib_structure04 import w_des_listes
from common import die
from download_iha06 import DOSSIER, LIGNAGES

ROOT = _Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "sc06"
CACHE = OUT / "unites"
CKPT = OUT / "par_unite_de_travail"
GTEX_OUT = ROOT / "results" / "gtex"

# ----------------------------------------------------------- QUESTION-06.md
# Recopie des regles. Tout ecart entre ce fichier et le pre-enregistrement est
# un bug, pas une mise a jour.
GRAINE = 6
N_CELLULES = 1500           # cellules retenues par unite, apres stratification
N_CELL_MIN = 3_000          # un type cellulaire en-deca est ecarte
N_DONNEURS_MIN = 50         # idem
DETECTION_MIN_FRAC = 0.01   # univers : gene detecte dans >= 1 % des cellules de l'atlas
TAILLE_MIN, TAILLE_MAX = 30, 500        # regle d'inclusion, celle de l'analyse 05
N_DELTA = 80                # jeux de genes pour Delta : 20 par collection
N_DESACCORDS = 40           # jeux de genes pour D_A/D_B : 10 par collection
N_NULL_DELTA = 1000         # replicats de nul pour Delta, comme la calibration 04
N_NUL = 5_000               # listes par nul pour les p empiriques, comme l'analyse 05
N_BOOT = 10_000
SEUIL_SIGNIFICATIF = 0.05
TAILLES_GRILLE = [30, 60, 124, 250, 500]   # grille de calibration de l'analyse 04
N_LISTES_STRUCTURE = 2000
# Les classes occupees se comptent sur un sous-echantillon des listes, par cout.
# Ce nombre est PERSISTE dans structure06.json : le rapport cite la colonne et
# doit pouvoir dire sur combien de listes elle repose, sans le taper a la main.
N_LISTES_CLASSES_OCCUPEES = 200
MARGE_P = 0.05
# Seuils de verdict
S1_RIEN = 0.0
S2_RIEN = 0.0
S3_SEUIL = 0.5
S4_RHO_ATTEINTE = 0.40      # |rho| exige pour `atteinte`, signe negatif attendu
S4_P = 0.01
S5_BAS, S5_HAUT = 0.75, 1.3333333333333333
S5_N_MIN = 15
N_PERM = 10_000


def ecrit(f: _Path, o) -> None:
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(o, indent=2, ensure_ascii=False), encoding="utf-8")


def lit(f: _Path):
    if not f.exists():
        die(f"{f.name} absent : une phase precedente n'a pas tourne")
    return json.loads(f.read_text(encoding="utf-8"))


def empreinte(*morceaux) -> str:
    return hashlib.sha256(
        json.dumps(morceaux, sort_keys=True, default=str).encode()).hexdigest()[:16]


def ic(v: np.ndarray) -> list[float]:
    return [float(q) for q in np.percentile(v, [2.5, 97.5])]


# ------------------------------------------------------------ phase unites
def _categorie(f, chemin: str) -> np.ndarray:
    g = f[chemin]
    if isinstance(g, h5py.Group):
        cats = np.asarray([x.decode() if isinstance(x, bytes) else str(x)
                           for x in g["categories"][:]], dtype=object)
        return cats[g["codes"][:]]
    return np.asarray([x.decode() if isinstance(x, bytes) else str(x)
                       for x in g[:]], dtype=object)


def tirage_stratifie(donneurs: np.ndarray, n_cible: int,
                     rng: np.random.Generator) -> np.ndarray:
    """n_cible positions, reparties entre donneurs au prorata (plus fort reste).

    Pourquoi stratifier plutot que tirer uniformement : l'age est une propriete
    du donneur. Un tirage uniforme laisserait, par malchance, un donneur hors de
    l'echantillon et retrecirait l'etendue de la variable de sortie. La
    stratification garantit que chaque donneur present dans l'unite y reste.
    """
    uniq, inv = np.unique(donneurs, return_inverse=True)
    tailles = np.bincount(inv)
    if tailles.sum() <= n_cible:
        return np.arange(len(donneurs))
    exact = tailles * n_cible / tailles.sum()
    quota = np.floor(exact).astype(np.int64)
    # Au moins une cellule par donneur, pour ne perdre aucun age.
    quota = np.maximum(quota, 1)
    while quota.sum() > n_cible:                 # retire aux plus gros d'abord
        quota[np.argmax(quota)] -= 1
    reste = n_cible - quota.sum()
    if reste > 0:
        ordre = np.argsort(-(exact - np.floor(exact)))
        for j in ordre[:reste]:
            quota[j] += 1
    quota = np.minimum(quota, tailles)
    pris = []
    for j in range(len(uniq)):
        pos = np.flatnonzero(inv == j)
        pris.append(pos if quota[j] >= pos.size
                    else rng.choice(pos, size=quota[j], replace=False))
    return np.sort(np.concatenate(pris))


def univers_de_genes() -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """Genes detectes dans >= DETECTION_MIN_FRAC des cellules de l'atlas entier.

    La regle du bulk (detecte dans >= 20 % des echantillons) n'est PAS reprise
    ici, et c'est un ecart assume, dit dans QUESTION-06.md : sur une matrice
    creuse elle ne laisserait que les genes les plus exprimes, donc elle
    effacerait precisement le regime qu'on veut mesurer. La regle retenue est
    celle de la pratique en cellules uniques (`sc.pp.filter_genes`), appliquee
    UNE FOIS sur l'atlas entier, comme le ferait un utilisateur.
    """
    f = OUT / "detection06.npz"
    if not f.exists():
        die("detection06.npz absent : lancer inventaire06.py")
    z = np.load(f, allow_pickle=False)
    detecte, symboles, n_cell = z["detecte"], z["symboles"], int(z["n_cellules"])
    garde = detecte >= DETECTION_MIN_FRAC * n_cell
    idx = np.flatnonzero(garde)
    # Un symbole peut etre porte par plusieurs lignes de l'annotation. Le reste
    # du harnais indexe les genes par symbole (`pos[g]`), donc un doublon y
    # perdrait silencieusement une ligne. On garde celle qui est detectee dans le
    # plus de cellules, egalites departagees par l'indice, et on le compte.
    ordre = idx[np.lexsort((idx, -detecte[idx]))]
    vus, retenus = set(), []
    for i in ordre:
        s = symboles[i]
        if s not in vus:
            vus.add(s)
            retenus.append(i)
    idx = np.sort(np.array(retenus, dtype=np.int64))
    return idx, symboles[idx], symboles, n_cell


def phase_unites() -> None:
    inv = lit(OUT / "inventaire06.json")
    idx_univers, symboles, symboles_annotes, n_cell_atlas = univers_de_genes()
    z = np.load(OUT / "detection06.npz", allow_pickle=False)
    n_detectes = int((z["detecte"] >= DETECTION_MIN_FRAC * n_cell_atlas).sum())
    emp_univers = hashlib.sha256("\n".join(symboles.tolist()).encode()).hexdigest()[:16]

    eligibles = sorted(
        (t for t, v in inv["par_type_cellulaire"].items()
         if v["n_cellules"] >= N_CELL_MIN and v["n_donneurs"] >= N_DONNEURS_MIN),
        key=lambda t: -inv["par_type_cellulaire"][t]["n_cellules"])
    if not eligibles:
        die("aucun type cellulaire ne passe la regle d'inclusion : il n'y a rien "
            "a mesurer, et ce n'est pas un resultat a contourner")
    # Une unite est construite a partir d'UN fichier de lignage. Un type present
    # dans deux fichiers serait reconstruit deux fois, la seconde n'ayant que les
    # cellules du second fichier, en silence. Aucun ne l'est dans ce jeu ; le
    # garde-fou existe pour que ce fait soit verifie et non suppose.
    eparpilles = {t: inv["par_type_cellulaire"][t]["lignages"] for t in eligibles
                  if len(inv["par_type_cellulaire"][t]["lignages"]) > 1}
    if eparpilles:
        die(f"{len(eparpilles)} type(s) cellulaire(s) presents dans plusieurs "
            f"fichiers de lignage : {eparpilles}. L'unite serait construite sur "
            f"une partie de ses cellules sans que rien ne le signale.")

    CACHE.mkdir(parents=True, exist_ok=True)
    fiches = {}
    for nom_l in LIGNAGES:
        chemin = DOSSIER / nom_l
        with h5py.File(chemin, "r") as f:
            types = _categorie(f, "obs/cell_type")
            presents = [t for t in eligibles if (types == t).any()]
            if not presents:
                continue
            donneurs_tous = _categorie(f, "obs/donor_id")
            ages_tous = f["obs/sample.subjectAgeAtDraw"][:].astype(np.float64)
            ptr = f["raw/X/indptr"][:]
            dat, ind = f["raw/X/data"], f["raw/X/indices"]
            # Correspondance gene annote -> colonne de l'univers, -1 si ecarte.
            carte = np.full(len(symboles_annotes), -1, dtype=np.int64)
            carte[idx_univers] = np.arange(len(idx_univers))
            for t in presents:
                slug = t.replace(" ", "_").replace("/", "-")
                fich = CACHE / f"{slug}.npz"
                emp = empreinte("unite", t, N_CELLULES, GRAINE, emp_univers)
                if fich.exists() and str(np.load(fich)["empreinte"]) == emp:
                    print(f"  {t:<46} repris", flush=True)
                    fiches[t] = {"fichier": fich.name, "empreinte": emp}
                    continue
                pos_t = np.flatnonzero(types == t)
                rng = np.random.default_rng(GRAINE)
                pris = pos_t[tirage_stratifie(donneurs_tous[pos_t], N_CELLULES, rng)]
                x = np.zeros((len(pris), len(idx_univers)), dtype=np.float64)
                for r, cellule in enumerate(pris):
                    s, e = int(ptr[cellule]), int(ptr[cellule + 1])
                    j = ind[s:e]
                    v = dat[s:e].astype(np.float64)
                    total = v.sum()
                    if total <= 0:
                        die(f"{t} : la cellule {cellule} a un compte total nul, "
                            f"la normalisation CP10K serait indefinie")
                    k = carte[j]
                    ok = k >= 0
                    x[r, k[ok]] = v[ok] * 1e4 / total
                np.log2(x + 1.0, out=x)
                np.savez_compressed(
                    fich, x=x, age=ages_tous[pris],
                    donneurs=donneurs_tous[pris].astype("U"),
                    bins=permnull.scanpy_bins(x.mean(axis=0), N_BINS),
                    genes=symboles.astype("U"), empreinte=emp)
                fiches[t] = {"fichier": fich.name, "empreinte": emp}
                print(f"  {t:<46} {x.shape[0]:>5} cellules x {x.shape[1]:>6} genes",
                      flush=True)
    ecrit(OUT / "unites06.json", {
        "nature": "construction des unites ; aucune mesure sous hypothese",
        "regles": {"n_cellules_par_unite": N_CELLULES, "graine": GRAINE,
                   "n_cellules_min": N_CELL_MIN, "n_donneurs_min": N_DONNEURS_MIN,
                   "detection_min_frac": DETECTION_MIN_FRAC,
                   "normalisation": "CP10K puis log2(x+1) depuis raw.X",
                   "stratification": "au prorata par donneur, plus fort reste"},
        "n_genes_univers": len(idx_univers), "empreinte_univers": emp_univers,
        "n_symboles_en_double_retires": int(n_detectes - len(idx_univers)),
        "n_cellules_atlas": n_cell_atlas,
        "n_types_eligibles": len(eligibles), "types_eligibles": eligibles,
        "types_ecartes": {t: v for t, v in inv["par_type_cellulaire"].items()
                          if t not in eligibles},
        "unites": fiches})
    print(f"\n{len(fiches)} unites, {len(idx_univers):,} genes")


def charge_unites() -> tuple[list[str], dict]:
    meta = lit(OUT / "unites06.json")
    noms = sorted(meta["unites"])
    unites = {}
    for t in noms:
        z = np.load(CACHE / meta["unites"][t]["fichier"], allow_pickle=False)
        x = z["x"].T                       # (genes, cellules), comme le bulk
        unites[t] = {"x": np.ascontiguousarray(x), "age": z["age"],
                     "donneurs": z["donneurs"], "bins": z["bins"],
                     "pos": {g: i for i, g in enumerate(z["genes"].tolist())}}
        print(f"  [charge] {t:<46} {x.shape[0]:>6} x {x.shape[1]:>5}", flush=True)
    return noms, unites


# ------------------------------------------------- jeux de genes (analyse 05)
def jeux_de_genes(unites: dict, noms: list[str]) -> tuple[list[dict], list[dict]]:
    """Les jeux de genes de l'analyse 05, reintersectes avec l'univers cellules uniques.

    Aucune nouvelle selection : la population, son tirage au sort (graine 5) et
    l'ordre des noms viennent de `echantillon05.json`, pre-enregistre et commite
    avant l'analyse 05. Seule la TAILLE change, l'univers n'etant pas le meme.
    """
    pop = lit(DOSSIER.parent / "msigdb05" / "population05.json")
    ech = lit(GTEX_OUT / "echantillon05.json")["echantillon"]
    par_nom = {x["nom"]: x for x in pop["listes"]}
    pos = unites[noms[0]]["pos"]
    cols = sorted(ech)
    # Alterne les collections, comme l'analyse 05 : un arret laisse un
    # sous-ensemble equilibre.
    ordre = [ech[c][i] for i in range(max(len(ech[c]) for c in cols))
             for c in cols if i < len(ech[c])]
    retenus, ecartes = [], []
    for nom in ordre:
        src = par_nom[nom]
        g = sorted(x for x in src["genes"] if x in pos)
        fiche = {"nom": nom, "collection": src["collection"],
                 "k_bulk": src["k"], "k": len(g)}
        if not (TAILLE_MIN <= len(g) <= TAILLE_MAX):
            fiche["motif_exclusion"] = (
                f"{len(g)} genes dans l'univers cellules uniques, hors de "
                f"{TAILLE_MIN}-{TAILLE_MAX} (regle d'inclusion de l'analyse 05)")
            ecartes.append(fiche)
            continue
        fiche["genes"] = g
        retenus.append(fiche)
    return retenus, ecartes


# ------------------------------------------------------------- mesures
def spearman_par_donneur(sc_mat: np.ndarray, donneurs: np.ndarray,
                         age: np.ndarray) -> np.ndarray:
    """rho(score moyen par donneur, age du donneur), une valeur par ligne.

    Bras secondaire : enleve la pseudo-replication en ramenant chaque donneur a
    une observation. `sc_mat` est (c, cellules).
    """
    uniq, inv = np.unique(donneurs, return_inverse=True)
    compte = np.bincount(inv).astype(np.float64)
    somme = np.zeros((sc_mat.shape[0], len(uniq)), dtype=np.float64)
    np.add.at(somme.T, inv, sc_mat.T)
    moy = somme / compte
    age_d = np.zeros(len(uniq))
    np.maximum.at(age_d, inv, age)        # l'age est constant par donneur
    return np.array([stats.spearmanr(m, age_d).statistic for m in moy])


def classes_occupees(bins: np.ndarray, idx: np.ndarray) -> int:
    return int(np.unique(bins[idx]).size)


def phase_structure(noms: list[str], unites: dict) -> None:
    """W de listes aleatoires, classes occupees et taux de zeros, par unite.

    Purement structurel : aucun score, aucun age, aucun tirage de controle.
    """
    calib = lit(GTEX_OUT / "calib_structure04.json")
    lignes = {}
    for t in noms:
        u = unites[t]
        rng = np.random.default_rng(GRAINE)
        n_genes = u["x"].shape[0]
        par_taille = {}
        for k in TAILLES_GRILLE:
            listes = np.stack([rng.choice(n_genes, size=k, replace=False)
                               for _ in range(N_LISTES_STRUCTURE)])
            w = w_des_listes(u["bins"], listes)
            occ = np.array([classes_occupees(u["bins"], l)
                            for l in listes[:N_LISTES_CLASSES_OCCUPEES]])
            par_taille[str(k)] = {
                "W_median": float(np.median(w)),
                "W_quantiles": {str(q): float(np.quantile(w, q))
                                for q in (.05, .25, .5, .75, .95)},
                "classes_occupees_mediane": float(np.median(occ)),
                "W_median_bulk_par_grappe": calib["par_taille"][str(k)]
                    ["mediane_par_grappe"]["quantiles"]["0.5"],
            }
        lignes[t] = {
            "n_cellules": int(u["x"].shape[1]), "n_genes": n_genes,
            "taux_de_zeros": float(np.mean(u["x"] == 0.0)),
            "n_classes_non_vides": int(np.unique(u["bins"]).size),
            "plus_grande_classe": int(np.bincount(u["bins"]).max()),
            "n_donneurs": int(np.unique(u["donneurs"]).size),
            "age_min": float(u["age"].min()), "age_max": float(u["age"].max()),
            "par_taille": par_taille}
        print(f"  {t:<46} zeros {lignes[t]['taux_de_zeros']:.3f}  "
              f"classes {lignes[t]['n_classes_non_vides']:>3}", flush=True)
    ecrit(OUT / "structure06.json",
          {"nature": "W, classes occupees et taux de zeros par unite ; "
                     "aucun score, aucun age",
           "n_listes_par_taille": N_LISTES_STRUCTURE,
           "n_listes_sous_echantillon_classes_occupees": N_LISTES_CLASSES_OCCUPEES,
           "graine": GRAINE,
           "comparateur_bulk": "results/gtex/calib_structure04.json, commite "
                               "le 2026-12-20 avant l'analyse 04",
           "unites": lignes})


def travaux(phase: str, retenus: list[dict], part: str) -> list[dict]:
    n = N_DELTA if phase == "delta" else N_DESACCORDS
    i, m = (int(v) for v in part.split("/"))
    return retenus[:n][i::m]


def delta_d_un_jeu(noms, unites, genes, device) -> tuple[dict, dict]:
    """|moyenne du nul apparie| sous A moins sous B, unite par unite.

    Meme quantite que `calib_artefact04.decalages_d_une_liste`, recrite pour la
    seule raison que le bras par donneur s'ajoute ; les ponderations et les
    tirages sont importes.
    """
    out, impossibles = {}, {}
    for t in noms:
        u = unites[t]
        sig = np.array([u["pos"][g] for g in genes])
        try:
            idx = permnull.sample_matched_indices(
                u["bins"], sig, N_NULL_DELTA, np.random.default_rng(GRAINE + 1),
                contexte=f"{t}, analyse 06")
        except ValueError as e:
            impossibles[t] = str(e).split(" -- ")[-1]
            continue
        bloc = {"classes_occupees": classes_occupees(u["bins"], sig)}
        for nom, cfg in PONDERATIONS.items():
            rng = np.random.default_rng(GRAINE + 1)
            nul = CV.spearman_null_variant(u["x"], idx, u["bins"], u["age"],
                                           rng=rng, device=device, chunk=64, **cfg)
            bloc[nom] = {"moyenne": float(nul.mean()), "sd": float(nul.std()),
                         "erreur_type": float(nul.std() / np.sqrt(N_NULL_DELTA))}
        bloc["ecart_abs"] = (abs(bloc["A_scanpy_bin"]["moyenne"])
                             - abs(bloc["B_pr4373_gene"]["moyenne"]))
        out[t] = bloc
    return out, impossibles


def d_d_un_jeu(noms, unites, genes, device) -> dict:
    """D_A et D_B : unites ou la conclusion a 0,05 differe entre les deux nuls.

    Meme quantite que `score_signatures04.d_d_une_signature`, avec le bras par
    donneur en plus.
    """
    par_unite, impossibles = [], {}
    for t in noms:
        u = unites[t]
        sig = np.array([u["pos"][g] for g in genes])
        try:
            idx_m = permnull.sample_matched_indices(
                u["bins"], sig, N_NUL, np.random.default_rng(SEED + 1),
                contexte=f"{t}, analyse 06")
        except ValueError as e:
            impossibles[t] = str(e).split(" -- ")[-1]
            continue
        idx_u = permnull.sample_uniform_indices(
            u["x"].shape[0], sig, len(sig), N_NUL, np.random.default_rng(SEED + 2))
        ligne = {"unite": t, "classes_occupees": classes_occupees(u["bins"], sig)}
        for nom, cfg in PONDERATIONS.items():
            rng_o = np.random.default_rng(SEED)
            obs = np.mean([CV.observed_score(u["x"], sig, u["bins"], rng=rng_o,
                                             **cfg) for _ in range(25)], axis=0)
            rho = float(stats.spearmanr(obs, u["age"]).statistic)
            nm = CV.spearman_null_variant(u["x"], idx_m, u["bins"], u["age"],
                                          rng=np.random.default_rng(SEED + 1),
                                          device=device, chunk=64, **cfg)
            nu = CV.spearman_null_variant(u["x"], idx_u, u["bins"], u["age"],
                                          rng=np.random.default_rng(SEED + 2),
                                          device=device, chunk=64, **cfg)
            ligne[f"{nom}__rho"] = rho
            ligne[f"{nom}__p_apparie"] = float((np.sum(nm >= rho) + 1) / (N_NUL + 1))
            ligne[f"{nom}__p_uniforme"] = float((np.sum(nu >= rho) + 1) / (N_NUL + 1))
            # Bras secondaire par donneur : une observation par donneur au lieu
            # d'une par cellule. Memes listes de nul (`idx_m`) ET memes tirages
            # de controle que le bras par cellule : le decoupage en blocs de 64
            # avec un seul generateur qui avance reproduit exactement la
            # sequence de `CV.spearman_null_variant`. Ce decoupage est aussi ce
            # qui empeche de materialiser (5000, k, 1500) flottants d'un coup --
            # 2 Gio pour k = 38, 18 Gio pour k = 322.
            rng_d = np.random.default_rng(SEED + 1)
            pools_d = CV.bin_pools(u["bins"])
            nd = np.empty(idx_m.shape[0], dtype=np.float64)
            for s in range(0, idx_m.shape[0], 64):
                si = idx_m[s:s + 64]
                w_m = CV.control_weights(cfg["variant"], u["bins"], si, pools_d,
                                         cfg["ctrl_size"], rng_d)
                sc_m = CV.scores_weighted(u["x"], si, w_m,
                                          exclude_set=cfg["exclude_set"])
                nd[s:s + 64] = spearman_par_donneur(
                    np.nan_to_num(sc_m, nan=0.0), u["donneurs"], u["age"])
            rho_d = spearman_par_donneur(
                CV.observed_score(u["x"], sig, u["bins"],
                                  rng=np.random.default_rng(SEED), **cfg)[None, :],
                u["donneurs"], u["age"])[0]
            ligne[f"{nom}__rho_donneur"] = float(rho_d)
            ligne[f"{nom}__p_apparie_donneur"] = float(
                (np.sum(nd >= rho_d) + 1) / (len(nd) + 1))
        par_unite.append(ligne)
    out = {"n_unites_utilisees": len(par_unite),
           "n_unites_sans_nul_apparie": len(impossibles),
           "unites_sans_nul_apparie": impossibles, "par_unite": par_unite}
    for nom in PONDERATIONS:
        pa = np.array([l[f"{nom}__p_apparie"] for l in par_unite])
        pu = np.array([l[f"{nom}__p_uniforme"] for l in par_unite])
        out[f"D_{nom}"] = int(np.sum((pa < SEUIL_SIGNIFICATIF)
                                     != (pu < SEUIL_SIGNIFICATIF)))
    return out


def phase_calcul(phase, retenus, noms, unites, part, device) -> None:
    CKPT.mkdir(parents=True, exist_ok=True)
    emp_u = lit(OUT / "unites06.json")["empreinte_univers"]
    for x in travaux(phase, retenus, part):
        f = CKPT / f"{phase}_{x['nom']}.json"
        emp = empreinte(phase, x["nom"], x["genes"], len(noms), emp_u,
                        PONDERATIONS, N_NULL_DELTA if phase == "delta" else N_NUL,
                        N_CELLULES, GRAINE)
        if f.exists() and lit(f)["empreinte"] == emp:
            continue
        t0 = time.perf_counter()
        base = {"nom": x["nom"], "collection": x["collection"], "k": x["k"],
                "k_bulk": x["k_bulk"], "empreinte": emp}
        if phase == "delta":
            dec, imp = delta_d_un_jeu(noms, unites, x["genes"], device)
            base.update(ecartee=len(imp) > len(noms) // 10,
                        unites_sans_nul_apparie=imp, par_unite=dec)
            if not base["ecartee"]:
                base["delta_median"] = float(np.median(
                    [v["ecart_abs"] for v in dec.values()]))
                base["classes_occupees_mediane"] = float(np.median(
                    [v["classes_occupees"] for v in dec.values()]))
        else:
            base.update(d_d_un_jeu(noms, unites, x["genes"], device))
        base["secondes"] = round(time.perf_counter() - t0)
        ecrit(f, base)
        print(f"  {phase} {x['nom'][:52]:<52} k={x['k']:>3} "
              f"{base['secondes']:>5} s", flush=True)


def phase_sonde(retenus, noms, unites, device) -> None:
    """Mesure le cout d'une unite de travail SANS ecrire de Delta.

    Le depot exige qu'un chiffre de cout sorte d'un fichier et non d'une regle de
    trois. Mesurer le cout demande de faire tourner le calcul une fois ; pour que
    cela ne soit pas un resultat lu avant le pre-enregistrement, la sonde emploie
    une liste aleatoire de graine jetable, et n'ecrit QUE des durees.
    """
    rng = np.random.default_rng(999)
    n_genes = unites[noms[0]]["x"].shape[0]
    genes = [list(unites[noms[0]]["pos"])[i]
             for i in rng.choice(n_genes, size=124, replace=False)]
    t0 = time.perf_counter()
    delta_d_un_jeu(noms[:1], unites, genes, device)
    t_delta = time.perf_counter() - t0
    t0 = time.perf_counter()
    d_d_un_jeu(noms[:1], unites, genes, device)
    t_des = time.perf_counter() - t0
    ecrit(OUT / "cout06.json", {
        "nature": "durees seules ; aucun Delta, aucune p-value n'est ecrit ici",
        "liste_de_sonde": "124 genes tires avec la graine jetable 999, hors "
                          "population de l'analyse",
        "n_unites": len(noms), "n_cellules_par_unite": N_CELLULES,
        "secondes_delta_par_unite": round(t_delta, 1),
        "secondes_desaccords_par_unite": round(t_des, 1),
        "heures_phase_delta_estimees":
            round(t_delta * len(noms) * N_DELTA / 3600, 2),
        "heures_phase_desaccords_estimees":
            round(t_des * len(noms) * N_DESACCORDS / 3600, 2)})
    print(f"delta {t_delta:.1f} s/unite -> "
          f"{t_delta * len(noms) * N_DELTA / 3600:.2f} h")
    print(f"desaccords {t_des:.1f} s/unite -> "
          f"{t_des * len(noms) * N_DESACCORDS / 3600:.2f} h")


# ------------------------------------------------------------------ regles
def verdict_intervalle(bas, haut, seuil, sens):
    """sens=-1 : atteinte si tout l'IC est sous le seuil ; +1 : au-dessus."""
    sous, dessus = haut < seuil, bas > seuil
    a, r = (sous, dessus) if sens < 0 else (dessus, sous)
    return np.where(a, "atteinte", np.where(r, "rejetee", "indeterminee"))


def verdict_s1(bas, haut):
    """bas, haut : (..., 5) IC de l'ecart de W par taille de la grille."""
    return np.where((bas > S1_RIEN).all(-1), "atteinte",
                    np.where((haut < S1_RIEN).all(-1), "rejetee", "indeterminee"))


def verdict_s2(bas, haut):
    return verdict_intervalle(bas, haut, S2_RIEN, +1)


def verdict_s3(bas, haut):
    return verdict_intervalle(bas, haut, S3_SEUIL, -1)


def verdict_s4(rho, p, bas, haut):
    """Lien entre classes occupees et biais, a travers les unites.

    POURQUOI LA BRANCHE DE REJET N'EST PAS UNE EQUIVALENCE A ZERO. La premiere
    redaction rejetait si l'IC de rho tenait dans [-0,20 ; 0,20]. Le banc l'a
    declaree IMPOSSIBLE avant tout calcul : avec une vingtaine d'unites, la
    demi-largeur de Fisher vaut 0,37 a 0,66, donc un IC de cette etroitesse ne
    peut jamais survenir. Prouver l'absence de lien demanderait des centaines
    d'unites, que ce jeu de donnees n'a pas.

    Ce qui la remplace repond a une question que le dispositif peut trancher :
    le lien est-il AUSSI FORT que le mecanisme l'annonce. Le signe attendu est
    negatif -- moins de classes occupees, plus de biais -- et il est declare
    avant les donnees, donc un rho positif fort tombe en `rejetee`, ce qui est
    la bonne reponse.
    """
    return np.where((rho <= -S4_RHO_ATTEINTE) & (p < S4_P), "atteinte",
                    np.where(bas > -S4_RHO_ATTEINTE, "rejetee", "indeterminee"))


def verdict_s5(bas, haut, n):
    """Le rapport Delta observe / Delta predit par la relation bulk."""
    return np.where(n < S5_N_MIN, "indeterminee",
                    np.where((bas >= S5_BAS) & (haut <= S5_HAUT), "atteinte",
                             np.where((haut < S5_BAS) | (bas > S5_HAUT),
                                      "rejetee", "indeterminee")))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", required=True, choices=[
        "unites", "structure", "delta", "desaccords", "sonde", "verdicts"])
    ap.add_argument("--part", default="0/1")
    ap.add_argument("--device", default="cuda")
    a = ap.parse_args()
    if a.phase == "unites":
        phase_unites()
        return 0
    if a.device != "numpy":
        import torch
        if not torch.cuda.is_available():
            die(f"--device {a.device} demande mais torch ne voit aucun GPU. "
                f"Un calcul de plusieurs heures ne doit pas le decouvrir en route.")
    noms, unites = charge_unites()
    if a.phase == "structure":
        phase_structure(noms, unites)
        return 0
    retenus, ecartes = jeux_de_genes(unites, noms)
    if a.phase == "sonde":
        phase_sonde(retenus, noms, unites, a.device)
    elif a.phase == "verdicts":
        from verdicts06 import phase_verdicts
        phase_verdicts(noms, unites, retenus, ecartes)
    else:
        phase_calcul(a.phase, retenus, noms, unites, a.part, a.device)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
