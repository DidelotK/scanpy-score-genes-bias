"""Noyau vectorise du controle negatif : scores de listes aleatoires + Spearman.

Deux backends interchangeables, meme algorithme et memes resultats :
  - "numpy" : CPU
  - "torch" : GPU CUDA (RTX 5090 = Blackwell sm_120, exige un build cu128+)

Principe (identique dans les deux backends)
-------------------------------------------
1. La matrice d'expression est z-scoree UNE SEULE FOIS, par gene.
2. Les rangs de l'age sont calcules UNE SEULE FOIS (ils ne changent jamais
   d'un tirage a l'autre).
3. Les R listes aleatoires sont scorees en bloc : score = moyenne des lignes
   z-scorees des genes de la liste.
4. Les R correlations de Spearman sont obtenues en bloc, comme un Pearson sur
   les rangs.

Tous les calculs de correlation sont faits en float64, GPU inclus : sur des
sommes de rangs, float32 perd trop de chiffres significatifs.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import rankdata


# ------------------------------------------------------------ preparation
def zscore_matrix(expr_values: np.ndarray) -> np.ndarray:
    """Z-score par gene (ligne). Les genes de variance nulle deviennent 0."""
    x = np.asarray(expr_values, dtype=np.float64)
    mu = x.mean(axis=1, keepdims=True)
    sd = x.std(axis=1, ddof=1, keepdims=True)
    sd[sd == 0] = np.nan
    z = (x - mu) / sd
    return np.nan_to_num(z, nan=0.0)


def sample_matched_indices(
    bin_ids: np.ndarray, sig_pos: np.ndarray, n_sets: int, rng: np.random.Generator,
    contexte: str = "",
) -> np.ndarray:
    """Indices des R listes aleatoires appariees sur l'abondance.

    Chaque liste reprend exactement le meme nombre de genes par classe
    d'abondance que la signature. Renvoie un tableau (n_sets, k).
    """
    bins, counts = np.unique(bin_ids[sig_pos], return_counts=True)
    sig_set = set(sig_pos.tolist())
    blocks = []
    # Une classe d'abondance dont le pool est epuise faisait disparaitre le
    # bloc entier, et `min(k, pool.size)` le faisait retrecir : les listes du
    # nul comptaient alors MOINS de genes que la signature, en silence, tandis
    # que le nul uniforme en renvoyait toujours exactement k. Les deux nuls
    # n'etaient plus comparables, ce dont depend toute l'analyse 02.
    manquants = []
    for b, k in zip(bins, counts):
        pool = np.array([i for i in np.flatnonzero(bin_ids == b) if i not in sig_set])
        if pool.size < k:
            manquants.append((int(b), int(k), int(pool.size)))
            continue
        take = int(min(k, pool.size))
        # Tirage sans remise a l'interieur de chaque classe, independamment par
        # liste : argsort d'uniformes, vectorise sur les R listes.
        order = np.argsort(rng.random((n_sets, pool.size)), axis=1)[:, :take]
        blocks.append(pool[order])
    if manquants:
        ou = f"{contexte} : " if contexte else ""
        detail = "; ".join(
            f"classe {b} demande {k} genes, le pool n'en offre que {p}"
            for b, k, p in manquants)
        raise ValueError(
            f"{ou}nul apparie impossible, {len(manquants)} classe(s) "
            f"d'abondance epuisee(s) -- {detail}. Les listes du nul seraient "
            f"plus petites que la signature ({len(sig_pos)} genes), donc non "
            "comparables au nul uniforme. Signature trop grande ou trop "
            "concentree pour ce jeu de donnees.")
    if not blocks:
        raise ValueError("aucune classe d'abondance exploitable")
    return np.concatenate(blocks, axis=1)


def sample_uniform_indices(
    n_genes: int, sig_pos: np.ndarray, k: int, n_sets: int,
    rng: np.random.Generator,
) -> np.ndarray:
    """Indices des R listes tirees uniformement (nul NON apparie, type markeR)."""
    pool = np.setdiff1d(np.arange(n_genes), sig_pos)
    order = np.argsort(rng.random((n_sets, pool.size)), axis=1)[:, :k]
    return pool[order]


# ------------------------- nul sur le score primaire (controle soustrait) ---
def scanpy_bins(mean_expr: np.ndarray, n_bins: int = 25) -> np.ndarray:
    """Classes d'abondance selon la regle exacte de scanpy.tl.score_genes.

    rank(method="min") // round(G / (n_bins - 1)) -- et NON des quantiles de
    meme effectif. Reproduit pour que le nul utilise le meme decoupage que le
    score primaire.
    """
    r = rankdata(mean_expr, method="min").astype(np.float64)
    n_items = int(np.round(len(mean_expr) / (n_bins - 1)))
    return (r // max(n_items, 1)).astype(np.int64)


def sample_bin_controls(
    bin_ids: np.ndarray, occupied_bins: np.ndarray, ctrl_size: int,
    n_sets: int, rng: np.random.Generator, journal: dict | None = None,
) -> np.ndarray:
    """(n_sets, m) indices de controle : ctrl_size genes par classe occupee.

    Reproduit la selection de scanpy : pour chaque classe ou la signature a au
    moins un gene, on tire ctrl_size genes DANS la classe (par classe, pas par
    gene). Les classes etant disjointes, l'union ne cree pas de doublon.

    POURQUOI IL N'Y A PAS DE GARDE « ECHOUER PLUTOT QUE RETRECIR » ICI.
    La regle du defaut 5 -- une classe epuisee doit faire echouer le tirage au
    lieu de le retrecir -- vaut pour le nul APPARIE (`sample_matched_indices`),
    ou des listes plus petites que la signature cessent d'etre comparables au
    nul uniforme. Elle ne vaut pas ici : cette fonction existe pour reproduire
    scanpy, et scanpy prend la classe ENTIERE quand elle est plus petite que
    ctrl_size, sans erreur (scanpy 1.10.4, _score_genes.py:249 -- `if ctrl_size
    < len(r_genes): r_genes = ... .sample(ctrl_size)`, donc aucun tirage et
    aucune plainte quand le pool est plus petit ; l. 243-248, une classe vide
    est seulement signalee par un avertissement). Y ajouter une erreur ferait
    diverger du logiciel dont on mesure le defaut.

    Un bloc d'erreur de `sample_matched_indices` avait ete colle ici par
    `ea4e018` ; il referencait `manquants`, `contexte` et `sig_pos`, absents de
    cette portee, et `if manquants:` etant evalue a chaque appel, la fonction
    levait une NameError systematique. Les analyses 01 et 02 ne pouvaient plus
    produire une ligne.

    Le retrecissement n'est pas silencieux pour autant : passer un dict a
    `journal` y fait consigner les classes tronquees et les classes vides, pour
    que l'appelant puisse les rapporter.
    """
    blocks, tronquees, vides = [], [], []
    for b in occupied_bins:
        pool = np.flatnonzero(bin_ids == b)
        if pool.size == 0:
            vides.append(int(b))
            continue
        take = int(min(ctrl_size, pool.size))
        if take < ctrl_size:
            tronquees.append((int(b), int(ctrl_size), int(pool.size)))
        order = np.argsort(rng.random((n_sets, pool.size)), axis=1)[:, :take]
        blocks.append(pool[order])
    if journal is not None:
        journal["classes_tronquees"] = tronquees
        journal["classes_vides"] = vides
        journal["n_controles_par_liste"] = (
            int(sum(b.shape[1] for b in blocks)) if blocks else 0)
    if not blocks:
        raise ValueError("aucune classe d'abondance occupee")
    return np.concatenate(blocks, axis=1)


def _cs_scores_numpy(x, sig_idx, ctrl_idx, n_genes):
    """Scores controle-soustraits d'un bloc de listes (backend numpy)."""
    c = sig_idx.shape[0]
    rows = np.arange(c)[:, None]
    inset = np.zeros((c, n_genes), dtype=bool)
    inset[rows, sig_idx] = True
    valid = ~inset[rows, ctrl_idx]                     # exclut set des controles
    cs = x[ctrl_idx]                                   # (c, m, S)
    ctrl_sum = (cs * valid[:, :, None]).sum(axis=1)
    ctrl_n = valid.sum(axis=1, keepdims=True).astype(np.float64)
    ctrl_n[ctrl_n == 0] = np.nan
    return x[sig_idx].mean(axis=1) - ctrl_sum / ctrl_n


def _cs_scores_torch(xt, sig_idx, ctrl_idx, n_genes, dev):
    import torch
    c = sig_idx.shape[0]
    si = torch.as_tensor(sig_idx, dtype=torch.long, device=dev)
    ci = torch.as_tensor(ctrl_idx, dtype=torch.long, device=dev)
    rows = torch.arange(c, device=dev).unsqueeze(1)
    inset = torch.zeros((c, n_genes), dtype=torch.bool, device=dev)
    inset[rows, si] = True
    valid = ~inset[rows, ci]
    cs = xt[ci]
    ctrl_sum = (cs * valid.unsqueeze(-1).to(torch.float64)).sum(dim=1)
    ctrl_n = valid.sum(dim=1, keepdim=True).to(torch.float64)
    ctrl_n = torch.where(ctrl_n == 0, torch.nan, ctrl_n)
    return xt[si].mean(dim=1) - ctrl_sum / ctrl_n


def spearman_null_control_subtracted(
    x: np.ndarray, sig_idx: np.ndarray, ctrl_idx: np.ndarray, age: np.ndarray,
    *, device: str = "numpy", chunk: int = 256,
) -> np.ndarray:
    """rho(score, age) pour des listes scorees comme le SCORE PRIMAIRE.

    x       : matrice d'expression NON z-scoree (genes x echantillons)
    sig_idx : (R, k) positions des genes de chaque liste
    ctrl_idx: (R, m) positions des genes de controle de chaque liste
    """
    x = np.asarray(x, dtype=np.float64)
    age_ranks = rankdata(np.asarray(age, dtype=np.float64)).astype(np.float64)
    n_sets, n_genes = sig_idx.shape[0], x.shape[0]
    out = np.empty(n_sets, dtype=np.float64)

    if device == "numpy":
        for s in range(0, n_sets, chunk):
            e = min(s + chunk, n_sets)
            sc = _cs_scores_numpy(x, sig_idx[s:e], ctrl_idx[s:e], n_genes)
            out[s:e] = _spearman_block_numpy(np.nan_to_num(sc, nan=0.0), age_ranks)
        return out

    import torch
    dev = torch.device(device)
    xt = torch.as_tensor(x, dtype=torch.float64, device=dev)
    at = torch.as_tensor(age_ranks, dtype=torch.float64, device=dev)
    at = at - at.mean()
    a_ss = (at * at).sum()
    for s in range(0, n_sets, chunk):
        e = min(s + chunk, n_sets)
        sc = _cs_scores_torch(xt, sig_idx[s:e], ctrl_idx[s:e], n_genes, dev)
        sc = torch.nan_to_num(sc, nan=0.0)
        order = sc.argsort(dim=1)
        ranks = torch.empty_like(order)
        ar = torch.arange(sc.shape[1], device=dev).expand_as(order)
        ranks.scatter_(1, order, ar)
        sr = ranks.to(torch.float64)
        sr = sr - sr.mean(dim=1, keepdim=True)
        denom = torch.sqrt((sr * sr).sum(dim=1) * a_ss)
        denom = torch.where(denom == 0, torch.nan, denom)
        out[s:e] = torch.nan_to_num((sr @ at) / denom, nan=0.0).cpu().numpy()
    return out


# ------------------------------------------------------------ backend numpy
def _spearman_block_numpy(scores: np.ndarray, age_ranks: np.ndarray) -> np.ndarray:
    """rho de Spearman entre chaque ligne de `scores` et l'age, en bloc."""
    sr = rankdata(scores, axis=1).astype(np.float64)
    a = age_ranks - age_ranks.mean()
    s = sr - sr.mean(axis=1, keepdims=True)
    denom = np.sqrt((s * s).sum(axis=1) * (a * a).sum())
    denom[denom == 0] = np.nan
    return np.nan_to_num((s @ a) / denom, nan=0.0)


def _run_numpy(z: np.ndarray, idx: np.ndarray, age_ranks: np.ndarray,
               chunk: int) -> np.ndarray:
    out = np.empty(idx.shape[0], dtype=np.float64)
    for s in range(0, idx.shape[0], chunk):
        sl = slice(s, min(s + chunk, idx.shape[0]))
        scores = z[idx[sl]].mean(axis=1)          # (c, n_samples)
        out[sl] = _spearman_block_numpy(scores, age_ranks)
    return out


# ------------------------------------------------------------ backend torch
def _run_torch(z: np.ndarray, idx: np.ndarray, age_ranks: np.ndarray,
               chunk: int, device: str) -> np.ndarray:
    import torch
    dev = torch.device(device)
    # float64 impose : voir docstring du module.
    zt = torch.as_tensor(z, dtype=torch.float64, device=dev)
    at = torch.as_tensor(age_ranks, dtype=torch.float64, device=dev)
    at = at - at.mean()
    a_ss = (at * at).sum()

    out = torch.empty(idx.shape[0], dtype=torch.float64, device=dev)
    for s in range(0, idx.shape[0], chunk):
        e = min(s + chunk, idx.shape[0])
        it = torch.as_tensor(idx[s:e], dtype=torch.long, device=dev)
        scores = zt[it].mean(dim=1)               # (c, n_samples)
        # Rangs moyens le long des echantillons. Les scores sont des flottants
        # continus : les ex aequo exacts sont negligeables, mais on utilise
        # quand meme le double argsort, qui donne les rangs ordinaires.
        order = scores.argsort(dim=1)
        ranks = torch.empty_like(order)
        ar = torch.arange(scores.shape[1], device=dev).expand_as(order)
        ranks.scatter_(1, order, ar)
        sr = ranks.to(torch.float64)
        sr = sr - sr.mean(dim=1, keepdim=True)
        denom = torch.sqrt((sr * sr).sum(dim=1) * a_ss)
        denom = torch.where(denom == 0, torch.nan, denom)
        out[s:e] = torch.nan_to_num((sr @ at) / denom, nan=0.0)
    return out.cpu().numpy()


# ------------------------------------------------------------ api
def spearman_null(
    z: np.ndarray, idx: np.ndarray, age: np.ndarray, *,
    device: str = "numpy", chunk: int = 2000,
) -> np.ndarray:
    """rho(score, age) pour chaque liste de genes decrite par `idx`.

    z    : matrice z-scoree (genes x echantillons)
    idx  : (n_sets, k) positions de genes
    age  : ages des donneurs
    device : "numpy", "cuda" ou "cpu" (les deux derniers via torch)
    """
    age_ranks = rankdata(np.asarray(age, dtype=np.float64)).astype(np.float64)
    if device == "numpy":
        return _run_numpy(z, idx, age_ranks, chunk)
    return _run_torch(z, idx, age_ranks, chunk, device)


def score_sets(z: np.ndarray, idx: np.ndarray) -> np.ndarray:
    """Scores z-moyens des listes decrites par idx (pour verification)."""
    return z[idx].mean(axis=1)
