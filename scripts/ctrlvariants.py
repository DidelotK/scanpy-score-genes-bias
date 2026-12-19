"""Les trois façons de constituer le jeu de gènes de contrôle (QUESTION-03.md).

Toutes trois calculent `moyenne(signature) - moyenne(controles)`. Elles ne
different que par la facon de choisir et de ponderer les controles.

A  `scanpy` actuel (variante "bin")
   `ctrl_size` genes tires dans chaque CLASSE d'abondance occupee par la
   signature, union, moyenne plate. Lu dans scanpy/tools/_score_genes.py 1.10.4 :
   l. 241 `for cut in np.unique(obs_cut.loc[gene_list])`, l. 249-250
   `sample(ctrl_size)`, l. 155 `union`, l. 163-167 moyenne unique.
   Les genes de la signature sont EXCLUS des controles (l. 252 `difference`).

B  PR #4373 `ctrl_per_gene` (variante "gene")
   Un jeu de `ctrl_size` genes tire POUR CHAQUE gene de la signature, dans la
   classe de ce gene ; chaque gene pese autant dans la moyenne de reference.
   Genes de la signature exclus, comme en A.

C  `Seurat::AddModuleScore` (variante "seurat")
   Tirage de `ctrl` genes par gene de la signature (l. 287-298 de
   R/utilities.R), puis MISE EN COMMUN et DEDUPLICATION (l. 299 `unique()`),
   puis moyenne plate (l. 307). La deduplication ecrase partiellement la
   ponderation : une classe tiree 11 fois ne fournit pas 11 fois plus de genes
   uniques. Defauts de Seurat : `nbin = 24`, `ctrl = 100`.
   **Seurat n'exclut PAS les genes de la signature des controles** : il n'y a
   aucun `setdiff` dans le code R. C'est une troisieme difference avec scanpy,
   en plus de la ponderation et des valeurs par defaut.

Le calcul passe par une matrice de poids (c, n_genes) multipliee par la matrice
d'expression, au lieu de collecter (c, k * ctrl_size, n_echantillons) valeurs :
meme resultat, memoire bien moindre, et les trois variantes s'expriment comme
un simple choix de poids.
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import numpy as np
from scipy.stats import rankdata

from permnull import _spearman_block_numpy


def bin_pools(bin_ids: np.ndarray) -> dict[int, np.ndarray]:
    """Positions des genes de chaque classe d'abondance."""
    order = np.argsort(bin_ids, kind="stable")
    sorted_bins = bin_ids[order]
    edges = np.flatnonzero(np.diff(sorted_bins)) + 1
    return {int(sorted_bins[s]): order[s:e]
            for s, e in zip(np.r_[0, edges], np.r_[edges, len(order)])}


def _draw(pool: np.ndarray, n_draws: int, take: int,
          rng: np.random.Generator) -> np.ndarray:
    """(n_draws, take) tirages sans remise dans `pool`, independants entre eux."""
    if take >= pool.size:
        return np.broadcast_to(pool, (n_draws, pool.size))
    r = rng.random((n_draws, pool.size))
    sel = np.argpartition(r, take - 1, axis=1)[:, :take]
    return pool[sel]


def control_weights(
    variant: str, bin_ids: np.ndarray, sig_idx: np.ndarray, pools: dict,
    ctrl_size: int, rng: np.random.Generator,
) -> np.ndarray:
    """(c, n_genes) poids des controles, une ligne par liste de genes.

    Les poids ne sont PAS encore normalises ni prives des genes de la
    signature : `scores_weighted` s'en charge, pour que l'exclusion et la
    renormalisation soient faites au meme endroit pour les trois variantes.
    """
    c, k = sig_idx.shape
    n_genes = bin_ids.size
    w = np.zeros((c, n_genes), dtype=np.float64)
    b_of = bin_ids[sig_idx]                                  # (c, k)

    if variant == "bin":
        # A : une seule selection par classe OCCUPEE, quel que soit le nombre
        # de genes de la signature dans cette classe.
        for row in range(c):
            for b in np.unique(b_of[row]):
                pool = pools[int(b)]
                take = min(ctrl_size, pool.size)
                w[row, _draw(pool, 1, take, rng)[0]] += 1.0
        return w

    # B et C : un tirage par GENE de la signature. On groupe par classe pour
    # vectoriser, en gardant un tirage independant par gene.
    # L'accumulation passe par np.bincount sur un indice aplati plutot que par
    # np.add.at, bien plus lent : c'est le goulot du calcul.
    flat_idx, flat_val = [], []
    for b in np.unique(b_of):
        mask = b_of == b                                     # (c, k)
        n_draws = int(mask.sum())
        if n_draws == 0:
            continue
        rows = np.repeat(np.arange(c), mask.sum(axis=1))
        pool = pools[int(b)]
        take = min(ctrl_size, pool.size)
        drawn = _draw(pool, n_draws, take, rng)              # (n_draws, take)
        # B : chaque gene pese 1, reparti sur ses `take` controles.
        # C : on ne retient que la presence, la deduplication venant apres.
        contrib = (1.0 / take) if variant == "gene" else 1.0
        flat_idx.append(np.repeat(rows, take) * n_genes + drawn.ravel())
        flat_val.append(np.full(drawn.size, contrib))
    if flat_idx:
        w = np.bincount(np.concatenate(flat_idx), np.concatenate(flat_val),
                        minlength=c * n_genes).reshape(c, n_genes)
    if variant == "seurat":
        np.minimum(w, 1.0, out=w)                            # unique()
    return w


def scores_weighted(
    x: np.ndarray, sig_idx: np.ndarray, w: np.ndarray, *, exclude_set: bool,
) -> np.ndarray:
    """(c, n_echantillons) scores = moyenne(signature) - moyenne ponderee(controles)."""
    c = sig_idx.shape[0]
    if exclude_set:
        w = w.copy()
        w[np.arange(c)[:, None], sig_idx] = 0.0
    tot = w.sum(axis=1, keepdims=True)
    tot[tot == 0] = np.nan
    return x[sig_idx].mean(axis=1) - (w / tot) @ x


def _scores_weighted_torch(xt, sig_idx, w, *, exclude_set: bool, dev):
    import torch
    c = sig_idx.shape[0]
    si = torch.as_tensor(sig_idx, dtype=torch.long, device=dev)
    wt = torch.as_tensor(w, dtype=torch.float64, device=dev)
    if exclude_set:
        wt = wt.clone()
        wt[torch.arange(c, device=dev).unsqueeze(1), si] = 0.0
    tot = wt.sum(dim=1, keepdim=True)
    tot = torch.where(tot == 0, torch.nan, tot)
    return xt[si].mean(dim=1) - (wt / tot) @ xt


def spearman_null_variant(
    x: np.ndarray, sig_idx: np.ndarray, bin_ids: np.ndarray, age: np.ndarray,
    *, variant: str, ctrl_size: int, rng: np.random.Generator,
    exclude_set: bool, device: str = "numpy", chunk: int = 256,
) -> np.ndarray:
    """rho(score, age) de chaque liste de `sig_idx`, sous la variante donnee.

    Les tirages de controle sont faits par bloc, pour ne jamais materialiser
    les poids des 20 000 listes a la fois.
    """
    if variant not in {"bin", "gene", "seurat"}:
        raise ValueError(f"variante inconnue : {variant!r}")
    x = np.asarray(x, dtype=np.float64)
    pools = bin_pools(bin_ids)
    age_ranks = rankdata(np.asarray(age, dtype=np.float64)).astype(np.float64)
    n_sets = sig_idx.shape[0]
    out = np.empty(n_sets, dtype=np.float64)

    use_torch = device != "numpy"
    if use_torch:
        import torch
        dev = torch.device(device)
        xt = torch.as_tensor(x, dtype=torch.float64, device=dev)
        at = torch.as_tensor(age_ranks, dtype=torch.float64, device=dev)
        at = at - at.mean()
        a_ss = (at * at).sum()

    for s in range(0, n_sets, chunk):
        e = min(s + chunk, n_sets)
        si = sig_idx[s:e]
        w = control_weights(variant, bin_ids, si, pools, ctrl_size, rng)
        if not use_torch:
            sc = scores_weighted(x, si, w, exclude_set=exclude_set)
            out[s:e] = _spearman_block_numpy(np.nan_to_num(sc, nan=0.0), age_ranks)
            continue
        sc = _scores_weighted_torch(xt, si, w, exclude_set=exclude_set, dev=dev)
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


def observed_score(
    x: np.ndarray, sig_idx: np.ndarray, bin_ids: np.ndarray, *,
    variant: str, ctrl_size: int, rng: np.random.Generator, exclude_set: bool,
) -> np.ndarray:
    """Score observe d'UNE liste de genes (la signature elle-meme)."""
    si = np.asarray(sig_idx).reshape(1, -1)
    w = control_weights(variant, bin_ids, si, bin_pools(bin_ids), ctrl_size, rng)
    return scores_weighted(np.asarray(x, dtype=np.float64), si, w,
                           exclude_set=exclude_set)[0]
