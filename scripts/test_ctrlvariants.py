"""Verifie les trois variantes de controle (QUESTION-03.md section 2).

Les tirages etant aleatoires, comparer deux implementations sur la moyenne de
quelques dizaines de tirages confond l'erreur de Monte-Carlo avec un defaut.
Les verifications ci-dessous sont donc DETERMINISTES partout ou c'est possible,
et la seule comparaison statistique est assortie de sa propre barre d'erreur.

1. `scores_weighted` contre un calcul a la main, poids explicites.      exact
2. La variante "bin" reproduit EXACTEMENT `score_control_subtracted`,
   dont `test_score_genes.py` etablit l'equivalence a scanpy, quand on
   lui donne le meme jeu de controles.                                  exact
3. Invariants structurels des poids des trois variantes.                exact
4. Backends numpy et cuda sur le nul.                                   exact
5. Moyenne du nul des trois variantes, avec erreur type.           statistique

Usage : python scripts/test_ctrlvariants.py [--device cuda]
Sortie : code 0 si tout concorde, 1 sinon.
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import _torch_first  # noqa: F401

import argparse
import json

import numpy as np
import pandas as pd

import ctrlvariants as CV
import permnull
from analyze import N_BINS, score_control_subtracted
from common import RESULTS

TOL = 1e-10


def scanpy_control_set(expr: pd.DataFrame, genes, ctrl_size, n_bins, seed):
    """Le jeu de controles que choisit scanpy, extrait pour pouvoir le rejouer.

    Reprend mot pour mot la selection de `analyze.score_control_subtracted`,
    elle-meme verifiee identique a scanpy.tl.score_genes a 1e-14 pres.
    """
    np.random.seed(seed)
    obs_avg = expr.mean(axis=1)
    obs_avg = obs_avg[np.isfinite(obs_avg)]
    n_items = int(np.round(len(obs_avg) / (n_bins - 1)))
    obs_cut = obs_avg.rank(method="min") // n_items
    gl = pd.Index([g for g in genes if g in obs_cut.index])
    control = pd.Index([], dtype=object)
    for cut in np.unique(obs_cut.loc[gl]):
        r_genes = obs_cut[obs_cut == cut].index
        if ctrl_size < len(r_genes):
            r_genes = r_genes.to_series().sample(ctrl_size).index
        control = control.union(r_genes.difference(gl))
    return gl, control


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--n-genes", type=int, default=4000)
    ap.add_argument("--n-samples", type=int, default=60)
    ap.add_argument("--n-sets", type=int, default=4000)
    args = ap.parse_args()

    rng0 = np.random.default_rng(12345)
    n_g, n_s = args.n_genes, args.n_samples
    base = rng0.lognormal(mean=2.0, sigma=2.0, size=n_g)[:, None]
    x = np.log2(base * rng0.lognormal(0, 0.6, size=(n_g, n_s)) + 1.0)
    names = [f"G{i:05d}" for i in range(n_g)]
    expr = pd.DataFrame(x, index=names)
    age = rng0.uniform(20, 90, size=n_s)
    bins = permnull.scanpy_bins(x.mean(axis=1), N_BINS)
    pos_of = {g: i for i, g in enumerate(names)}

    # Signature deliberement desequilibree sur les classes d'abondance : c'est
    # exactement le cas ou les variantes doivent differer.
    order = np.argsort(-x.mean(axis=1))
    # 90 genes pris dans la classe la plus abondante (~166 genes) n'y laissaient
    # pas 90 genes hors signature : la garde du defaut 5 arretait la suite avant
    # l'epreuve 4, et les resultats persistes dataient d'avant cette garde. 60
    # garde le desequilibre voulu tout en laissant un nul apparie possible.
    sig_pos = np.sort(np.r_[order[:60], order[n_g // 2: n_g // 2 + 20], order[-14:]])
    sig_names = [names[i] for i in sig_pos]
    occ = np.unique(bins[sig_pos])
    counts = np.array([(bins[sig_pos] == b).sum() for b in occ])
    ok = True
    print(f"matrice {n_g} x {n_s} | signature {len(sig_pos)} genes")
    print(f"classes occupees : {len(occ)} sur {len(np.unique(bins))} | "
          f"genes par classe : min {counts.min()}, max {counts.max()}\n")

    # -- 1. scores_weighted contre un calcul a la main --------------------
    w = np.zeros((2, n_g))
    w[0, [5, 9, 11]] = [1.0, 2.0, 1.0]
    w[1, [3, 7]] = [0.5, 0.5]
    si = np.array([sig_pos[:10], sig_pos[5:15]])
    got = CV.scores_weighted(x, si, w, exclude_set=False)
    exp0 = x[si[0]].mean(axis=0) - (1 * x[5] + 2 * x[9] + 1 * x[11]) / 4
    exp1 = x[si[1]].mean(axis=0) - (0.5 * x[3] + 0.5 * x[7]) / 1.0
    d1 = max(float(np.max(np.abs(got[0] - exp0))), float(np.max(np.abs(got[1] - exp1))))
    st = "OK" if d1 < TOL else "ECHEC"; ok &= st == "OK"
    persist = {"tolerance": TOL}
    persist["moyenne_ponderee_vs_main"] = float(d1)
    print(f"1. moyenne ponderee contre calcul a la main : {d1:.3e}  [{st}]")

    # -- 2. "bin" reproduit exactement le score valide contre scanpy ------
    worst = 0.0
    for seed in range(12):
        gl, ctrl = scanpy_control_set(expr, sig_names, 50, N_BINS, seed)
        wref = np.zeros((1, n_g))
        wref[0, [pos_of[g] for g in ctrl]] = 1.0
        mine = CV.scores_weighted(x, np.array([[pos_of[g] for g in gl]]), wref,
                                  exclude_set=False)[0]
        ref = score_control_subtracted(expr, sig_names, ctrl_size=50,
                                       n_bins=N_BINS, random_state=seed)
        worst = max(worst, float(np.max(np.abs(mine - ref))))
    st = "OK" if worst < TOL else "ECHEC"; ok &= st == "OK"
    persist["meme_controles_que_scanpy_12_graines"] = float(worst)
    print(f"2. meme jeu de controles que scanpy -> meme score (12 graines) : "
          f"{worst:.3e}  [{st}]")

    # -- 2 bis. B et C contre une implementation naive, ecrite separement --
    # Le pre-enregistrement exigeait une implementation de reference naive pour
    # CHAQUE variante. L'epreuve 2 ne couvrait que A, alors que B est la variante
    # PRIMAIRE : c'est elle qui porte D_B, F_B et S_B, et c'est contre elle que C
    # et C' sont mesurees. Une relecture adverse l'a releve.
    #
    # L'appariement du tirage aleatoire n'est pas le sujet : on FIXE ici une
    # affectation de controles par gene, puis on compare deux calculs du score a
    # partir de la meme affectation. Formule naive, derivee du principe et non du
    # code : B donne a chaque gene de la signature un poids 1 reparti sur ses
    # `take` controles, donc
    #     score = moyenne(signature) - (1/k) * somme_genes moyenne(x[controles du gene])
    # et C prend l'UNION des controles, chacun pesant 1 :
    #     score = moyenne(signature) - moyenne(x[union des controles])
    rng_fix = np.random.default_rng(777)
    pools_fix = CV.bin_pools(bins)
    affect = [rng_fix.choice(pools_fix[int(bins[g])],
                             size=min(50, pools_fix[int(bins[g])].size),
                             replace=False) for g in sig_pos]

    w_b = np.zeros((1, n_g))
    for ctrl in affect:
        w_b[0, ctrl] += 1.0 / ctrl.size
    got_b = CV.scores_weighted(x, np.array([sig_pos]), w_b, exclude_set=True)[0]
    # L'exclusion retire les genes de la signature APRES ponderation, donc la
    # renormalisation se fait sur le poids RESTANT : on la refait depuis le
    # principe, pas depuis le code teste.
    poids_restant = sum(sum(1 / ctrl.size for c in ctrl if c not in set(sig_pos))
                        for ctrl in affect)
    naif_b = x[sig_pos].mean(axis=0) - sum(
        sum(x[c] / ctrl.size for c in ctrl if c not in set(sig_pos))
        for ctrl in affect) / poids_restant
    d_b = float(np.max(np.abs(got_b - naif_b)))
    st = "OK" if d_b < TOL else "ECHEC"; ok &= st == "OK"
    persist["B_contre_implementation_naive"] = d_b
    print(f"2 bis. B contre une implementation naive (affectation fixee) : "
          f"{d_b:.3e}  [{st}]")

    w_c = np.zeros((1, n_g))
    for ctrl in affect:
        w_c[0, ctrl] = 1.0
    got_c = CV.scores_weighted(x, np.array([sig_pos]), w_c, exclude_set=False)[0]
    union = sorted(set(int(c) for ctrl in affect for c in ctrl))
    naif_c = x[sig_pos].mean(axis=0) - x[union].mean(axis=0)
    d_c = float(np.max(np.abs(got_c - naif_c)))
    st = "OK" if d_c < TOL else "ECHEC"; ok &= st == "OK"
    persist["C_contre_implementation_naive"] = d_c
    print(f"       C contre une implementation naive (meme affectation) : "
          f"{d_c:.3e}  [{st}]")

    # -- 3. invariants structurels des poids ------------------------------
    print("\n3. invariants des poids")
    pools = CV.bin_pools(bins)
    k = len(sig_pos)
    sset = np.array([sig_pos])
    checks = []
    wb = CV.control_weights("bin", bins, sset, pools, 50, np.random.default_rng(1))
    exp_total = sum(min(50, pools[int(b)].size) for b in occ)
    checks.append(("bin : poids tous a 1", bool(np.all(np.isin(wb[0][wb[0] > 0], [1.0])))))
    checks.append((f"bin : {exp_total} controles, un tirage par classe occupee",
                   abs(wb.sum() - exp_total) < TOL))
    wg = CV.control_weights("gene", bins, sset, pools, 50, np.random.default_rng(1))
    checks.append((f"gene : poids total = {k} (un par gene de la signature)",
                   abs(wg.sum() - k) < 1e-9))
    per_bin = np.array([wg[0][pools[int(b)]].sum() for b in occ])
    checks.append(("gene : poids par classe proportionnel au nombre de genes",
                   bool(np.allclose(per_bin, counts, atol=1e-9))))
    ws = CV.control_weights("seurat", bins, sset, pools, 100, np.random.default_rng(1))
    checks.append(("seurat : poids binaires apres unique()",
                   bool(np.all(np.isin(ws[0][ws[0] > 0], [1.0])))))
    # Seurat tire `ctrl` genes n_b fois dans la classe b, puis deduplique.
    # Chaque gene de la classe a une chance t/P d'etre tire a chaque fois, donc
    # le nombre attendu de genes UNIQUES vaut P * (1 - (1 - t/P)^n_b). C'est
    # cette saturation qui fait que Seurat ne pondere que partiellement.
    got_u = np.array([ws[0][pools[int(b)]].sum() for b in occ])
    exp_u = np.array([(P := pools[int(b)].size) *
                      (1 - (1 - min(100, P) / P) ** n)
                      for b, n in zip(occ, counts)])
    # Cette epreuve-ci ne discrimine presque rien, et il faut le dire : avec
    # ctrl = 100 dans des pools de ~166, quelques tirages epuisent le pool, les
    # deux membres valent P, et la tolerance admet 4*sqrt(P) genes d'ecart. Toute
    # implementation qui unionne assez de tirages la passe.
    checks.append((f"seurat : saturation attendue en regime SATURE, peu "
                   f"discriminant (ecart max {np.max(np.abs(got_u - exp_u)):.1f} "
                   f"gene(s), tolerance {4 * np.sqrt(exp_u).max():.1f})",
                   bool(np.max(np.abs(got_u - exp_u)) < 4 * np.sqrt(exp_u).max())))
    # Le regime de GTEx est l'inverse : ~34 500 genes sur 24 classes, donc des
    # pools d'environ 1 440 pour ctrl = 100 et 1 a 20 genes de signature par
    # classe. La deduplication n'y pondere que PARTIELLEMENT, et c'est la que se
    # joue le rapport de largeur R = 0,9783. On le teste donc aussi la. Le jeu
    # synthetique a 60 genes de signature dans sa plus grosse classe, contre 1 a
    # 20 sur GTEx : ce n'est pas le rapport ctrl/pool qu'on reproduit, mais le
    # TAUX D'OCCUPATION du pool, qui vaut ici 0,22 a 0,66 contre 0,24 a 0,93 sur
    # GTEx. La formule y est informative, au lieu de degenerer en P.
    ctrl_ns = 3
    ws_ns = CV.control_weights("seurat", bins, sset, pools, ctrl_ns,
                               np.random.default_rng(2))
    got_ns = np.array([ws_ns[0][pools[int(b)]].sum() for b in occ])
    exp_ns = np.array([(P := pools[int(b)].size) *
                       (1 - (1 - min(ctrl_ns, P) / P) ** n)
                       for b, n in zip(occ, counts)])
    # Ecart-type du nombre de genes uniques, loi d'occupation : chaque gene du
    # pool est pris ou non, independamment des autres a cette approximation.
    q_ns = np.array([(1 - min(ctrl_ns, pools[int(b)].size) / pools[int(b)].size) ** n
                     for b, n in zip(occ, counts)])
    pools_sizes = np.array([pools[int(b)].size for b in occ])
    sd_ns = np.sqrt(pools_sizes * q_ns * (1 - q_ns))
    sature = bool(np.all(exp_ns < 0.95 * pools_sizes))
    checks.append((f"seurat : regime NON sature teste "
                   f"(attendu {exp_ns.min():.0f}-{exp_ns.max():.0f} genes uniques "
                   f"sur des pools de {pools_sizes.min()}-{pools_sizes.max()}, "
                   f"loin de la saturation : {sature})", sature))
    checks.append((f"seurat : saturation attendue en regime NON sature "
                   f"(ecart max {np.max(np.abs(got_ns - exp_ns)):.1f} gene(s), "
                   f"tolerance 4 ET = {4 * sd_ns.max():.1f})",
                   bool(np.max(np.abs(got_ns - exp_ns)) < 4 * sd_ns.max())))
    for label, good in checks:
        ok &= good
        persist.setdefault("invariants", {})[label] = bool(good)
        print(f"   {'OK   ' if good else 'ECHEC'} {label}")

    # -- 4. backends ------------------------------------------------------
    print("\n4. backends numpy et cuda sur le nul apparie")
    idx = permnull.sample_matched_indices(bins, sig_pos, 400,
                                          np.random.default_rng(3))
    for variant, ctrl, excl in (("bin", 50, True), ("gene", 50, True),
                                ("seurat", 100, False)):
        a = CV.spearman_null_variant(x, idx, bins, age, variant=variant,
                                     ctrl_size=ctrl, rng=np.random.default_rng(11),
                                     exclude_set=excl, device="numpy")
        try:
            b = CV.spearman_null_variant(x, idx, bins, age, variant=variant,
                                         ctrl_size=ctrl,
                                         rng=np.random.default_rng(11),
                                         exclude_set=excl, device=args.device)
        except Exception as exc:                                  # noqa: BLE001
            print(f"   {variant:<7} backend {args.device} indisponible : {exc}")
            continue
        d = float(np.max(np.abs(a - b)))
        st = "OK" if d < TOL else "ECHEC"; ok &= st == "OK"
        persist.setdefault("numpy_vs_cuda", {})[variant] = float(d)
        print(f"   {variant:<7} max|delta| = {d:.3e}  [{st}]")

    # -- 5. moyenne du nul, avec son erreur type --------------------------
    print(f"\n5. moyenne du nul apparie, {args.n_sets} listes (informatif)")
    print("   Attention : une moyenne non nulle n'est PAS un defaut du code.")
    print("   Les scores des listes partagent une composante commune ; si celle-ci")
    print("   correle avec le vecteur d'age tire ici, toutes les listes heritent de")
    print("   cette correlation. L'echelle pertinente est l'erreur d'echantillonnage")
    print(f"   d'une correlation, 1/racine(n-3) = {1/np.sqrt(n_s-3):.3f}, et non")
    print("   l'erreur type de la moyenne sur les listes. C'est precisement le")
    print("   phenomene que l'analyse 03 mesure sur donnees reelles.")
    idx = permnull.sample_matched_indices(bins, sig_pos, args.n_sets,
                                          np.random.default_rng(5))
    for variant, ctrl, excl in (("bin", 50, True), ("gene", 50, True),
                                ("seurat", 100, False)):
        v = CV.spearman_null_variant(x, idx, bins, age, variant=variant,
                                     ctrl_size=ctrl, rng=np.random.default_rng(21),
                                     exclude_set=excl, device=args.device)
        se = v.std() / np.sqrt(len(v))
        persist.setdefault("moyenne_du_nul", {})[variant] = {
            "moyenne": float(v.mean()), "erreur_type": float(se)}
        print(f"   {variant:<7} moyenne {v.mean():+.4f} +/- {se:.4f} "
              f"(ecart-type {v.std():.4f})")

    # Le rapport 03 cite ces ecarts : ils doivent sortir d'un fichier.
    persist["tout_concorde"] = bool(ok)
    RESULTS.mkdir(parents=True, exist_ok=True)
    dest = RESULTS / "tests_variantes_controle.json"
    dest.write_text(json.dumps(persist, indent=2))
    print("\n" + ("TOUT CONCORDE" if ok else "ECHEC — ne pas utiliser ces variantes"))
    print(f"Ecrit : {dest}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
