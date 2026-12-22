"""Epreuves du code propre a l'analyse 06.

Ce qui est importe des analyses 03 a 05 est deja couvert par `test_ctrlvariants.py`
et `test_score_genes.py`. Ce qui est NEUF ici, et donc non couvert, est de trois
sortes, et chacune a son epreuve :

  1. `spearman_par_donneur`, l'agregation du bras secondaire ;
  2. `tirage_stratifie`, le sous-echantillonnage des cellules ;
  3. les enveloppes `delta_d_un_jeu` et `d_d_un_jeu`, qui ont ete RECRITES pour
     ajouter le bras par donneur. L'epreuve la plus importante du fichier
     verifie qu'elles rendent, sur la meme entree, exactement ce que rendent
     `calib_artefact04.decalages_d_une_liste` et
     `score_signatures04.d_d_une_signature` -- sans quoi « le harnais est
     reutilise » serait une affirmation et non un fait.

Les verdicts sont eprouves sur des cas construits a la main, branche par branche.
Le banc d'essai verifie qu'aucune branche n'est morte ; ces epreuves verifient
qu'elles repondent ce qu'elles doivent sur des valeurs connues.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/test_sc06.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import _torch_first  # noqa: F401

import json

import numpy as np
from scipy import stats

import calib_artefact04 as C4
import permnull
import sc06 as S
import score_signatures04 as S4
from analyze import N_BINS

ECHECS: list[str] = []
TOL = 1e-12


def verifie(nom: str, ok: bool, detail: str = "") -> None:
    print(f"  [{'ok  ' if ok else 'ECHEC'}] {nom}" + (f" -- {detail}" if detail else ""))
    if not ok:
        ECHECS.append(nom)


def unite_synthetique(n_genes=1200, n_cellules=90, graine=0) -> dict:
    """Une unite creuse de forme realiste : beaucoup de zeros, ages par donneur."""
    rng = np.random.default_rng(graine)
    x = np.zeros((n_genes, n_cellules))
    actifs = rng.random((n_genes, n_cellules)) < 0.12       # ~88 % de zeros
    x[actifs] = rng.exponential(1.5, size=int(actifs.sum()))
    np.log2(x + 1.0, out=x)
    donneurs = np.array([f"d{j // 6}" for j in range(n_cellules)])
    ages = np.array([25.0 + 3 * (j // 6) for j in range(n_cellules)])
    return {"x": x, "age": ages, "donneurs": donneurs,
            "bins": permnull.scanpy_bins(x.mean(axis=1), N_BINS),
            "pos": {f"G{i}": i for i in range(n_genes)}}


def test_spearman_par_donneur() -> None:
    rng = np.random.default_rng(1)
    don = np.array([f"d{i // 7}" for i in range(42)])
    age = np.array([20.0 + 5 * (i // 7) for i in range(42)])
    sc = rng.normal(size=(5, 42))
    obtenu = S.spearman_par_donneur(sc, don, age)
    attendu = []
    for ligne in sc:
        u = sorted(set(don.tolist()))
        attendu.append(stats.spearmanr(
            [ligne[don == d].mean() for d in u],
            [age[don == d][0] for d in u]).statistic)
    ecart = float(np.abs(obtenu - np.array(attendu)).max())
    verifie("spearman_par_donneur = calcul naif", ecart <= TOL, f"ecart {ecart:.1e}")


def test_tirage_stratifie() -> None:
    don = np.array(["a"] * 500 + ["b"] * 300 + ["c"] * 2 + ["d"] * 198)
    pris = S.tirage_stratifie(don, 100, np.random.default_rng(S.GRAINE))
    u = set(np.unique(don[pris]).tolist())
    verifie("tirage_stratifie rend exactement n_cible", len(pris) == 100)
    verifie("tirage_stratifie garde tous les donneurs",
            u == set(np.unique(don).tolist()), f"{len(u)} donneurs")
    verifie("tirage_stratifie est deterministe", np.array_equal(
        pris, S.tirage_stratifie(don, 100, np.random.default_rng(S.GRAINE))))
    petit = S.tirage_stratifie(np.array(["a", "b"]), 100,
                               np.random.default_rng(S.GRAINE))
    verifie("tirage_stratifie ne depasse pas l'effectif disponible",
            len(petit) == 2)
    # Proportionnalite : 'a' represente la moitie des cellules.
    verifie("tirage_stratifie respecte le prorata",
            int((don[pris] == "a").sum()) == 50)


def test_equivalence_delta() -> None:
    """delta_d_un_jeu rend le meme Delta que l'analyse 04 sur la meme entree."""
    u = unite_synthetique()
    genes = [f"G{i}" for i in sorted(
        np.random.default_rng(2).choice(1200, size=40, replace=False))]
    noms, unites = ["U"], {"U": u}

    a, _ = S.delta_d_un_jeu(noms, unites, genes, "numpy")
    # L'analyse 04 attend la meme forme de dict ; sa graine est passee en
    # argument, et sc06 emploie GRAINE. On l'appelle donc avec GRAINE.
    b, _ = C4.decalages_d_une_liste({"U": u}, noms, genes,
                                    S.N_NULL_DELTA, "numpy", S.GRAINE)
    ecarts = [abs(a["U"][p]["moyenne"] - b["U"][p]["moyenne"])
              for p in ("A_scanpy_bin", "B_pr4373_gene")]
    ecarts.append(abs(a["U"]["ecart_abs"] - b["U"]["ecart_abs"]))
    verifie("delta_d_un_jeu = calib_artefact04.decalages_d_une_liste",
            max(ecarts) <= TOL, f"ecart max {max(ecarts):.1e}")

    # CONTROLE NEGATIF. Une epreuve d'egalite qui compare deux appels pilotes par
    # la meme graine pourrait etre une tautologie : si les deux cotes bougeaient
    # ensemble, l'ecart resterait nul quoi qu'on change. On verifie donc que la
    # comparaison est SENSIBLE -- avec une graine differente d'un seul cote,
    # l'ecart doit cesser d'etre nul. Mon premier controle negatif deplacait la
    # graine des deux cotes a la fois et ne prouvait rien.
    c, _ = C4.decalages_d_une_liste({"U": u}, noms, genes,
                                    S.N_NULL_DELTA, "numpy", S.GRAINE + 1)
    bouge = abs(a["U"]["ecart_abs"] - c["U"]["ecart_abs"])
    verifie("l'epreuve d'equivalence Delta n'est pas une tautologie",
            bouge > TOL, f"une graine differente change le Delta de {bouge:.2e}")


def test_equivalence_desaccords() -> None:
    """d_d_un_jeu rend les memes p appariees et uniformes que l'analyse 04."""
    u = unite_synthetique(n_genes=900, n_cellules=60, graine=3)
    genes = [f"G{i}" for i in sorted(
        np.random.default_rng(4).choice(900, size=35, replace=False))]
    noms, unites = ["U"], {"U": u}

    a = S.d_d_un_jeu(noms, unites, genes, "numpy")
    b = S4.d_d_une_signature({"U": u}, noms, genes, "numpy", S.N_NUL)
    la, lb = a["par_unite"][0], b["par_tissu"][0]
    cles = [f"{p}__p_{n}" for p in ("A_scanpy_bin", "B_pr4373_gene")
            for n in ("apparie", "uniforme")]
    cles += [f"{p}__rho" for p in ("A_scanpy_bin", "B_pr4373_gene")]
    ecarts = [abs(la[c] - lb[c]) for c in cles]
    verifie("d_d_un_jeu = score_signatures04.d_d_une_signature",
            max(ecarts) <= TOL, f"ecart max {max(ecarts):.1e}")
    verifie("d_d_un_jeu produit le bras par donneur",
            all(f"{p}__p_apparie_donneur" in la
                for p in ("A_scanpy_bin", "B_pr4373_gene")))


def test_partage_des_tirages_par_donneur() -> None:
    """Le bras par donneur tire bien les MEMES controles que le bras par cellule.

    Le bras par donneur reconstruit les scores lui-meme, par blocs de 64 avec un
    seul generateur qui avance. Le commentaire du code affirme que cette
    sequence est exactement celle de `CV.spearman_null_variant`. Si c'etait faux,
    les deux bras partageraient les listes de nul mais pas les tirages de
    controle, et la comparaison entre eux n'aurait plus de sens. On le verifie en
    refaisant le meme decoupage et en exigeant les memes rho par cellule.
    """
    CV = S.CV
    # 2000 genes sur 25 classes : 80 genes par reservoir, soit plus que
    # `ctrl_size = 50`. En-dessous, le tirage prend le reservoir ENTIER et ne
    # depend plus du generateur : l'epreuve passerait sans rien prouver, ce que
    # le controle negatif plus bas a effectivement revele.
    u = unite_synthetique(n_genes=2000, n_cellules=50, graine=11)
    genes = [f"G{i}" for i in sorted(
        np.random.default_rng(12).choice(2000, size=25, replace=False))]
    sig = np.array([u["pos"][g] for g in genes])
    idx = permnull.sample_matched_indices(u["bins"], sig, 200,
                                          np.random.default_rng(1),
                                          contexte="epreuve")
    cfg = S.PONDERATIONS["B_pr4373_gene"]

    attendu = CV.spearman_null_variant(u["x"], idx, u["bins"], u["age"],
                                        rng=np.random.default_rng(7),
                                        device="numpy", chunk=64, **cfg)
    rng = np.random.default_rng(7)
    pools = CV.bin_pools(u["bins"])
    obtenu = np.empty(idx.shape[0])
    for s in range(0, idx.shape[0], 64):
        si = idx[s:s + 64]
        w = CV.control_weights(cfg["variant"], u["bins"], si, pools,
                               cfg["ctrl_size"], rng)
        sc = np.nan_to_num(CV.scores_weighted(u["x"], si, w,
                                              exclude_set=cfg["exclude_set"]),
                           nan=0.0)
        obtenu[s:s + 64] = [stats.spearmanr(l, u["age"]).statistic for l in sc]
    ecart = float(np.max(np.abs(attendu - obtenu)))
    verifie("le bras par donneur rejoue les tirages du bras par cellule",
            ecart <= 1e-9, f"ecart max {ecart:.1e}")

    # CONTROLE NEGATIF. Si le decoupage n'avait aucune importance, l'epreuve
    # ci-dessus passerait aussi avec un autre decoupage ; elle ne prouverait
    # rien. Un bloc de 32 doit donc donner des tirages differents.
    rng = np.random.default_rng(7)
    autre = np.empty(idx.shape[0])
    for s in range(0, idx.shape[0], 32):
        si = idx[s:s + 32]
        w = CV.control_weights(cfg["variant"], u["bins"], si, pools,
                               cfg["ctrl_size"], rng)
        sc = np.nan_to_num(CV.scores_weighted(u["x"], si, w,
                                              exclude_set=cfg["exclude_set"]),
                           nan=0.0)
        autre[s:s + 32] = [stats.spearmanr(l, u["age"]).statistic for l in sc]
    bouge = float(np.max(np.abs(attendu - autre)))
    verifie("l'epreuve de partage des tirages n'est pas une tautologie",
            bouge > 1e-9, f"un bloc de 32 deplace les rho de {bouge:.2e}")


def test_garde_nul_apparie() -> None:
    """Une liste trop concentree doit faire ECHOUER le nul apparie, pas le retrecir."""
    u = unite_synthetique(n_genes=400, n_cellules=40, graine=5)
    # On prend toute une classe d'abondance : son pool est alors epuise.
    classe = int(np.bincount(u["bins"]).argmax())
    idx = np.flatnonzero(u["bins"] == classe)
    genes = [f"G{i}" for i in idx]
    _, imp = S.delta_d_un_jeu(["U"], {"U": u}, genes, "numpy")
    verifie("le nul apparie echoue quand une classe est epuisee",
            "U" in imp, f"{len(genes)} genes dans la classe {classe}")


def test_verdicts() -> None:
    cinq = np.ones(5)
    verifie("S1 atteinte", str(S.verdict_s1(0.01 * cinq, 0.05 * cinq)) == "atteinte")
    verifie("S1 rejetee", str(S.verdict_s1(-0.05 * cinq, -0.01 * cinq)) == "rejetee")
    mix_b, mix_h = np.array([.01, .01, -.02, .01, .01]), np.array([.05] * 5)
    verifie("S1 indeterminee si une seule taille enjambe zero",
            str(S.verdict_s1(mix_b, mix_h)) == "indeterminee")
    verifie("S2 atteinte", str(S.verdict_s2(np.array(.002), np.array(.02))) == "atteinte")
    verifie("S2 rejetee", str(S.verdict_s2(np.array(-.02), np.array(-.002))) == "rejetee")
    verifie("S3 atteinte", str(S.verdict_s3(np.array(.05), np.array(.2))) == "atteinte")
    verifie("S3 rejetee", str(S.verdict_s3(np.array(.6), np.array(.9))) == "rejetee")
    verifie("S3 indeterminee si l'IC enjambe 0,5",
            str(S.verdict_s3(np.array(.4), np.array(.7))) == "indeterminee")
    verifie("S4 atteinte", str(S.verdict_s4(
        np.array(-.7), np.array(.001), np.array(-.9), np.array(-.45))) == "atteinte")
    verifie("S4 rejetee si le lien est plus faible que le seuil", str(S.verdict_s4(
        np.array(-.1), np.array(.6), np.array(-.35), np.array(.2))) == "rejetee")
    verifie("S4 rejetee si le signe est l'autre", str(S.verdict_s4(
        np.array(.8), np.array(.001), np.array(.5), np.array(.93))) == "rejetee")
    verifie("S4 indeterminee si p ne suit pas rho", str(S.verdict_s4(
        np.array(-.5), np.array(.2), np.array(-.85), np.array(-.6)))
        == "indeterminee")
    verifie("S5 atteinte", str(S.verdict_s5(
        np.array(.9), np.array(1.1), np.array(40))) == "atteinte")
    verifie("S5 rejetee", str(S.verdict_s5(
        np.array(1.6), np.array(2.1), np.array(40))) == "rejetee")
    verifie("S5 indeterminee faute de jeux jugeables", str(S.verdict_s5(
        np.array(.9), np.array(1.1), np.array(3))) == "indeterminee")


def main() -> int:
    print("Epreuves du code propre a l'analyse 06\n")
    test_spearman_par_donneur()
    test_tirage_stratifie()
    test_equivalence_delta()
    test_equivalence_desaccords()
    test_partage_des_tirages_par_donneur()
    test_garde_nul_apparie()
    test_verdicts()
    S.OUT.mkdir(parents=True, exist_ok=True)
    (S.OUT / "tests_sc06.json").write_text(json.dumps(
        {"nature": "epreuves du code neuf de l'analyse 06",
         "n_echecs": len(ECHECS), "echecs": ECHECS,
         "tolerance": TOL}, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n{len(ECHECS)} echec(s)")
    return 1 if ECHECS else 0


if __name__ == "__main__":
    raise SystemExit(main())
