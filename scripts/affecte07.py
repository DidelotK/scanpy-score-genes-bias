"""Mon resultat est-il affecte ? -- ce que la structure peut dire, et ce qu'elle
ne peut pas.

Outil autonome, pour quelqu'un qui a score une liste de genes avec
`scanpy.tl.score_genes` sur sa propre matrice et se demande ce que le choix de
tirage des temoins lui fait.

CE QU'IL NE FAIT PAS, ET C'EST LE PLUS IMPORTANT
------------------------------------------------
Il ne dit PAS si votre conclusion change. L'analyse 07 a mesure exactement cela
et l'a mis en defaut : la structure seule distingue mal les comparaisons dont le
verdict bascule, et il faudrait en signaler presque toutes pour en attraper la
plupart. Pire pour l'honnetete de ce depot : `W`, la statistique que ce projet
a construite, predit MOINS BIEN que la simple taille de la liste. Les chiffres
ne sont pas recopies ici : l'outil les LIT dans `results/gtex/regle07.json` et
les affiche avant tout le reste. Le pre-enregistrement qui les encadre est
`QUESTION-07.md`.

Donc cet outil ne porte aucun verdict et refuse d'en porter un.

CE QU'IL FAIT
-------------
1. Il mesure la structure de votre liste sur votre matrice : combien de classes
   d'abondance elle occupe, et `W`, l'ecart entre la ponderation par classe de
   `scanpy` et la ponderation par gene. `W` predit bien l'AMPLEUR du
   deplacement des scores (analyse 05, hypothese K3) -- pas la bascule d'un
   verdict. Les deux ne sont pas la meme chose : une bascule
   depend aussi de l'endroit ou votre p se trouvait par rapport a son seuil, et
   cela, aucune structure ne le sait.
2. Il calcule vos scores des DEUX facons, sur vos donnees, et vous montre de
   combien ils bougent. Ce n'est plus une prediction, c'est une mesure.

Ce qu'il mesure n'engage que `scanpy.tl.score_genes` et son heritier
`score_genes_cell_cycle`. `Seurat` tire par gene et n'est pas concerne.

Aucune conclusion biologique ni clinique n'est tiree, ici ni ailleurs dans ce
depot : il s'agit d'un instrument de mesure.

Exemple :
    python -I scripts/affecte07.py --matrice ma_matrice.csv --liste ma_liste.txt

La matrice : un CSV ou TSV, genes en premiere colonne, un echantillon (ou une
cellule) par colonne suivante, valeurs deja normalisees et log-transformees,
comme `score_genes` les attend. Les gros fichiers `.npz` portant `x` (echantillons
x genes) et `genes` sont lus aussi.
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import argparse
import json

import numpy as np
import pandas as pd

import ctrlvariants
import permnull
import regle07

MESURES = _Path(__file__).resolve().parents[1] / "results" / "gtex" / "regle07.json"


def limites() -> str:
    """Les limites, LUES dans le fichier de mesure et jamais tapees ici.

    Un outil qui recopie a la main les chiffres qui le limitent finit par
    annoncer des limites perimees. S'il ne peut pas les lire, il s'arrete.
    """
    if not MESURES.exists():
        raise SystemExit(
            f"{MESURES} absent : les limites de cet outil viennent de la, et "
            f"un outil qui ne peut pas enoncer ses limites ne tourne pas. "
            f"Lancer d'abord scripts/regle07.py.")
    d = json.loads(MESURES.read_text(encoding="utf-8"))
    a, ic = d["H1"]["valeur"], d["H1"]["ic95"]
    sens, part = d["H2"]["sensibilite"], d["H2"]["part_signalee"]
    ak = d["Y1"]["auroc_k"]
    return (
        "LIRE D'ABORD. Cet outil ne dit pas si votre conclusion change.\n"
        f"  - La structure seule distingue mal les bascules de verdict : aire\n"
        f"    sous la courbe {a:.3f}, IC [{ic[0]:.3f} ; {ic[1]:.3f}], sur "
        f"{d['n_comparaisons']} comparaisons bulk GTEx.\n"
        f"  - Pour attraper {sens * 100:.0f} % des bascules il faudrait en\n"
        f"    signaler {part * 100:.0f} % de tout.\n"
        f"  - W predit moins bien que la simple taille de la liste "
        f"({a:.3f} contre {ak:.3f}).\n"
        "  - Tout cela est calibre sur UNE question (un score contre l'age du\n"
        "    donneur, GTEx) et sur UN regime de donnees. Le transfert aux\n"
        f"    cellules uniques a ete teste : {d['H4']['verdict']}.\n"
        "Ce qui suit est donc une description de vos donnees, pas un pronostic.\n")


def charge_matrice(chemin: _Path) -> tuple[np.ndarray, list[str]]:
    """(x, genes) avec x de forme (echantillons, genes)."""
    if chemin.suffix == ".npz":
        z = np.load(chemin, allow_pickle=True)
        if "x" not in z or "genes" not in z:
            raise SystemExit(f"{chemin.name} : il faut les tableaux `x` et "
                             f"`genes`. Trouve : {sorted(z.keys())}")
        return np.asarray(z["x"], dtype=np.float64), [str(g) for g in z["genes"]]
    sep = "\t" if chemin.suffix in (".tsv", ".txt") else ","
    t = pd.read_csv(chemin, sep=sep, index_col=0)
    return t.to_numpy(dtype=np.float64).T, [str(g) for g in t.index]


def charge_liste(chemin: _Path) -> list[str]:
    brut = chemin.read_text(encoding="utf-8")
    morceaux = [m.strip() for ligne in brut.splitlines()
                for m in ligne.replace(";", ",").split(",")]
    return sorted({m for m in morceaux if m})


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Ce que la structure dit, et ce qu'elle ne dit pas.")
    ap.add_argument("--matrice", required=True, type=_Path)
    ap.add_argument("--liste", required=True, type=_Path)
    ap.add_argument("--classes", type=int, default=25,
                    help="nombre de classes d'abondance ; 25 comme scanpy")
    ap.add_argument("--tirages", type=int, default=20,
                    help="repetitions du tirage des temoins")
    ap.add_argument("--graine", type=int, default=0)
    ap.add_argument("--json", type=_Path, default=None,
                    help="ou ecrire le resultat complet")
    a = ap.parse_args()

    print(limites())

    x, genes = charge_matrice(a.matrice)
    demandes = charge_liste(a.liste)
    pos = {g: i for i, g in enumerate(genes)}
    presents = [g for g in demandes if g in pos]
    absents = [g for g in demandes if g not in pos]
    if not presents:
        raise SystemExit(
            "aucun gene de la liste n'est dans la matrice : rien a mesurer. "
            "Un outil qui ne peut pas verifier s'arrete, il ne rend pas 0.")
    idx = np.array([pos[g] for g in presents])

    moyennes = x.mean(axis=0)
    bins = permnull.scanpy_bins(moyennes, a.classes)
    w = regle07.w_d_une_liste(bins, idx)
    b = regle07.classes_occupees(bins, idx)
    k = len(presents)

    # ctrl_size : la valeur par defaut de scanpy
    ctrl = 50
    ecarts = []
    for t in range(a.tirages):
        rng_a = np.random.default_rng(a.graine + t)
        rng_b = np.random.default_rng(a.graine + t)
        sa = ctrlvariants.observed_score(x.T, idx, bins, variant="bin",
                                        ctrl_size=ctrl, rng=rng_a,
                                        exclude_set=True)
        sb = ctrlvariants.observed_score(x.T, idx, bins, variant="gene",
                                        ctrl_size=ctrl, rng=rng_b,
                                        exclude_set=True)
        ecarts.append(sa - sb)
    ecarts = np.asarray(ecarts)                     # (tirages, echantillons)
    par_echantillon = ecarts.mean(axis=0)
    # l'etalon de comparaison : la dispersion des scores eux-memes
    rng = np.random.default_rng(a.graine)
    scores_a = ctrlvariants.observed_score(x.T, idx, bins, variant="bin",
                                           ctrl_size=ctrl, rng=rng,
                                           exclude_set=True)
    sd_scores = float(np.std(scores_a))

    res = {
        "matrice": str(a.matrice), "liste": str(a.liste),
        "n_echantillons": int(x.shape[0]), "n_genes_matrice": int(x.shape[1]),
        "n_genes_demandes": len(demandes),
        "n_genes_trouves": k, "n_genes_absents": len(absents),
        "genes_absents": absents[:50],
        "classes_occupees": b, "n_classes": a.classes,
        "W": w,
        "ecart_A_moins_B": {
            "median": float(np.median(par_echantillon)),
            "median_absolu": float(np.median(np.abs(par_echantillon))),
            "p10": float(np.quantile(par_echantillon, 0.10)),
            "p90": float(np.quantile(par_echantillon, 0.90)),
        },
        "sd_des_scores_A": sd_scores,
        "ecart_median_en_sd_des_scores": (
            float(np.median(np.abs(par_echantillon)) / sd_scores)
            if sd_scores > 0 else float("nan")),
        "ctrl_size": ctrl, "tirages": a.tirages, "graine": a.graine,
        "ce_que_ceci_n_est_pas": (
            "une prediction de bascule de verdict ; voir QUESTION-07.md et "
            "results/gtex/regle07.json"),
    }

    print(f"liste       : {k} genes trouves sur {len(demandes)} demandes"
          f"{f' ({len(absents)} absents de la matrice)' if absents else ''}")
    print(f"matrice     : {x.shape[0]} echantillons x {x.shape[1]} genes")
    print(f"structure   : {b} classes d'abondance occupees sur {a.classes}, "
          f"W = {w:.4f}")
    print(f"deplacement : le score bouge en median de "
          f"{res['ecart_A_moins_B']['median_absolu']:.4g} entre les deux "
          f"tirages, soit {res['ecart_median_en_sd_des_scores']:.2f} fois "
          f"l'ecart-type des scores eux-memes")
    print(f"              (intervalle [p10 ; p90] de l'ecart signe : "
          f"[{res['ecart_A_moins_B']['p10']:.4g} ; "
          f"{res['ecart_A_moins_B']['p90']:.4g}])")
    print()
    print("Ce deplacement est une mesure sur VOS donnees. Qu'il change ou non "
          "votre conclusion depend de votre test, et cet outil n'en sait rien.")

    if a.json:
        a.json.write_text(json.dumps(res, indent=1, ensure_ascii=False),
                          encoding="utf-8")
        print(f"\necrit {a.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
