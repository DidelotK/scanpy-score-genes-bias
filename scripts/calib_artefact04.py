"""Analyse 04, calibration 2/2 : la distribution de l'artefact sur listes aleatoires.

QUESTION-04.md section 5, etape 2. Toujours AUCUN seuil, et AUCUNE signature
publiee autre que SenMayo, qui est declaree non aveugle.

CE QUI EST MESURE. Pour une liste L, l'artefact est

    Delta(L) = mediane sur les 49 tissus de ( |decalage_A| - |decalage_B| )

ou decalage_V(L, t) est la MOYENNE du nul apparie sous la ponderation V. Le nul
apparie d'une liste ne depend de cette liste que par son PROFIL DE CLASSES
d'abondance : on n'a donc pas besoin de scorer L elle-meme, seulement de tirer
ses listes appariees et de les scorer sous A puis sous B. C'est ce qui rend la
calibration abordable.

NOMBRE DE TIRAGES. 2 000 par liste et par ponderation, contre 20 000 dans les
analyses 02 et 03. La quantite estimee est une MOYENNE de nul, dont l'erreur
type vaut sd/racine(n) : environ 0,0027 par tissu ici, et la mediane sur 49
tissus resserre encore. Les p empiriques, eux, demanderaient les 20 000 tirages
- mais aucune p n'est calculee ici. Ce choix est declare, et le script ecrit
l'erreur type de Monte-Carlo a cote de chaque chiffre pour qu'on puisse juger.

ECHANTILLONNAGE DES LISTES. Pour chaque taille, on tire un grand vivier de
listes, on calcule leur W (gratuit), et on retient celles qui couvrent
l'etendue de W par tranches de quantile. Sans cela, toutes les listes auraient
un W proche de la mediane et H1 serait testee sur un intervalle minuscule.
C'est un echantillonnage par STRATES, pas une selection sur le resultat : W est
connu avant tout scoring et Delta ne l'est pas.

REPRISE. Un fichier par liste dans results/gtex/calib04_par_liste/. Le run peut
etre interrompu et repris ; l'empreinte couvre tout ce qui determine un chiffre,
et un fichier dont l'empreinte differe est ignore.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/calib_artefact04.py [--device cuda]
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import _torch_first  # noqa: F401

import argparse
import hashlib
import json
import time

import numpy as np
import pandas as pd

import ctrlvariants as CV
import permnull
from analyze import N_BINS, SEED, filter_genes
from analyze_gtex import GTEX, OUT
from calib_structure04 import grappe, w_des_listes
from common import DATA, die

# Les deux ponderations comparees. Memes reglages que l'analyse 03, sans C :
# la question 04 porte sur l'ecart entre scanpy et la correction, pas sur Seurat.
PONDERATIONS = {
    "A_scanpy_bin": dict(variant="bin", ctrl_size=50, exclude_set=True),
    "B_pr4373_gene": dict(variant="gene", ctrl_size=50, exclude_set=True),
}
TAILLES = [30, 60, 124, 250, 500]
N_PAR_TAILLE = 10          # listes retenues par taille, etalees sur W
N_VIVIER = 400             # moitie uniformes, moitie de structure forcee
N_NULL = 1000              # moyenne de nul : erreur type ~0,004 par tissu


def signature_de_l_univers(commun: list[str]) -> str:
    """Empreinte de l'univers de genes lui-meme, composition comprise.

    Deux univers de meme taille mais de composition differente donnent deux
    empreintes differentes : c'est tout l'interet, un filtrage GTEx modifie
    pouvant garder le meme compte.
    """
    return hashlib.sha256(("\n".join(commun)).encode()).hexdigest()[:16]


def empreinte(n_null: int, tailles, n_par_taille: int, graine: int,
              univers: str) -> str:
    """Tout ce qui determine les chiffres d'une liste.

    `univers` A ETE AJOUTE LE 21/12, apres une relecture adverse. L'empreinte
    n'attestait que l'identite des PARAMETRES : ni l'univers de genes, ni la
    composition des listes (la ligne persistee retire `genes`) n'y entraient. Un
    filtrage GTEx modifie aurait donc fait reutiliser silencieusement les
    anciens Delta -- un garde-fou qui atteste ce qu'il peut verifier et se tait
    sur le reste, au lieu d'echouer.

    CONSEQUENCE ASSUMEE : les points de reprise ecrits avant ce changement
    portent l'ancienne empreinte et ne seront plus repris. Les resultats deja
    commites restent valides -- `w_par_grappe_calib04.py` etablit, en regenerant
    les 51 listes des deux tirages depuis leur graine, que leur W reproduit
    exactement celui des fichiers commites, ce qui ne serait pas le cas sous un
    autre univers. Ce qui est perdu est la reprise, pas la preuve. Les points de
    reprise ne sont pas restampes : on ne reecrit pas la piece a conviction.
    """
    cle = json.dumps({"n_null": n_null, "tailles": tailles,
                      "n_par_taille": n_par_taille, "n_vivier": N_VIVIER,
                      "seed": graine, "n_bins": N_BINS,
                      "univers": univers,
                      "ponderations": PONDERATIONS}, sort_keys=True)
    return hashlib.sha256(cle.encode()).hexdigest()[:16]


def charge_tissus(samples: pd.DataFrame, slugs: list[str]) -> dict:
    """Expression filtree, age et classes d'abondance de chaque tissu."""
    tissus = {}
    for i, slug in enumerate(slugs, 1):
        chemin = GTEX / "tissues" / f"{slug}.parquet"
        if not chemin.exists():
            die(f"{slug} : {chemin} absent. Lancer scripts/download_gtex.py")
        brut = pd.read_parquet(chemin)
        sub = samples[samples["tissue_slug"] == slug]
        cols = [c for c in brut.columns if c in set(sub["sampid"])]
        expr = filter_genes(np.log2(brut[cols].astype(np.float64) + 1.0))
        tissus[slug] = {
            "x": expr.to_numpy(),
            "age": sub.set_index("sampid").loc[cols, "age"].to_numpy(dtype=float),
            "bins": permnull.scanpy_bins(expr.mean(axis=1).to_numpy(), N_BINS),
            "pos": {g: j for j, g in enumerate(expr.index)},
        }
        print(f"[{i:2d}/{len(slugs)}] {slug:<44} {expr.shape[0]:>6} x {len(cols):>3}",
              flush=True)
    return tissus


def decalages_d_une_liste(tissus: dict, slugs: list[str], genes: list[str],
                          n_null: int, device: str, graine: int) -> dict:
    """|moyenne du nul apparie| sous A et sous B, tissu par tissu."""
    out, impossibles = {}, {}
    for slug in slugs:
        t = tissus[slug]
        sig = np.array([t["pos"][g] for g in genes])
        rng_m = np.random.default_rng(graine + 1)
        try:
            idx = permnull.sample_matched_indices(t["bins"], sig, n_null, rng_m,
                                                  contexte=f"{slug}, calibration 04")
        except ValueError as e:
            # Le nul apparie n'existe PAS pour cette liste dans ce tissu : une
            # classe d'abondance ne contient qu'un gene, celui de la liste, donc
            # aucun controle apparie n'est disponible. La garde du defaut 5
            # echoue au lieu de retrecir le nul, et c'est la bonne reponse. On
            # compte le tissu comme impossible au lieu de l'escamoter.
            impossibles[slug] = str(e).split(" -- ")[-1]
            continue
        bloc = {}
        for nom, cfg in PONDERATIONS.items():
            rng = np.random.default_rng(graine + 1)
            nul = CV.spearman_null_variant(t["x"], idx, t["bins"], t["age"],
                                           rng=rng, device=device, chunk=64, **cfg)
            bloc[nom] = {"moyenne": float(nul.mean()), "sd": float(nul.std()),
                         "erreur_type": float(nul.std() / np.sqrt(n_null))}
        bloc["ecart_abs"] = abs(bloc["A_scanpy_bin"]["moyenne"]) - \
            abs(bloc["B_pr4373_gene"]["moyenne"])
        out[slug] = bloc
    return out, impossibles


def listes_a_calculer(commun, bins_mat, slugs, pos_commun, graine: int) -> list:
    """Les listes a scorer : vivier, stratification sur W, puis SenMayo.

    EXTRAITE DE `main` SANS CHANGEMENT DE COMPORTEMENT, pour qu'un autre script
    puisse regenerer exactement les memes listes sans rescorer -- le W par
    grappe des listes deja calculees n'etait nulle part, parce que la ligne
    persistee retire `genes`. La preuve que l'extraction est fidele est dans
    `w_par_grappe_calib04.py`, qui echoue si le W par tissu regenere ne
    reproduit pas celui des fichiers commites, liste par liste.
    """
    rng = np.random.default_rng(graine)
    a_faire = []

    def vivier_biaise(k: int, n: int) -> np.ndarray:
        """Listes de k genes dont la CONCENTRATION en abondance varie.

        POURQUOI. Un premier essai a vide n'a tire que des listes uniformes :
        leur W tient dans une plage de 0,19 a 0,23, alors que SenMayo est a
        0,28. Tester « W predit l'artefact » sur une plage aussi etroite
        n'aurait rien teste du tout. On force donc la structure, en tirant les
        genes autour d'une classe d'abondance centrale avec une largeur tau
        variable : tau grand redonne des listes quasi uniformes, tau petit des
        listes tres concentrees.

        Ce ne sont plus des listes « au hasard » au sens du brief, et c'est
        assume : ce sont des listes de structure CHOISIE et de contenu
        aleatoire. Le contenu reste sans rapport avec l'age, donc elles restent
        un comparateur legitime pour l'artefact. L'amendement le dira.
        """
        b0 = bins_mat[0]                       # un tissu de reference pour la structure
        classes = np.arange(int(b0.max()) + 1)
        sorties = []
        for i in range(n):
            tau = 10 ** rng.uniform(-0.5, 1.2)          # de ~0,3 a ~16 classes
            centre = rng.choice(classes)
            poids = np.exp(-np.abs(b0 - centre) / tau)
            poids = poids / poids.sum()
            sorties.append(rng.choice(len(commun), size=k, replace=False, p=poids))
        return np.stack(sorties)

    for k in TAILLES:
        vivier = np.concatenate([
            np.stack([rng.choice(len(commun), size=k, replace=False)
                      for _ in range(N_VIVIER // 2)]),
            vivier_biaise(k, N_VIVIER // 2)])
        w = np.median(np.stack([w_des_listes(bins_mat[i], vivier)
                                for i in range(len(slugs))]), axis=0)
        # Une liste par tranche de quantile : couverture de l'etendue de W.
        bords = np.quantile(w, np.linspace(0, 1, N_PAR_TAILLE + 1))
        for j in range(N_PAR_TAILLE):
            dans = np.flatnonzero((w >= bords[j]) & (w <= bords[j + 1]))
            if dans.size:
                choisi = int(dans[np.argmin(np.abs(w[dans] - (bords[j] + bords[j + 1]) / 2))])
                a_faire.append({"id": f"k{k}_s{j}", "k": k, "W": float(w[choisi]),
                                "genes": [commun[i] for i in vivier[choisi]]})
    # SenMayo, declaree non aveugle (QUESTION-04.md section 5).
    senmayo = json.loads((DATA / "senmayo" / "senmayo_genes.json")
                         .read_text(encoding="utf-8"))["genes"]
    sen = [g for g in senmayo if g in pos_commun]
    w_sen = float(np.median([w_des_listes(bins_mat[i], np.array([[pos_commun[g]
                                                                  for g in sen]]))[0]
                             for i in range(len(slugs))]))
    a_faire.append({"id": "senmayo_non_aveugle", "k": len(sen), "W": w_sen,
                    "genes": sen, "non_aveugle": True})
    return a_faire


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--n-null", type=int, default=N_NULL)
    ap.add_argument("--graine", type=int, default=SEED,
                    help="graine du tirage des listes ET du nul ; "
                         "la graine 1 est la replication imposee par l'amendement 1")
    args = ap.parse_args()
    suffixe = "" if args.graine == SEED else f"_g{args.graine}"
    ckpt = OUT / f"calib04_par_liste{suffixe}"
    fichier_sortie = OUT / f"calib_artefact04{suffixe}.json"
    t0 = time.perf_counter()

    samples = pd.read_csv(GTEX / "samples.csv")
    slugs = sorted(samples["tissue_slug"].unique())
    noms = {s: samples[samples["tissue_slug"] == s]["tissue"].iloc[0] for s in slugs}
    if len(slugs) != 49:
        die(f"{len(slugs)} tissus au lieu de 49 : le perimetre de l'analyse 02 a change")

    ckpt.mkdir(parents=True, exist_ok=True)
    tissus = charge_tissus(samples, slugs)

    commun = sorted(set.intersection(*(set(t["pos"]) for t in tissus.values())))
    pos_commun = {g: i for i, g in enumerate(commun)}
    bins_mat = np.stack([
        np.array([tissus[s]["bins"][tissus[s]["pos"][g]] for g in commun])
        for s in slugs])
    grappes = np.array([grappe(noms[s]) for s in slugs])
    cles_grappes = sorted(set(grappes))
    sig_univers = signature_de_l_univers(commun)
    emp = empreinte(args.n_null, TAILLES, N_PAR_TAILLE, args.graine, sig_univers)
    print(f"\nunivers commun : {len(commun)} genes (empreinte {sig_univers})")

    # --- choix des listes : vivier, W, puis strates sur W ---------------
    a_faire = listes_a_calculer(commun, bins_mat, slugs, pos_commun, args.graine)
    print(f"{len(a_faire)} listes a calculer, W de "
          f"{min(d['W'] for d in a_faire):.4f} a {max(d['W'] for d in a_faire):.4f}\n")

    faits = []
    for n, d in enumerate(a_faire, 1):
        fich = ckpt / f"{d['id']}.json"
        if fich.exists():
            dejala = json.loads(fich.read_text(encoding="utf-8"))
            if dejala.get("empreinte") == emp:
                faits.append(dejala)
                print(f"[{n:3d}/{len(a_faire)}] {d['id']:<22} repris", flush=True)
                continue
        t1 = time.perf_counter()
        dec, impossibles = decalages_d_une_liste(tissus, slugs, d["genes"],
                                                 args.n_null, args.device,
                                                 args.graine)
        utilisables = [s for s in slugs if s in dec]
        # Une liste dont le nul apparie manque dans plus d'un dixieme des tissus
        # n'est pas comparable aux autres : elle est ECARTEE et COMPTEE, jamais
        # completee. Le seuil d'un dixieme est une regle de comparabilite, pas un
        # seuil de decision : aucune hypothese n'en depend.
        if len(impossibles) > len(slugs) // 10:
            ligne = {**{kk: vv for kk, vv in d.items() if kk != "genes"},
                     "empreinte": emp, "n_null": args.n_null,
                     "ecartee": True, "n_tissus_sans_nul_apparie": len(impossibles),
                     "tissus_sans_nul_apparie": impossibles}
            fich.write_text(json.dumps(ligne, indent=2, ensure_ascii=False),
                            encoding="utf-8")
            faits.append(ligne)
            print(f"[{n:3d}/{len(a_faire)}] {d['id']:<22} ECARTEE : nul apparie "
                  f"impossible dans {len(impossibles)} tissus", flush=True)
            continue
        ecarts = np.array([dec[s]["ecart_abs"] for s in utilisables])
        g_util = grappes[[slugs.index(s) for s in utilisables]]
        par_grappe = np.array([np.median(ecarts[g_util == c])
                               for c in cles_grappes if (g_util == c).any()])
        ligne = {**{kk: vv for kk, vv in d.items() if kk != "genes"},
                 "empreinte": emp, "n_null": args.n_null,
                 "n_genes_utilises": len(d["genes"]),
                 "delta_median_par_tissu": float(np.median(ecarts)),
                 "delta_median_par_grappe": float(np.median(par_grappe)),
                 "delta_min": float(ecarts.min()), "delta_max": float(ecarts.max()),
                 "ecartee": False,
                 "n_tissus_utilises": len(utilisables),
                 "n_tissus_sans_nul_apparie": len(impossibles),
                 "tissus_sans_nul_apparie": impossibles,
                 "secondes": round(time.perf_counter() - t1),
                 # NOM CORRIGE le 21/12. Ce champ s'appelait
                 # `erreur_type_mc_mediane`, ce qui annoncait l'incertitude du
                 # Delta median ; il n'a jamais rien calcule d'autre que la
                 # mediane des erreurs types par tissu de la ponderation A
                 # SEULE. L'incertitude de Delta est desormais etablie par
                 # `ic_delta_calib04.py`, sous la forme d'intervalles
                 # reechantillonnes aux deux niveaux que la section 7 exigeait.
                 "mediane_erreur_type_mc_de_A_seule": float(np.median(
                     [dec[s]["A_scanpy_bin"]["erreur_type"] for s in utilisables])),
                 "mediane_erreur_type_mc_de_l_ecart_par_tissu": float(np.median([
                     np.hypot(dec[s]["A_scanpy_bin"]["erreur_type"],
                              dec[s]["B_pr4373_gene"]["erreur_type"])
                     for s in utilisables])),
                 "par_tissu": dec}
        fich.write_text(json.dumps(ligne, indent=2, ensure_ascii=False),
                        encoding="utf-8")
        faits.append(ligne)
        print(f"[{n:3d}/{len(a_faire)}] {d['id']:<22} k={d['k']:>3} W={d['W']:.4f} "
              f"-> Delta={ligne['delta_median_par_tissu']:+.4f} "
              f"({time.perf_counter() - t1:.0f}s)", flush=True)

    sortie = {
        "graine": args.graine, "n_null": args.n_null, "n_tissus": len(slugs),
        "n_grappes": len(cles_grappes), "empreinte": emp,
        "nature": "calibration : AUCUN seuil n'est fixe ici, aucune signature "
                  "publiee hors SenMayo (non aveugle)",
        "n_genes_univers_commun": len(commun),
        "empreinte_de_l_univers": sig_univers,
        "n_listes_ecartees": sum(1 for f in faits if f.get("ecartee")),
        "regle_d_ecartement": "liste sans nul apparie dans plus de 4 tissus sur 49 ; "
                              "ecartee et comptee, jamais completee",
        "listes": [{kk: vv for kk, vv in f.items() if kk != "par_tissu"}
                   for f in faits],
    }
    fichier_sortie.write_text(
        json.dumps(sortie, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n{(time.perf_counter() - t0) / 60:.1f} min")
    print(f"Ecrit : {fichier_sortie}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
