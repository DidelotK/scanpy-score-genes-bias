"""Analyse 04 : H2, H3 et H4 sur les signatures publiees.

Les seuils appliques sont ceux de l'amendement 1 (2026-12-20), fixes avant que
la moindre signature soit scoree. Ils ne sont pas redefinis ici : ils y sont
recopies en constantes, et tout ecart entre ce fichier et l'amendement est un
bug, pas une mise a jour.

TROIS PHASES, parce que leurs couts n'ont aucun rapport
-------------------------------------------------------
- `H3` : purement structurel. W des signatures contre les quantiles de W des
  listes aleatoires. Aucun score, aucun age. Quelques minutes.
- `H2` : Delta de chaque signature, et Delta de >= 30 listes aleatoires appariees
  en k et en W. Plusieurs heures.
- `H4` : D_A et D_B, donc le scoring complet contre 20 000 listes sous les deux
  nuls. Plusieurs heures.

`--estimer` chiffre le cout des phases couteuses a partir des **temps reellement
mesures** par la calibration, puis s'arrete sans rien calculer. Le chiffre sort
d'un fichier, pas d'une regle de trois faite de tete.

Reprise par unite de travail (une signature, ou une liste appariee), comme la
calibration : une interruption ne coute que l'unite en cours.

EMPREINTE DE REPRISE, durcie le 2026-12-21 apres la fin de H4
-------------------------------------------------------------
Elle ne retenait que le NOM et la TAILLE de la signature : deux listes de meme
nom et de meme taille mais de composition differente partageaient un point de
reprise, et un univers GTEx refiltre passait inapercu. Elle couvre desormais la
composition triee des genes et l'empreinte de l'univers commun, comme
calib_artefact04.py depuis 4eee71d.

Consequence assumee : les 13 points de reprise de H4 portent l'ancienne
empreinte et ne seront PAS repris. Ce n'est pas une perte -- l'agregat de H4 est
deja ecrit dans results/gtex/signatures04_H4.json, et ses D_A/D_B se
re-derivent independamment depuis les p-values par tissu des points de reprise
eux-memes, ce qui a ete fait et concorde (87 -> 17, median 4 -> 1, verdict
rejetee). Les points de reprise ne sont deliberement PAS re-estampilles : on ne
reecrit pas la piece a conviction pour la faire coller a l'outil.

Le durcissement a ete fait dans la fenetre entre la fin de H4 et le demarrage de
H2, precisement parce que H2 n'avait alors aucun point de reprise a perdre.

Usage :
  .venv/Scripts/python.exe -I scripts/score_signatures04.py --phase H3
  .venv/Scripts/python.exe -I scripts/score_signatures04.py --phase H2 --estimer
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import _torch_first  # noqa: F401  -- torch AVANT pyarrow, voir ce module

import argparse
import hashlib
import json
import time

import numpy as np
import pandas as pd
from scipy import stats

import ctrlvariants as CV
import permnull
from analyze import N_BINS, SEED, filter_genes
from analyze_gtex import GTEX, OUT
from calib_artefact04 import PONDERATIONS, decalages_d_une_liste, charge_tissus
from calib_structure04 import grappe, w_des_listes
from common import DATA, die

# ---------------------------------------------------------------- amendement 1
# Recopie des seuils. NE PAS AJUSTER : les deplacer apres avoir vu un resultat
# est le premier point de la section 10 du pre-enregistrement.
H2_N_APPARIEES_MIN = 30          # en deca : indeterminee, et le compte est dit
H2_TOLERANCE_K = 0.10            # +/- 10 % sur la taille
H2_BANDE_W = 0.02                # +/- 0,02 sur W
H2_FACTEUR_SD = 1.5              # |Delta - mediane| <= 1,5 ecart-type
H2_GRAINE_APPARIEES = 2          # graine des listes appariees, dite par l'amendement
H2_N_APPARIEES_CIBLE = 40        # tirees ; « au moins 30 » laisse cette marge
H3_QUANTILE = 0.95               # 95e centile de W des listes aleatoires
H3_P_BINOMIAL = 0.01             # test binomial contre l'attente de 5 %
H4_D_A_MIN_PUISSANCE = 2         # D_A median <= 2 -> H4 indeterminee
# Regle d'inclusion 3, declaree dans download_signatures04.py
TAILLE_MIN, TAILLE_MAX = 20, 600

# Protocole de l'analyse 03, repris sans modification (section 2 de QUESTION-04)
N_ALEATOIRES = 20_000             # listes par nul, pour les p empiriques
N_NULL_DELTA = 1000               # replicats de nul pour Delta, comme la calibration
SEUIL_SIGNIFICATIF = 0.05
REPERE_NON_AVEUGLE = "SAUL_SEN_MAYO"

CKPT = OUT / "signatures04_par_unite"


def empreinte(*morceaux) -> str:
    cle = json.dumps(morceaux, sort_keys=True, default=str)
    return hashlib.sha256(cle.encode()).hexdigest()[:16]


def signature_de_l_univers(commun: list[str]) -> str:
    """Empreinte de l'univers de genes lui-meme, composition comprise.

    Identique a celle de calib_artefact04.py, volontairement : deux univers de
    meme taille mais de composition differente doivent donner deux empreintes
    differentes, un filtrage GTEx modifie pouvant garder le meme compte.
    """
    return hashlib.sha256(("\n".join(commun)).encode()).hexdigest()[:16]


# --------------------------------------------------------------------- socle
def univers_et_tissus() -> tuple:
    """Les 49 tissus, l'univers commun, les classes d'abondance et les grappes."""
    samples = pd.read_csv(GTEX / "samples.csv")
    slugs = sorted(samples["tissue_slug"].unique())
    noms = {s: samples[samples["tissue_slug"] == s]["tissue"].iloc[0] for s in slugs}
    if len(slugs) != 49:
        die(f"{len(slugs)} tissus au lieu de 49 : le perimetre de l'analyse 02 "
            f"a change, et les quantiles de calibration ne valent plus")

    tissus = charge_tissus(samples, slugs)
    commun = sorted(set.intersection(*(set(t["pos"]) for t in tissus.values())))
    pos = {g: i for i, g in enumerate(commun)}
    bins_mat = np.stack([
        np.array([tissus[s]["bins"][tissus[s]["pos"][g]] for g in commun])
        for s in slugs])
    grappes = np.array([grappe(noms[s]) for s in slugs])
    return samples, slugs, noms, tissus, commun, pos, bins_mat, grappes


def signatures_retenues(pos: dict) -> tuple[list, list]:
    """Applique la regle d'inclusion 3 : 20 a 600 genes dans l'univers GTEx.

    L'intersection avec l'univers se fait ici et nulle part ailleurs, pour que la
    taille qui decide soit celle qui sera scoree.
    """
    fich = DATA / "signatures04" / "provenance04.json"
    if not fich.exists():
        die("provenance04.json absent : lancer download_signatures04.py. "
            "Un test qui ne peut pas verifier sa source echoue.")
    prov = json.loads(fich.read_text(encoding="utf-8"))

    retenues, exclues = [], list(prov["exclusions"])
    for s in prov["signatures"]:
        dans = sorted(g for g in s["genes"] if g in pos)
        fiche = {k: v for k, v in s.items() if k != "genes"}
        fiche["n_genes_univers_gtex"] = len(dans)
        fiche["n_genes_perdus"] = s["n_genes_msigdb"] - len(dans)
        if not (TAILLE_MIN <= len(dans) <= TAILLE_MAX):
            fiche["retenue"] = False
            fiche["motif_exclusion"] = (
                f"{len(dans)} genes dans l'univers GTEx, hors de "
                f"{TAILLE_MIN}-{TAILLE_MAX} (regle d'inclusion 3)")
            exclues.append(fiche)
            continue
        fiche["genes"] = dans
        retenues.append(fiche)

    if not retenues:
        die("aucune signature ne passe la regle d'inclusion : il n'y a rien a "
            "scorer, et ce n'est pas un resultat a contourner")
    return retenues, exclues


def w_d_une_liste(bins_mat: np.ndarray, idx: np.ndarray) -> np.ndarray:
    """W de la liste dans chacun des 49 tissus."""
    return np.array([w_des_listes(bins_mat[i], idx.reshape(1, -1))[0]
                     for i in range(bins_mat.shape[0])])


def mediane_par_grappe(valeurs: np.ndarray, grappes: np.ndarray) -> float:
    """Mediane des medianes par grappe anatomique : le chiffre a citer."""
    par = [np.median(valeurs[grappes == c]) for c in sorted(set(grappes))]
    return float(np.median(par))


# ------------------------------------------------------------------------ H3
def quantile_interpole(calib: dict, k: int, q: float, cle: str) -> float:
    """Quantile q de W a la taille k, interpole entre les tailles de la grille.

    L'interpolation est la regle de l'amendement 1. Hors de la grille, on
    n'extrapole pas : on echoue.
    """
    tailles = sorted(int(t) for t in calib["par_taille"])
    val = [calib["par_taille"][str(t)][cle]["quantiles"][str(q)] for t in tailles]
    if not (tailles[0] <= k <= tailles[-1]):
        die(f"taille {k} hors de la grille de calibration {tailles} : "
            f"l'amendement 1 n'autorise que l'interpolation, pas "
            f"l'extrapolation")
    return float(np.interp(k, tailles, val))


def seuil_h3_ou_none(calib: dict, k: int) -> float | None:
    """Le q95 de W a la taille k, ou None si k est hors de la grille.

    `quantile_interpole` echoue toujours plutot que d'extrapoler ; cette
    enveloppe transforme l'echec en « indeterminee pour cette signature »
    au lieu de laisser tomber les douze autres.
    """
    tailles = [int(t) for t in calib["par_taille"]]
    if not (min(tailles) <= k <= max(tailles)):
        return None
    return quantile_interpole(calib, k, H3_QUANTILE, "mediane_par_grappe")


def phase_h3(retenues, exclues, pos, bins_mat, grappes, commun) -> dict:
    calib = json.loads((OUT / "calib_structure04.json").read_text(encoding="utf-8"))
    if calib["n_genes_univers_commun"] != len(commun):
        die(f"univers commun de {len(commun)} genes contre "
            f"{calib['n_genes_univers_commun']} a la calibration : les "
            f"quantiles ne portent pas sur le meme univers")

    lignes = []
    for s in retenues + [None]:
        if s is None:                      # le repere non aveugle, a part
            sen = json.loads((DATA / "senmayo" / "senmayo_genes.json")
                             .read_text(encoding="utf-8"))["genes"]
            dans = sorted(g for g in sen if g in pos)
            s = {"nom": REPERE_NON_AVEUGLE, "genes": dans,
                 "n_genes_univers_gtex": len(dans), "non_aveugle": True}

        idx = np.array([pos[g] for g in s["genes"]])
        k = len(idx)
        w_t = w_d_une_liste(bins_mat, idx)
        w_tissu, w_grappe = float(np.median(w_t)), mediane_par_grappe(w_t, grappes)

        seuil = seuil_h3_ou_none(calib, k)

        lignes.append({
            "nom": s["nom"], "k": k,
            "non_aveugle": bool(s.get("non_aveugle")),
            "W_median_par_tissu": w_tissu,
            "W_median_par_grappe": w_grappe,
            "seuil_q95_interpole": seuil,
            "jugeable": seuil is not None,
            "motif_non_jugeable": None if seuil is not None else (
                f"k = {k} hors de la grille de calibration de W "
                f"(30 a 500) : l'amendement 1 n'autorise pas l'extrapolation"),
            "au_dessus_du_q95": None if seuil is None else bool(w_grappe > seuil),
        })
        if seuil is None:
            print(f"  {s['nom']:<58} k={k:>4}  W={w_grappe:.4f}  "
                  f"INDETERMINEE : taille hors grille", flush=True)
        else:
            print(f"  {s['nom']:<58} k={k:>4}  W={w_grappe:.4f}  "
                  f"q95={seuil:.4f}  "
                  f"{'au-dessus' if w_grappe > seuil else 'dans le corps'}",
                  flush=True)

    toutes = [l for l in lignes if not l["non_aveugle"]]
    testees = [l for l in toutes if l["jugeable"]]
    non_jugeables = [l for l in toutes if not l["jugeable"]]
    n_au_dessus = sum(l["au_dessus_du_q95"] for l in testees)
    n = len(testees)
    if n == 0:
        die("aucune signature n'a une taille dans la grille de calibration de "
            "W : H3 n'est pas testable, et ce n'est pas un resultat a "
            "contourner en elargissant la grille apres coup")
    # Test binomial contre l'attente de 5 % sous le hasard.
    p_bin = float(stats.binomtest(n_au_dessus, n, 1 - H3_QUANTILE,
                                  alternative="greater").pvalue)
    if n_au_dessus > n / 2 and p_bin < H3_P_BINOMIAL:
        verdict = "atteinte"
    elif n_au_dessus <= n * (1 - H3_QUANTILE):
        verdict = "rejetee"
    else:
        verdict = "indeterminee"

    return {
        "seuils": {"quantile": H3_QUANTILE, "p_binomial": H3_P_BINOMIAL,
                   "regle": "majorite stricte ET p binomial < 0,01",
                   "fixes_le": "2026-12-20 (amendement 1)"},
        "n_signatures_testees": n,
        "n_signatures_non_jugeables": len(non_jugeables),
        "signatures_non_jugeables": [
            {"nom": l["nom"], "k": l["k"], "motif": l["motif_non_jugeable"]}
            for l in non_jugeables],
        "defaut_de_mes_propres_regles": (
            "la regle d'inclusion 3 accepte 20 a 600 genes, la grille de "
            "calibration de W ne couvre que 30 a 500 : les deux ont ete ecrites "
            "a un jour d'intervalle sans se parler. Une signature dans l'ecart "
            "est indeterminee sur H3, comptee et dite, jamais extrapolee."),
        "n_au_dessus_du_q95": n_au_dessus,
        "p_binomial": p_bin,
        "verdict": verdict,
        "repere_non_aveugle": [l for l in lignes if l["non_aveugle"]],
        "signatures": toutes,
        "exclusions": [{k: v for k, v in e.items() if k != "genes"}
                       for e in exclues],
    }


# ------------------------------------------------------------------------ H2
def w_par_grappe_lot(bins_mat: np.ndarray, grappes: np.ndarray,
                     listes: np.ndarray) -> np.ndarray:
    """W median par grappe pour chaque ligne de `listes`, en une passe.

    `w_des_listes` est deja vectorise sur les listes : on l'appelle 49 fois, une
    par tissu, au lieu de 49 fois par liste. C'est ce qui rend un vivier de
    plusieurs milliers de candidates calculable.
    """
    w = np.stack([w_des_listes(bins_mat[i], listes)
                  for i in range(bins_mat.shape[0])])          # (49, n)
    par = np.stack([np.median(w[grappes == c], axis=0)
                    for c in sorted(set(grappes))])            # (29, n)
    return np.median(par, axis=0)


def candidates_structurees(commun, bins_mat, k: int, n: int,
                           rng: np.random.Generator) -> np.ndarray:
    """n listes de k genes : moitie uniformes, moitie de structure forcee.

    POURQUOI LA STRUCTURE FORCEE EST INDISPENSABLE ICI. La premiere version de
    `vivier_apparie` ne tirait que des listes uniformes. Or le W des listes
    uniformes ne depasse pas 0,2833 sur les 10 000 listes de la calibration
    structurelle, alors que six des treize signatures retenues ont un W dont le
    bord bas de bande est AU-DESSUS de ce maximum (jusqu'a 0,4249 pour
    FRIDMAN_SENESCENCE_UP). Pour ces six-la, aucune liste appariee n'existait et
    H2 serait sortie « indeterminee » apres avoir depense le calcul pour
    l'apprendre -- d'autant plus souvent que H3 reussit sur la signature. Les
    deux hypotheses s'asphyxiaient mutuellement par construction du comparateur.

    CE QUI CHANGE ET CE QUI NE CHANGE PAS. L'amendement 1 fixe la BANDE (k a
    +/- 10 %, W a +/- 0,02) et le nombre minimal de listes ; il ne dit pas
    comment les tirer. Atteindre la bande avec un tirage structure respecte donc
    l'amendement au lieu de le contourner : aucun seuil ne bouge. Le mecanisme
    est celui de `vivier_biaise` de la calibration -- genes tires autour d'une
    classe d'abondance centrale, largeur tau variable -- avec une plage de tau
    elargie vers le bas pour atteindre les W les plus eleves.

    Ces listes ont une structure CHOISIE et un contenu ALEATOIRE. Le contenu
    reste sans rapport avec l'age, ce qui est la seule chose dont H2 a besoin
    d'elles. Le rapport dira que les listes appariees ne sont pas « au hasard »
    au sens du brief.
    """
    b0 = bins_mat[0]
    classes = np.arange(int(b0.max()) + 1)
    moitie = n // 2
    uniformes = np.stack([rng.choice(len(commun), size=k, replace=False)
                          for _ in range(n - moitie)])
    forcees = []
    for _ in range(moitie):
        tau = 10 ** rng.uniform(-1.2, 1.2)        # de ~0,06 a ~16 classes
        centre = rng.choice(classes)
        poids = np.exp(-np.abs(b0 - centre) / tau)
        forcees.append(rng.choice(len(commun), size=k, replace=False,
                                  p=poids / poids.sum()))
    return np.concatenate([uniformes, np.stack(forcees)])


def vivier_apparie(commun, bins_mat, grappes, k_cible, w_cible, rng,
                   n_essais_max=24_000, lot=600):
    """Listes aleatoires de taille et de W apparies a la signature.

    Rend moins de `H2_N_APPARIEES_MIN` listes plutot que d'elargir la bande :
    elargir reviendrait a comparer la signature a autre chose que ce que
    l'amendement a fixe. Le nombre d'essais est rendu avec les listes, pour que
    « indeterminee » soit publiee avec le cout qui l'etablit.
    """
    k_min = max(1, int(round(k_cible * (1 - H2_TOLERANCE_K))))
    k_max = int(round(k_cible * (1 + H2_TOLERANCE_K)))
    trouvees, essais, w_vus = [], 0, []
    while len(trouvees) < H2_N_APPARIEES_CIBLE and essais < n_essais_max:
        k = int(rng.integers(k_min, k_max + 1))
        listes = candidates_structurees(commun, bins_mat, k, lot, rng)
        w = w_par_grappe_lot(bins_mat, grappes, listes)
        w_vus.append((float(w.min()), float(w.max())))
        for j in np.flatnonzero(np.abs(w - w_cible) <= H2_BANDE_W):
            trouvees.append({"k": k, "W": float(w[j]),
                             "genes": [commun[i] for i in listes[j]]})
            if len(trouvees) >= H2_N_APPARIEES_CIBLE:
                break
        essais += lot
    return trouvees, essais, w_vus


def delta_d_une_liste(tissus, slugs, genes, grappes, device, graine) -> dict | None:
    """Delta d'une liste : median(|nul A| - |nul B|). None si trop de tissus
    n'ont pas de nul apparie (meme regle que la calibration)."""
    dec, impossibles = decalages_d_une_liste(tissus, slugs, genes, N_NULL_DELTA,
                                             device, graine)
    utilisables = [s for s in slugs if s in dec]
    if len(impossibles) > len(slugs) // 10:
        return {"ecartee": True, "n_tissus_sans_nul_apparie": len(impossibles),
                "tissus_sans_nul_apparie": impossibles}
    ecarts = np.array([dec[s]["ecart_abs"] for s in utilisables])
    g = grappes[[slugs.index(s) for s in utilisables]]
    return {
        "ecartee": False,
        "delta_median_par_tissu": float(np.median(ecarts)),
        "delta_median_par_grappe": mediane_par_grappe(ecarts, g),
        "n_tissus_utilises": len(utilisables),
        "n_tissus_sans_nul_apparie": len(impossibles),
        "tissus_sans_nul_apparie": impossibles,
    }


def verdict_h2(delta_sig: float, deltas: np.ndarray) -> tuple[str, dict]:
    m, sd = float(np.median(deltas)), float(deltas.std(ddof=1))
    q05, q95 = (float(x) for x in np.percentile(deltas, [5, 95]))
    dans_bande = q05 <= delta_sig <= q95
    dans_marge = abs(delta_sig - m) <= H2_FACTEUR_SD * sd
    if dans_bande and dans_marge:
        v = "atteinte"
    elif not dans_bande and not dans_marge:
        v = "rejetee"
    else:
        v = "indeterminee"
    return v, {"mediane_appariees": m, "ecart_type_appariees": sd,
               "q05_appariees": q05, "q95_appariees": q95,
               "dans_la_bande_5_95": dans_bande,
               "dans_la_marge_1_5_sd": dans_marge,
               "ecart_a_la_mediane": float(delta_sig - m)}


def phase_h2(retenues, tissus, slugs, commun, pos, bins_mat, grappes,
             device) -> dict:
    sig_univers = signature_de_l_univers(commun)
    sorties = []
    for s in retenues:
        rng = np.random.default_rng(
            [H2_GRAINE_APPARIEES,
             int.from_bytes(hashlib.sha256(s["nom"].encode()).digest()[:8], "big")])
        nom, genes = s["nom"], s["genes"]
        idx = np.array([pos[g] for g in genes])
        w_cible = mediane_par_grappe(w_d_une_liste(bins_mat, idx), grappes)
        emp = empreinte("H2", nom, sorted(genes), len(genes), N_NULL_DELTA,
                        PONDERATIONS, H2_TOLERANCE_K, H2_BANDE_W,
                        H2_N_APPARIEES_MIN, sig_univers)
        fich = CKPT / f"H2_{nom}.json"
        if fich.exists():
            deja = json.loads(fich.read_text(encoding="utf-8"))
            if deja.get("empreinte") == emp:
                sorties.append(deja)
                print(f"  {nom:<58} repris", flush=True)
                continue

        t0 = time.perf_counter()
        d_sig = delta_d_une_liste(tissus, slugs, genes, grappes, device, SEED)
        appariees, n_essais, w_vus = vivier_apparie(
            commun, bins_mat, grappes, len(genes), w_cible, rng)
        deltas, ecartees = [], 0
        for a in appariees:
            r = delta_d_une_liste(tissus, slugs, a["genes"], grappes, device, SEED)
            if r["ecartee"]:
                ecartees += 1
                continue
            deltas.append(r["delta_median_par_grappe"])

        bloc = {"nom": nom, "empreinte": emp, "k": len(genes), "W": w_cible,
                "n_appariees_demandees": H2_N_APPARIEES_CIBLE,
                "n_appariees_minimum_du_verdict": H2_N_APPARIEES_MIN,
                "n_appariees_trouvees": len(appariees),
                "n_listes_candidates_tirees": n_essais,
                "W_min_max_des_candidates": w_vus,
                "n_appariees_ecartees": ecartees,
                "n_appariees_utilisables": len(deltas),
                "signature_ecartee": d_sig["ecartee"],
                "secondes": round(time.perf_counter() - t0)}

        # Le garde-fou echoue au lieu d'elargir la bande ou de completer.
        if d_sig["ecartee"]:
            bloc.update(verdict="indeterminee",
                        motif="la signature elle-meme n'a pas de nul apparie "
                              "dans plus de 4 tissus sur 49")
        elif len(deltas) < H2_N_APPARIEES_MIN:
            bloc.update(delta_signature=d_sig["delta_median_par_grappe"],
                        verdict="indeterminee",
                        motif=f"{len(deltas)} listes appariees utilisables pour "
                              f"{H2_N_APPARIEES_MIN} demandees sur {n_essais} "
                              f"candidates tirees ; la bande de W n'est pas "
                              f"elargie")
        else:
            v, detail = verdict_h2(d_sig["delta_median_par_grappe"],
                                   np.array(deltas))
            bloc.update(delta_signature=d_sig["delta_median_par_grappe"],
                        verdict=v, **detail)
        bloc["deltas_appariees"] = deltas
        fich.write_text(json.dumps(bloc, indent=2, ensure_ascii=False),
                        encoding="utf-8")
        sorties.append(bloc)
        print(f"  {nom:<58} {bloc['verdict']:<13} "
              f"({bloc['secondes']}s)", flush=True)

    return {"seuils": {"n_appariees_min": H2_N_APPARIEES_MIN,
                       "tolerance_k": H2_TOLERANCE_K, "bande_W": H2_BANDE_W,
                       "facteur_sd": H2_FACTEUR_SD,
                       "graine_appariees": H2_GRAINE_APPARIEES,
                       "n_appariees_cible": H2_N_APPARIEES_CIBLE,
                       "fixes_le": "2026-12-20 (amendement 1)"},
            "avertissement": "la marge est large : l'atteindre est une preuve "
                             "faible, la seule reference disponible etant la "
                             "dispersion des listes aleatoires elles-memes",
            "nature_des_listes_appariees": (
                "structure CHOISIE, contenu ALEATOIRE. Un tirage uniforme ne "
                "depasse pas W = 0,2833 et ne pouvait apparier six des treize "
                "signatures ; les candidates sont donc tirees autour d'une "
                "classe d'abondance centrale avec une largeur variable. Le "
                "contenu reste sans rapport avec l'age, ce qui est la seule "
                "propriete dont H2 a besoin d'elles. Ce ne sont pas des listes "
                "« au hasard » au sens du brief, et le rapport le dira."),
            "signatures": sorties}


# ------------------------------------------------------------------------ H4
def d_d_une_signature(tissus, slugs, genes, device, n_aleatoires) -> dict:
    """D_A et D_B : nombre de tissus ou la conclusion a 0,05 differe entre le
    nul apparie et le nul uniforme, sous chaque ponderation."""
    par_tissu, impossibles = [], {}
    for slug in slugs:
        t = tissus[slug]
        sig = np.array([t["pos"][g] for g in genes])
        ligne = {"slug": slug}
        try:
            rng_m = np.random.default_rng(SEED + 1)
            idx_m = permnull.sample_matched_indices(
                t["bins"], sig, n_aleatoires, rng_m,
                contexte=f"{slug}, H4 analyse 04")
        except ValueError as e:
            impossibles[slug] = str(e).split(" -- ")[-1]
            continue
        rng_u = np.random.default_rng(SEED + 2)
        idx_u = permnull.sample_uniform_indices(t["x"].shape[0], sig, len(sig),
                                                n_aleatoires, rng_u)
        for nom, cfg in PONDERATIONS.items():
            rng_o = np.random.default_rng(SEED)
            obs = np.mean([CV.observed_score(t["x"], sig, t["bins"], rng=rng_o,
                                             **cfg) for _ in range(25)], axis=0)
            rho = float(stats.spearmanr(obs, t["age"])[0])
            nm = CV.spearman_null_variant(t["x"], idx_m, t["bins"], t["age"],
                                          rng=np.random.default_rng(SEED + 1),
                                          device=device, chunk=64, **cfg)
            nu = CV.spearman_null_variant(t["x"], idx_u, t["bins"], t["age"],
                                          rng=np.random.default_rng(SEED + 2),
                                          device=device, chunk=64, **cfg)
            ligne[f"{nom}__rho"] = rho
            ligne[f"{nom}__p_apparie"] = float(
                (np.sum(nm >= rho) + 1) / (n_aleatoires + 1))
            ligne[f"{nom}__p_uniforme"] = float(
                (np.sum(nu >= rho) + 1) / (n_aleatoires + 1))
        par_tissu.append(ligne)

    out = {"n_tissus_utilises": len(par_tissu),
           "n_tissus_sans_nul_apparie": len(impossibles),
           "tissus_sans_nul_apparie": impossibles, "par_tissu": par_tissu}
    for nom in PONDERATIONS:
        pa = np.array([l[f"{nom}__p_apparie"] for l in par_tissu])
        pu = np.array([l[f"{nom}__p_uniforme"] for l in par_tissu])
        out[f"D_{nom}"] = int(np.sum((pa < SEUIL_SIGNIFICATIF)
                                     != (pu < SEUIL_SIGNIFICATIF)))
    return out


def phase_h4(retenues, tissus, slugs, commun, device, n_aleatoires) -> dict:
    sig_univers = signature_de_l_univers(commun)
    sorties = []
    for s in retenues:
        nom, genes = s["nom"], s["genes"]
        emp = empreinte("H4", nom, sorted(genes), len(genes), n_aleatoires,
                        PONDERATIONS, sig_univers)
        fich = CKPT / f"H4_{nom}.json"
        if fich.exists():
            deja = json.loads(fich.read_text(encoding="utf-8"))
            if deja.get("empreinte") == emp:
                sorties.append(deja)
                print(f"  {nom:<58} repris", flush=True)
                continue
        t0 = time.perf_counter()
        r = d_d_une_signature(tissus, slugs, genes, device, n_aleatoires)
        bloc = {"nom": nom, "empreinte": emp, "k": len(genes),
                "n_aleatoires": n_aleatoires,
                "secondes": round(time.perf_counter() - t0), **r}
        fich.write_text(json.dumps(bloc, indent=2, ensure_ascii=False),
                        encoding="utf-8")
        sorties.append(bloc)
        print(f"  {nom:<58} D_A={bloc['D_A_scanpy_bin']:>2} "
              f"D_B={bloc['D_B_pr4373_gene']:>2} ({bloc['secondes']}s)", flush=True)

    d_a = np.array([x["D_A_scanpy_bin"] for x in sorties])
    d_b = np.array([x["D_B_pr4373_gene"] for x in sorties])
    # Controle de puissance AVANT le verdict : si le dispositif n'a pas montre
    # qu'il savait detecter une discordance, D_B = 0 ne prouve rien.
    if float(np.median(d_a)) <= H4_D_A_MIN_PUISSANCE:
        verdict, motif = "indeterminee", (
            f"D_A median = {float(np.median(d_a))} <= {H4_D_A_MIN_PUISSANCE} : "
            f"le dispositif n'a pas montre qu'il savait detecter une "
            f"discordance, donc D_B = {int(d_b.sum())} au total ne prouve rien")
    elif int(d_b.sum()) == 0:
        verdict, motif = "atteinte", "D_B = 0 pour toutes les signatures"
    else:
        verdict, motif = "rejetee", (
            f"{int((d_b > 0).sum())} signature(s) gardent une discordance "
            f"sous la ponderation corrigee")
    return {"seuils": {"tolerance": 0,
                       "controle_de_puissance": f"D_A median > {H4_D_A_MIN_PUISSANCE}",
                       "fixes_le": "2026-12-20 (amendement 1)"},
            "D_A_median": float(np.median(d_a)), "D_A_total": int(d_a.sum()),
            "D_B_median": float(np.median(d_b)), "D_B_total": int(d_b.sum()),
            "verdict": verdict, "motif": motif, "signatures": sorties}


# -------------------------------------------------------------------- estimer
def estimation(retenues, phase: str, n_aleatoires: int) -> dict:
    """Cout des phases couteuses, a partir des temps MESURES par la calibration.

    Pas une regle de trois faite de tete : la relation entre la taille d'une
    liste et le temps d'un Delta est ajustee sur les 51 listes de la calibration.
    """
    mesures, sources = [], []
    for nom in ("calib_artefact04.json", "calib_artefact04_g1.json"):
        f = OUT / nom
        if not f.exists():
            continue
        lu = [(x["k"], x["secondes"])
              for x in json.loads(f.read_text(encoding="utf-8"))["listes"]
              if x.get("secondes")]
        if lu:
            mesures += lu
            sources.append(f"{nom} ({len(lu)} listes)")
    if len(mesures) < 10:
        die("aucun tirage de calibration n'a persiste ses temps par liste "
            "(seulement " + (", ".join(sources) or "rien") + ") : le cout ne "
            "peut pas etre estime a partir d'une mesure, et je ne l'invente "
            "pas. Relancer un tirage avec la version du script qui persiste "
            "`secondes`, ou mesurer une signature de la phase voulue.")
    k, s = np.array([m[0] for m in mesures], float), np.array([m[1] for m in mesures], float)
    a, b = np.polyfit(k, s, 1)
    secondes_delta = lambda kk: float(a * kk + b)

    tailles = [len(x["genes"]) for x in retenues]
    if phase == "H2":
        tot = sum(secondes_delta(t) * (1 + H2_N_APPARIEES_MIN) for t in tailles)
    else:
        tot = sum(secondes_delta(t) * (n_aleatoires / N_NULL_DELTA) for t in tailles)
    return {"phase": phase, "n_signatures": len(retenues),
            "ajustement_secondes_par_liste": {"pente": float(a), "ordonnee": float(b)},
            "heures_estimees": round(tot / 3600, 1),
            "fonde_sur": "temps par liste mesures : " + ", ".join(sources)}


# ----------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", required=True, choices=["H2", "H3", "H4"])
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--n-aleatoires", type=int, default=N_ALEATOIRES)
    ap.add_argument("--estimer", action="store_true",
                    help="chiffrer le cout et s'arreter sans rien calculer")
    args = ap.parse_args()
    t0 = time.perf_counter()
    CKPT.mkdir(parents=True, exist_ok=True)

    if args.phase in ("H2", "H4") and args.device != "numpy":
        if _torch_first.torch is None:
            die(f"--device {args.device} demande mais torch n'a pas pu etre "
                f"charge (voir scripts/_torch_first.py). Un run de plusieurs "
                f"heures ne doit pas le decouvrir en cours de route.")
        if args.device.startswith("cuda") and not _torch_first.torch.cuda.is_available():
            die("--device cuda demande mais aucun GPU CUDA visible")
        print(f"backend verifie : {args.device}")

    (samples, slugs, noms, tissus, commun, pos,
     bins_mat, grappes) = univers_et_tissus()
    retenues, exclues = signatures_retenues(pos)
    print(f"\nunivers commun : {len(commun)} genes")
    print(f"{len(retenues)} signatures retenues, {len(exclues)} ecartees "
          f"(regle d'inclusion appliquee, jamais contournee)")
    for e in exclues:
        print(f"  ECARTEE {e['nom']:<50} {e['motif_exclusion']}")

    if args.estimer:
        if args.phase == "H3":
            die("--estimer ne vaut que pour H2 et H4 : H3 est structurel")
        est = estimation(retenues, args.phase, args.n_aleatoires)
        print(f"\ncout estime de la phase {args.phase} : "
              f"{est['heures_estimees']} heures "
              f"({est['fonde_sur']})")
        return 0

    print(f"\nphase {args.phase}\n")
    if args.phase == "H3":
        sortie = phase_h3(retenues, exclues, pos, bins_mat, grappes, commun)
    elif args.phase == "H2":
        sortie = phase_h2(retenues, tissus, slugs, commun, pos, bins_mat,
                          grappes, args.device)
    else:
        sortie = phase_h4(retenues, tissus, slugs, commun, args.device,
                          args.n_aleatoires)

    sortie["nature"] = (f"analyse 04, phase {args.phase} ; seuils de "
                        f"l'amendement 1 du 2026-12-20, anterieurs a ce calcul")
    sortie["n_signatures_retenues"] = len(retenues)
    sortie["n_signatures_ecartees"] = len(exclues)
    sortie["minutes"] = round((time.perf_counter() - t0) / 60, 1)
    dest = OUT / f"signatures04_{args.phase}.json"
    dest.write_text(json.dumps(sortie, indent=2, ensure_ascii=False),
                    encoding="utf-8")
    if "verdict" in sortie:
        print(f"\nverdict {args.phase} : {sortie['verdict'].upper()}")
    print(f"{sortie['minutes']} min — Ecrit : {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
