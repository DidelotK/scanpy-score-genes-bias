"""Banc d'essai des regles de decision, a lancer AVANT de commiter un pre-enregistrement.

POURQUOI CE SCRIPT EXISTE
=========================
Le pre-enregistrement protege contre le DEPLACEMENT d'un seuil apres avoir vu les
donnees. Il ne protege pas contre un seuil MAL CONSTRUIT. Sur l'analyse 04, aucun
seuil n'a bouge -- les relectures adverses l'ont cherche explicitement et le git
log le confirme -- mais trois hypotheses sur quatre avaient une branche de verdict
qui ne pouvait pratiquement jamais se declencher, fixee de bonne foi avant toute
donnee.

C'est un biais plus pernicieux que le deplacement, parce qu'il se presente comme de
la rigueur : un seuil severe et inatteignable a l'air plus honnete qu'un seuil
atteignable. Et il coute cher -- vingt heures de GPU engagees sur des regles dont
on savait deja, en principe, qu'elles ne pouvaient rendre qu'un seul verdict.

CE QUE LE BANC FAIT
===================
Pour chaque regle, il exige que CHAQUE branche du verdict soit vivante, et il
distingue deux morts differentes, qui appellent deux reparations differentes :

  - IMPOSSIBLE : la branche ne se declenche sous aucune valeur des parametres,
    meme en balayant tres large. C'est une faute de logique dans la regle.
  - MORTE EN PRATIQUE : la branche est logiquement atteignable mais sa frequence
    tombe sous le plancher sous les lois declarees comme plausibles. C'est une
    faute de calibration : la regle est coherente, mais elle ne pourra pas
    trancher.

Il ECHOUE (code de sortie 1) des qu'une branche n'est pas vivante. Il ne propose
aucune reparation : deplacer le seuil pour faire passer le banc une fois les
donnees vues serait exactement ce que le banc sert a empecher. Il se lance AVANT.

CE QUE LE BANC NE FAIT PAS
==========================
Il ne dit pas si une hypothese est vraie, ni si elle est interessante, ni si son
comparateur a un sens -- H3 de l'analyse 04 avait toutes ses branches vivantes et
comparait pourtant des listes curees a un tirage uniforme, ce qui la rendait
quasi certaine d'avance. Un banc vert n'est pas une validation de la regle. Il
atteste qu'aucune branche n'est morte, et rien d'autre.

Il depend entierement des LOIS DECLAREES. Une loi optimiste rend n'importe quelle
branche vivante. C'est pourquoi chaque loi porte sa `source` et son `anteriorite`,
et pourquoi le banc les imprime : une loi non sourcee est signalee comme telle
dans le rapport, et une loi posterieure aux donnees qu'elle est censee anticiper
est un aveu, pas une justification.
"""
import argparse
import hashlib
import json
import sys
from dataclasses import dataclass, field
from typing import Callable

import numpy as np
from scipy.stats import binomtest

# Plancher de frequence sous lequel une branche est declaree morte en pratique.
# NE PAS AJUSTER pour faire passer une regle : c'est le reglage meme que le banc
# existe pour interdire. Le changer demande un amendement date, comme un seuil.
PLANCHER_BRANCHE = 0.01
N_TIRAGES = 200_000
N_TIRAGES_LARGE = 200_000


@dataclass
class Loi:
    """Une loi declaree plausible pour un parametre, avec d'ou elle vient."""

    tirage: Callable[[np.random.Generator, int], np.ndarray]
    source: str
    # "anterieure" : etablie par un fichier commite AVANT le pre-enregistrement.
    # "non_sourcee" : prior large assume, aucune mesure derriere.
    # "posterieure" : connue seulement apres les donnees. A n'utiliser que pour un
    #                 controle retrospectif, et le banc le signale bruyamment.
    anteriorite: str
    # Bornes larges pour le test d'atteignabilite logique, qui ignore la loi.
    large: tuple[float, float] | None = None


@dataclass
class Regle:
    nom: str
    enonce: str
    lois: dict[str, Loi]
    verdict: Callable[[dict[str, np.ndarray]], np.ndarray]
    branches: tuple[str, ...] = ("atteinte", "rejetee", "indeterminee")
    # Parametre a balayer pour dire OU une branche meurt, quand elle meurt.
    balayage: tuple[str, np.ndarray] | None = None
    notes: list[str] = field(default_factory=list)


def _tire(lois: dict[str, Loi], rng: np.random.Generator, n: int,
          large: bool) -> dict[str, np.ndarray]:
    out = {}
    for nom, loi in lois.items():
        if large:
            if loi.large is None:
                raise ValueError(
                    f"ARRET : le parametre '{nom}' n'a pas de bornes larges, donc "
                    f"l'atteignabilite logique ne peut pas etre testee. Un "
                    f"garde-fou qui ne peut pas verifier echoue, il ne passe pas.")
            bas, haut = loi.large
            out[nom] = rng.uniform(bas, haut, n)
        else:
            out[nom] = loi.tirage(rng, n)
    return out


def frequences(regle: Regle, rng: np.random.Generator, n: int,
               large: bool = False) -> dict[str, float]:
    v = regle.verdict(_tire(regle.lois, rng, n, large))
    v = np.asarray(v)
    inconnues = set(np.unique(v)) - set(regle.branches)
    if inconnues:
        sys.exit(f"ARRET : la regle '{regle.nom}' a rendu des verdicts hors de ses "
                 f"branches declarees : {sorted(inconnues)}.")
    return {b: float(np.mean(v == b)) for b in regle.branches}


def ou_meurt(regle: Regle, rng: np.random.Generator) -> list[str]:
    """Pour chaque valeur balayee, quelles branches restent vivantes."""
    if regle.balayage is None:
        return []
    nom, valeurs = regle.balayage
    lignes = []
    for val in valeurs:
        lois = dict(regle.lois)
        lois[nom] = Loi(tirage=lambda r, n, _v=val: np.full(n, _v),
                        source="balaye par le banc", anteriorite="non_sourcee",
                        large=regle.lois[nom].large)
        f = frequences(Regle(regle.nom, regle.enonce, lois, regle.verdict,
                             regle.branches), rng, 20_000)
        vivantes = [b for b, x in f.items() if x >= PLANCHER_BRANCHE]
        lignes.append(f"    {nom} = {val:<8.4g} -> vivantes : "
                      f"{', '.join(vivantes) if vivantes else 'AUCUNE'}"
                      f"   (atteinte {f['atteinte']:.4f})")
    return lignes


def examine(regle: Regle, graine: int) -> dict:
    rng = np.random.default_rng(graine)
    f = frequences(regle, rng, N_TIRAGES)
    fl = frequences(regle, np.random.default_rng(graine + 1), N_TIRAGES_LARGE,
                    large=True)

    etats = {}
    for b in regle.branches:
        if f[b] >= PLANCHER_BRANCHE:
            etats[b] = "vivante"
        elif fl[b] >= PLANCHER_BRANCHE or fl[b] > 0:
            etats[b] = "morte_en_pratique"
        else:
            etats[b] = "impossible"

    return {
        "nom": regle.nom,
        "enonce": regle.enonce,
        "frequences_sous_les_lois_declarees": f,
        "frequences_en_balayage_large": fl,
        "etat_des_branches": etats,
        "lois": {n: {"source": l.source, "anteriorite": l.anteriorite}
                 for n, l in regle.lois.items()},
        "lois_non_anterieures": sorted(
            n for n, l in regle.lois.items() if l.anteriorite != "anterieure"),
        "notes": regle.notes,
        "verdict_du_banc": ("passe" if all(e == "vivante" for e in etats.values())
                            else "echoue"),
        "ou_meurt": ou_meurt(regle, np.random.default_rng(graine + 2)),
    }


# ---------------------------------------------------------------------------
# Les quatre regles de l'analyse 04, recopiees de QUESTION-04.md section A1.3.
#
# Elles servent de CONTROLE RETROSPECTIF du banc : on sait deja, par deux
# relectures adverses et par les resultats, lesquelles ont une branche morte. Si
# le banc ne les retrouve pas, c'est le banc qui est faux. Les lois marquees
# "posterieure" utilisent ce qu'on a appris APRES coup : ce controle montre que
# le banc SAIT detecter le defaut, pas qu'il l'aurait detecte avec les seules
# informations disponibles a l'epoque. La distinction est imprimee.
# ---------------------------------------------------------------------------

def _regles_04() -> list[Regle]:
    r = []

    # H1 -- atteinte si rho >= 0,40 et p < 0,01 ; rejetee si rho < 0,20 ou
    # p >= 0,05 ; indeterminee entre les deux.
    r.append(Regle(
        nom="H1",
        enonce="rho >= 0,40 et p < 0,01 -> atteinte ; rho < 0,20 ou p >= 0,05 -> rejetee",
        lois={
            "rho": Loi(lambda g, n: g.uniform(0.0, 0.9, n),
                       "prior large sur une correlation partielle, aucune mesure",
                       "non_sourcee", (-1.0, 1.0)),
            "p": Loi(lambda g, n: 10 ** g.uniform(-4, 0, n),
                     "prior large sur un p de permutation, echelle log",
                     "non_sourcee", (0.0, 1.0)),
        },
        verdict=lambda d: np.where(
            (d["rho"] >= 0.40) & (d["p"] < 0.01), "atteinte",
            np.where((d["rho"] < 0.20) | (d["p"] >= 0.05), "rejetee",
                     "indeterminee")),
    ))

    # H2 -- atteinte si Delta dans la bande 5-95 % des appariees ET |Delta - m|
    # <= 1,5 s ; rejetee si hors bande ET |Delta - m| > 1,5 s ; indeterminee
    # sinon. Indeterminee aussi si moins de 30 appariees tirables.
    def v_h2(d):
        dans_bande = (d["z"] >= -1.645) & (d["z"] <= 1.645)
        dans_marge = np.abs(d["z"]) <= 1.5
        v = np.where(dans_bande & dans_marge, "atteinte",
                     np.where(~dans_bande & ~dans_marge, "rejetee",
                              "indeterminee"))
        return np.where(d["n_appariees"] < 30, "indeterminee", v)

    r.append(Regle(
        nom="H2",
        enonce="Delta dans la bande 5-95 % ET |Delta - m| <= 1,5 s -> atteinte ; "
               "hors bande ET hors marge -> rejetee ; < 30 appariees -> indeterminee",
        lois={
            # z = (Delta - m) / s, ecart de la signature a ses appariees.
            "z": Loi(lambda g, n: g.normal(0, 1.5, n),
                     "prior large : la signature s'ecarte de ses appariees de "
                     "l'ordre de quelques ecarts-types",
                     "non_sourcee", (-8.0, 8.0)),
            "n_appariees": Loi(lambda g, n: g.integers(0, 60, n),
                               "vivier reel : 30 a 40 appariees visees, 0 pour "
                               "les signatures de W extreme",
                               "non_sourcee", (0, 60)),
        },
        verdict=v_h2,
        notes=[
            "La bande 5-95 % (+-1,645 s si les Delta apparies sont a peu pres "
            "normaux) est PLUS LARGE que la marge 1,5 s. 'Hors bande ET hors "
            "marge' se reduit donc a 'hors bande' : la clause de marge ne "
            "contraint rien dans la branche de rejet, exactement comme la clause "
            "binomiale de H3 est impliquee par sa clause de majorite.",
            "RESERVE : verifie pour |z| > 1,645, donc sous l'hypothese que les "
            "Delta apparies sont a peu pres normaux. La bande est en realite le "
            "5-95 centile EMPIRIQUE des apparies ; si leur distribution est "
            "dissymetrique, la bande peut etre plus etroite que 1,5 s d'un cote "
            "et la clause de marge reprendrait un role. A verifier sur le vivier "
            "reel quand H2 aura tourne.",
        ],
    ))

    # H3 -- atteinte si majorite stricte au-dessus du q95 avec binomial p < 0,01 ;
    # rejetee si la proportion n'excede pas 5 % ; indeterminee sinon. n = 11.
    N_H3 = 11
    p_binom = np.array([binomtest(k, N_H3, 0.05, alternative="greater").pvalue
                        for k in range(N_H3 + 1)])

    def v_h3(d):
        k = np.clip(d["n_succes"].astype(int), 0, N_H3)
        majorite = k > N_H3 / 2
        signif = p_binom[k] < 0.01
        return np.where(majorite & signif, "atteinte",
                        np.where(k / N_H3 <= 0.05, "rejetee", "indeterminee"))

    r.append(Regle(
        nom="H3",
        enonce=f"sur n = {N_H3} jugeables : majorite stricte ET binomial p < 0,01 "
               "-> atteinte ; proportion <= 5 % -> rejetee",
        lois={
            "n_succes": Loi(
                lambda g, n: g.binomial(N_H3, g.uniform(0.0, 1.0, n)),
                "prior large : taux de reussite par signature uniforme sur [0,1]",
                "non_sourcee", (0, N_H3)),
        },
        verdict=v_h3,
        notes=[
            f"Avec n = {N_H3}, 'proportion <= 5 %' veut dire k/{N_H3} <= 0,05, "
            f"donc k = 0 : la branche de rejet exige ZERO reussite sur onze.",
            "La clause binomiale est impliquee par la clause de majorite : "
            f"p_binom(k = 6, n = {N_H3}) = {p_binom[6]:.2e} < 0,01. Des qu'une "
            "majorite stricte est atteinte, le test binomial l'est aussi. Elle ne "
            "contraint donc rien.",
            "LIMITE DU BANC, A LIRE : le banc declare cette branche de rejet "
            "VIVANTE, alors qu'on sait par ailleurs qu'elle exige k = 0. Elle ne "
            "l'est que parce que le prior uniforme sur [0,1] passe du temps pres "
            "de zero. Sous un taux de reussite de 0,5 la branche tombe a 0,0005, "
            "et sous 0,7 a zero -- or des jeux de genes ANNOTES sont biaises en "
            "abondance, donc le taux realiste est eleve. Le banc n'attrape ce "
            "defaut-la que si la loi est sourcee. Un banc dont toutes les lois "
            "sont 'non_sourcee' ne detecte que les fautes de logique grossieres.",
        ],
    ))

    # H4 -- atteinte si D_B = 0 pour les 13 signatures ; rejetee si une seule a
    # D_B >= 1 ; indeterminee si mediane D_A <= 2, quoi que vaille D_B.
    N_SIG, N_TISSUS = 13, 49

    def v_h4(d):
        aucune_discordance = d["n_discordances_B"] < 1
        return np.where(d["mediane_D_A"] <= 2, "indeterminee",
                        np.where(aucune_discordance, "atteinte", "rejetee"))

    r.append(Regle(
        nom="H4",
        enonce=f"D_B = 0 sur les {N_SIG} signatures -> atteinte ; une seule "
               "D_B >= 1 -> rejetee ; mediane D_A <= 2 -> indeterminee",
        lois={
            # Nombre total de discordances sous B sur les 13 x 49 comparaisons.
            "n_discordances_B": Loi(
                lambda g, n: g.binomial(N_SIG * N_TISSUS,
                                        g.uniform(0.002, 0.08, n)),
                f"prior large : taux de discordance par comparaison entre 0,2 % et "
                f"8 % sur les {N_SIG * N_TISSUS} comparaisons. Aucune mesure "
                f"derriere ce prior, d'ou le balayage ci-dessous.",
                "non_sourcee", (0, N_SIG * N_TISSUS)),
            "mediane_D_A": Loi(lambda g, n: g.integers(0, 30, n),
                               "prior large sur le controle positif",
                               "non_sourcee", (0, 49)),
        },
        verdict=v_h4,
        balayage=("taux_B", np.array([0.0, 0.0005, 0.001, 0.002, 0.005, 0.01,
                                      0.02, 0.05])),
        notes=[
            "C'est la branche ATTEINTE qui est en cause pour H4, pas la branche de "
            "rejet : A1.3 dit 'atteinte si D_B = 0 partout ; rejetee si une seule "
            "liste a D_B >= 1'. Rejeter est donc TRIVIAL, et c'est pire qu'une "
            "zone de rejet morte -- cela veut dire que le rejet etait acquis "
            "d'avance.",
            f"Atteinte exige la concordance sur les {N_SIG * N_TISSUS} "
            "comparaisons : sa probabilite vaut (1 - taux)^637, d'ou le balayage.",
        ],
    ))

    # Le balayage de H4 porte sur un taux, pas sur un parametre de la regle : on
    # le branche en reecrivant la loi du compte de discordances.
    r[-1].balayage = ("n_discordances_B", np.array([0.0]))  # remplace plus bas
    return r


def _balayage_h4(graine: int) -> list[str]:
    """Ou meurt la branche 'atteinte' de H4, en fonction du taux par comparaison."""
    N = 13 * 49
    rng = np.random.default_rng(graine)
    lignes = []
    for taux in (0.0, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05):
        p = float(np.mean(rng.binomial(N, taux, 50_000) < 1))
        etat = "vivante" if p >= PLANCHER_BRANCHE else "MORTE"
        lignes.append(f"    taux de discordance par comparaison = {taux:<7.4g} -> "
                      f"P(atteinte) = {p:.5f}  [{etat}]")
    return lignes


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--graine", type=int, default=0)
    ap.add_argument("--sortie", default="results/banc_seuils04.json")
    args = ap.parse_args()

    regles = _regles_04()
    for reg in regles:
        if reg.nom == "H4":
            reg.balayage = None  # balaye a part, le taux n'est pas un parametre

    print(__doc__.split("CE QUE LE BANC FAIT")[0].strip())
    print("=" * 78)
    print("CONTROLE RETROSPECTIF sur les quatre regles de l'analyse 04 "
          "(QUESTION-04.md, A1.3).")
    print("On sait deja, par deux relectures adverses, lesquelles ont une branche")
    print("morte. Si le banc ne les retrouve pas, c'est le banc qui est faux.")
    print("=" * 78)

    rapports = []
    for reg in regles:
        rap = examine(reg, args.graine)
        if reg.nom == "H4":
            rap["ou_meurt"] = _balayage_h4(args.graine + 3)
        rapports.append(rap)

        print(f"\n### {rap['nom']} — {rap['enonce']}")
        for b in reg.branches:
            f = rap["frequences_sous_les_lois_declarees"][b]
            fl = rap["frequences_en_balayage_large"][b]
            print(f"  {b:<14} {rap['etat_des_branches'][b]:<18} "
                  f"frequence {f:.4f}   (balayage large {fl:.4f})")
        if rap["lois_non_anterieures"]:
            print(f"  lois NON anterieures au pre-enregistrement : "
                  f"{', '.join(rap['lois_non_anterieures'])}")
        for n in rap["notes"]:
            print(f"  note : {n}")
        for l in rap["ou_meurt"]:
            print(l)
        print(f"  -> banc : {rap['verdict_du_banc'].upper()}")

    echecs = [r["nom"] for r in rapports if r["verdict_du_banc"] == "echoue"]
    sortie = {
        "question": "chaque branche de verdict peut-elle se declencher ?",
        "statut": "controle retrospectif ; aucune regle de decision de l'analyse "
                  "04 n'est modifiee par ce fichier, et aucun verdict n'en depend",
        "plancher_de_branche": PLANCHER_BRANCHE,
        "n_tirages": N_TIRAGES,
        "graine": args.graine,
        "ce_que_le_banc_ne_dit_pas":
            "ni si une hypothese est vraie, ni si son comparateur a un sens. H3 a "
            "toutes ses branches vivantes et comparait pourtant des listes curees "
            "a un tirage uniforme. Un banc vert n'est pas une validation.",
        "regles": rapports,
        "regles_en_echec": echecs,
    }
    emp = hashlib.sha256(json.dumps(sortie, sort_keys=True).encode()).hexdigest()[:16]
    sortie["empreinte"] = emp
    with open(args.sortie, "w", encoding="utf-8") as fh:
        json.dump(sortie, fh, indent=1, ensure_ascii=True)
    print(f"\n{args.sortie} (empreinte {emp})")

    if echecs:
        print(f"\nARRET : branche morte dans {', '.join(echecs)}. Un "
              f"pre-enregistrement portant ces regles ne doit pas etre commite "
              f"tel quel. Ne PAS deplacer le seuil pour faire passer le banc : "
              f"reecrire la regle, ou renoncer a l'hypothese et le dire.")
        sys.exit(1)
    print("\nToutes les branches sont vivantes. Cela n'atteste rien d'autre.")


if __name__ == "__main__":
    main()
