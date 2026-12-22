"""Vérifie que chaque nombre du rapport 04 EXISTE dans les fichiers de résultats.

CE QUE CE SCRIPT CONTRÔLE, ET CE QU'IL NE CONTRÔLE PAS. Il extrait tous les nombres
du rapport assemblé et vérifie que chacun correspond à une valeur présente dans les
fichiers de résultats de l'analyse 04 (ou à une de leurs mises en forme : pourcentage,
arrondi de zéro à quatre décimales, séparateur de milliers). **Il contrôle donc
l'EXISTENCE d'un nombre, et JAMAIS la grandeur qu'il désigne.** Un chiffre juste placé
sous le mauvais libellé, pris au mauvais niveau d'agrégation, ou écrit à l'envers, lui
échappe entièrement et par construction : la valeur, elle, existe bien.

Ce n'est pas une remarque de principe. Les relectures adverses du 20 décembre ont
trouvé trois chiffres justes désignant la mauvaise grandeur, dont un écrit à l'envers.
Ce vérificateur n'en aurait attrapé aucun. L'obligation 8.2 du pré-enregistrement le
dit avant tout résultat : il « sera en place, avec son contrôle négatif chiffré, mais
il ne sera jamais présenté comme une garantie ».

CONTRÔLE NÉGATIF CHIFFRÉ. Un vérificateur qui accepte tout ne vérifie rien. Plutôt que
de tester des valeurs inventées — qui peuvent se trouver être de vrais résultats, et le
contrôle devient alors un faux échec — on perturbe le dernier chiffre de chaque nombre
réellement présent dans le rapport et on exige qu'une part minimale des versions
fautives soit rejetée. C'est exactement la faute cherchée : une coquille d'un chiffre.
Le taux n'atteint pas 100 % parce qu'un nombre perturbé peut coïncider avec un autre
résultat réel.

PÉRIMÈTRE DES FICHIERS ACCEPTÉS. `results/gtex/` contient aussi les résultats des
analyses 02 et 03 ; accepter tout le dossier rendrait l'ensemble des valeurs admises
assez large pour affaiblir le contrôle. Seuls les fichiers de l'analyse 04 sont lus, et
ils sont nommés ici. Un fichier attendu mais absent n'est pas ignoré en silence : il
est dit, et il fait échouer le script si le rapport en dépend (obligation 8.4).

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/verifie_rapport04.py
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
OUT = RACINE / "results" / "gtex"
DATA = RACINE / "data" / "signatures04"
RAPPORT = RACINE / "rapport-04-structure-artefact.md"

SEUIL_AUTOTEST = 0.75   # part minimale de coquilles d'un chiffre que le contrôle doit rejeter

# Fichiers de l'analyse 04, et eux seuls. `signatures04_H2.json` et
# `signatures04_H4.json` n'existent pas tant que leur phase n'est pas terminée : leur
# absence est dite, pas tue, et les tableaux d'attente correspondants ne contiennent
# aucune valeur venue d'eux.
FICHIERS = ["calib_structure04.json", "calib_artefact04.json",
            "calib_artefact04_g1.json", "test_h1_04.json",
            "w_par_grappe_calib04.json", "ic_delta_calib04.json",
            "signatures04_H2.json", "signatures04_H3.json",
            "signatures04_H4.json", "derives_tables04.json",
            "complements04.json", "complements04_residus.json"]

# Nombres qui ne viennent pas des résultats : seuils pré-enregistrés, dates, renvois de
# sections, paramètres déclarés dans QUESTION-04.md, et deux chiffres cités comme des
# citations de l'amendement 1 — précisément parce qu'ils sont faux et que la correction 1
# les rectifie.
AUTORISES = {
    # seuils de l'amendement 1 (A1.3), fixés avant tout calcul
    "0.40", "0.4", "0.20", "0.2", "0.01", "0.05",   # H1
    "0.02", "1.5", "30",                            # H2 : bande de W, marge, listes mini
    "600",                                          # règle d'inclusion : 20 à 600 gènes
    "95",                                           # niveau du quantile de H2 et H3
    # dates du pré-enregistrement, de l'amendement et de la correction
    "2026", "19", "20", "21",
    # renvois à des sections de QUESTION-04.md et numéros d'analyse
    "01", "02", "03", "04", "3", "5", "7", "8", "9", "10", "11", "8.5",
    # référence de la pondération correcte
    "2016", "4373",
    # cités comme citations de l'amendement 1, que la correction 1 rectifie
    "0.19", "0.23",
}


# Valeurs brutes que le rapport ne cite pas. Les accepter saturait l'espace des formes :
# les milliers de p par tissu de H4 faisaient tomber le contrôle négatif à 50,9 % pour un
# plancher de 75 %. Le plancher n'a pas bougé ; c'est l'ensemble accepté qui est resserré.
# Celles que le rapport cite une par une sont persistées dans derives_tables04.json.
# Même geste à l'arrivée de H2 (64,5 % avant resserrement) : les étendues et erreurs types
# par liste de la calibration sortent de l'ensemble, le rapport n'en cite aucune.
BRUTES_NON_CITEES = {"par_tissu", "deltas_appariees", "W_min_max_des_candidates",
                     "delta_min", "delta_max", "delta_median_par_tissu",
                     "erreur_type_bootstrap", "erreur_type_mc_mediane",
                     "mediane_erreur_type_mc_de_A_seule",
                     "mediane_erreur_type_mc_de_B_seule",
                     "mediane_erreur_type_mc_de_l_ecart_par_tissu",
                     # complements : detail que le rapport ne cite pas
                     "composition_h2", "part_A", "part_B", "delta_par_tissu",
                     "ecart_a_la_mediane", "D_par_liste"}
# Dans complements04.json seulement : cles citees ailleurs depuis signatures04_H2.json, mais
# dont la version a taille exacte n'est pas dans le rapport.
NON_CITEES_DES_COMPLEMENTS = {"W", "delta_signature", "n_candidates", "mediane_appariees",
                              "ecart_type_appariees", "q05_appariees", "q95_appariees",
                              "n_uniformes", "n_utilisables", "n_significatif_apparie",
                              "n_significatif_uniforme", "n_p_uniforme_sous_0_1",
                              "n_p_apparie_plus_grand_si_p_uniforme_sous_0_1"}
# Les intervalles d'une centaine de listes de calibration : le rapport en cite trois, que
# tables04.py persiste a part dans derives_tables04.json.
NON_CITEES_PAR_FICHIER = {"complements04.json": NON_CITEES_DES_COMPLEMENTS,
                          "ic_delta_calib04.json": {"ic95", "mediane"}}


def valeurs_des_fichiers() -> tuple[set, set, list]:
    """Toutes les mises en forme plausibles des valeurs numériques des fichiers 04."""
    vus: set[float] = set()
    absents: list[str] = []

    def visite(o, exclues=frozenset()):
        if isinstance(o, dict):
            for cle, v in o.items():
                if cle not in BRUTES_NON_CITEES and cle not in exclues:
                    visite(v, exclues)
        elif isinstance(o, list):
            for v in o:
                visite(v, exclues)
        elif isinstance(o, bool):
            pass
        elif isinstance(o, (int, float)):
            vus.add(float(o))
        elif isinstance(o, str) and o.isdigit():
            # une valeur numérique stockée comme chaîne reste une valeur sortie d'un
            # script : les clefs de taille de la grille de calibration, par exemple.
            vus.add(float(o))

    for nom in FICHIERS:
        f = OUT / nom
        if not f.exists():
            absents.append(nom)
            continue
        visite(json.loads(f.read_text(encoding="utf-8")),
               NON_CITEES_PAR_FICHIER.get(nom, frozenset()))
    # Controles bilateral et cerveau de H4, calcules par rederive05.py : ce bloc-la, pas le
    # reste du fichier, qui appartient a l'analyse 05.
    f = OUT / "derives05.json"
    if f.exists():
        visite(json.loads(f.read_text(encoding="utf-8"))["apres_relecture"]["analyse04_H4"])
    else:
        absents.append(f.name)
    prov = DATA / "provenance04.json"
    if prov.exists():
        visite(json.loads(prov.read_text(encoding="utf-8")))
    else:
        absents.append("provenance04.json")

    # Une part stockée en fraction est souvent écrite en pourcentage dans le rapport :
    # 0,95 -> 95 %. C'est une MISE EN FORME de la même valeur, pas un autre nombre. Ces
    # formes ne valent que pour un nombre SUIVI DE « % » : admises partout, elles faisaient
    # accepter « 2,12 » parce qu'un Δ de 0,0212 existe quelque part.
    return (mises_en_forme(vus),
            mises_en_forme({v * 100 for v in vus if 0 < abs(v) < 1}), absents)


def mises_en_forme(valeurs: set) -> set:
    formes = set()
    for v in valeurs:
        # Le signe est écrit à part dans le rapport : c'est la GRANDEUR qui compte, et
        # c'est aussi la raison pour laquelle un chiffre écrit à l'envers passe.
        x = abs(v)
        for d in range(0, 5):
            formes.add(f"{x:.{d}f}")
            formes.add(f"{x:.{d}f}".rstrip("0").rstrip(".") if d else f"{x:.0f}")
    return formes


def normalise(brut: str) -> str:
    s = (brut.replace(" ", "").replace("\u202f", "").replace("\u00a0", "")
         .replace(",", "."))
    return s.rstrip(".")


def connu(s: str, formes: set) -> bool:
    return (s in AUTORISES or s in formes or s.lstrip("0") in formes
            or s.rstrip("0").rstrip(".") in formes)


def autotest(formes: set, formes_pct: set, bruts: list) -> tuple[float, int, int]:
    """Contrôle négatif : perturbe le dernier chiffre et exige un taux de rejet."""
    teste = rejete = 0
    for b, pct in bruts:
        s = normalise(b)
        if not s or not s[-1].isdigit() or s in AUTORISES:
            continue
        # Le contrôle porte sur les MESURES : perturber un numéro de section donne un
        # autre petit entier, collision garantie qui ne dit rien. Ces entiers restent
        # vérifiés plus bas, ils ne comptent simplement pas dans le contrôle négatif.
        if len(s.replace(".", "").lstrip("0")) < 3:
            continue
        faux = s[:-1] + str((int(s[-1]) + 1) % 10)
        teste += 1
        if not connu(faux, formes | formes_pct if pct else formes):
            rejete += 1
    taux = rejete / teste if teste else 0.0
    return taux, rejete, teste


if not RAPPORT.exists():
    sys.exit(f"ARRÊT : {RAPPORT.name} absent. Lancer scripts/assemble04.py.")

texte = RAPPORT.read_text(encoding="utf-8")
# on ignore les blocs de code (commandes de reproduction)
texte = re.sub(r"```.*?```", " ", texte, flags=re.S)
# ... et les extraits en ligne entre accents graves : ce sont des noms de fichiers, des
# identifiants de listes et des renvois à du code, jamais des mesures. Les laisser
# passer obligerait à inscrire chaque identifiant dans la liste des valeurs autorisées,
# ce qui la rendrait assez permissive pour ne plus rien vérifier.
texte = re.sub(r"`[^`]*`", " ", texte)

formes, formes_pct, absents = valeurs_des_fichiers()

# Un nombre collé à des lettres fait partie d'un identifiant (H1, D_A, GTEx v8) et n'est
# pas un résultat : on ne le contrôle pas.
MOTIF = r"(?<![0-9A-Za-z])\d[\d \u202f\u00a0]*(?:[.,]\d+)?(?![0-9A-Za-z])"
bruts = [(m.group(), texte[m.end():].lstrip(" \u202f\u00a0").startswith("%"))
         for m in re.finditer(MOTIF, texte)]
inconnus = [b.strip() for b, pct in bruts
            if not connu(normalise(b), formes | formes_pct if pct else formes)]

taux, rejete, teste = autotest(formes, formes_pct, bruts)

print("PORTÉE DU CONTRÔLE : il vérifie que chaque nombre du rapport EXISTE dans les "
      "fichiers de results/gtex/ ;")
print("                     il ne vérifie JAMAIS la grandeur que ce nombre désigne, "
      "ni son libellé,")
print("                     ni son niveau d'agrégation. Ce n'est pas une garantie de "
      "justesse.")
if absents:
    print(f"Fichiers de l'analyse 04 absents, donc non lus : {', '.join(absents)} "
          f"(phases non terminées ; dit, jamais tu).")

if taux < SEUIL_AUTOTEST:
    print(f"ÉCHEC du contrôle négatif : seules {taux:.1%} des coquilles d'un chiffre "
          f"sont rejetées ({rejete}/{teste}), pour un seuil de {SEUIL_AUTOTEST:.0%}. "
          f"L'ensemble des formes acceptées est trop permissif, la vérification ne "
          f"vaut rien.")
    sys.exit(1)

if inconnus:
    print(f"ÉCHEC : {len(inconnus)} nombre(s) du rapport introuvable(s) dans les "
          f"fichiers de l'analyse 04")
    for x in sorted(set(inconnus)):
        print(f"  {x}")
    sys.exit(1)

print(f"OK : les {len(bruts)} nombres du rapport existent tous dans les fichiers de "
      f"l'analyse 04 (ou dans la liste des seuils pré-enregistrés).")
print(f"Contrôle négatif : {taux:.1%} des coquilles d'un chiffre sont rejetées "
      f"({rejete}/{teste}), seuil {SEUIL_AUTOTEST:.0%}.")
