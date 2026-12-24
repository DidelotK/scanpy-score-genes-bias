"""Vérifie que chaque nombre du rapport 04 vient d'une CLÉ des fichiers de résultats.

CE QUI A CHANGÉ LE 2026-12-23, ET POURQUOI
==========================================
La version précédente contrôlait l'EXISTENCE d'un nombre : elle vérifiait que chaque
nombre du rapport correspondait à une valeur présente quelque part dans les fichiers de
résultats, sous une de ses mises en forme plausibles. Son propre docstring le disait déjà
sans détour — « il contrôle donc l'EXISTENCE d'un nombre, et JAMAIS la grandeur qu'il
désigne » — et rappelait que les relectures adverses du 20 décembre avaient trouvé trois
chiffres justes désignant la mauvaise grandeur, dont un écrit à l'envers, qu'il n'aurait
attrapé ni l'un ni l'autre.

Ce qui a décidé du changement est une mesure faite le 2026-12-22 dans le dépôt voisin :
d'une note de correction contenant quatre facteurs calculés à la main, un contrôle
d'appartenance n'en a refusé qu'UN. Les trois autres passaient parce que leurs chiffres
figuraient ailleurs par coïncidence. Sur des résultats denses, « ce nombre existe quelque
part » ne veut presque rien dire.

Le critère est donc remplacé, et non son seuil : on exige maintenant « ce nombre vient de
cette clé-là ». `scripts/tables04.py` enregistre chaque nombre qu'il affiche avec la
valeur dont il est la mise en forme ; ce script reparcourt le chemin de clé annoncé, relit
la valeur, lui réapplique la mise en forme déclarée et exige de retomber exactement sur le
rendu. Le mécanisme est celui de `scripts/provenance.py`, dont le docstring décrit les
deux moitiés et, surtout, ce qu'elles ne garantissent pas.

CE QUE CELA NE CHANGE PAS
=========================
**Ce contrôle ne dit toujours pas que le rapport dit vrai.** Il ne vérifie pas que la clé
est la BONNE pour la phrase qui l'entoure : un rendu du manifeste reste utilisable
ailleurs dans le rapport sans que rien ne s'en aperçoive. Il ne dit rien des nombres
écrits en toutes lettres, ni d'une phrase qui compte mal des chiffres pourtant exacts —
la classe de défaut que les relectures adverses de décembre ont trouvée partout. Et il ne
capture pas le signe, de sorte qu'un nombre juste écrit à l'envers lui échappe encore.

L'obligation 8.2 du pré-enregistrement le dit avant tout résultat : ce garde-fou « sera en
place, avec son contrôle négatif chiffré, mais il ne sera jamais présenté comme une
garantie ». Cela reste vrai, à un cran plus haut.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import provenance  # noqa: E402

# Une console Windows en cp1252 ne sait pas ecrire le signe moins typographique
# « − » que portent nos rendus negatifs. Sans cette ligne, un garde-fou qui veut
# NOMMER un rendu negatif divergent meurt sur UnicodeEncodeError au lieu de dire
# quoi diverge : il echoue, donc il ne passe pas en silence, mais il ne remplit
# pas son office. Defaut mis au jour par un sabotage de l'analyse 09.
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(errors="replace")

RACINE = Path(__file__).resolve().parent.parent
OUT = RACINE / "results" / "gtex"
RAPPORT = RACINE / "rapport-04-structure-artefact.md"
TABLES = OUT / "tables04.md"
MANIFESTE = "manifeste_nombres04.json"

# Constantes qui ne sont PAS des mesures. Chacune porte sa raison : une entrée sans raison
# est une porte ouverte, et cette liste est le seul endroit où ce contrôle accepte un
# nombre sans provenance.
AUTORISES = {
    "95": "« IC 95 % » : niveau de confiance, convention",
    "90": "« IC 90 % » : niveau de confiance, convention",
    "1": "numéro de section, de tableau et d'amendement",
    "2": "numéro de section, de tableau et d'amendement",
    "3": "numéro de section et de tableau",
    "4": "numéro de section, de tableau et de l'analyse",
    "5": "numéro de section et de tableau",
    "6": "numéro de section et de tableau",
    "7": "numéro de section et de tableau",
    "8": "numéro de section, et renvoi aux obligations 8.x du pré-enregistrement",
    "9": "numéro de tableau",
    "04": "numéro de l'analyse",
    "3845": "numéro du ticket scverse/scanpy, identifiant et non mesure",
    "4373": "numéro de la pull request scanpy, identifiant et non mesure",
    "2026": "dates des amendements et des notes de correction",
    "12": "dates des amendements et des notes de correction",
    "20": "date de l'amendement 1 : 2026-12-20",
    "22": "date des notes de correction du 2026-12-22",
    "23": "date des notes de correction du 2026-12-23",
    # Seuils pré-enregistrés, écrits dans QUESTION.md avant le premier calcul. Aucun
    # fichier de résultats ne les porte comme valeur : ce sont des engagements de texte.
    "0,01": "seuil de p pré-enregistré de H1 (« rho >= 0,4 et p < 0,01 »)",
    "0,05": "seuil de p pré-enregistré de rejet de H1 (« rho < 0,2 ou p >= 0,05 »)",
    "0,50": "la valeur attendue sans penchant, convention et non mesure",
    # Un nombre que le rapport déclare lui-même comme ne venant pas des résultats.
    "0,19": "borne d'un « chiffre venu d'un essai à vide non commité », que le rapport "
            "signale comme tel au lieu de le faire passer pour un résultat",
    # Numéros de section, d'obligation, d'analyse et de fichier.
    "01": "renvoi au rapport 01",
    "02": "renvoi au rapport 02",
    "03": "renvoi au rapport 03",
    "05": "renvoi au rapport 05",
    "8.5": "renvoi à l'obligation de méthode 8.5 du pré-enregistrement",
    # Le rapport cite la sortie de sa PROPRE version précédente pour dire en quoi elle
    # était fausse : « La version précédente publiait 0.0, un zéro qu'aucun tirage de
    # permutation ne peut produire. » C'est une citation d'un défaut corrigé.
    "0.0": "citation de la sortie fautive de la version précédente, signalée comme telle",
}

# Nombres de PROSE, hors tableau, dont la clé est déclarée puis vérifiée. Le rendu doit se
# reproduire exactement depuis la clé : déclarer une clé fausse arrête le script.
CITATIONS_PROSE = {
    # Les six nombres du paragraphe « le test est unilatéral » viennent tous du même bloc,
    # mesuré par la relecture de l'analyse 05 À PROPOS de l'analyse 04 et persisté dans son
    # fichier de dérivées. C'est bien une clé réelle, simplement dans le fichier d'une
    # analyse voisine. Quatre d'entre eux (10, 87, 17, 51) passaient déjà le contrôle, mais
    # par coïncidence avec une autre clé : les déclarer ici les rend vérifiés au lieu de
    # fortuits, ce qui est tout l'objet de la conversion.
    "91": ("derives05.json", ["apres_relecture", "analyse04_H4", "D_A"], "n:0"),
    "10": ("derives05.json", ["apres_relecture", "analyse04_H4", "D_B"], "n:0"),
    "87": ("derives05.json",
           ["apres_relecture", "analyse04_H4", "unilateral_D_A"], "n:0"),
    "17": ("derives05.json",
           ["apres_relecture", "analyse04_H4", "unilateral_D_B"], "n:0"),
    "51": ("derives05.json",
           ["apres_relecture", "analyse04_H4", "D_A_cerveau"], "n:0"),
    "169": ("derives05.json", ["apres_relecture", "analyse04_H4", "n_cerveau"], "n:0"),
}

# Nombres qui vivent dans une CHAÎNE des fichiers de résultats, et non sous une clé
# numérique : ce sont des règles pré-enregistrées citées textuellement, du genre
# « atteinte si rho >= 0.4 et p < 0.01 ». On ne les reformate pas — reformater une règle
# citée reviendrait à la réécrire — et on ne les dispense pas non plus : chacune est
# vérifiée par inclusion dans la chaîne à la clé déclarée.
CITATIONS_TEXTE = {
    # Les deux règles portent chacune deux nombres : « rho >= 0.4 et p < 0.01 » et
    # « rho < 0.2 ou p >= 0.05 ». Chacun est vérifié par inclusion dans la chaîne.
    "0.4": ("test_h1_04.json", ["seuils_de_l_amendement_1", "atteinte"]),
    "0.01": ("test_h1_04.json", ["seuils_de_l_amendement_1", "atteinte"]),
    "0.2": ("test_h1_04.json", ["seuils_de_l_amendement_1", "rejetee"]),
    "0.05": ("test_h1_04.json", ["seuils_de_l_amendement_1", "rejetee"]),
    "0.00010": ("test_h1_04.json",
                ["graine_0_mesure_non_un_verdict", "convention_p"]),
    "400": ("signatures04_H3.json", ["exclusions", "0", "motif_exclusion"]),
}

surs = provenance.rendus_recontroles(OUT, TABLES, MANIFESTE)
surs |= provenance.citations_recontrolees(OUT, CITATIONS_PROSE)
surs |= provenance.citations_texte_recontrolees(OUT, CITATIONS_TEXTE)
sys.exit(provenance.controle(RAPPORT, surs, AUTORISES))
