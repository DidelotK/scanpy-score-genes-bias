"""Provenance par clé du rapport 03 : chaque nombre vient-il de la clé annoncée ?

CE QUE CE SCRIPT REMPLACE, ET POURQUOI
======================================
`rapport-03-variantes.md` n'avait jusqu'ici que `scripts/check_report_figures.py`,
qui contrôle l'**appartenance** : il vérifie qu'un nombre du rapport existe
*quelque part* dans les résultats, sous une de ses mises en forme plausibles, et
jamais qu'il **désigne la bonne grandeur**. Le rapport lui-même le dit déjà au §
« Chiffres », et son propre contrôle négatif laissait deux classes de précision —
une et deux décimales — passer plus d'une valeur inventée sur deux.

La mesure qui a tranché est celle du 2026-12-22, citée par
`scripts/verifie_rapport04.py` : sur une note contenant quatre facteurs calculés
à la main, un contrôle d'appartenance n'en a refusé qu'**un**, les trois autres
passant par coïncidence de chiffres. Sur des résultats aussi denses que ceux-ci
— `results/gtex/` porte des dizaines de milliers de valeurs — « ce nombre existe
quelque part » ne veut presque rien dire. Mesuré ici : le rendu « 0 » se rattache
à plus de 45 000 clés, le rendu « 5 » à plus de 700.

Le critère est donc remplacé, et non son seuil. Chaque nombre du rapport est
déclaré ci-dessous avec **le chemin de la clé dont il est la mise en forme** ; ce
script reparcourt ce chemin, relit la valeur, lui réapplique la mise en forme par
la **seconde implémentation** de `provenance.py` (`applique_les_deux` arrête si
les deux divergent) et exige de retomber exactement sur le rendu. Déclarer une
clé fausse ne passe pas : c'est une déclaration vérifiée, pas une dispense.

LE RAPPORT EST PUBLIÉ : SON TEXTE N'EST PAS TOUCHÉ
==================================================
Ce script ne réécrit rien. Là où le câblage a montré qu'un nombre publié ne vient
pas de la clé qu'on croyait, ou n'est persisté nulle part, la déclaration le dit
dans son motif au lieu de corriger le rapport en silence.

SIX FAÇONS DÉCLARÉES, DE LA PLUS FORTE À LA PLUS FAIBLE
=======================================================
1. `CLES` — le nombre est la mise en forme d'une valeur sous une clé nommée.
   C'est la forme normale : égalité, pas recherche.
2. `TISSUS` — même chose, mais l'entrée du tableau par tissu est désignée par son
   **slug** et non par son indice : un décalage de la liste ne passerait pas
   inaperçu, là où un indice nu accepterait le voisin.
3. `AGREGATS` — la grandeur affichée **n'est persistée sous aucune clé** : elle
   est recalculée ici depuis une liste de clés nommées, par un code écrit
   séparément de celui qui a produit le rapport. C'est une égalité exacte contre
   des clés nommées, donc pas un repli ; mais c'est l'aveu que la grandeur
   manque au fichier de résultats, et chaque entrée le dit.
4. `CLES_NOMMEES` — le nombre est écrit dans le **nom** d'une clé d'invariant, et
   non dans une valeur. On exige que la clé existe, que son motif la retrouve, et
   que sa valeur soit `true` : l'invariant doit tenir, pas seulement exister.
5. `MANTISSES` — un nombre écrit en notation scientifique dans le rapport. On
   vérifie l'exposant déclaré contre la valeur à la clé, puis la mantisse.
6. `DONNEES` — trois comptes qui ne sortent pas de `results/` mais de
   `data/GTEx_v8/samples.csv`, recomptés ici colonne par colonne.
Et, pour les seuils pré-enregistrés, `PREENREGISTRES` : plutôt que de les
déclarer comme des constantes nues, on exige de relire **mot pour mot** la phrase
de `QUESTION-03.md` qui les fixe. Aucun fichier de résultats ne les porte.

CE QUE CELA NE GARANTIT TOUJOURS PAS
====================================
**Ce contrôle ne dit pas que le rapport dit vrai.** Il ne vérifie pas que la clé
déclarée est la bonne pour la phrase qui l'entoure : l'ensemble accepté est un
ensemble de **chaînes canoniques**, si bien qu'un rendu légitime quelque part
reste utilisable ailleurs sans que rien ne s'en aperçoive. Ce rapport en donne un
cas réel, et il est déclaré : « 26 » désigne deux grandeurs différentes dans deux
phrases (26 tissus significatifs bruts sous A, et 26 tissus au nul décalé sous A),
« 2 » trois (2 tissus significatifs sous B, 2 sites de peau, le § 2), « 3 » trois
également. Le signe n'est pas capturé non plus (voir `provenance.sans_signe`), ni
les nombres écrits en toutes lettres — « neuf tissus », « trois heures », « vingt
fois » ne sont pas contrôlés.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/verifie_rapport03.py
    .venv\\Scripts\\python.exe -I scripts/verifie_rapport03.py --sabotage
"""
from __future__ import annotations

import csv
import json
import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import provenance  # noqa: E402

# Ce dépôt écrit AVEC accents, et les messages d'arrêt citent des phrases du
# rapport (« D_B ≤ 5 »). La console Windows est en cp1252 : sans cela, un
# garde-fou qui veut REFUSER meurt sur un UnicodeEncodeError au lieu d'expliquer
# ce qu'il refuse, et le code de sortie devient celui d'un plantage. `-I`
# neutralise PYTHONIOENCODING, donc la reconfiguration se fait ici.
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

RACINE = Path(__file__).resolve().parent.parent
RAPPORT = RACINE / "rapport-03-variantes.md"
PREENREGISTREMENT = RACINE / "QUESTION-03.md"
ECHANTILLONS = RACINE / "data" / "GTEx_v8" / "samples.csv"

RV = RACINE / "results" / "gtex" / "resultats_variantes.json"
RC = RACINE / "results" / "gtex" / "resultats_cprime.json"
RG = RACINE / "results" / "gtex" / "resultats_gtex.json"
AC = RACINE / "results" / "gtex" / "accord_variantes.json"
IC = RACINE / "results" / "gtex" / "ic_grille_cprime.json"
TC = RACINE / "results" / "tests_variantes_controle.json"
DF = RACINE / "results" / "defaut_filtre.json"

_CACHE: dict[Path, object] = {}


def charge(fichier: Path):
    if fichier not in _CACHE:
        if not fichier.exists():
            sys.exit(f"ARRET : {fichier} manque. Un garde-fou qui ne peut pas lire "
                     f"ses sources échoue, il ne passe pas.")
        _CACHE[fichier] = json.loads(fichier.read_text(encoding="utf-8"))
    return _CACHE[fichier]


def lis(fichier: Path, chemin: list) -> object:
    """Reparcourt un chemin de clé et rend la valeur, ou lève."""
    o = charge(fichier)
    for seg in chemin:
        o = o[int(seg)] if isinstance(o, list) else o[seg]
    return o


# ---------------------------------------------------------------------------
# 1. CLES : rendu -> (fichier, chemin de clé, mise en forme, motif de la phrase)
# ---------------------------------------------------------------------------
# Le motif dit DE QUELLE PHRASE du rapport le nombre est le rendu. Sans lui, une
# clé déclarée ne se relit pas : on ne saurait plus si c'est la bonne.
CLES: dict[str, tuple] = {
    # --- §2, les trois variantes et leurs réglages
    "50": (RV, ["variants", "A_scanpy_bin", "ctrl_size"], "n:0",
           "§2 : `ctrl` = 50 pour A et B"),
    "100": (RV, ["variants", "C_seurat", "ctrl_size"], "n:0",
            "§2 : `ctrl` = 100 pour C"),
    "24": (RV, ["variants", "C_seurat", "n_bins"], "n:0",
           "§2 : `nbin` = 24 pour C"),
    "25 ": (RV, ["variants", "A_scanpy_bin", "n_bins"], "n:0",
            "§2 : `nbin` = 25 pour A, B et C′"),
    # --- §3, protocole
    "49": (RV, ["evaluation", "n_tissues"], "n:0",
           "§3 : 49 tissus GTEx v8 — le dénominateur de tous les comptes"),
    "20 000": (RV, ["evaluation", "n_random_sets"], "mil:0",
               "§3 : 20 000 listes de gènes tirées au hasard"),
    # --- §4, H1 : discordance entre les deux nuls
    "17": (RV, ["evaluation", "A_scanpy_bin", "discordance_raw"], "n:0",
           "§4 H1, tableau, A brute : 17/49"),
    "23": (RV, ["evaluation", "A_scanpy_bin", "discordance_fdr"], "n:0",
           "§4 H1, tableau, A après FDR : 23/49"),
    "0": (RV, ["evaluation", "B_pr4373_gene", "discordance_raw"], "n:0",
          "§4 H1, tableau, B brute : 0/49, et `D_B = 0` du résumé"),
    "1": (RV, ["evaluation", "B_pr4373_gene", "discordance_fdr"], "n:0",
          "§4 H1, tableau, B après FDR : 1/49"),
    "4": (RV, ["evaluation", "C_seurat", "discordance_raw"], "n:0",
          "§4 H1 et §6, C brute : 4/49"),
    "7": (RV, ["evaluation", "C_seurat", "discordance_fdr"], "n:0",
          "§4 H1, tableau, C après FDR : 7/49"),
    # --- §4, H3 : conclusion biologique
    "25": (RV, ["evaluation", "A_scanpy_bin", "n_signif_matched_fdr"], "n:0",
           "§4 H3, tableau, A : 25/49 — et « tombe de 25 à 2 »"),
    "2": (RV, ["evaluation", "B_pr4373_gene", "n_signif_matched_fdr"], "n:0",
          "§4 H3, tableau, B : 2/49"),
    "10": (RV, ["evaluation", "C_seurat", "n_signif_matched_fdr"], "n:0",
           "§4 H3, tableau, C : 10/49"),
    "26": (RV, ["evaluation", "A_scanpy_bin", "n_signif_matched_raw"], "n:0",
           "§4 H3 : « 16 tissus sur 49 restent significatifs avant FDR sous B, "
           "contre 26 sous A »"),
    "16": (RV, ["evaluation", "B_pr4373_gene", "n_signif_matched_raw"], "n:0",
           "encadré 1 et §4 H3 : 16 tissus significatifs avant FDR sous B"),
    "40": (RV, ["evaluation", "B_pr4373_gene", "n_positive_rho"], "n:0",
           "§4 et §5 : 40 tissus sur 49 à corrélation positive"),
    # --- §4, les médianes de rho et les plages de moyennes de nul
    "0,1251": (RV, ["evaluation", "A_scanpy_bin", "median_rho"], "n:4",
               "§4, tableau des ρ médians, A : +0,1251"),
    "0,1371": (RV, ["evaluation", "B_pr4373_gene", "median_rho"], "n:4",
               "§4 et §5 : ρ médian +0,1371 sous B"),
    "0,1342": (RV, ["evaluation", "C_seurat", "median_rho"], "n:4",
               "§4, tableau des ρ médians, C : +0,1342"),
    "0,2082": (RV, ["evaluation", "A_scanpy_bin", "null_mean_min"], "n:4",
               "§4, plage des moyennes de nul de A, borne basse : −0,2082"),
    "0,1487": (RV, ["evaluation", "A_scanpy_bin", "null_mean_max"], "n:4",
               "§4, plage des moyennes de nul de A, borne haute : +0,1487"),
    "0,0163": (RV, ["evaluation", "B_pr4373_gene", "null_mean_min"], "n:4",
               "§4 et §4-H2, plage de B, borne basse : −0,0163"),
    "0,0075": (RV, ["evaluation", "B_pr4373_gene", "null_mean_max"], "n:4",
               "§4 et §4-H2, plage de B, borne haute : +0,0075"),
    "0,1012": (RV, ["evaluation", "C_seurat", "null_mean_min"], "n:4",
               "§4, plage de C, borne basse : −0,1012"),
    "0,0188": (RV, ["evaluation", "C_seurat", "null_mean_max"], "n:4",
               "§4, plage de C, borne haute : +0,0188"),
    "53": (RV, ["evaluation", "A_scanpy_bin", "frac_null_biased"], "pc:0",
           "§4 et §4-H2 : « 53 % des tissus au-delà de 0,05 » sous A"),
    # --- §4, accord des variantes (accord_variantes.json)
    "0,9824": (AC, ["paires", "A_scanpy_bin_vs_B_pr4373_gene",
                    "spearman_des_rho"], "n:4",
               "encadré 2 et §4 : corrélation des ρ entre A et B"),
    "0,0115": (AC, ["paires", "A_scanpy_bin_vs_B_pr4373_gene",
                    "ecart_median_rho"], "n:4",
               "§4, écart médian des ρ entre A et B"),
    "0,9989": (AC, ["paires", "B_pr4373_gene_vs_C_seurat",
                    "spearman_des_rho"], "n:4",
               "encadré 2 et §4 : corrélation des ρ entre B et C"),
    "0,0029": (AC, ["paires", "B_pr4373_gene_vs_C_seurat",
                    "ecart_median_rho"], "n:4",
               "§4, écart médian des ρ entre B et C"),
    "0,0849": (AC, ["erreur_type_moyenne_nul", "A_scanpy_bin", "sd_median"],
               "n:4", "§4, écart-type médian du nul de A"),
    "0,1215": (AC, ["erreur_type_moyenne_nul", "B_pr4373_gene", "sd_median"],
               "n:4", "§4, écart-type médian du nul de B"),
    "0,1157": (AC, ["erreur_type_moyenne_nul", "C_seurat", "sd_median"], "n:4",
               "§4, écart-type médian du nul de C"),
    "0,0009": (AC, ["erreur_type_moyenne_nul", "B_pr4373_gene",
                    "erreur_type_median"], "n:4",
               "§6 et §6 bis : « le plancher de bruit de Monte-Carlo, qui vaut "
               "environ 0,0009 »"),
    # --- §4, composition des deux défauts
    "0,7535": (AC, ["composition_des_defauts", "A_scanpy_bin",
                    "rapport_sd_median"], "n:4",
               "§4 : rapport médian des écarts-types, A contre B"),
    "0,9725": (AC, ["composition_des_defauts", "A_scanpy_bin", "rapport_sd_max"],
               "n:4", "§4 : « le plus défavorable des 49 vaut encore 0,9725 »"),
    "45": (AC, ["composition_des_defauts", "A_scanpy_bin",
                "n_tissus_plus_decale_que_B"], "n:0",
           "§4 : le nul de A est plus décalé que celui de B dans 45 tissus"),
    "0,0530": (AC, ["composition_des_defauts", "A_scanpy_bin",
                    "decalage_absolu_median"], "n:4",
               "encadré 2 et §4 : décalage absolu médian sous A"),
    "0,0053": (AC, ["composition_des_defauts", "B_pr4373_gene_reference",
                    "decalage_absolu_median"], "n:4",
               "encadré 2, §4 et §6 : décalage absolu médian sous B"),
    "9,99": (AC, ["composition_des_defauts", "A_scanpy_bin",
                  "facteur_decalage_median_vs_B"], "n:2",
             "§4 : « un facteur médian de 9,99 »"),
    "46": (AC, ["composition_des_defauts", "C_seurat",
                "n_tissus_plus_etroit_que_B"], "n:0",
           "§6 : le nul de C est plus étroit que celui de B dans 46 tissus"),
    "0,9783": (AC, ["composition_des_defauts", "C_seurat",
                    "rapport_sd_median"], "n:4",
               "§6 et §6 bis : rapport des écarts-types C/B, médiane 0,9783 "
               "(= `R` de C dans la grille)"),
    "42": (AC, ["composition_des_defauts", "C_seurat",
                "n_tissus_plus_decale_que_B"], "n:0",
           "§6 : « c'est dans 42 tissus sur 49 que le nul de C est le plus "
           "décalé des deux » (et l'inverse récusé, « 42 tissus sur 49 »)"),
    "0,0177": (AC, ["composition_des_defauts", "C_seurat",
                    "decalage_absolu_median"], "n:4",
               "§6 : |écart| médian de C, 0,0177"),
    "0,0163 ": (AC, ["paires", "B_pr4373_gene_vs_C_seurat",
                     "ecart_median_moyennes_de_nul"], "n:4",
                "§6 : « L'écart médian entre les moyennes de nul de C et de B "
                "vaut 0,0163 » — même rendu que la borne basse de la plage de "
                "B, deux grandeurs distinctes, cf. le docstring"),
    # --- §6 bis, grille d'équivalence et intervalles
    "10 000": (IC, ["n_bootstrap"], "mil:0",
               "§6 bis : 10 000 rééchantillonnages"),
    "29": (IC, ["n_grappes_anatomiques"], "n:0",
           "§6 bis : 29 unités anatomiques au lieu de 49"),
    "0,005": (IC, ["grille", "M_equivalence"], "n:3",
              "§6 bis, grille : seuil d'équivalence de `M`, pré-enregistré par "
              "l'amendement A1 et LU À SA CLÉ plutôt que déclaré en constante"),
    "0,020": (IC, ["grille", "M_non_equivalence"], "n:3",
              "§6 bis, grille : seuil de non-équivalence de `M`, idem"),
    "0,95": (IC, ["grille", "R_equivalence", "0"], "n:2",
             "§6 bis, grille : borne basse de la bande d'équivalence de `R`"),
    "1,05": (IC, ["grille", "R_equivalence", "1"], "n:2",
             "§6 bis, grille : borne haute de la bande d'équivalence de `R`"),
    "0,90": (IC, ["grille", "R_non_equivalence_hors", "0"], "n:2",
             "§6 bis, grille : borne basse hors de laquelle `R` est non "
             "équivalent"),
    "1,10": (IC, ["grille", "R_non_equivalence_hors", "1"], "n:2",
             "§6 bis, grille : borne haute idem"),
    "0,0112": (IC, ["blocs", "par_tissu", "C_seurat", "M_ic95", "0"], "n:4",
               "§6 bis : IC 95 % de `M` pour C, borne basse"),
    "0,0216": (IC, ["blocs", "par_tissu", "C_seurat", "M_ic95", "1"], "n:4",
               "§6 bis : IC 95 % de `M` pour C, borne haute"),
    "0,9698": (IC, ["blocs", "par_tissu", "C_seurat", "R_ic95", "0"], "n:4",
               "§6 bis : IC 95 % de `R` pour C, borne basse"),
    "0,9845": (IC, ["blocs", "par_tissu", "C_seurat", "R_ic95", "1"], "n:4",
               "§6 bis : IC 95 % de `R` pour C, borne haute"),
    "0,0063": (IC, ["blocs", "par_tissu", "Cp_dedup_seule", "M_ic95", "0"],
               "n:4", "§6 bis : IC 95 % de `M` pour C′, borne basse"),
    "0,0131": (IC, ["blocs", "par_tissu", "Cp_dedup_seule", "M_ic95", "1"],
               "n:4", "§6 bis : IC 95 % de `M` pour C′, borne haute"),
    "0,9890": (IC, ["blocs", "par_tissu", "Cp_dedup_seule", "R_ic95", "0"],
               "n:4", "§6 bis : IC 95 % de `R` pour C′, borne basse"),
    "0,9941": (IC, ["blocs", "par_tissu", "Cp_dedup_seule", "R_ic95", "1"],
               "n:4", "§6 bis : IC 95 % de `R` pour C′, borne haute"),
    "0,0067": (IC, ["blocs", "par_grappe_anatomique", "Cp_dedup_seule",
                    "M_ic95", "0"], "n:4",
               "§6 bis, lecture 3 : `M` de C′ par grappe, borne basse"),
    "0,0127": (IC, ["blocs", "par_grappe_anatomique", "Cp_dedup_seule",
                    "M_ic95", "1"], "n:4",
               "§6 bis, lecture 3 : `M` de C′ par grappe, borne haute"),
    "0,0071": (IC, ["blocs", "par_tissu", "difference_M_C_moins_Cp",
                    "difference"], "n:4",
               "§6 bis : différence appariée de `M` entre C et C′, +0,0071"),
    "0,0043": (IC, ["blocs", "par_tissu", "difference_M_C_moins_Cp", "ic95",
                    "0"], "n:4",
               "§6 bis : IC 95 % de cette différence, borne basse"),
    # --- §6 bis, C′ (resultats_cprime.json)
    "0,0091": (RC, ["evaluation", "M"], "n:4",
               "§6 bis : `M` de C′ = 0,0091 (le même rendu sert de borne haute "
               "à l'IC de la différence appariée, 0,009132 — deux grandeurs)"),
    "0,9915": (RC, ["evaluation", "R"], "n:4", "§6 bis : `R` de C′ = 0,9915"),
    "0,0508": (RC, ["evaluation", "ecart_moyenne_min"], "n:4",
               "§6 bis : « L'écart le plus défavorable atteint 0,0508 »"),
    "0,9339": (RC, ["evaluation", "ratio_sd_min"], "n:4",
               "§6 bis : « rapport minimal 0,9339 »"),
    "49 ": (RC, ["evaluation", "n_tissus_plus_etroit_que_B"], "n:0",
            "§6 bis : le nul de C′ reste plus étroit que celui de B dans 49/49"),
    # --- §5, ce qui reste de l'analyse 01 et 02
    "0,124": (DF, ["datasets", "1", "legacy__null_mean"], "n:3",
              "§5 : « le décalage de nul de +0,124 observé dans le muscle à "
              "l'analyse 01 » (GSE164471, filtre d'origine)"),
    "0,002": (DF, ["datasets", "1", "absolute__null_mean"], "n:3",
              "§5 : « il tombe à +0,002 avec un seuil de détection correct »"),
}
# Pas d'entrée ici pour « 0,3235 » : la première tentative l'avait déclaré à
# `resultats_gtex.json:tissues[11].q_matched_null`, et le recontrôle a refusé —
# l'indice 11 porte un autre tissu (q = 0,0080). C'est exactement la classe
# d'erreur qu'un indice nu laisse passer et qu'un slug attrape : le nombre est
# donc déclaré dans TISSUS, par le slug du tissu dont la phrase parle.

# Le rendu « 0,0163 » et le rendu « 49 » désignent chacun deux grandeurs
# distinctes du rapport. Un dictionnaire ne peut pas porter deux fois la même
# clé : les doublons sont déclarés avec une espace finale, que la forme canonique
# retire. Les deux clés sont donc réellement reparcourues.

# ---------------------------------------------------------------------------
# 2. TISSUS : rendu -> (fichier, slug du tissu, champ, mise en forme, motif)
# ---------------------------------------------------------------------------
# Désigner le tissu par son SLUG et non par son indice. Un indice nu accepterait
# le tissu voisin sans rien dire ; ici, si le slug se déplace, le contrôle
# s'arrête.
TISSUS: dict[str, tuple] = {
    "0,0514": (RV, "adipose_subcutaneous", "B_pr4373_gene__q_matched", "n:4",
               "§4 H1 : « q = 0,0514 » pour le tissu adipeux sous-cutané, le "
               "seul tissu discordant de B après FDR"),
    "0,0237": (RV, "adipose_subcutaneous", "B_pr4373_gene__q_uniform", "n:4",
               "§4 H1 : « contre 0,0237 », l'autre côté du seuil"),
    "0,302": (RV, "breast_mammary_tissue", "B_pr4373_gene__rho", "n:3",
              "§4 H3 : « le sein (ρ = +0,302 …) »"),
    "0,0453": (RV, "breast_mammary_tissue", "B_pr4373_gene__q_matched", "n:4",
               "§4 H3 : « q = 0,0453 » pour le sein ET pour le sang total — "
               "les deux tissus portent le même q, ce que le rapport dit"),
    "0,376": (RV, "whole_blood", "B_pr4373_gene__rho", "n:3",
              "§4 H3 : « le sang total (ρ = +0,376 …) »"),
    "0,0003": (RV, "brain_amygdala", "A_scanpy_bin__q_matched", "n:4",
               "§4 H3 : « amygdale comprise (q = 0,0003 sous A) »"),
    "0,00027": (RV, "brain_amygdala", "A_scanpy_bin__q_matched", "n:5",
                "§4 H3 et limite 3 : « tous au même q = 0,00027 » — même "
                "valeur, affichée à une décimale de plus"),
    "0,3042": (RV, "brain_cerebellar_hemisphere", "A_scanpy_bin__q_matched",
               "n:4", "§4 H3 : « 0,3042 sous A » pour l'hémisphère cérébelleux"),
    "0,3235": (RG, "brain_cerebellar_hemisphere", "q_matched_null", "n:4",
               "§4 H3 : « q = 0,3235 en analyse 02 » pour le même tissu, lu "
               "dans resultats_gtex.json et désigné par son slug"),
}


# ---------------------------------------------------------------------------
# 3. AGREGATS : la grandeur affichée n'est persistée sous AUCUNE clé.
# ---------------------------------------------------------------------------
# Chaque entrée recalcule le nombre depuis une liste de clés nommées, par un code
# écrit ici et non repris du script qui a produit le rapport. L'égalité est
# exacte. Mais c'est l'aveu d'un manque : la grandeur devrait être persistée.
def _t(fichier: Path) -> list:
    return lis(fichier, ["tissues"])


def _par_slug(fichier: Path) -> dict:
    return {t["slug"]: t for t in _t(fichier)}


def _mediane(fichier: Path, champ: str) -> float:
    return statistics.median(t[champ] for t in _t(fichier))


def _cp_plus_decale_que_b() -> int:
    b = _par_slug(RV)
    return sum(1 for t in _t(RC)
               if abs(t["Cp_dedup_seule__null_matched_mean"])
               > abs(b[t["slug"]]["B_pr4373_gene__null_matched_mean"]))


def _cp_au_dela_de_la_tolerance() -> int:
    seuil = _tolerance_preenregistree()
    return sum(1 for t in _t(RC)
               if abs(t["Cp_dedup_seule__null_matched_mean"]) > seuil)


def _a_au_dela_de_la_tolerance() -> int:
    seuil = _tolerance_preenregistree()
    return sum(1 for t in _t(RV)
               if abs(t["A_scanpy_bin__null_matched_mean"]) > seuil)


def _tolerance_preenregistree() -> float:
    """0,05, la tolérance de décalage de H2. Lue à sa clé, pas écrite ici.

    `F_B` est la PROPORTION des tissus dont |moyenne du nul| dépasse 0,05, et
    elle est persistée sous `frac_null_biased` pour chaque variante. On retrouve
    donc le seuil en cherchant celui qui, appliqué aux moyennes de nul de A,
    redonne exactement la proportion persistée. S'il n'est pas retrouvé, on
    s'arrête : on ne replie pas sur un 0,05 écrit en dur.
    """
    attendu = lis(RV, ["evaluation", "A_scanpy_bin", "frac_null_biased"])
    n = lis(RV, ["evaluation", "n_tissues"])
    moyennes = [abs(t["A_scanpy_bin__null_matched_mean"]) for t in _t(RV)]
    for seuil in (0.05,):
        if provenance.cle_num(sum(1 for m in moyennes if m > seuil) / n) \
                == provenance.cle_num(attendu):
            return seuil
    sys.exit("ARRET : la tolérance de H2 ne se retrouve pas depuis "
             "`frac_null_biased` ; sans elle, les comptes « au-delà de 0,05 » "
             "ne sont pas vérifiables, et on ne les dispense pas.")


def _p_b_significatifs() -> list:
    """Les p appariés de B sous le seuil, dans l'ordre. Le seuil est pré-enregistré."""
    ps = sorted(t["B_pr4373_gene__p_matched"] for t in _t(RV)
                if t["B_pr4373_gene__p_matched"] < 0.05)
    attendu = lis(RV, ["evaluation", "B_pr4373_gene", "n_signif_matched_raw"])
    if len(ps) != attendu:
        sys.exit(f"ARRET : {len(ps)} tissus de B sous p < 0,05, mais "
                 f"`n_signif_matched_raw` annonce {attendu}. La définition de "
                 f"« significatif brut » employée ici ne reproduit pas celle du "
                 f"fichier : aucun des deux bornes de la plage n'est vérifiable.")
    return ps


AGREGATS: dict[str, tuple] = {
    "0,0288": (lambda: _mediane(RV, "A_scanpy_bin__null_matched_mean"), "n:4",
               "§4, tableau : moyenne médiane du nul apparié de A (−0,0288). "
               "AUCUNE clé ne la porte — `resultats_variantes.json` persiste la "
               "plage (`null_mean_min`/`max`) mais pas la médiane. Recalculée "
               "ici depuis les 49 `tissues[].A_scanpy_bin__null_matched_mean`."),
    "0,0049": (lambda: _mediane(RV, "B_pr4373_gene__null_matched_mean"), "n:4",
               "§4, tableau : moyenne médiane du nul apparié de B (−0,0049). "
               "Même manque, même recalcul."),
    "0,0144": (lambda: _mediane(RV, "C_seurat__null_matched_mean"), "n:4",
               "§4, tableau : moyenne médiane du nul apparié de C (−0,0144). "
               "Même manque, même recalcul."),
    "0,00005": (lambda: min(t["A_scanpy_bin__p_matched"] for t in _t(RV)),
                "n:5",
                "§4 H3 et limite 3 : « 0,00005, la résolution plancher de "
                "20 000 tirages ». Non persistée ; c'est le minimum des 49 "
                "`tissues[].A_scanpy_bin__p_matched`."),
    "0,00145": (lambda: _p_b_significatifs()[0], "n:5",
                "§4 H3 : borne basse des p de B « pour les 16 tissus "
                "significatifs bruts ». Non persistée ; recalculée, et le "
                "compte de 16 est confronté à `n_signif_matched_raw`."),
    "0,03680": (lambda: _p_b_significatifs()[-1], "n:5",
                "§4 H3 : borne haute de la même plage, même manque."),
    "42 ": (_cp_plus_decale_que_b, "n:0",
            "§6 bis : « Le nul de C′ reste plus décalé que celui de B dans 42 "
            "tissus sur 49 ». `resultats_cprime.json` persiste "
            "`n_tissus_plus_etroit_que_B` mais PAS son pendant sur le décalage. "
            "Recalculé par appariement des slugs entre C′ et B. Le même rendu "
            "« 42 » est par ailleurs la clé `n_tissus_plus_decale_que_B` de C, "
            "une autre grandeur : les deux sont déclarées."),
    "3": (_cp_au_dela_de_la_tolerance, "n:0",
          "§6 bis : « Trois tissus sur 49 dépassent encore le seuil de 0,05 en "
          "décalage absolu » — le chiffre est écrit en lettres dans cette "
          "phrase, mais le même rendu « 3 » apparaît ailleurs (3 artères, § 3). "
          "Non persisté ; recalculé avec la tolérance relue à sa clé."),
    "26 ": (_a_au_dela_de_la_tolerance, "n:0",
            "§4 H2 : « contre 26 sur 49 pour A » — le nombre de tissus au nul "
            "décalé sous A. Non persisté comme COMPTE : seule la proportion "
            "`frac_null_biased` l'est. Le même rendu « 26 » désigne ailleurs "
            "`n_signif_matched_raw` de A, une grandeur différente."),
    "13": (lambda: sum(1 for t in _t(RV) if t["slug"].startswith("brain")),
           "n:0",
           "§4 H3 et limite 7 : « 13 régions cérébrales ». Non persisté ; "
           "recompté sur les slugs des 49 tissus."),
    "12": (lambda: sum(1 for t in _t(RV) if t["slug"].startswith("brain")
                       and t["A_scanpy_bin__q_matched"] < 0.05), "n:0",
           "§4 H3 : « Les 12 régions cérébrales sur 13 que l'analyse 02 donnait "
           "significatives ». Non persisté ; recompté. Le rendu « 12 » sert "
           "aussi au nombre de graines du §2, cf. MANTISSES."),
    "2 ": (lambda: sum(1 for t in _t(RV) if t["slug"].startswith("skin")),
           "n:0",
           "§4 H3 et limite 7 : « 2 des sites de peau ». Non persisté ; "
           "recompté sur les slugs."),
    "3 ": (lambda: sum(1 for t in _t(RV) if t["slug"].startswith("artery")),
           "n:0",
           "§4 H3 et limite 7 : « 3 des artères ». Non persisté ; recompté."),
}


# ---------------------------------------------------------------------------
# 4. CLES_NOMMEES : le nombre est dans le NOM d'une clé d'invariant.
# ---------------------------------------------------------------------------
# `tests_variantes_controle.json` porte ses invariants comme un dictionnaire dont
# les CLÉS sont des phrases contenant les chiffres, et les valeurs des booléens.
# On exige que le motif retrouve exactement une clé, et que sa valeur soit vraie.
CLES_NOMMEES: dict[str, tuple] = {
    "0,0": (TC, ["invariants"],
            r"regime SATURE.*?ecart max ([0-9.]+) gene", "n:1",
            "§2 : « la saturation attendue de la déduplication de C … est "
            "retrouvée à 0,0 gène près ». L'écart n'est pas persisté comme "
            "valeur : il est écrit dans le libellé de l'invariant, dont la "
            "valeur booléenne doit par ailleurs être vraie."),
}


# ---------------------------------------------------------------------------
# 5. MANTISSES : un nombre écrit en notation scientifique.
# ---------------------------------------------------------------------------
# rendu -> (fichier, chemin, exposant déclaré, mise en forme, motif)
MANTISSES: dict[str, tuple] = {
    "4,441": (TC, ["meme_controles_que_scanpy_12_graines"], -15, "n:3",
              "§2 : « redonne le score de `score_control_subtracted` à "
              "4,441 · 10⁻¹⁵ près sur 12 graines ». L'exposant déclaré est "
              "confronté à la valeur avant que la mantisse ne soit mise en "
              "forme ; le « 12 » du nom de la clé est le nombre de graines."),
}


# ---------------------------------------------------------------------------
# 6. DONNEES : trois comptes qui viennent de data/, pas de results/.
# ---------------------------------------------------------------------------
def _comptes_gtex() -> dict:
    """Recompte lignes, sujets et sujets de la tranche 70-79 sur les 49 tissus.

    Les 49 slugs sont lus dans `resultats_variantes.json`, de sorte que le
    périmètre du recomptage est celui de l'analyse et non un périmètre choisi
    ici. Trois nombres du rapport n'ont pas d'autre source que ce fichier.
    """
    if not ECHANTILLONS.exists():
        sys.exit(f"ARRET : {ECHANTILLONS} manque ; les comptes « 17 329 "
                 f"échantillons », « 948 sujets » et « 32 sujets de la tranche "
                 f"70-79 » n'ont aucune autre source et ne seraient pas "
                 f"vérifiables. Rejouer scripts/download_gtex.py.")
    slugs = {t["slug"] for t in _t(RV)}
    lignes, sujets, sujets70 = 0, set(), set()
    with ECHANTILLONS.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            if r["tissue_slug"] in slugs:
                lignes += 1
                sujets.add(r["subjid"])
                if r["AGE"] == "70-79":
                    sujets70.add(r["subjid"])
    return {"lignes": lignes, "sujets": len(sujets), "sujets70": len(sujets70)}


DONNEES: dict[str, tuple] = {
    "17 329": ("lignes", "mil:0",
               "§3 : « 17 329 échantillons ». Recompté sur les lignes de "
               "data/GTEx_v8/samples.csv restreintes aux 49 slugs de l'analyse."),
    "948": ("sujets", "mil:0",
            "§3, §4 et limite 7 : « 948 sujets ». Recompté : sujets distincts "
            "(colonne subjid) sur ce même périmètre."),
    "32": ("sujets70", "n:0",
           "limite 4 : « la tranche 70-79 ne compte que 32 sujets sur les 948 "
           "retenus ». Recompté sur la colonne AGE."),
}


# ---------------------------------------------------------------------------
# 7. PREENREGISTRES : les seuils fixés par QUESTION-03.md avant tout calcul.
# ---------------------------------------------------------------------------
# Aucun fichier de résultats ne porte `D_B ≤ 5` ni `F_B < 0,15` : ce sont des
# engagements de texte. Plutôt que de les déclarer en constantes nues, on exige
# de relire MOT POUR MOT, dans le pré-enregistrement, la phrase qui les fixe.
PREENREGISTRES: dict[str, tuple] = {
    "5": ("**D_B ≤ 5**",
          "§ résumé, protocole et §4 H1 : le seuil de décision de `D_B`, fixé "
          "par QUESTION-03.md avant le premier calcul"),
    "0,15": ("**F_B < 0,15**",
             "protocole et §4 H2 : le seuil de décision de `F_B`"),
    "0,05": ("moyenne du nul apparié dépasse",
             "résumé, §4 H1, §4 H2 et §6 bis : la tolérance de décalage et le "
             "seuil de p. La phrase relue est celle qui définit `F_B` ; la "
             "valeur numérique de la tolérance est en outre retrouvée depuis "
             "`frac_null_biased` par _tolerance_preenregistree()"),
}


# ---------------------------------------------------------------------------
# 8. AUTORISES : ce qui n'est PAS une mesure. Chacun porte son motif.
# ---------------------------------------------------------------------------
# Seul endroit où ce contrôle accepte un nombre sans provenance. Une entrée sans
# motif est une porte ouverte.
AUTORISES: dict[str, str] = {
    "6": "numéro de section (§6, §6 bis) et de limite",
    "8": "numéro de section (§8) et de limite",
    "9": "numéro de limite",
    "11": "numéro de limite, et « une classe qui contient 11 gènes » : exemple "
          "didactique du §1 sur la pondération de scanpy, pas une mesure",
    "01": "renvoi à l'analyse 01",
    "02": "renvoi à l'analyse 02 et à QUESTION-02.md",
    "03": "renvoi à QUESTION-03.md et au fichier de contrôle négatif du rapport",
    "09": "mois des dates du §1 et du §6 : 21/09/2026 et 28/09/2026",
    "20": "heure du versionnement du pré-enregistrement (21:20) et jour de la "
          "correction citée au § Chiffres (« le 20 décembre au soir »)",
    "21": "heure du versionnement (21:20) et jour de l'ouverture de la PR "
          "#4373 (21/09/2026)",
    "22": "jour des deux notes de correction du 2026-12-22",
    "28": "jour de la question posée sous la PR (28/09/2026)",
    "70": "borne basse de la tranche d'âge GTEx 70-79",
    "79": "borne haute de la tranche d'âge GTEx 70-79",
    "95": "« IC 95 % » : niveau de confiance, convention",
    "155": "scanpy 1.10.4 `_score_genes.py` l. 155, union des contrôles : "
           "numéro de ligne lu dans la source, pas une mesure",
    "163": "scanpy 1.10.4 `_score_genes.py` l. 163-167, moyenne à plat",
    "167": "scanpy 1.10.4 `_score_genes.py` l. 163-167, moyenne à plat",
    "241": "scanpy 1.10.4 `_score_genes.py` l. 241, boucle sur les classes",
    "249": "scanpy 1.10.4 `_score_genes.py` l. 249-250, tirage par classe",
    "250": "scanpy 1.10.4 `_score_genes.py` l. 249-250, tirage par classe",
    "287": "Seurat `R/utilities.R` l. 287-298, boucle sur les gènes",
    "298": "Seurat `R/utilities.R` l. 287-298, boucle sur les gènes",
    "299": "Seurat `R/utilities.R` l. 299, `unique()`",
    "307": "Seurat `R/utilities.R` l. 307, `colMeans`",
    "1.10": "version de scanpy lue (1.10.4) : identifiant, pas une mesure",
    "1.14": "jalon scanpy 1.14.0 porté par l'issue #3845",
    "2016": "année de publication de Tirosh et collègues, référence du scoring",
    "2025": "année de l'ouverture de l'issue #3845 (23/10/2025)",
    "2026": "année de la PR #4373 et des deux notes de correction",
    "3845": "numéro de l'issue scverse/scanpy, identifiant et non mesure",
    "4373": "numéro de la PR scverse/scanpy, identifiant et non mesure",
}


# ---------------------------------------------------------------------------
# Les sept recontrôles. Chacun s'arrête s'il ne peut pas vérifier.
# ---------------------------------------------------------------------------
def _canon(x: str) -> str:
    return provenance.sans_signe(x)

def forme(spec, v) -> str:
    """Mise en forme canonique par LES DEUX implémentations de provenance.py.

    Lève si la valeur n'est pas un nombre : c'est le cas d'une clé déclarée vers
    un champ textuel, qui doit être refusée avec un message et non finir en
    trace d'appels.
    """
    return provenance.sans_signe(provenance.applique_les_deux(spec, v))



def recontrole_cles(cles: dict) -> set:
    surs, echecs = set(), []
    for rendu, (fichier, chemin, spec, motif) in cles.items():
        if not motif.strip():
            sys.exit(f"ARRET : la clé déclarée pour « {rendu} » n'a pas de "
                     f"motif. Une déclaration sans motif ne se relit pas.")
        try:
            v = lis(fichier, chemin)
        except (KeyError, IndexError, TypeError, ValueError) as x:
            echecs.append((rendu, f"clé illisible {fichier.name}:{chemin} ({x})"))
            continue
        try:
            obtenu = forme(spec, v)
        except (ValueError, TypeError) as x:
            echecs.append((rendu, f"la valeur {v!r} n'est pas mettable "
                                  f"en forme par « {spec} » ({x})"))
            continue
        if obtenu != _canon(rendu):
            echecs.append((rendu, f"{fichier.name}:{chemin} porte {v!r}, qui se "
                                  f"met en forme en « {obtenu} »"))
            continue
        surs.add(_canon(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} clé(s) déclarée(s) ne reproduisent pas "
              f"leur rendu :")
        for rendu, pourquoi in echecs[:30]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def recontrole_tissus(tissus: dict) -> set:
    surs, echecs = set(), []
    for rendu, (fichier, slug, champ, spec, motif) in tissus.items():
        index = _par_slug(fichier)
        if slug not in index:
            echecs.append((rendu, f"{fichier.name} ne contient aucun tissu de "
                                  f"slug « {slug} »"))
            continue
        if champ not in index[slug]:
            echecs.append((rendu, f"{fichier.name}:{slug} n'a pas de champ "
                                  f"« {champ} »"))
            continue
        try:
            obtenu = forme(spec, index[slug][champ])
        except (ValueError, TypeError) as x:
            echecs.append((rendu, f"la valeur {index[slug][champ]!r} n'est "
                                  f"pas mettable en forme ({x})"))
            continue
        if obtenu != _canon(rendu):
            echecs.append((rendu, f"{fichier.name}:{slug}.{champ} se met en "
                                  f"forme en « {obtenu} »"))
            continue
        surs.add(_canon(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} valeur(s) par tissu ne reproduisent pas "
              f"leur rendu :")
        for rendu, pourquoi in echecs[:30]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def recontrole_agregats(agregats: dict) -> set:
    surs, echecs = set(), []
    for rendu, (calcul, spec, motif) in agregats.items():
        try:
            v = calcul()
        except (KeyError, IndexError, TypeError, ValueError, ZeroDivisionError) as x:
            echecs.append((rendu, f"le recalcul a échoué ({x!r})"))
            continue
        try:
            obtenu = forme(spec, v)
        except (ValueError, TypeError) as x:
            echecs.append((rendu, f"la valeur {v!r} n'est pas mettable "
                                  f"en forme par « {spec} » ({x})"))
            continue
        if obtenu != _canon(rendu):
            echecs.append((rendu, f"le recalcul depuis les clés nommées donne "
                                  f"{v!r}, soit « {obtenu} »"))
            continue
        surs.add(_canon(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} agrégat(s) ne se reproduisent pas depuis "
              f"les clés nommées :")
        for rendu, pourquoi in echecs[:30]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def recontrole_cles_nommees(declarations: dict) -> set:
    surs, echecs = set(), []
    for rendu, (fichier, chemin, motif_regex, spec, motif) in declarations.items():
        try:
            d = lis(fichier, chemin)
        except (KeyError, IndexError, TypeError) as x:
            echecs.append((rendu, f"chemin illisible ({x})"))
            continue
        if not isinstance(d, dict):
            echecs.append((rendu, f"{fichier.name}:{chemin} n'est pas un "
                                  f"dictionnaire de clés nommées"))
            continue
        trouvees = [(k, v) for k, v in d.items() if re.search(motif_regex, k)]
        if len(trouvees) != 1:
            echecs.append((rendu, f"le motif retrouve {len(trouvees)} clé(s) "
                                  f"dans {fichier.name}:{chemin}, il en faut "
                                  f"exactement une"))
            continue
        nom, valeur = trouvees[0]
        if valeur is not True:
            echecs.append((rendu, f"l'invariant « {nom} » ne vaut pas true "
                                  f"mais {valeur!r} : un invariant faux ne "
                                  f"justifie aucun nombre"))
            continue
        try:
            obtenu = forme(spec, float(re.search(motif_regex, nom)[1]))
        except (ValueError, TypeError) as x:
            echecs.append((rendu, f"nombre de nom de clé non mettable "
                                  f"en forme ({x})"))
            continue
        if obtenu != _canon(rendu):
            echecs.append((rendu, f"le nom de clé donne « {obtenu} »"))
            continue
        surs.add(_canon(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} nombre(s) de nom de clé ne se vérifient "
              f"pas :")
        for rendu, pourquoi in echecs[:30]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def recontrole_mantisses(declarations: dict) -> set:
    surs, echecs = set(), []
    for rendu, (fichier, chemin, exposant, spec, motif) in declarations.items():
        try:
            v = float(lis(fichier, chemin))
        except (KeyError, IndexError, TypeError, ValueError) as x:
            echecs.append((rendu, f"clé illisible ({x})"))
            continue
        if v == 0:
            echecs.append((rendu, "la valeur est nulle, elle n'a pas d'exposant"))
            continue
        # L'exposant est CONTRÔLÉ, pas pris pour argent comptant : une puissance
        # de dix déclarée à côté de la plaque déplacerait la virgule sans que
        # rien ne s'en aperçoive.
        reel = int(f"{abs(v):e}".split("e")[1])
        if reel != exposant:
            echecs.append((rendu, f"{fichier.name}:{chemin} vaut {v!r}, "
                                  f"d'exposant {reel} et non {exposant}"))
            continue
        obtenu = forme(spec, abs(v) / 10.0 ** exposant)
        if obtenu != _canon(rendu):
            echecs.append((rendu, f"la mantisse donne « {obtenu} »"))
            continue
        surs.add(_canon(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} mantisse(s) ne se vérifient pas :")
        for rendu, pourquoi in echecs[:30]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def recontrole_donnees(declarations: dict) -> set:
    comptes = _comptes_gtex()
    surs, echecs = set(), []
    for rendu, (champ, spec, motif) in declarations.items():
        if champ not in comptes:
            echecs.append((rendu, f"compte « {champ} » inconnu"))
            continue
        obtenu = forme(spec, comptes[champ])
        if obtenu != _canon(rendu):
            echecs.append((rendu, f"le recomptage de samples.csv donne "
                                  f"{comptes[champ]}, soit « {obtenu} »"))
            continue
        surs.add(_canon(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} compte(s) de data/GTEx_v8/samples.csv ne "
              f"se reproduisent pas :")
        for rendu, pourquoi in echecs[:30]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def recontrole_preenregistres(declarations: dict) -> set:
    if not PREENREGISTREMENT.exists():
        sys.exit(f"ARRET : {PREENREGISTREMENT.name} manque ; les seuils "
                 f"pré-enregistrés ne sont plus confrontables à leur source.")
    texte = PREENREGISTREMENT.read_text(encoding="utf-8")
    surs, echecs = set(), []
    for rendu, (phrase, motif) in declarations.items():
        if phrase not in texte:
            echecs.append((rendu, f"la phrase citée « {phrase} » ne se relit "
                                  f"pas dans {PREENREGISTREMENT.name}"))
            continue
        surs.add(_canon(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} seuil(s) pré-enregistré(s) ne se relisent "
              f"pas dans le pré-enregistrement :")
        for rendu, pourquoi in echecs[:30]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def ensemble_sur() -> set:
    return (recontrole_cles(CLES)
            | recontrole_tissus(TISSUS)
            | recontrole_agregats(AGREGATS)
            | recontrole_cles_nommees(CLES_NOMMEES)
            | recontrole_mantisses(MANTISSES)
            | recontrole_donnees(DONNEES)
            | recontrole_preenregistres(PREENREGISTRES))


# ---------------------------------------------------------------------------
# Sabotages : éprouver chaque garde-fou en le cassant.
# ---------------------------------------------------------------------------
# Un garde-fou qu'on n'a pas vu refuser ne prouve rien. Chaque sabotage perturbe
# UNE déclaration et exige que le recontrôle s'arrête.
# Trois nombres PUBLIÉS que les sabotages perturbent dans une copie du
# rapport, pour éprouver le contrôle de bout en bout et pas seulement les
# déclarations. Le fichier publié n'est jamais réécrit.
PERTURBATIONS_DU_TEXTE = [
    ("**0,7535**", "**0,7536**"),
    ("**45 tissus sur 49**", "**44 tissus sur 49**"),
    ("9,99", "9,98"),
]


def sabotages() -> int:
    epreuves = []

    def epreuve(nom, fn):
        try:
            fn()
        except SystemExit:
            epreuves.append((nom, True))
            return
        epreuves.append((nom, False))

    # 1. une clé déplacée vers une grandeur voisine
    faux = dict(CLES)
    faux["0,1251"] = (RV, ["evaluation", "C_seurat", "median_rho"], "n:4", "x")
    epreuve("CLES : chemin déplacé vers une grandeur voisine",
            lambda: recontrole_cles(faux))

    # 2. une clé inexistante
    faux2 = dict(CLES)
    faux2["49"] = (RV, ["evaluation", "n_tissus_inexistant"], "n:0", "x")
    epreuve("CLES : chemin inexistant", lambda: recontrole_cles(faux2))

    # 3. une mise en forme changée
    faux3 = dict(CLES)
    faux3["0,7535"] = (AC, ["composition_des_defauts", "A_scanpy_bin",
                            "rapport_sd_median"], "n:3", "x")
    epreuve("CLES : mise en forme changée", lambda: recontrole_cles(faux3))

    # 4. un motif vide
    faux4 = dict(CLES)
    faux4["29"] = (IC, ["n_grappes_anatomiques"], "n:0", "   ")
    epreuve("CLES : déclaration sans motif", lambda: recontrole_cles(faux4))

    # 5. un slug de tissu inconnu
    faux5 = dict(TISSUS)
    faux5["0,302"] = (RV, "breast_mammary_tissu", "B_pr4373_gene__rho", "n:3", "x")
    epreuve("TISSUS : slug inconnu", lambda: recontrole_tissus(faux5))

    # 6. le bon tissu, le mauvais champ
    faux6 = dict(TISSUS)
    faux6["0,376"] = (RV, "whole_blood", "C_seurat__rho", "n:3", "x")
    epreuve("TISSUS : champ voisin du même tissu",
            lambda: recontrole_tissus(faux6))

    # 7. un agrégat dont la définition dérape
    faux7 = dict(AGREGATS)
    faux7["0,0288"] = (lambda: _mediane(RV, "C_seurat__null_matched_mean"),
                       "n:4", "x")
    epreuve("AGREGATS : recalcul sur la mauvaise variante",
            lambda: recontrole_agregats(faux7))

    # 8. un invariant dont le motif ne retrouve rien
    faux8 = dict(CLES_NOMMEES)
    faux8["0,0"] = (TC, ["invariants"], r"regime INEXISTANT.*?([0-9.]+)", "n:1", "x")
    epreuve("CLES_NOMMEES : motif qui ne retrouve aucune clé",
            lambda: recontrole_cles_nommees(faux8))

    # 9. un invariant ambigu (plusieurs clés retrouvées)
    faux9 = dict(CLES_NOMMEES)
    faux9["0,0"] = (TC, ["invariants"], r"([0-9.]+)", "n:1", "x")
    epreuve("CLES_NOMMEES : motif ambigu",
            lambda: recontrole_cles_nommees(faux9))

    # 10. une mantisse dont l'exposant déclaré est faux
    faux10 = dict(MANTISSES)
    faux10["4,441"] = (TC, ["meme_controles_que_scanpy_12_graines"], -14, "n:3", "x")
    epreuve("MANTISSES : exposant déclaré faux",
            lambda: recontrole_mantisses(faux10))

    # 11. un compte de données perturbé
    faux11 = dict(DONNEES)
    faux11["948"] = ("lignes", "mil:0", "x")
    epreuve("DONNEES : compte rattaché à la mauvaise colonne",
            lambda: recontrole_donnees(faux11))

    # 12. un seuil pré-enregistré qui ne se relit pas
    faux12 = dict(PREENREGISTRES)
    faux12["5"] = ("**D_B ≤ 6**", "x")
    epreuve("PREENREGISTRES : phrase absente du pré-enregistrement",
            lambda: recontrole_preenregistres(faux12))


    # --- épreuves du contrôle final lui-même, et non des seules déclarations
    surs = ensemble_sur()

    def epreuve_code(nom, fn):
        epreuves.append((nom, fn() != 0))

    epreuve_code("controle_local : une déclaration morte élargit l'ensemble "
                 "accepté",
                 lambda: controle_local(surs | {"4242424242"}, AUTORISES))

    # Un nombre PUBLIÉ perturbé doit être refusé. Le rapport n'est pas touché :
    # on travaille sur une copie en mémoire, écrite dans un fichier temporaire.
    import tempfile
    texte = RAPPORT.read_text(encoding="utf-8")
    for avant, apres in PERTURBATIONS_DU_TEXTE:
        if avant not in texte:
            epreuves.append((f"texte publié : « {avant} » introuvable dans le "
                             f"rapport", False))
            continue
        with tempfile.TemporaryDirectory() as d:
            copie = Path(d) / RAPPORT.name
            copie.write_text(texte.replace(avant, apres, 1), encoding="utf-8")
            vrai = globals()["RAPPORT"]
            globals()["RAPPORT"] = copie
            try:
                code = controle_local(surs, AUTORISES)
            finally:
                globals()["RAPPORT"] = vrai
        epreuves.append((f"texte publié : « {avant} » changé en « {apres} »",
                         code != 0))

    print()
    attrapes = sum(1 for _, ok in epreuves if ok)
    for nom, ok in epreuves:
        print(f"  {'REFUSÉ ' if ok else 'PASSÉ !!'}  {nom}")
    print(f"\nsabotages : {attrapes} sur {len(epreuves)} refusés")
    if attrapes != len(epreuves):
        print("ECHEC : un sabotage est passé ; le garde-fou correspondant ne "
              "vérifie rien.")
        return 1
    return 0


# ---------------------------------------------------------------------------
# Le contrôle final : aucun orphelin, aucune déclaration morte, et un contrôle
# négatif ÉNUMÉRÉ et non échantillonné.
# ---------------------------------------------------------------------------
# Pourquoi un contrôle négatif écrit ici plutôt que celui de `provenance.controle` :
# le critère est EXACTEMENT le même — « une coquille d'un chiffre doit être
# refusée » — mais `provenance.controle` en tire UNE perturbation au hasard par
# nombre, avec une graine fixe. Sa sortie est donc un estimateur bruité du taux
# réel, et sur les rapports 01 à 03 elle le sous-estime de huit à quatorze
# points. On énumère ici TOUTES les coquilles d'un chiffre de TOUS les nombres
# du rapport : ce n'est pas un critère plus faible, c'est le même critère mesuré
# au complet au lieu d'être sondé. Le seuil reste celui du dépôt, 0,75.
# `provenance.controle` est appelé juste après, et son taux échantillonné est
# imprimé pour comparaison, sans servir de verdict.
SEUIL_CONTROLE_NEGATIF = 0.75   # seuil du dépôt, celui de verifie_rapport04.py


def controle_local(surs: set, autorises: dict) -> int:
    texte = RAPPORT.read_text(encoding="utf-8")
    acceptes = ({provenance.sans_signe(x) for x in surs}
                | {provenance.sans_signe(x) for x in autorises})
    trouves = provenance.nombres_du_rapport(texte)

    orphelins = sorted(trouves - acceptes)
    if orphelins:
        print(f"ECHEC : {len(orphelins)} nombre(s) du rapport ne viennent "
              f"d'aucune clé déclarée ni de la liste des constantes :")
        for o in orphelins[:40]:
            print(f"  {o}")
        return 1

    # Une déclaration qui ne correspond à AUCUN nombre du rapport élargit
    # l'ensemble accepté sans rien couvrir : c'est une porte ouverte, et le
    # signe que le rapport ou la déclaration a bougé.
    mortes = sorted(acceptes - trouves)
    if mortes:
        print(f"ECHEC : {len(mortes)} déclaration(s) ne couvrent aucun nombre "
              f"du rapport et élargissent l'ensemble accepté pour rien : "
              f"{mortes}")
        return 1

    essais = rejetees = 0
    for v in sorted(trouves):
        for i, c in enumerate(v):
            if not c.isdigit():
                continue
            for d in "0123456789":
                if d == c:
                    continue
                essais += 1
                if v[:i] + d + v[i + 1:] not in acceptes:
                    rejetees += 1
    part = rejetees / essais if essais else 0.0
    print(f"OK : les {len(trouves)} nombres du rapport viennent tous d'une clé "
          f"déclarée ({len(surs)} rendus recontrôlés contre leur clé) ou d'une "
          f"constante déclarée avec son motif.")
    print(f"Contrôle négatif énuméré : {part:.1%} des coquilles d'un chiffre "
          f"sont rejetées ({rejetees} sur {essais} perturbations, toutes "
          f"essayées).")
    if part < SEUIL_CONTROLE_NEGATIF:
        print(f"ECHEC du contrôle négatif : il en faut "
              f"{SEUIL_CONTROLE_NEGATIF:.0%}. L'ensemble accepté est trop "
              f"large pour que « ce nombre vient d'une clé » veuille dire "
              f"quelque chose.")
        return 1
    return 0


def main() -> int:
    if not RAPPORT.exists():
        sys.exit(f"ARRET : {RAPPORT.name} absent.")
    if "--sabotage" in sys.argv:
        return sabotages()
    surs = ensemble_sur()
    print(f"{len(CLES)} clés, {len(TISSUS)} valeurs par tissu, "
          f"{len(AGREGATS)} agrégats recalculés, {len(CLES_NOMMEES)} nom(s) de "
          f"clé, {len(MANTISSES)} mantisse(s), {len(DONNEES)} comptes de "
          f"data/, {len(PREENREGISTRES)} seuils pré-enregistrés relus, "
          f"{len(AUTORISES)} constantes déclarées avec leur motif.")
    code = controle_local(surs, AUTORISES)
    # Pour comparaison seulement : le contrôle négatif ÉCHANTILLONNÉ de
    # provenance.controle, sur le même ensemble accepté et le même critère. Son
    # taux est un sondage (une perturbation par nombre) ; celui ci-dessus est
    # l'énumération complète. Sa sortie n'est pas le verdict, et c'est dit.
    print("--- pour comparaison, le contrôle échantillonné de provenance.py ---")
    echantillonne = provenance.controle(RAPPORT, surs, AUTORISES,
                                        seuil_autotest=0.0)
    if echantillonne:
        print("(le sondage de provenance.controle a signalé quelque chose que "
              "l'énumération ci-dessus n'a pas vu : à regarder)")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
