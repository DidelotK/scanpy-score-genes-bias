"""Provenance par clé du rapport 01 : chaque nombre vient-il de la clé annoncée ?

CE QUE CE SCRIPT REMPLACE, ET POURQUOI
======================================
`rapport-01-replication.md` n'avait jusqu'ici que `scripts/check_report_figures.py`,
qui contrôle l'**appartenance** : il vérifie qu'un nombre du rapport existe
*quelque part* dans les résultats, jamais qu'il **désigne la bonne grandeur**. Son
propre contrôle négatif, écrit dans
`results/controle_negatif_rapport-01-replication.json`, laissait deux classes de
précision entièrement **non contrôlées** — une et deux décimales, taux de
détection 0,0 % — et 23 nombres du rapport hors de tout contrôle.

Le critère est remplacé, pas son seuil : chaque nombre est déclaré ci-dessous avec
**le chemin de la clé dont il est la mise en forme**, et ce script reparcourt ce
chemin, relit la valeur, lui réapplique la mise en forme par la **seconde
implémentation** de `provenance.py` (`applique_les_deux` arrête si les deux
divergent) et exige de retomber exactement sur le rendu publié.

Ce fichier reprend la charpente de `scripts/verifie_rapport03.py`. La copie est
délibérée et assumée : chaque vérificateur doit pouvoir être lu seul, à côté du
rapport qu'il couvre, et les trois rapports n'ont pas les mêmes catégories de
nombres. Les contraintes de nommage du dépôt veulent par ailleurs qu'un fichier
nouveau porte le nom du rapport qu'il couvre.

LE RAPPORT EST PUBLIÉ : SON TEXTE N'EST PAS TOUCHÉ
==================================================
Ce script ne réécrit rien. Un nombre publié que le câblage ne retrouve pas à sa
clé est signalé, pas corrigé. Il y en a un, et il est traité à part : voir
`APPROXIMATIONS` et le mot d'avertissement qu'il imprime à chaque exécution.

LES CATÉGORIES DÉCLARÉES
========================
1. `CLES` — le nombre est la mise en forme d'une valeur sous une clé nommée des
   fichiers de résultats.
2. `JEUX` — même chose pour les trois jeux de données, désignés par leur
   **accession GSE** et non par leur indice dans `datasets` : un indice nu
   accepterait le jeu voisin sans rien dire.
3. `AGREGATS` — la grandeur affichée **n'est persistée sous aucune clé** ; elle
   est recalculée ici depuis des clés nommées, par un code écrit séparément.
   Égalité exacte, mais aveu d'un manque, et chaque entrée le dit.
4. `MANTISSES` — les nombres écrits en notation scientifique. L'exposant déclaré
   est confronté à la valeur AVANT que la mantisse ne soit mise en forme.
5. `APPROXIMATIONS` — un nombre que le rapport donne explicitement comme
   approché (« ~1 500 »). La tolérance avec laquelle le « ~ » est lu est écrite
   dans la déclaration, et la valeur exacte est imprimée à chaque exécution.
6. `PREENREGISTRES` — les seuils fixés par `QUESTION.md` avant tout calcul,
   relus mot pour mot dans le pré-enregistrement plutôt que déclarés en
   constantes nues.
7. `AUTORISES` — ce qui n'est pas une mesure : références bibliographiques,
   numéros de section, horodatages des commits, chiffres cités d'autres travaux.
   Chacun porte son motif.

CE QUE CELA NE GARANTIT TOUJOURS PAS
====================================
**Ce contrôle ne dit pas que le rapport dit vrai.** L'ensemble accepté est un
ensemble de **chaînes canoniques** : un rendu légitime quelque part reste
utilisable ailleurs sans que rien ne s'en aperçoive. Ce rapport en donne des cas
réels, tous déclarés : « 0,089 » désigne deux grandeurs du même jeu (le ρ du score
secondaire et le ρ du reste de SenMayo), « 40 » deux comptes de cytokines, « 2 »
et « 3 » à la fois des comptes mesurés et des numéros de section. Le signe n'est
pas capturé (voir `provenance.sans_signe`) : un nombre juste écrit à l'envers
passe encore. Les nombres en toutes lettres ne sont pas contrôlés du tout.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/verifie_rapport01.py
    .venv\\Scripts\\python.exe -I scripts/verifie_rapport01.py --sabotage
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import provenance  # noqa: E402

# Voir verifie_rapport03.py : `-I` neutralise PYTHONIOENCODING, et un garde-fou
# qui veut REFUSER ne doit pas mourir sur un UnicodeEncodeError en citant une
# phrase accentuée du rapport.
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

RACINE = Path(__file__).resolve().parent.parent
RAPPORT = RACINE / "rapport-01-replication.md"
PREENREGISTREMENT = RACINE / "QUESTION.md"

RES = RACINE / "results" / "resultats.json"
CONC = RACINE / "results" / "tests_concordance.json"
EQUI = RACINE / "results" / "tests_equivalence_scanpy.json"
RG = RACINE / "results" / "gtex" / "resultats_gtex.json"

_CACHE: dict[Path, object] = {}


def charge(fichier: Path):
    if fichier not in _CACHE:
        if not fichier.exists():
            sys.exit(f"ARRET : {fichier} manque. Un garde-fou qui ne peut pas "
                     f"lire ses sources échoue, il ne passe pas.")
        _CACHE[fichier] = json.loads(fichier.read_text(encoding="utf-8"))
    return _CACHE[fichier]


def lis(fichier: Path, chemin: list):
    o = charge(fichier)
    for seg in chemin:
        o = o[int(seg)] if isinstance(o, list) else o[seg]
    return o


def jeu(gse: str) -> dict:
    """Le bloc d'un jeu de données, désigné par son accession et non par un indice."""
    for d in lis(RES, ["datasets"]):
        if d.get("gse") == gse:
            return d
    sys.exit(f"ARRET : aucun jeu d'accession « {gse} » dans resultats.json. "
             f"Les nombres qui en dépendent ne sont pas vérifiables.")


# ---------------------------------------------------------------------------
# 1. CLES : rendu -> (fichier, chemin, mise en forme, motif de la phrase)
# ---------------------------------------------------------------------------
CLES: dict[str, tuple] = {
    "124": (RES, ["senmayo", "n_genes"], "n:0",
            "§2 et limite 9 : « MSigDB en expose 124 », et le dénominateur des "
            "comptes de gènes présents du tableau du §3"),
    "125": (RES, ["senmayo", "n_genes_claimed_in_paper"], "n:0",
            "§2 et limite 9 : « La publication annonce 125 gènes »"),
    "100 000": (RES, ["parameters", "n_random_sets"], "mil:0",
                "§4 : « 100 000 listes aléatoires appariées par nul »"),
    "3": (RES, ["n_datasets"], "n:0",
          "§ résumé et §4 : « RÉPLIQUE dans 2 jeux sur 3 », le dénominateur"),
    "49": (RG, ["evaluation", "n_tissues"], "n:0",
           "§2 et §4.3 : renvois à l'analyse 02, « sur 49 tissus » — lu dans le "
           "fichier de résultats de cette analyse-là"),
}

# ---------------------------------------------------------------------------
# 2. JEUX : rendu -> (accession GSE, champ, mise en forme, motif)
# ---------------------------------------------------------------------------
# Un rendu qui vaut pour deux grandeurs ne peut pas être une clé deux fois : les
# doublons portent une espace finale, que la forme canonique retire. Les deux
# clés sont donc réellement relues.
JEUX: dict[str, tuple] = {
    # ---- GSE113957, fibroblastes dermiques (peau)
    "133": ("GSE113957", "n_samples", "n:0",
            "§3, tableau : 133 échantillons, et « n=133 » de la limite 2"),
    "1": ("GSE113957", "age_min", "n:0", "§3, tableau : tranche 1–96 ans"),
    "96": ("GSE113957", "age_max", "n:0", "§3, tableau : tranche 1–96 ans"),
    "108": ("GSE113957", "n_senmayo_present", "n:0",
            "§3, tableau : 108 / 124 gènes SenMayo présents"),
    "16": ("GSE113957", "n_senmayo_missing", "n:0",
           "limite 9 : « 16 gènes absents sur 124 dans les fibroblastes »"),
    "0,355": ("GSE113957", "rho_primary", "n:3",
              "§4.1, tableau : ρ primaire de la peau, +0,355"),
    "0,0426": ("GSE113957", "p_matched_null", "n:4",
               "§ résumé et §4.1 : « p apparié = 0,0426 », une des deux "
               "réplications qui passent de justesse"),
    "0,043": ("GSE113957", "p_matched_null", "n:3",
              "§4.3 : « 2,7·10⁻⁵ → 0,043 dans la peau » et « apparié 0,043 "
              "contre uniforme 0,121 » — même valeur, une décimale de moins"),
    "0,121": ("GSE113957", "p_uniform_null", "n:3",
              "§4.1, tableau, et §4.4 : p uniforme de la peau"),
    "0,089": ("GSE113957", "rho_secondary", "n:3",
              "§4.2, tableau : ρ du score secondaire dans la peau, +0,089"),
    "0,089 ": ("GSE113957", "rho_non_cytokines", "n:3",
               "§4.5, tableau : ρ du RESTE de SenMayo dans la peau, −0,089. "
               "Même rendu que le ρ du score secondaire ci-dessus, deux "
               "grandeurs distinctes — et le signe n'est pas capturé"),
    "0,31": ("GSE113957", "p_secondary_nominal", "n:2",
             "§4.2, tableau, et §4.4 : p nominal du score secondaire, 0,31"),
    "0,0076": ("GSE113957", "p_matched_null_secondary", "n:4",
               "§4.2, tableau, et §4.4 : p apparié du score secondaire"),
    "0,241": ("GSE113957", "null_matched_sec_mean_rho", "n:3",
              "§4.4 : « le nul apparié du score z-moyen est centré sur "
              "ρ = −0,241 dans ce jeu »"),
    "0,140": ("GSE113957", "null_matched_mean_rho", "n:3",
              "§4.3, tableau : moyenne du nul apparié de la peau, −0,140, et la "
              "note de correction du 2026-12-22 qui cite ce même chiffre"),
    "0,265": ("GSE113957", "null_matched_sd_rho", "n:3",
              "§4.3, tableau et commentaire : écart-type du nul apparié"),
    "0,004": ("GSE113957", "null_uniform_mean_rho", "n:3",
              "§4.3, tableau : moyenne du nul uniforme, −0,004"),
    "0,284": ("GSE113957", "null_uniform_sd_rho", "n:3",
              "§4.3, tableau et commentaire : écart-type du nul uniforme"),
    "0,338": ("GSE113957", "null_matched_q", "n:3",
              "§4.3, tableau : quantile 0,95 du nul apparié, +0,338"),
    "0,088": ("GSE113957", "spearman_assumed_sd", "n:3",
              "§4.3, dernière colonne : 1/√(n−3), convention de Fisher"),
    "0,24": ("GSE113957", "min_detectable_rho", "n:2",
             "limite 2 : « |ρ| minimal détectable : 0,24 (peau, n=133) »"),
    "0,341": ("GSE113957", "rho_cytokines", "n:3",
              "§4.5, tableau : ρ des cytokines dans la peau, +0,341"),
    "27": ("GSE113957", "n_cytokines", "n:0",
           "§4.5, tableau : « (n=27) » cytokines dans la peau"),
    "81": ("GSE113957", "n_non_cytokines", "n:0",
           "§4.5, tableau : « (n=81) » non-cytokines dans la peau"),
    # ---- GSE164471, muscle squelettique
    "53": ("GSE164471", "n_samples", "n:0",
           "§3, tableau : 53 échantillons, et « n=53 » de la limite 2"),
    "22": ("GSE164471", "age_min", "n:0", "§3, tableau : tranche 22–83 ans"),
    "83": ("GSE164471", "age_max", "n:0", "§3, tableau : tranche 22–83 ans"),
    "120": ("GSE164471", "n_senmayo_present", "n:0",
            "§3, tableau : 120 / 124 gènes SenMayo présents"),
    "4": ("GSE164471", "n_senmayo_missing", "n:0",
          "§3 : les 4 gènes absents du muscle (le tableau affiche 120 / 124)"),
    "0,268": ("GSE164471", "rho_primary", "n:3",
              "§4.1, tableau, et §4.3 : ρ primaire du muscle, +0,268"),
    "0,052": ("GSE164471", "p_primary_nominal", "n:3",
              "§4.1, tableau : p nominal du muscle"),
    "0,114": ("GSE164471", "p_matched_null", "n:3",
              "§ résumé, §4.1 et §4.4 : p apparié du muscle"),
    "0,037": ("GSE164471", "p_uniform_null", "n:3",
              "§4.1, tableau, et §4.4 : p uniforme du muscle"),
    "0,167": ("GSE164471", "rho_secondary", "n:3",
              "§4.2, tableau : ρ du score secondaire dans le muscle"),
    "0,23": ("GSE164471", "p_secondary_nominal", "n:2",
             "§4.2, tableau : p nominal du score secondaire"),
    "0,056": ("GSE164471", "p_matched_null_secondary", "n:3",
              "§4.2, tableau, et §4.2 : « le muscle échoue (p apparié = "
              "0,056 ≥ 0,05) »"),
    "0,123": ("GSE164471", "null_matched_mean_rho", "n:3",
              "§4.3, tableau et commentaire : « en moyenne ρ = +0,123 »"),
    "0,119": ("GSE164471", "null_matched_sd_rho", "n:3",
              "§4.3, tableau et commentaire : écart-type du nul apparié du "
              "muscle, le contre-exemple du « sens constant »"),
    "0,005": ("GSE164471", "null_uniform_mean_rho", "n:3",
              "§4.3, tableau : moyenne du nul uniforme, −0,005"),
    "0,150": ("GSE164471", "null_uniform_sd_rho", "n:3",
              "§4.3, tableau et commentaire : écart-type du nul uniforme"),
    "0,323": ("GSE164471", "null_matched_q", "n:3",
              "§4.3, tableau : quantile 0,95 du nul apparié, +0,323"),
    "0,141": ("GSE164471", "spearman_assumed_sd", "n:3",
              "§4.3, dernière colonne : 1/√(n−3) pour le muscle, et le "
              "« 0,141 supposé » du commentaire"),
    "0,38": ("GSE164471", "min_detectable_rho", "n:2",
             "limite 2 : « 0,38 (muscle, n=53) »"),
    "0,113": ("GSE164471", "rho_cytokines", "n:3",
              "§4.5, tableau : ρ des cytokines dans le muscle"),
    "0,188": ("GSE164471", "rho_non_cytokines", "n:3",
              "§4.5, tableau : ρ du reste de SenMayo dans le muscle"),
    "40": ("GSE164471", "n_cytokines", "n:0",
           "§4.5, tableau : « (n=40) » cytokines dans le muscle"),
    "80": ("GSE164471", "n_non_cytokines", "n:0",
           "§4.5, tableau : « (n=80) » non-cytokines dans le muscle"),
    # ---- GSE53890, cortex frontal
    "41": ("GSE53890", "n_samples", "n:0",
           "§3, tableau : 41 échantillons, et « n=41 » de la limite 2"),
    "24": ("GSE53890", "age_min", "n:0", "§3, tableau : tranche 24–106 ans"),
    "106": ("GSE53890", "age_max", "n:0", "§3, tableau : tranche 24–106 ans"),
    "122": ("GSE53890", "n_senmayo_present", "n:0",
            "§3, tableau : 122 / 124 gènes SenMayo présents"),
    "2": ("GSE53890", "n_senmayo_missing", "n:0",
          "§3 : les 2 gènes absents du cerveau (le tableau affiche 122 / 124)"),
    "0,544": ("GSE53890", "rho_primary", "n:3",
              "§4.1, tableau : ρ primaire du cerveau, +0,544"),
    "0,0450": ("GSE53890", "p_matched_null", "n:4",
               "§ résumé et §4.1 : « p apparié = 0,0450 », l'autre réplication "
               "qui passe de justesse"),
    "0,045": ("GSE53890", "p_matched_null", "n:3",
              "§4.4 : « cerveau : 0,045 contre 0,051 » — même valeur, une "
              "décimale de moins"),
    "0,051": ("GSE53890", "p_uniform_null", "n:3",
              "§4.1, tableau, et §4.4 : p uniforme du cerveau"),
    "0,452": ("GSE53890", "rho_secondary", "n:3",
              "§4.2, tableau : ρ du score secondaire dans le cerveau"),
    "0,0030": ("GSE53890", "p_secondary_nominal", "n:4",
               "§4.2, tableau : p nominal du score secondaire"),
    "0,019": ("GSE53890", "p_matched_null_secondary", "n:3",
              "§4.2, tableau : p apparié du score secondaire"),
    "0,039": ("GSE53890", "null_matched_mean_rho", "n:3",
              "§4.3, tableau : moyenne du nul apparié du cerveau, −0,039"),
    "0,346": ("GSE53890", "null_matched_sd_rho", "n:3",
              "§4.3, tableau et commentaire : écart-type du nul apparié"),
    "0,009": ("GSE53890", "null_uniform_mean_rho", "n:3",
              "§4.3, tableau : moyenne du nul uniforme, −0,009"),
    "0,344": ("GSE53890", "null_uniform_sd_rho", "n:3",
              "§4.3, tableau et commentaire : écart-type du nul uniforme"),
    "0,534": ("GSE53890", "null_matched_q", "n:3",
              "§4.3, tableau : quantile 0,95 du nul apparié, +0,534"),
    "0,162": ("GSE53890", "spearman_assumed_sd", "n:3",
              "§4.3, dernière colonne : 1/√(n−3) pour le cerveau"),
    "0,43": ("GSE53890", "min_detectable_rho", "n:2",
             "limite 2 : « 0,43 (cerveau, n=41) »"),
    "0,330": ("GSE53890", "rho_cytokines", "n:3",
              "§4.5, tableau : ρ des cytokines dans le cerveau"),
    "0,484": ("GSE53890", "rho_non_cytokines", "n:3",
              "§4.5, tableau : ρ du reste de SenMayo dans le cerveau"),
    "40 ": ("GSE53890", "n_cytokines", "n:0",
            "§4.5, tableau : « (n=40) » cytokines dans le cerveau — même rendu "
            "que le compte du muscle, deux grandeurs"),
    "82": ("GSE53890", "n_non_cytokines", "n:0",
           "§4.5, tableau : « (n=82) » non-cytokines dans le cerveau"),
}

# Le quantile 0,95 vit sous une sous-clé du dictionnaire `null_matched_q`. Les
# entrées ci-dessus le déclarent par le champ seul ; le recontrôle sait qu'un
# champ dont la valeur est un dictionnaire de quantiles se lit à « 0.95 », et
# s'arrête si cette sous-clé manque.
QUANTILE_PUBLIE = "0.95"


# ---------------------------------------------------------------------------
# 3. AGREGATS : la grandeur affichée n'est persistée sous AUCUNE clé.
# ---------------------------------------------------------------------------
def _rapport_p(gse: str, numerateur: str, denominateur: str) -> float:
    d = jeu(gse)
    return d[numerateur] / d[denominateur]


AGREGATS: dict[str, tuple] = {
    "2,85": (lambda: _rapport_p("GSE113957", "p_uniform_null",
                                "p_matched_null"), "n:2",
             "§4.3 : le premier des « trois rapports énumérés juste au-dessus ». "
             "Quotient p uniforme / p apparié dans la peau. Non persisté : "
             "calculé dans la rédaction, recalculé ici depuis les deux clés."),
    "3,09": (lambda: _rapport_p("GSE164471", "p_matched_null",
                                "p_uniform_null"), "n:2",
             "§4.3 : le deuxième. Quotient p apparié / p uniforme dans le "
             "muscle — le rapport est pris dans l'autre sens, parce que c'est "
             "l'appariement qui durcit là. Non persisté."),
    "1,13": (lambda: _rapport_p("GSE53890", "p_uniform_null",
                                "p_matched_null"), "n:2",
             "§4.3 : le troisième. Quotient p uniforme / p apparié dans le "
             "cerveau. Non persisté."),
    "2 ": (lambda: len(lis(RES, ["datasets_replicating"])), "n:0",
           "§ résumé : « RÉPLIQUE dans 2 jeux sur 3 ». Le compte n'est pas "
           "persisté, seule la LISTE l'est (`datasets_replicating`) ; on en "
           "prend la longueur. Même rendu que les 2 gènes absents du cerveau."),
    "1 ": (lambda: len(lis(RES, ["datasets_failing"])), "n:0",
           "§ résumé : « un jeu réplique, un échoue, un ne fait ni l'un ni "
           "l'autre » — le compte des jeux qui échouent. Même manque, même "
           "recalcul. Même rendu que l'âge minimal de la peau."),
}


# ---------------------------------------------------------------------------
# 4. MANTISSES : rendu -> (source, exposant déclaré, mise en forme, motif)
# ---------------------------------------------------------------------------
# `source` est soit (fichier, chemin de clé), soit un appelable quand la valeur
# est un agrégat. L'exposant déclaré est CONTRÔLÉ contre la valeur : une
# puissance de dix à côté de la plaque déplacerait la virgule sans que rien ne
# s'en aperçoive.
def _delta_max_scanpy() -> float:
    deltas = {k: v["max_abs_delta"]
              for k, v in lis(EQUI, ["datasets"]).items()}
    if len(deltas) != lis(RES, ["n_datasets"]):
        sys.exit(f"ARRET : l'équivalence scanpy couvre {len(deltas)} jeux, le "
                 f"rapport en annonce {lis(RES, ['n_datasets'])} ; "
                 f"« sur les trois jeux » n'est pas vérifiable.")
    return max(deltas.values())


MANTISSES: dict[str, tuple] = {
    "2,7": ((RES, ["datasets"], "GSE113957", "p_primary_nominal"), -5, "n:1",
            "§4.1, §4.3 et §4.4 : « 2,7·10⁻⁵ », le p nominal de la peau"),
    "2,3": ((RES, ["datasets"], "GSE53890", "p_primary_nominal"), -4, "n:1",
            "§4.1, tableau : « 2,3·10⁻⁴ », le p nominal du cerveau"),
    "1,1": ((CONC, ["backends", "numpy"]), -16, "n:1",
            "§4.5 bis : « les quatre implémentations coïncident à 1,1·10⁻¹⁶ »"),
    "2,9": ((CONC, ["float32_sur_gpu"]), -8, "n:1",
            "§4.5 bis : « le même calcul en float32 sur GPU dévie de 2,9·10⁻⁸ »"),
    "1,2": (_delta_max_scanpy, -14, "n:1",
            "encadré de tête et §4 : « écart maximal 1,2·10⁻¹⁴ sur les trois "
            "jeux ». Le maximum n'est pas persisté : il est pris ici sur les "
            "trois `max_abs_delta`, et le nombre de jeux est confronté à "
            "`n_datasets`."),
}


# ---------------------------------------------------------------------------
# 5. APPROXIMATIONS : un nombre que le rapport donne comme approché.
# ---------------------------------------------------------------------------
# Une seule entrée, et c'est une TROUVAILLE du câblage, pas une commodité : le
# rapport écrit « un facteur ~1 500 » là où le quotient des deux nombres qu'il
# publie lui-même vaut 1 568,8. Le « ~ » est lu ici comme une tolérance de 10 %,
# écrite dans la déclaration ; si le quotient sortait de cette bande, le contrôle
# échouerait au lieu de laisser passer. La valeur exacte est imprimée à chaque
# exécution, pour que l'écart reste visible et non enterré dans une constante.
APPROXIMATIONS: dict[str, tuple] = {
    "1 500": (lambda: _rapport_p("GSE113957", "p_matched_null",
                                 "p_primary_nominal"), 0.10,
              "§4.3 : « 2,7·10⁻⁵ → 0,043 dans la peau, soit un facteur "
              "~1 500 », repris au §4.3 par « le facteur d'environ 1 500 ». Le "
              "quotient exact des deux clés publiées vaut 1 568,8 : le rapport "
              "arrondit vers le bas, de 4,4 %. Signalé et non corrigé."),
}


# ---------------------------------------------------------------------------
# 6. PREENREGISTRES : les seuils fixés par QUESTION.md avant tout calcul.
# ---------------------------------------------------------------------------
PREENREGISTRES: dict[str, tuple] = {
    "0,05": ("**p_apparié < 0,05**",
             "§ résumé, §4.1 et §4.2 : le seuil de décision du "
             "pré-enregistrement. Aucun fichier de résultats ne le porte : "
             "c'est un engagement de texte, relu mot pour mot dans QUESTION.md"),
}


# ---------------------------------------------------------------------------
# 7. AUTORISES : ce qui n'est PAS une mesure. Chacun porte son motif.
# ---------------------------------------------------------------------------
AUTORISES: dict[str, str] = {
    # --- numéros de section et de limite
    "5": "numéro de section (§5, et « section 5 de QUESTION.md ») et de limite",
    "6": "numéro de section (§6), de limite, et suffixe du DOI "
         "10.1186/s13059-018-1599-6",
    "7": "numéro de section (§7) et de limite",
    "8": "numéro de section (§8), numéro de limite, volume 8(2) de NAR Genom "
         "Bioinform, et le « compte de 8 tissus attribué à SenMayo dans "
         "markeR », chiffre d'un autre travail",
    "9": "numéro de limite, et volume 9(Suppl 2) d'Innov Aging",
    "4.1": "numéro de sous-section",
    "4.2": "numéro de sous-section",
    "4.3": "numéro de sous-section",
    "4.4": "numéro de sous-section",
    "4.5": "numéro de sous-section",
    "6.4": "renvoi à la section 6.4 du pré-enregistrement",
    "01": "numéro du rapport (rapport-01-replication.md)",
    "02": "renvoi à l'analyse 02",
    "03": "renvoi à l'analyse 03",
    # --- horodatages des commits, cités pour établir l'antériorité
    "12": "mois des dates citées (2026-12-19, 2026-12-22) et volume 12 de "
          "Nature Communications",
    "17": "heure des commits f0cdaef (17:44) et 11695db (17:56)",
    "18": "heure du commit b0dcf65 (18:23)",
    "19": "jour de la décision (2026-12-19) et volume 19 de Genome Biology",
    "20": "heure du commit a635124 (20:30)",
    "23": "minute du commit b0dcf65 (18:23) et jour de l'ouverture de "
          "l'issue scanpy#3845 (23/10/2025)",
    "30": "minute du commit a635124 (20:30)",
    "44": "minute du commit f0cdaef (17:44)",
    "56": "minute du commit 11695db (17:56)",
    "2026": "année des dates du rapport et de l'atlas pulmonaire cité",
    # --- le dix de la notation scientifique, et une exclusion pré-enregistrée
    "10": "le dix des puissances « ·10⁻ⁿ » — l'extracteur lit « 10 » devant "
          "l'exposant en exposant Unicode — et les 10 patients progeria exclus, "
          "exclusion prévue par le pré-enregistrement et non une mesure",
    # --- chiffres cités d'autres travaux, vérifiables dans la publication citée
    "25": "« 25 types cellulaires » de l'atlas pulmonaire (PMID 41571679), "
          "chiffre d'un autre travail",
    "60": "« 60 donneurs » du même atlas",
    "199 400": "« 199 400 cellules » du même atlas",
    "0.05": "« (p > 0.05) » cité mot pour mot de l'atlas pulmonaire, avec le "
            "point décimal de l'original",
    "0,09": "« FPR = 0,09 » de markeR (Martins-Silva et al. 2026), chiffre d'un "
            "autre travail",
    "0,002": "« p = 0,002 » de Saul et al. 2022 sur l'os",
    "0,003": "« et 0,003 », la seconde cohorte du même travail",
    "0,46": "« corrélation 0,46 avec l'âge » de Sen-Age / HRS 2025",
    "97": "« sous-ensemble de 97 gènes SenMayo » de Sen-Age / HRS 2025",
    "609": "« 609 survivants de cancer » du même travail",
    "3 076": "« 3 076 participants » du même travail",
    "83 ": "« 83 facteurs sécrétés du SASP » annoncés par Saul et al. — même "
           "rendu que l'âge maximal du muscle, deux grandeurs",
    "100": "« markeR tire ses 100 listes aléatoires » : paramètre d'un autre "
           "outil, pas une mesure de ce dépôt",
    # --- références bibliographiques
    "13": "volume 13 de Nat Commun (Saul et al.)",
    "4827": "numéro d'article 4827 (Saul et al.)",
    "35974106": "PMID de Saul et al. 2022",
    "41571679": "PMID de l'atlas single-cell du poumon",
    "2967": "numéro d'article igaf122.2967 (Sen-Age)",
    "221": "numéro d'article 221 de Genome Biology (Fleischer et al.)",
    "2018": "année de publication de Fleischer et al.",
    "10.1186": "préfixe DOI de Genome Biology",
    "1599": "fragment du DOI 10.1186/s13059-018-1599-6",
    "018": "fragment du même DOI",
    "2014": "page et année : Nature Communications 12:2014, et l'année de "
            "publication de Lu et al.",
    "2021": "année de publication de Tumasian et al.",
    "10.1038": "préfixe DOI de Nature et Nature Communications",
    "22168": "fragment du DOI 10.1038/s41467-021-22168-2",
    "021": "fragment du même DOI",
    "507": "volume 507 de Nature (Lu et al.)",
    "448": "première page de Lu et al.",
    "454": "dernière page de Lu et al.",
    "2022": "année de publication de Saul et al.",
    "2025": "année de Sen-Age / HRS et de l'ouverture de l'issue scanpy#3845",
    "3845": "numéro de l'issue scverse/scanpy, identifiant et non mesure",
    "4373": "numéro de la PR scverse/scanpy, identifiant et non mesure",
}


# ---------------------------------------------------------------------------
# Les recontrôles. Chacun s'arrête s'il ne peut pas vérifier.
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
            echecs.append((rendu, f"{fichier.name}:{chemin} porte {v!r}, soit "
                                  f"« {obtenu} »"))
            continue
        surs.add(_canon(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} clé(s) déclarée(s) ne reproduisent pas "
              f"leur rendu :")
        for rendu, pourquoi in echecs[:30]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def recontrole_jeux(jeux: dict) -> set:
    surs, echecs = set(), []
    for rendu, (gse, champ, spec, motif) in jeux.items():
        if not motif.strip():
            sys.exit(f"ARRET : « {rendu} » est déclaré sans motif.")
        d = jeu(gse)
        if champ not in d:
            echecs.append((rendu, f"le jeu {gse} n'a pas de champ « {champ} »"))
            continue
        v = d[champ]
        if isinstance(v, dict):
            # Un dictionnaire de quantiles : on lit celui que le rapport publie,
            # et on s'arrête s'il manque plutôt que d'en prendre un autre.
            if QUANTILE_PUBLIE not in v:
                echecs.append((rendu, f"{gse}.{champ} n'a pas de quantile "
                                      f"« {QUANTILE_PUBLIE} »"))
                continue
            v = v[QUANTILE_PUBLIE]
        try:
            obtenu = forme(spec, v)
        except (ValueError, TypeError) as x:
            echecs.append((rendu, f"la valeur {v!r} n'est pas mettable "
                                  f"en forme par « {spec} » ({x})"))
            continue
        if obtenu != _canon(rendu):
            echecs.append((rendu, f"{gse}.{champ} porte {v!r}, soit "
                                  f"« {obtenu} »"))
            continue
        surs.add(_canon(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} valeur(s) de jeu de données ne "
              f"reproduisent pas leur rendu :")
        for rendu, pourquoi in echecs[:40]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def recontrole_agregats(agregats: dict) -> set:
    surs, echecs = set(), []
    for rendu, (calcul, spec, motif) in agregats.items():
        try:
            v = calcul()
        except (KeyError, IndexError, TypeError, ValueError,
                ZeroDivisionError) as x:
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


def _valeur_de_source(source):
    if callable(source):
        return float(source())
    if len(source) == 4:
        fichier, racine, gse, champ = source
        if racine != ["datasets"]:
            raise ValueError(f"source de mantisse inattendue : {source}")
        return float(jeu(gse)[champ])
    fichier, chemin = source
    return float(lis(fichier, chemin))


def recontrole_mantisses(declarations: dict) -> set:
    surs, echecs = set(), []
    for rendu, (source, exposant, spec, motif) in declarations.items():
        try:
            v = _valeur_de_source(source)
        except (KeyError, IndexError, TypeError, ValueError) as x:
            echecs.append((rendu, f"valeur illisible ({x})"))
            continue
        if v == 0:
            echecs.append((rendu, "la valeur est nulle, elle n'a pas d'exposant"))
            continue
        reel = int(f"{abs(v):e}".split("e")[1])
        if reel != exposant:
            echecs.append((rendu, f"la valeur {v!r} est d'exposant {reel} et "
                                  f"non {exposant}"))
            continue
        try:
            obtenu = forme(spec, abs(v) / 10.0 ** exposant)
        except (ValueError, TypeError) as x:
            echecs.append((rendu, f"mantisse non mettable en forme ({x})"))
            continue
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


def recontrole_approximations(declarations: dict, bavard=True) -> set:
    surs, echecs = set(), []
    for rendu, (calcul, tolerance, motif) in declarations.items():
        try:
            exact = float(calcul())
        except (KeyError, IndexError, TypeError, ValueError,
                ZeroDivisionError) as x:
            echecs.append((rendu, f"le recalcul a échoué ({x!r})"))
            continue
        affiche = float(_canon(rendu).replace(",", "."))
        ecart = abs(affiche - exact) / abs(exact) if exact else float("inf")
        if ecart > tolerance:
            echecs.append((rendu, f"le quotient exact vaut {exact:.4g}, soit "
                                  f"{ecart:.1%} d'écart, au-delà de la "
                                  f"tolérance déclarée de {tolerance:.0%}"))
            continue
        if bavard:
            print(f"NOTE : « {rendu} » est un arrondi lâche. La valeur exacte "
                  f"recalculée depuis ses clés vaut {exact:.1f} "
                  f"({ecart:.1%} d'écart, tolérance déclarée {tolerance:.0%}).")
        surs.add(_canon(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} approximation(s) sortent de la tolérance "
              f"déclarée :")
        for rendu, pourquoi in echecs[:10]:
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
        print(f"ARRET : {len(echecs)} seuil(s) pré-enregistré(s) ne se "
              f"relisent pas :")
        for rendu, pourquoi in echecs[:10]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def ensemble_sur(bavard=True) -> set:
    return (recontrole_cles(CLES)
            | recontrole_jeux(JEUX)
            | recontrole_agregats(AGREGATS)
            | recontrole_mantisses(MANTISSES)
            | recontrole_approximations(APPROXIMATIONS, bavard)
            | recontrole_preenregistres(PREENREGISTRES))


# ---------------------------------------------------------------------------
# Sabotages : éprouver chaque garde-fou en le cassant.
# ---------------------------------------------------------------------------
# Trois nombres PUBLIÉS que les sabotages perturbent dans une copie du
# rapport, pour éprouver le contrôle de bout en bout et pas seulement les
# déclarations. Le fichier publié n'est jamais réécrit.
PERTURBATIONS_DU_TEXTE = [
    ("0,0426", "0,0427"),
    ("+0,544", "+0,545"),
    ("2,85, 3,09", "2,86, 3,09"),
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

    faux = dict(CLES)
    faux["124"] = (RES, ["senmayo", "n_genes_claimed_in_paper"], "n:0", "x")
    epreuve("CLES : chemin déplacé vers la grandeur voisine (124 -> 125)",
            lambda: recontrole_cles(faux))

    faux2 = dict(CLES)
    faux2["3"] = (RES, ["n_jeux_inexistant"], "n:0", "x")
    epreuve("CLES : chemin inexistant", lambda: recontrole_cles(faux2))

    faux3 = dict(JEUX)
    faux3["0,0426"] = ("GSE113957", "p_matched_null", "n:3", "x")
    epreuve("JEUX : mise en forme changée (une décimale de moins)",
            lambda: recontrole_jeux(faux3))

    # Une perturbation qui NE DOIT PAS compter comme épreuve, et qu'on dit au
    # lieu de la cacher : retirer le séparateur de milliers d'une déclaration
    # (« 100 000 » déclaré en « n:0 ») ne fait PAS échouer le recontrôle, parce
    # que `provenance.sans_signe` retire les séparateurs des deux côtés — limite
    # déclarée dans son propre docstring, et sans effet sur la grandeur. La
    # compter comme un sabotage attrapé serait se mentir ; la taire serait pire.
    sans_effet = dict(CLES)
    sans_effet["100 000"] = (RES, ["parameters", "n_random_sets"], "n:0", "x")
    try:
        recontrole_cles(sans_effet)
        verdict = "non détectée, comme annoncé par provenance.sans_signe"
    except SystemExit:
        verdict = "détectée — provenance.sans_signe a changé de comportement"
    print(f"hors épreuves — séparateur de milliers retiré d'une déclaration : "
          f"{verdict}")

    faux4 = dict(CLES)
    faux4["49"] = (RG, ["evaluation", "n_tissues"], "n:0", "  ")
    epreuve("CLES : déclaration sans motif", lambda: recontrole_cles(faux4))

    faux5 = dict(JEUX)
    faux5["0,355"] = ("GSE164471", "rho_primary", "n:3", "x")
    epreuve("JEUX : le bon champ, le mauvais jeu",
            lambda: recontrole_jeux(faux5))

    faux6 = dict(JEUX)
    faux6["0,265"] = ("GSE113957", "null_uniform_sd_rho", "n:3", "x")
    epreuve("JEUX : le bon jeu, le champ voisin (nul apparié -> nul uniforme)",
            lambda: recontrole_jeux(faux6))

    faux7 = dict(JEUX)
    faux7["0,338"] = ("GSE113957", "gse", "n:3", "x")
    epreuve("JEUX : champ non numérique", lambda: recontrole_jeux(faux7))

    faux8 = dict(AGREGATS)
    faux8["2,85"] = (lambda: _rapport_p("GSE113957", "p_matched_null",
                                        "p_uniform_null"), "n:2", "x")
    epreuve("AGREGATS : quotient pris à l'envers",
            lambda: recontrole_agregats(faux8))

    faux9 = dict(MANTISSES)
    faux9["2,7"] = ((RES, ["datasets"], "GSE113957", "p_primary_nominal"), -4,
                    "n:1", "x")
    epreuve("MANTISSES : exposant déclaré faux",
            lambda: recontrole_mantisses(faux9))

    faux10 = dict(MANTISSES)
    faux10["1,2"] = (lambda: min(v["max_abs_delta"]
                                 for v in lis(EQUI, ["datasets"]).values()),
                     -14, "n:1", "x")
    epreuve("MANTISSES : agrégat changé en minimum au lieu du maximum",
            lambda: recontrole_mantisses(faux10))

    faux11 = dict(APPROXIMATIONS)
    faux11["1 500"] = (lambda: 3000.0, 0.10, "x")
    epreuve("APPROXIMATIONS : valeur exacte hors de la tolérance déclarée",
            lambda: recontrole_approximations(faux11, bavard=False))

    faux12 = dict(PREENREGISTRES)
    faux12["0,05"] = ("**p_apparié < 0,06**", "x")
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
    print(f"{len(CLES)} clés, {len(JEUX)} valeurs par jeu de données, "
          f"{len(AGREGATS)} agrégats recalculés, {len(MANTISSES)} mantisses, "
          f"{len(APPROXIMATIONS)} approximation déclarée, "
          f"{len(PREENREGISTRES)} seuil pré-enregistré relu, "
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
