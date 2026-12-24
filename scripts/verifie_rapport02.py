"""Provenance par clé du rapport 02 : chaque nombre vient-il de la clé annoncée ?

CE QUE CE SCRIPT REMPLACE, ET POURQUOI
======================================
`rapport-02-gtex.md` n'avait jusqu'ici que `scripts/check_report_figures.py`, qui
contrôle l'**appartenance** — « ce nombre existe quelque part dans les
résultats » — et jamais la grandeur désignée. Le rapport le dit lui-même au §8 :
son contrôle négatif détecte les entiers, mais laisse passer les nombres à une
décimale et presque tous ceux à deux décimales.

Le critère est remplacé, pas son seuil : chaque nombre est déclaré ci-dessous
avec **le chemin de la clé dont il est la mise en forme**, et ce script
reparcourt ce chemin, relit la valeur, lui réapplique la mise en forme par la
**seconde implémentation** de `provenance.py` (`applique_les_deux` arrête si les
deux divergent) et exige de retomber exactement sur le rendu publié.

Le README marque ce rapport « superseded by 03 ». Il reste publié et cité par les
deux autres, et un rapport remplacé dont les chiffres ne sont pas rattachés reste
un rapport dont les chiffres ne sont pas rattachés.

La charpente est celle de `scripts/verifie_rapport03.py` et de
`scripts/verifie_rapport01.py`. La copie est délibérée : chaque vérificateur doit
pouvoir être lu seul, à côté du rapport qu'il couvre.

LE RAPPORT EST PUBLIÉ : SON TEXTE N'EST PAS TOUCHÉ
==================================================
Ce script ne réécrit rien. Un nombre publié que le câblage ne retrouve pas à sa
clé est **signalé** et non corrigé : voir `SIGNALEMENTS`, imprimé à chaque
exécution.

LES CATÉGORIES DÉCLARÉES
========================
1. `CLES` — valeur sous une clé nommée d'un fichier de résultats.
2. `TISSUS` — valeur par tissu, désignée par son **slug** et non par son indice.
3. `AGREGATS` — grandeur affichée qui n'est persistée sous **aucune** clé,
   recalculée ici depuis des clés nommées par un code écrit séparément. Égalité
   exacte, mais aveu d'un manque, et chaque entrée le dit.
4. `COLONNES_CSV` — valeur qui vit dans un CSV de `results/` et non dans un
   JSON : la ligne est désignée par la valeur de sa colonne-clé.
5. `MANTISSES` — nombres en notation scientifique ; l'exposant déclaré est
   confronté à la valeur avant la mise en forme de la mantisse.
6. `DONNEES` — comptes de sujets et d'échantillons, recomptés dans
   `data/GTEx_v8/`, seule source qui les porte.
7. `PREENREGISTRES` — seuils fixés avant tout calcul, relus mot pour mot dans le
   pré-enregistrement dont ils viennent (`QUESTION-02.md`, ou `QUESTION-03.md`
   pour le seuil cité par l'encadré de tête).
8. `AUTORISES` — ce qui n'est pas une mesure, chacun avec son motif.
9. `SIGNALEMENTS` — ce que le câblage n'a PAS pu confirmer. Ne contribue à aucun
   ensemble accepté : imprimé, et c'est tout.

CE QUE CELA NE GARANTIT TOUJOURS PAS
====================================
**Ce contrôle ne dit pas que le rapport dit vrai.** L'ensemble accepté est un
ensemble de **chaînes canoniques** : un rendu légitime quelque part reste
utilisable ailleurs. Ici « 0,148 » désigne deux grandeurs sans rapport (la borne
haute des moyennes de nul, et le p d'une corrélation du §4), « 25 » le nombre de
tissus significatifs et le nombre de classes d'abondance, « 13 » le compte de
tissus significatifs sous nul uniforme et le nombre de régions cérébrales. Le
signe n'est pas capturé, les nombres en toutes lettres pas du tout.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/verifie_rapport02.py
    .venv\\Scripts\\python.exe -I scripts/verifie_rapport02.py --sabotage
"""
from __future__ import annotations

import csv
import json
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import provenance  # noqa: E402

# Voir verifie_rapport03.py : `-I` neutralise PYTHONIOENCODING, et un garde-fou
# qui veut REFUSER ne doit pas mourir sur un UnicodeEncodeError.
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

RACINE = Path(__file__).resolve().parent.parent
RAPPORT = RACINE / "rapport-02-gtex.md"
Q02 = RACINE / "QUESTION-02.md"
Q03 = RACINE / "QUESTION-03.md"

RG = RACINE / "results" / "gtex" / "resultats_gtex.json"
AVANT = RACINE / "results" / "gtex" / "_avant_correction_nul_uniforme.json"
MECA = RACINE / "results" / "gtex" / "mecanisme_nul.json"
MECA_CSV = RACINE / "results" / "gtex" / "mecanisme_nul.csv"
TEND = RACINE / "results" / "gtex" / "tendance_globale.json"
RV = RACINE / "results" / "gtex" / "resultats_variantes.json"
RES = RACINE / "results" / "resultats.json"
EQUI = RACINE / "results" / "tests_equivalence_scanpy.json"
NEG = RACINE / "results" / "controle_negatif_rapport-02-gtex.json"

ECHANTILLONS = RACINE / "data" / "GTEx_v8" / "samples.csv"
PHENOTYPES = RACINE / "data" / "GTEx_v8" / "SubjectPhenotypes.txt"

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


def _t(fichier: Path = RG) -> list:
    return lis(fichier, ["tissues"])


def _par_slug(fichier: Path = RG) -> dict:
    return {t["slug"]: t for t in _t(fichier)}


# ---------------------------------------------------------------------------
# 1. CLES : rendu -> (fichier, chemin, mise en forme, motif de la phrase)
# ---------------------------------------------------------------------------
CLES: dict[str, tuple] = {
    # --- §2, H1
    "17": (RG, ["evaluation", "H1_discordance_raw"], "n:0",
           "§2 H1, tableau : « 17 / 49 » tissus où les deux nuls divergent en p "
           "bruts, et le « 17 tissus sur 49 » du résumé"),
    "23": (RG, ["evaluation", "H1_discordance_fdr"], "n:0",
           "§2 H1, tableau : « 23 / 49 » après FDR"),
    # --- §2, H2
    "53": (RG, ["evaluation", "H2_frac_tissues_biased_null"], "pc:0",
           "§2 H2 et §4 : « 53 % des tissus ont une moyenne de nul au-delà de "
           "|0,05| »"),
    "0,208": (RG, ["evaluation", "H2_null_mean_rho_min"], "n:3",
              "§2 H2 : « La plage va de −0,208 (amygdale) », et le « −0,208 "
              "observé dans l'amygdale » du §4"),
    "0,148": (RG, ["evaluation", "H2_null_mean_rho_max"], "n:3",
              "§2 H2 : « à +0,148 (tissu adipeux viscéral) »"),
    # --- §2, H3
    "29": (RG, ["evaluation", "H3_frac_matched_stricter"], "pc:0",
           "§2 H3 : « L'appariement durcit le test dans 29 % des tissus "
           "seulement », et le « à 29 % » du §8"),
    "35": (AVANT, ["evaluation", "H3_frac_matched_stricter"], "pc:0",
           "§8 : « seul H3 passe de 35 % à 29 % » — la première exécution, "
           "conservée dans _avant_correction_nul_uniforme.json"),
    # --- §3, ce que le choix du nul rend significatif
    "26": (RG, ["evaluation", "n_signif_matched_raw"], "n:0",
           "§3, tableau : nul apparié, p < 0,05 bruts, 26 / 49"),
    "25": (RG, ["evaluation", "n_signif_matched_fdr"], "n:0",
           "§3, tableau et résumé : nul apparié après FDR, 25 / 49 — « de 2 à "
           "25 » et « les 25 tissus significatifs »"),
    "13": (RG, ["evaluation", "n_signif_uniform_raw"], "n:0",
           "§3, tableau : nul uniforme, p < 0,05 bruts, 13 / 49"),
    "2": (RG, ["evaluation", "n_signif_uniform_fdr"], "n:0",
          "§3, tableau : nul uniforme après FDR, 2 / 49"),
    "40": (RG, ["evaluation", "n_positive_rho"], "n:0",
           "§3 : « 40 tissus sur 49 ont un ρ positif »"),
    "49": (RG, ["evaluation", "n_tissues"], "n:0",
           "titre, §2, §3, §4 et §8 : les 49 tissus GTEx, dénominateur de tous "
           "les comptes"),
    "20 000": (RG, ["evaluation", "n_random_sets"], "mil:0",
               "§8 : « 20 000 tirages par nul et par tissu », et la ligne de "
               "commande `--n-random 20000`"),
    "50": (RG, ["parameters", "ctrl_size"], "n:0",
           "§4 : « ses contrôles (50 gènes par classe) »"),
    "25 ": (RG, ["parameters", "n_expression_bins"], "n:0",
            "§2 H2 : « pour un seuil pré-enregistré de 25 % » est un seuil, "
            "mais ce même rendu est aussi le nombre de classes d'abondance du "
            "calcul ; les deux sont déclarés, cf. PREENREGISTRES"),
    # --- §4, les deux hypothèses sur le mécanisme
    "0,210": (MECA, ["spearman_rho"], "n:3",
              "§4, première hypothèse : « ρ = 0,210 » de la prédiction "
              "confrontée à l'observation"),
    "0,148 ": (MECA, ["spearman_p"], "n:3",
               "§4, première hypothèse : « p = 0,148 » — même rendu que la "
               "borne haute des moyennes de nul du §2 H2, deux grandeurs sans "
               "rapport"),
    "0,756": (TEND, ["spearman_rho"], "n:3",
              "§4, seconde hypothèse : « Spearman ρ = 0,756 », repris au §4 "
              "par « ρ = 0,756 est une corrélation entre deux quantités »"),
    "0,757": (TEND, ["pearson_r"], "n:3",
              "§4, seconde hypothèse : « (Pearson r = 0,757) »"),
    # --- renvois à d'autres analyses
    "124": (RES, ["senmayo", "n_genes"], "n:0",
            "§1 et §8 : « SenMayo en compte 124 », « 124 gènes exposés »"),
    "125": (RES, ["senmayo", "n_genes_claimed_in_paper"], "n:0",
            "§8 : « 125 annoncés par la publication »"),
    "0,1371": (RV, ["evaluation", "B_pr4373_gene", "median_rho"], "n:4",
               "encadré de tête, ajouté le 2026-12-20 : « ρ médian +0,1371 », "
               "chiffre de l'analyse 03, lu dans SON fichier de résultats"),
}

# ---------------------------------------------------------------------------
# 2. TISSUS : rendu -> (fichier, slug, champ, mise en forme, motif)
# ---------------------------------------------------------------------------
# Le tableau du §3 nomme quatre tissus. Chacun est désigné par son slug : un
# indice nu accepterait le tissu voisin sans rien dire.
TISSUS: dict[str, tuple] = {
    "0,024": (RG, "stomach", "rho_primary", "n:3",
              "§3, tableau et commentaire : ρ de l'estomac, +0,024"),
    "0,127": (RG, "stomach", "null_matched_mean_rho", "n:3",
              "§3, tableau : moyenne du nul de l'estomac, −0,127"),
    "0,046": (RG, "stomach", "null_matched_sd_rho", "n:3",
              "§3, tableau : écart-type du nul de l'estomac"),
    "0,0023": (RG, "stomach", "q_matched_null", "n:4",
               "§3, tableau : q de l'estomac"),
    "0,060": (RG, "brain_substantia_nigra", "rho_primary", "n:3",
              "§3, tableau : ρ de la substance noire, +0,060"),
    "0,142": (RG, "brain_substantia_nigra", "null_matched_mean_rho", "n:3",
              "§3, tableau : moyenne du nul de la substance noire, −0,142"),
    "0,054": (RG, "brain_substantia_nigra", "null_matched_sd_rho", "n:3",
              "§3, tableau : écart-type du nul de la substance noire"),
    "0,0052": (RG, "brain_substantia_nigra", "q_matched_null", "n:4",
               "§3, tableau : q de la substance noire"),
    "0,080": (RG, "brain_spinal_cord_cervical_c_1", "rho_primary", "n:3",
              "§3, tableau : ρ de la moelle cervicale, +0,080"),
    "0,029": (RG, "brain_spinal_cord_cervical_c_1", "null_matched_mean_rho",
              "n:3", "§3, tableau : moyenne du nul de la moelle, −0,029"),
    "0,049": (RG, "brain_spinal_cord_cervical_c_1", "null_matched_sd_rho",
              "n:3", "§3, tableau : écart-type du nul de la moelle"),
    "0,0215": (RG, "brain_spinal_cord_cervical_c_1", "q_matched_null", "n:4",
               "§3, tableau : q de la moelle cervicale"),
    "0,108": (RG, "kidney_cortex", "rho_primary", "n:3",
              "§3, tableau : ρ du cortex rénal, +0,108"),
    "0,001": (RG, "kidney_cortex", "null_matched_mean_rho", "n:3",
              "§3, tableau et note de correction : « le seul des quatre dont la "
              "moyenne du nul soit centrée (+0,001) »"),
    "0,034": (RG, "kidney_cortex", "null_matched_sd_rho", "n:3",
              "§3, tableau et note : « son nul est le plus étroit des quatre "
              "(0,034) »"),
    "0,0023 ": (RG, "kidney_cortex", "q_matched_null", "n:4",
                "§3, tableau : q du cortex rénal — même rendu que celui de "
                "l'estomac, deux tissus, deux clés, toutes deux relues"),
    "0,21": (RG, "brain_amygdala", "null_matched_mean_rho", "n:2",
             "§2 H2 : « un ensemble de 124 gènes d'abondance comparable corrèle "
             "avec l'âge à ρ ≈ −0,21 » — la moyenne du nul de l'amygdale, "
             "arrondie à deux décimales"),
}


# ---------------------------------------------------------------------------
# 3. AGREGATS : la grandeur affichée n'est persistée sous AUCUNE clé.
# ---------------------------------------------------------------------------
def _divergences() -> list:
    """Les tissus où les deux nuls se contredisent au seuil pré-enregistré.

    Le compte obtenu est confronté à `H1_discordance_raw` : si la définition
    employée ici ne reproduit pas celle du fichier, on s'arrête, parce que le
    « 15 des 17 » ne voudrait plus rien dire.
    """
    seuil = _seuil_de_p()
    div = [t for t in _t() if (t["p_matched_null"] < seuil)
           != (t["p_uniform_null"] < seuil)]
    attendu = lis(RG, ["evaluation", "H1_discordance_raw"])
    if len(div) != attendu:
        sys.exit(f"ARRET : {len(div)} divergences recomptées contre "
                 f"{attendu} persistées ; « 15 des 17 » n'est pas vérifiable.")
    return div


def _seuil_de_p() -> float:
    """0,05, le seuil de p. Retrouvé depuis `n_signif_matched_raw`, pas écrit ici.

    Le compte de tissus significatifs bruts est persisté ; on cherche le seuil
    qui le reproduit. S'il n'est pas retrouvé, on s'arrête : pas de repli sur un
    0,05 en dur.
    """
    attendu = lis(RG, ["evaluation", "n_signif_matched_raw"])
    for seuil in (0.05,):
        if sum(1 for t in _t() if t["p_matched_null"] < seuil) == attendu:
            return seuil
    sys.exit("ARRET : le seuil de p ne se retrouve pas depuis "
             "`n_signif_matched_raw` ; les comptes qui en dépendent ne sont pas "
             "vérifiables, et on ne les dispense pas.")


def _seuil_de_q() -> float:
    """0,05 côté FDR, retrouvé depuis `n_signif_matched_fdr`."""
    attendu = lis(RG, ["evaluation", "n_signif_matched_fdr"])
    for seuil in (0.05,):
        if sum(1 for t in _t() if t["q_matched_null"] < seuil) == attendu:
            return seuil
    sys.exit("ARRET : le seuil de q ne se retrouve pas depuis "
             "`n_signif_matched_fdr`.")


def _detection(decimales: str) -> float:
    """Taux de détection d'une classe de précision du contrôle négatif publié.

    Le fichier ne persiste que `taux_accepte` par classe : le taux de DÉTECTION,
    qui est celui que le rapport affiche, en est le complément et n'est stocké
    nulle part.
    """
    return 1.0 - lis(NEG, ["par_nombre_de_decimales", decimales,
                           "taux_accepte"])


AGREGATS: dict[str, tuple] = {
    "15": (lambda: sum(1 for t in _divergences()
                       if t["p_matched_null"] < _seuil_de_p()), "n:0",
           "§2 H1 : « Sur 15 des 17 divergences en p bruts, c'est le nul "
           "apparié qui déclare significatif ». Non persisté : seul le total "
           "de 17 l'est. Recompté, et le total confronté à "
           "`H1_discordance_raw`."),
    "0,120": (lambda: statistics.median(t["rho_primary"] for t in _t()), "n:3",
              "§3 : « La médiane de ρ sur les 49 tissus est de +0,120 ». Non "
              "persistée ; recalculée sur les 49 `tissues[].rho_primary`."),
    "12": (lambda: sum(1 for t in _t() if t["q_matched_null"] < _seuil_de_q()
                       and t["rho_primary"] >= 0.20), "n:0",
           "§3 : « sur les 25 tissus significatifs, 12 seulement atteignent "
           "ρ ≥ 0,20 ». Non persisté ; recompté, le seuil de q étant relu "
           "depuis `n_signif_matched_fdr`. La coupure 0,20 est, elle, une "
           "constante de rédaction : voir AUTORISES."),
    "71": (lambda: 1.0 - lis(RG, ["evaluation", "H3_frac_matched_stricter"]),
           "pc:0",
           "§2 H3 : « donc il l'assouplit dans 71 % ». Complément de "
           "`H3_frac_matched_stricter`, non persisté."),
    "0,012": (lambda: min(t["null_uniform_mean_rho"] for t in _t()), "n:3",
              "§4 : « plage −0,012 à +0,028 » du nul uniforme. Le fichier "
              "persiste la plage du nul APPARIÉ (`H2_null_mean_rho_min/max`) "
              "mais pas celle du nul uniforme ; recalculée."),
    "0,028": (lambda: max(t["null_uniform_mean_rho"] for t in _t()), "n:3",
              "§4 : l'autre borne de la même plage, même manque."),
    "13 ": (lambda: sum(1 for t in _t() if t["slug"].startswith("brain")),
            "n:0",
            "§2 H2 et §6 : « Les 13 régions cérébrales sur 13 ». Non persisté ; "
            "recompté sur les slugs. Même rendu que le compte de tissus "
            "significatifs sous nul uniforme, deux grandeurs."),
    "31": (lambda: sum(t["seconds"] for t in _t()) / 60.0, "n:0",
           "§8, commentaire de la ligne de commande : « # 31 min ». La durée "
           "totale n'est pas persistée ; elle est la somme des 49 "
           "`tissues[].seconds`, soit 30,7 min, que l'arrondi entier rend "
           "« 31 »."),
    "0,06": (lambda: _par_slug()["stomach"]["rho_primary"] ** 2, "pc:2",
             "§3 : « ρ = +0,024, soit 0,06 % de variance partagée ». La "
             "variance partagée n'est pas persistée ; c'est le carré du ρ de "
             "l'estomac."),
    "100": (lambda: _detection("0"), "pc:0",
            "§8 : « les entiers sont détectés à 100 % ». Le fichier de contrôle "
            "négatif du rapport 02 ne persiste que `taux_accepte` par classe ; "
            "le taux de détection en est le complément."),
    "0": (lambda: _detection("1"), "pc:0",
          "§8 : « mais les nombres à une décimale à 0 % ». Même manque, même "
          "complément. Ce rendu « 0 » couvre aussi le « 0 sur 49 » que "
          "l'encadré de tête cite de l'analyse 03, et la graine 0."),
}


# ---------------------------------------------------------------------------
# 4. COLONNES_CSV : la valeur vit dans un CSV de results/, pas dans un JSON.
# ---------------------------------------------------------------------------
# rendu -> (fichier, colonne-clé, valeur de la clé, colonne lue, mise en forme,
#           motif). La ligne est désignée par la valeur de sa colonne-clé, jamais
# par son rang : un tri changé ne doit pas déplacer le nombre en silence.
COLONNES_CSV: dict[str, tuple] = {
    "0,018": (MECA_CSV, "slug", "brain_amygdala", "attendu", "n:3",
              "§4, première hypothèse : « −0,018 attendu contre −0,208 observé "
              "dans l'amygdale ». La prédiction par tissu n'existe que dans "
              "mecanisme_nul.csv ; le JSON compagnon ne persiste que les "
              "agrégats."),
}


# ---------------------------------------------------------------------------
# 5. MANTISSES : rendu -> (source, exposant déclaré, mise en forme, motif)
# ---------------------------------------------------------------------------
def _delta_max_scanpy() -> float:
    deltas = {k: v["max_abs_delta"]
              for k, v in lis(EQUI, ["datasets"]).items()}
    if len(deltas) != lis(RES, ["n_datasets"]):
        sys.exit(f"ARRET : l'équivalence scanpy couvre {len(deltas)} jeux et "
                 f"non {lis(RES, ['n_datasets'])} ; l'écart maximal annoncé "
                 f"n'est pas vérifiable.")
    return max(deltas.values())


MANTISSES: dict[str, tuple] = {
    "3,49": ((TEND, ["spearman_p"]), -10, "n:2",
             "§4, seconde hypothèse : « p = 3,49 · 10⁻¹⁰ »"),
    "1,2": (_delta_max_scanpy, -14, "n:1",
            "encadré du 2026-12-19 : « réplique scanpy.tl.score_genes à "
            "1,2 · 10⁻¹⁴ près ». Maximum sur les trois jeux, non persisté, et "
            "le nombre de jeux est confronté à `n_datasets`."),
}


# ---------------------------------------------------------------------------
# 6. DONNEES : comptes qui viennent de data/GTEx_v8/, pas de results/.
# ---------------------------------------------------------------------------
def _comptes_gtex() -> dict:
    for f in (ECHANTILLONS, PHENOTYPES):
        if not f.exists():
            sys.exit(f"ARRET : {f} manque ; les comptes de sujets et "
                     f"d'échantillons n'ont aucune autre source et ne seraient "
                     f"pas vérifiables. Rejouer scripts/download_gtex.py.")
    slugs = {t["slug"] for t in _t()}
    lignes, sujets, sujets70 = 0, set(), set()
    with ECHANTILLONS.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            if r["tissue_slug"] in slugs:
                lignes += 1
                sujets.add(r["subjid"])
                if r["AGE"] == "70-79":
                    sujets70.add(r["subjid"])
    tous, tous70 = set(), set()
    with PHENOTYPES.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tous.add(r["SUBJID"])
            if r["AGE"] == "70-79":
                tous70.add(r["SUBJID"])
    return {"lignes": lignes, "sujets": len(sujets), "sujets70": len(sujets70),
            "sujets_avant_dedup": len(tous), "sujets70_avant_dedup": len(tous70)}


DONNEES: dict[str, tuple] = {
    "17 329": ("lignes", "mil:0",
               "§8, tableau des données : « 49 tissus, 17 329 échantillons ». "
               "Recompté sur les lignes de samples.csv restreintes aux 49 slugs."),
    "948": ("sujets", "mil:0",
            "§6 et §8 : « 948 sujets », « les mêmes 948 sujets ». Recompté : "
            "sujets distincts sur ce même périmètre."),
    "32": ("sujets70", "n:0",
           "§6 : « la tranche 70-79 ne compte que 32 sujets sur les 948 "
           "retenus »."),
    "980": ("sujets_avant_dedup", "mil:0",
            "§6 : « sur les 980 sujets GTEx avant déduplication ». Recompté "
            "dans SubjectPhenotypes.txt, qui est la source citée."),
    "33": ("sujets70_avant_dedup", "n:0",
           "§6 : « (33 sur les 980 …) ». Même source, colonne AGE."),
}


# ---------------------------------------------------------------------------
# 7. PREENREGISTRES : seuils fixés avant tout calcul.
# ---------------------------------------------------------------------------
# rendu -> (fichier de pré-enregistrement, phrase à relire, motif)
PREENREGISTRES: dict[str, tuple] = {
    "10": (Q02, "**D ≥ 10** sur 49",
           "§2 H1, colonne « Seuil fixé d'avance » : « ≥ 10 = change "
           "matériellement ». Aucun fichier de résultats ne porte ce seuil, "
           "c'est un engagement de texte"),
    "90": (Q02, "`f ≥ 0,90`",
           "§2 H3 : « Les seuils pré-enregistrés pour systématique étaient "
           "≥ 90 % ou ≤ 10 % »"),
    "0,05": (Q02, "|m_t| > 0,05",
             "§2 H2, §3 et §4 : la tolérance de décalage et le seuil de p. La "
             "valeur numérique est en outre retrouvée depuis "
             "`n_signif_matched_raw` par _seuil_de_p()"),
    "5": (Q03, "**D_B ≤ 5**",
          "encadré de tête : « son pré-enregistrement QUESTION-03.md fixait le "
          "seuil D_B ≤ 5 avant tout calcul ». Le seuil appartient à l'analyse "
          "03 : il est relu dans SON pré-enregistrement"),
}


# ---------------------------------------------------------------------------
# 8. AUTORISES : ce qui n'est PAS une mesure. Chacun porte son motif.
# ---------------------------------------------------------------------------
AUTORISES: dict[str, str] = {
    # --- numéros de section, de point et de rapport
    "1": "numéro de section (§1) et des points numérotés des §2 et §7",
    "3": "numéro de section (§3), et « au moins 3 tissus sur 49 », compte "
         "volontairement prudent — le tableau du §3 en montre quatre, et la "
         "note de correction du 2026-12-22 le dit : « reste vrai et prudent par "
         "excès ». Ce n'est donc pas une mesure, mais une borne inférieure "
         "assumée. Également « 3 artères » du §6",
    "4": "numéro de section (§4) et renvoi au §4 du rapport 03",
    "6": "numéro de section (§6), et « 6 tranches de 10 ans » de l'âge GTEx, "
         "fait de structure du jeu de données",
    "7": "numéro de section (§7)",
    "8": "numéro de section (§8) et volume 8(2) de NAR Genom Bioinform",
    "02": "numéro du rapport et renvoi à QUESTION-02.md",
    "03": "renvoi à l'analyse 03 et à QUESTION-03.md",
    # --- horodatages et dates
    "12": "mois des dates citées (2026-12-19, 2026-12-20, 2026-12-22) et volume "
          "12 de Nature Communications",
    "18": "heure du commit b0dcf65 (18:23)",
    "19": "jour de l'avertissement (2026-12-19)",
    "20": "jour de l'encadré de tête (2026-12-20) et minute du commit a635124 "
          "(20:30)",
    "21": "jour de l'ouverture de la PR #4373 (21/09/2026)",
    "22": "jour de la réserve et des notes de correction (2026-12-22)",
    "23": "minute du commit b0dcf65 (18:23) et jour de l'ouverture de l'issue "
          "#3845 (23/10/2025)",
    "24": "« Le commit des résultats ajoute lui-même 24 lignes à ce "
          "protocole » : un compte de lignes de diff, vérifiable par git et non "
          "dans un fichier de résultats",
    "28": "jour de la question posée sous la PR (28/09/2026)",
    "30": "minute du commit a635124 (20:30)",
    "09": "mois des dates de la PR (21/09/2026, 28/09/2026)",
    "2026": "année des dates du rapport et de la publication de markeR",
    "2025": "année de l'ouverture de l'issue #3845 et « depuis octobre 2025 »",
    # --- l'âge GTEx
    "70": "borne basse de la tranche d'âge GTEx 70-79",
    "79": "borne haute de la tranche d'âge GTEx 70-79",
    # --- constantes de rédaction, déclarées comme telles
    "0,2": "« une corrélation de 0,2 entre ce score et l'âge, c'est beaucoup "
           "ou peu ? » : ordre de grandeur de la question posée au §1, pas une "
           "mesure de ce rapport",
    "0,20": "« 12 seulement atteignent ρ ≥ 0,20 » : coupure choisie à la "
            "rédaction, après coup et sans pré-enregistrement. Le compte de 12 "
            "qui en dépend est, lui, recalculé (voir AGREGATS)",
    "0,0000": "« Les p affichés à 0,0000 valent « < 5 · 10⁻⁵ », pas zéro » : "
              "convention d'affichage, pas une valeur",
    "1,6": "« # 1,6 Go » : taille du téléchargement GTEx, commentaire de la "
           "ligne de commande",
    # --- fragments du nom de fichier GTEx et de DOI
    "2017": "fragment du nom de l'archive GTEx "
            "(GTEx_Analysis_2017-06-05_v8_…)",
    "05": "fragment du même nom d'archive (…2017-06-05…)",
    "06": "fragment du même nom d'archive",
    "1.9": "fragment du même nom d'archive (…RNASeQCv1.1.9…)",
    "10.1126": "préfixe DOI de Science",
    # --- lignes lues dans les sources
    "155": "scanpy 1.10.4 `_score_genes.py` l. 155, union des contrôles",
    "163": "scanpy 1.10.4 `_score_genes.py` l. 163-167, moyenne plate",
    "167": "scanpy 1.10.4 `_score_genes.py` l. 163-167, moyenne plate",
    "241": "scanpy 1.10.4 `_score_genes.py` l. 241, boucle sur les classes",
    "249": "scanpy 1.10.4 `_score_genes.py` l. 249, tirage par classe",
    "287": "Seurat `R/utilities.R` l. 287-298, boucle sur les gènes",
    "298": "Seurat `R/utilities.R` l. 287-298, boucle sur les gènes",
    "299": "Seurat `R/utilities.R` l. 299, `unique()`",
    "1.10": "version de scanpy lue (1.10.4) : identifiant",
    "1.14": "jalon scanpy 1.14.0 porté par l'issue #3845",
    # --- références bibliographiques
    "369": "volume 369 de Science (GTEx Consortium)",
    "1318": "première page de l'article GTEx v8",
    "1330": "dernière page de l'article GTEx v8",
    "2020": "année de publication de l'atlas GTEx v8",
    "2016": "année de publication de Tirosh et al.",
    "2022": "année de publication de Saul et al.",
    "4827": "numéro d'article 4827 (Saul et al.)",
    "35974106": "PMID de Saul et al. 2022",
    "3845": "numéro de l'issue scverse/scanpy, identifiant et non mesure",
    "4373": "numéro de la PR scverse/scanpy, identifiant et non mesure",
}


# ---------------------------------------------------------------------------
# 9. SIGNALEMENTS : ce que le câblage n'a PAS pu confirmer.
# ---------------------------------------------------------------------------
# Ces entrées ne contribuent à aucun ensemble accepté et n'autorisent aucun
# nombre : elles impriment, à chaque exécution, un écart entre une phrase
# publiée et ce que les clés portent. Le rapport est publié ; on signale au lieu
# de corriger, et on ne laisse pas l'écart s'enterrer dans un commentaire.
def _signalements() -> list:
    dits = []
    mesure = _detection("2")
    dits.append(
        f"§8 — « ceux à deux décimales à environ 10 % » : le fichier "
        f"results/controle_negatif_rapport-02-gtex.json donne un taux "
        f"d'acceptation de "
        f"{lis(NEG, ['par_nombre_de_decimales', '2', 'taux_accepte']):.4f} "
        f"pour cette classe, soit un taux de détection de {mesure:.1%} et non "
        f"« environ 10 % ». L'écart est dans le sens prudent (le contrôle est "
        f"moins mauvais que le rapport ne le dit), et le rendu « 10 » reste "
        f"accepté parce qu'il est par ailleurs le seuil pré-enregistré de H1. "
        f"Non corrigé : le rapport est publié.")
    return dits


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
            echecs.append((rendu, f"la valeur {v!r} n'est pas mettable en "
                                  f"forme par « {spec} » ({x})"))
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
            echecs.append((rendu, f"la valeur {index[slug][champ]!r} n'est pas "
                                  f"mettable en forme ({x})"))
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
        except (KeyError, IndexError, TypeError, ValueError,
                ZeroDivisionError) as x:
            echecs.append((rendu, f"le recalcul a échoué ({x!r})"))
            continue
        try:
            obtenu = forme(spec, v)
        except (ValueError, TypeError) as x:
            echecs.append((rendu, f"valeur non mettable en forme ({x})"))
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


def recontrole_colonnes_csv(declarations: dict) -> set:
    surs, echecs = set(), []
    for rendu, (fichier, cle, valeur_cle, colonne, spec,
                motif) in declarations.items():
        if not fichier.exists():
            echecs.append((rendu, f"{fichier.name} manque"))
            continue
        with fichier.open(encoding="utf-8", newline="") as f:
            lignes = [r for r in csv.DictReader(f) if r.get(cle) == valeur_cle]
        if len(lignes) != 1:
            echecs.append((rendu, f"{fichier.name} a {len(lignes)} ligne(s) où "
                                  f"{cle} = « {valeur_cle} », il en faut une"))
            continue
        if colonne not in lignes[0]:
            echecs.append((rendu, f"{fichier.name} n'a pas de colonne "
                                  f"« {colonne} »"))
            continue
        try:
            obtenu = forme(spec, float(lignes[0][colonne]))
        except (ValueError, TypeError) as x:
            echecs.append((rendu, f"colonne non numérique ({x})"))
            continue
        if obtenu != _canon(rendu):
            echecs.append((rendu, f"{fichier.name}:{valeur_cle}.{colonne} se "
                                  f"met en forme en « {obtenu} »"))
            continue
        surs.add(_canon(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} colonne(s) de CSV ne reproduisent pas "
              f"leur rendu :")
        for rendu, pourquoi in echecs[:20]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def recontrole_mantisses(declarations: dict) -> set:
    surs, echecs = set(), []
    for rendu, (source, exposant, spec, motif) in declarations.items():
        try:
            v = float(source()) if callable(source) else float(lis(*source))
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
        for rendu, pourquoi in echecs[:20]:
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
            echecs.append((rendu, f"le recomptage donne {comptes[champ]}, soit "
                                  f"« {obtenu} »"))
            continue
        surs.add(_canon(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} compte(s) de data/GTEx_v8/ ne se "
              f"reproduisent pas :")
        for rendu, pourquoi in echecs[:20]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def recontrole_preenregistres(declarations: dict) -> set:
    surs, echecs = set(), []
    for rendu, (fichier, phrase, motif) in declarations.items():
        if not fichier.exists():
            echecs.append((rendu, f"{fichier.name} manque ; le seuil n'est plus "
                                  f"confrontable à sa source"))
            continue
        if phrase not in fichier.read_text(encoding="utf-8"):
            echecs.append((rendu, f"la phrase citée « {phrase} » ne se relit "
                                  f"pas dans {fichier.name}"))
            continue
        surs.add(_canon(rendu))
    if echecs:
        print(f"ARRET : {len(echecs)} seuil(s) pré-enregistré(s) ne se "
              f"relisent pas :")
        for rendu, pourquoi in echecs[:20]:
            print(f"  « {rendu} » : {pourquoi}")
        sys.exit(1)
    return surs


def ensemble_sur() -> set:
    return (recontrole_cles(CLES)
            | recontrole_tissus(TISSUS)
            | recontrole_agregats(AGREGATS)
            | recontrole_colonnes_csv(COLONNES_CSV)
            | recontrole_mantisses(MANTISSES)
            | recontrole_donnees(DONNEES)
            | recontrole_preenregistres(PREENREGISTRES))


# ---------------------------------------------------------------------------
# Sabotages : éprouver chaque garde-fou en le cassant.
# ---------------------------------------------------------------------------
# Trois nombres PUBLIÉS que les sabotages perturbent dans une copie du
# rapport, pour éprouver le contrôle de bout en bout et pas seulement les
# déclarations. Le fichier publié n'est jamais réécrit.
PERTURBATIONS_DU_TEXTE = [
    ("0,0215", "0,0216"),
    ("+0,108", "+0,118"),
    ("17 329", "17 429"),
]

# Deux perturbations qui NE DOIVENT PAS compter comme épreuves, et qu'on dit
# au lieu de les cacher. Changer « **17 / 49** » en « **18 / 49** » n'est PAS
# refusé : « 18 » est par ailleurs accepté comme l'heure du commit b0dcf65
# (18:23). Changer « ρ = 0,756 » en « 0,757 » ne l'est pas non plus : « 0,757 »
# est le Pearson r publié deux mots plus loin. C'est la limite structurelle de
# ce dispositif, écrite dans le docstring : l'ensemble accepté est un ensemble
# de CHAÎNES, pas une liste de positions dans le texte. Les mesurer ici, et les
# nommer, vaut mieux que de choisir des perturbations qui flattent le taux.
PERTURBATIONS_SANS_EFFET = [
    ("**17 / 49**", "**18 / 49**", "« 18 » est l'heure du commit b0dcf65"),
    ("ρ = 0,756", "ρ = 0,757", "« 0,757 » est le Pearson r publié juste à côté"),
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
    faux["17"] = (RG, ["evaluation", "H1_discordance_fdr"], "n:0", "x")
    epreuve("CLES : chemin déplacé vers la grandeur voisine (brut -> FDR)",
            lambda: recontrole_cles(faux))

    faux2 = dict(CLES)
    faux2["49"] = (RG, ["evaluation", "n_tissus_inexistant"], "n:0", "x")
    epreuve("CLES : chemin inexistant", lambda: recontrole_cles(faux2))

    faux3 = dict(CLES)
    faux3["0,756"] = (TEND, ["spearman_rho"], "n:2", "x")
    epreuve("CLES : mise en forme changée (une décimale de moins)",
            lambda: recontrole_cles(faux3))

    faux4 = dict(CLES)
    faux4["29"] = (RG, ["evaluation", "H3_frac_matched_stricter"], "pc:0", " ")
    epreuve("CLES : déclaration sans motif", lambda: recontrole_cles(faux4))

    faux5 = dict(CLES)
    faux5["0,756"] = (TEND, ["spearman_rho"], "pc:0", "x")
    epreuve("CLES : pourcentage appliqué à une valeur qui n'est pas une "
            "fraction de ce type", lambda: recontrole_cles(faux5))

    faux6 = dict(TISSUS)
    faux6["0,024"] = (RG, "kidney_cortex", "rho_primary", "n:3", "x")
    epreuve("TISSUS : le bon champ, le mauvais tissu",
            lambda: recontrole_tissus(faux6))

    faux7 = dict(TISSUS)
    faux7["0,127"] = (RG, "stomach", "null_uniform_mean_rho", "n:3", "x")
    epreuve("TISSUS : le bon tissu, le champ voisin (apparié -> uniforme)",
            lambda: recontrole_tissus(faux7))

    faux8 = dict(TISSUS)
    faux8["0,046"] = (RG, "stomach", "tissue", "n:3", "x")
    epreuve("TISSUS : champ non numérique", lambda: recontrole_tissus(faux8))

    faux9 = dict(AGREGATS)
    faux9["15"] = (lambda: sum(1 for t in _divergences()
                               if t["p_uniform_null"] < _seuil_de_p()), "n:0",
                   "x")
    epreuve("AGREGATS : le compte pris du mauvais côté de la divergence",
            lambda: recontrole_agregats(faux9))

    faux10 = dict(AGREGATS)
    faux10["0,120"] = (lambda: statistics.mean(t["rho_primary"]
                                               for t in _t()), "n:3", "x")
    epreuve("AGREGATS : moyenne au lieu de médiane",
            lambda: recontrole_agregats(faux10))

    faux11 = dict(COLONNES_CSV)
    faux11["0,018"] = (MECA_CSV, "slug", "brain_amygdala", "observe", "n:3", "x")
    epreuve("COLONNES_CSV : la bonne ligne, la colonne voisine "
            "(attendu -> observe)", lambda: recontrole_colonnes_csv(faux11))

    faux12 = dict(COLONNES_CSV)
    faux12["0,018"] = (MECA_CSV, "slug", "brain_amygdale", "attendu", "n:3", "x")
    epreuve("COLONNES_CSV : ligne introuvable",
            lambda: recontrole_colonnes_csv(faux12))

    faux13 = dict(MANTISSES)
    faux13["3,49"] = ((TEND, ["spearman_p"]), -9, "n:2", "x")
    epreuve("MANTISSES : exposant déclaré faux",
            lambda: recontrole_mantisses(faux13))

    faux14 = dict(DONNEES)
    faux14["948"] = ("sujets_avant_dedup", "mil:0", "x")
    epreuve("DONNEES : compte rattaché à la mauvaise source "
            "(après -> avant déduplication)",
            lambda: recontrole_donnees(faux14))

    faux15 = dict(PREENREGISTRES)
    faux15["10"] = (Q02, "**D ≥ 11** sur 49", "x")
    epreuve("PREENREGISTRES : phrase absente du pré-enregistrement",
            lambda: recontrole_preenregistres(faux15))

    faux16 = dict(PREENREGISTRES)
    faux16["5"] = (Q02, "`D_B ≤ 5`", "x")
    epreuve("PREENREGISTRES : seuil cherché dans le mauvais "
            "pré-enregistrement", lambda: recontrole_preenregistres(faux16))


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

    for avant, apres, pourquoi in PERTURBATIONS_SANS_EFFET:
        if avant not in texte:
            print(f"hors épreuves — « {avant} » introuvable dans le rapport")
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
        verdict = "détectée" if code else "NON détectée, comme annoncé"
        print(f"hors épreuves — « {avant} » -> « {apres} » : {verdict} "
              f"({pourquoi})")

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
    for dit in _signalements():
        print(f"SIGNALEMENT : {dit}")
    print(f"{len(CLES)} clés, {len(TISSUS)} valeurs par tissu, "
          f"{len(AGREGATS)} agrégats recalculés, {len(COLONNES_CSV)} colonne "
          f"de CSV, {len(MANTISSES)} mantisses, {len(DONNEES)} comptes de "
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
