"""Tableaux du rapport 04, tous lus depuis results/gtex/ et data/signatures04/.

OBLIGATION DE MÉTHODE 8.1 DU PRÉ-ENREGISTREMENT. « Chaque chiffre du rapport sort
d'un fichier, écrit par le script qui le produit. Les quantités dérivées affichées
dans les tableaux sont persistées, pas recalculées à la volée dans la prose. » Ce
script est la moitié « écrite par un script » de cette obligation : il lit les
fichiers de résultats, met les chiffres en forme, et persiste dans
`results/gtex/derives_tables04.json` **toute** quantité qu'il calcule lui-même —
sommes, écarts, minima sur une collection, mantisses et exposants des p-values
écrites en notation scientifique. La prose n'en recalcule aucune.

PHASES INCOMPLÈTES. Quand H2 ou H4 est encore en cours de calcul, leurs
agrégats (`signatures04_H2.json`, `signatures04_H4.json`) n'existent pas.
Les tableaux correspondants sont alors rendus comme **tableaux d'attente** : ils
disent quel fichier manque et quelles unités sont déjà sur disque, et ils ne
rendent **aucune** valeur partielle. Rendre les D_A / D_B des trois signatures déjà
calculées reviendrait à annoncer un verdict H4 sur un sous-ensemble choisi par
l'ordre de passage, alors que la règle de l'amendement 1 (« rejetée si une seule
liste a D_B >= 1 ») porte sur les treize. Dès que l'agrégat existe, le même
marqueur reçoit le vrai tableau, sans que la prose change.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/tables04.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import provenance  # noqa: E402

RACINE = Path(__file__).resolve().parent.parent
OUT = RACINE / "results" / "gtex"
DATA = RACINE / "data"
CKPT = OUT / "signatures04_par_unite"


def lire(chemin: Path) -> dict | None:
    """Lit un JSON, ou rend None s'il n'existe pas encore.

    Un fichier absent n'est jamais remplacé par une valeur : il produit un
    tableau d'attente qui le nomme. Un garde-fou qui ne peut pas vérifier doit
    échouer ou se taire, jamais compléter (obligation 8.4).
    """
    if not chemin.exists():
        return None
    return json.loads(chemin.read_text(encoding="utf-8"))


STRUCT = lire(OUT / "calib_structure04.json")
ART = {"0": lire(OUT / "calib_artefact04.json"),
       "1": lire(OUT / "calib_artefact04_g1.json")}
H1 = lire(OUT / "test_h1_04.json")
H2 = lire(OUT / "signatures04_H2.json")
H3 = lire(OUT / "signatures04_H3.json")
H4 = lire(OUT / "signatures04_H4.json")
WG = lire(OUT / "w_par_grappe_calib04.json")
IC = lire(OUT / "ic_delta_calib04.json")
PROV = lire(DATA / "signatures04" / "provenance04.json")

for nom, obj in (("calib_structure04.json", STRUCT), ("test_h1_04.json", H1),
                 ("signatures04_H3.json", H3), ("ic_delta_calib04.json", IC),
                 ("w_par_grappe_calib04.json", WG),
                 ("calib_artefact04.json", ART["0"]),
                 ("calib_artefact04_g1.json", ART["1"]),
                 ("provenance04.json", PROV)):
    if obj is None:
        raise SystemExit(f"ARRÊT : {nom} absent. Ce tableau ne s'invente pas ; "
                         f"relancer le script qui le produit.")

# Quantités dérivées affichées par les tableaux. Elles n'existent dans aucun
# fichier de résultats : ce script les écrit, pour que « tout chiffre du rapport
# sort d'un fichier » reste vrai même des sommes et des minima.
DERIVES: dict = {}


# La mise en forme vient du module de provenance, et tout nombre affiché s'enregistre au
# passage dans REGISTRE. C'est ce registre qui permet, à la fin, de rattacher chaque
# nombre publié à la CLÉ de results/ dont il est la mise en forme — et non plus seulement
# de vérifier qu'il existe quelque part, ce qui ne disait rien de la grandeur désignée.
REGISTRE = provenance.Registre()


def n(x, d=4) -> str:
    """Nombre à la française : virgule décimale, espace fine pour les milliers."""
    return REGISTRE.n(x, d)


def mil(v) -> str:
    return REGISTRE.mil(v, 0)


def sci(cle: str, v: float, d: int = 4) -> str:
    """p-value en notation scientifique, mantisse et exposant persistés.

    Écrire « 1,03·10⁻¹² » dans un tableau introduirait deux nombres (1,03 et 12)
    qu'aucun fichier ne contient : le vérificateur les refuserait, à juste titre,
    puisque ce sont des quantités dérivées. Ils sont donc persistés comme tels.
    """
    exposant = 0
    m = float(v)
    while m and abs(m) < 1:
        m *= 10
        exposant -= 1
    DERIVES[f"{cle}__mantisse"] = m
    DERIVES[f"{cle}__exposant"] = exposant
    chiffres = "⁰¹²³⁴⁵⁶⁷⁸⁹"
    exp = "⁻" + "".join(chiffres[int(c)] for c in str(abs(exposant)))
    return f"{n(m, d)}·10{exp}"


def ent(v) -> str:
    """Un entier affiché. `str` contournait le registre : un nombre affiché sans passer
    par un formateur n'est jamais enregistré, donc jamais rattaché à sa clé."""
    return REGISTRE.n(v, 0)


def oui(b) -> str:
    return "**oui**" if b else "non"


S: list[tuple[str, list[str]]] = []

# --------------------------------------------------------------------- T1
# Périmètre : données GTEx, signatures sourcées, et TOUTES les exclusions.
# Les exclusions sont bouclées, jamais listées en dur : c'est le défaut que la
# relecture du rapport 06 avait trouvé (une exclusion entière invisible, et le
# tableau qui ne bouclait même pas arithmétiquement).
ecart_regle = PROV["n_retenues"] - H3["n_signatures_retenues"]
DERIVES["n_signatures_ecartees_par_la_regle_d_inclusion"] = ecart_regle
L = ["| | |", "|---|---|",
     "| Données | GTEx, celles de l'analyse 02, **rien de retéléchargé** |",
     f"| Tissus | {n(STRUCT['n_tissus'], 0)} |",
     f"| Grappes anatomiques | {n(STRUCT['n_grappes'], 0)} |",
     f"| Gènes de l'univers commun aux tissus | {mil(STRUCT['n_genes_univers_commun'])} |",
     f"| Classes d'abondance | {n(STRUCT['n_bins'], 0)} |",
     f"| Noms de signatures candidats | {n(PROV['n_candidats'], 0)} |",
     f"| Téléchargées avec provenance complète | {n(PROV['n_retenues'], 0)} |",
     f"| Écartées au téléchargement | {n(PROV['n_exclues'], 0)} |",
     f"| Écartées par la règle d'inclusion (taille dans l'univers GTEx) | "
     f"{n(ecart_regle, 0)} |",
     f"| **Signatures retenues** | **{n(H3['n_signatures_retenues'], 0)}** |",
     f"| Écartées au total | {n(H3['n_signatures_ecartees'], 0)} |",
     "", "Le détail des exclusions, dans l'ordre du fichier de provenance :",
     "", "| Signature écartée | Gènes MSigDB | Gènes dans l'univers GTEx | Motif |",
     "|---|---:|---:|---|"]
for e in H3["exclusions"]:
    L.append(f"| {e['nom']} | {e.get('n_genes_msigdb', '—')} | "
             f"{e.get('n_genes_univers_gtex', '—')} | {e['motif_exclusion']} |")
L += ["", f"**La sélection des candidats est un échantillon de convenance, et le "
          f"pré-enregistrement ne le prévoyait pas ainsi.** Le fichier de provenance "
          f"l'écrit : « {PROV['limite_de_selection']} » La liste de noms est commitée "
          f"avant le premier téléchargement, ce qui empêche de la choisir après coup, "
          f"mais ne la rend pas exhaustive pour autant.",
      "", f"Le repère non aveugle, {PROV['repere_non_aveugle_exclu_des_candidats']}, "
          f"est exclu des candidats : ses chiffres étaient connus avant l'analyse 04 "
          f"et il ne sert jamais de test."]
S.append(("périmètre, signatures sourcées, et tout ce qui en a été retiré", L))

# --------------------------------------------------------------------- T2
# Distribution de W sur des listes tirées UNIFORMÉMENT, par taille.
L = ["| k | W médian par tissu | W médian par grappe | 5ᵉ centile (grappe) "
     "| 95ᵉ centile (grappe) | min–max par tissu | Classes occupées (médiane) |",
     "|---:|---:|---:|---:|---:|---|---:|"]
mins, maxs = [], []
for k in STRUCT["tailles"]:
    b = STRUCT["par_taille"][str(k)]
    pt, pg = b["mediane_par_tissu"], b["mediane_par_grappe"]
    mins.append(pt["min"])
    maxs.append(pt["max"])
    L.append(f"| {n(k, 0)} | {n(pt['quantiles']['0.5'])} | {n(pg['quantiles']['0.5'])} "
             f"| {n(pg['quantiles']['0.05'])} | {n(pg['quantiles']['0.95'])} "
             f"| {n(pt['min'])} – {n(pt['max'])} "
             f"| {n(b['n_classes_occupees_mediane'], 1)} |")
DERIVES["W_uniforme_min_toutes_tailles"] = min(mins)
DERIVES["W_uniforme_max_toutes_tailles"] = max(maxs)
L += ["", f"{mil(STRUCT['n_listes_par_taille'])} listes par taille, graine "
          f"{n(STRUCT['graine'], 0)}. **Aucun score, aucun âge, aucun seuil** : "
          f"{STRUCT['nature']}.",
      "", f"Sur l'ensemble des tailles, `W` des listes uniformes va de "
          f"**{n(DERIVES['W_uniforme_min_toutes_tailles'])} à "
          f"{n(DERIVES['W_uniforme_max_toutes_tailles'])}**. L'amendement 1 annonçait "
          f"« 0,19 à 0,23 », chiffre venu d'un essai à vide non commité ; la correction "
          f"1 le rectifie. L'erreur allait contre son auteur : elle faisait paraître le "
          f"vivier à structure forcée plus artificiel qu'il ne l'est.",
      "", f"La colonne « W médian par tissu » et la suivante diffèrent par le niveau "
          f"d'agrégation, non par la définition. Les trois hypothèses qui lisent `W` "
          f"utilisent désormais le même niveau — la grappe —, ce qui n'était pas le cas "
          f"avant la correction 1."]
S.append(("la structure W des listes tirées uniformément, par taille", L))

# --------------------------------------------------------------------- T3
# Δ sur les deux tirages de calibration, avec les intervalles rééchantillonnés.
L = ["| Tirage | Listes retenues | Écartées | k | W par grappe | Δ par grappe "
     "| IC 95 % excluant zéro (tissu / grappe) |", "|---|---:|---:|---|---|---|---|"]
for g in ("0", "1"):
    h = H1["graine_0_mesure_non_un_verdict" if g == "0" else "graine_1_replication"]
    t = IC["tirages"][g]
    L.append(f"| graine {n(g, 0)} | {n(h['n_listes_retenues'], 0)} | {n(h['n_listes_ecartees'], 0)} "
             f"| {n(h['k_min'], 0)} – {n(h['k_max'], 0)} | {n(h['W_min'])} – {n(h['W_max'])} "
             f"| {n(h['delta_min'])} – {n(h['delta_max'])} "
             f"| {n(t['n_ic95_excluant_zero_par_tissu'], 0)} / "
             f"{n(t['n_ic95_excluant_zero_par_grappe'], 0)} sur "
             f"{n(t['n_listes_testees'], 0)} |")
# Minimum des bornes basses par grappe : la quantité qui porte l'affirmation
# « Δ est positif pour toutes les listes », et qui dit à quel prix.
for g in ("0", "1"):
    cand = [l for l in IC["tirages"][g]["listes"]
            if not l.get("non_aveugle") and "par_grappe" in l]
    pire = min(cand, key=lambda l: l["par_grappe"]["ic95"][0])
    DERIVES[f"borne_basse_minimale_par_grappe_graine{n(g, 0)}"] = pire["par_grappe"]["ic95"][0]
    DERIVES[f"liste_a_la_borne_basse_minimale_graine{n(g, 0)}"] = pire["id"]
    DERIVES[f"k_a_la_borne_basse_minimale_graine{n(g, 0)}"] = pire["k"]
L += ["", f"{mil(ART['0']['n_null'])} réplicats nuls par liste et par tissu, "
          f"{n(ART['0']['n_tissus'], 0)} tissus. Les intervalles sont rééchantillonnés "
          f"{mil(IC['n_bootstrap'])} fois, graine {n(IC['graine'], 0)}, aux deux niveaux "
          f"exigés par la section 7 du pré-enregistrement ; **c'est la grappe qui se "
          f"cite**.",
      "", "| Tirage | Liste à la borne basse la plus faible | k | Médiane par grappe "
          "| IC 95 % par grappe |", "|---|---|---:|---:|---:|"]
for g in ("0", "1"):
    pid = DERIVES[f"liste_a_la_borne_basse_minimale_graine{n(g, 0)}"]
    l = next(x for x in IC["tirages"][g]["listes"] if x["id"] == pid)
    L.append(f"| graine {n(g, 0)} | `{pid}` | {n(l['k'], 0)} | {n(l['par_grappe']['mediane'])} "
             f"| [{n(l['par_grappe']['ic95'][0])} ; {n(l['par_grappe']['ic95'][1])}] |")
sen = next(x for x in IC["tirages"]["0"]["listes"] if x.get("non_aveugle"))
# Les seuls intervalles de calibration que le rapport cite, un par ligne du tableau.
DERIVES["intervalles_cites_t3"] = [
    next(x for x in IC["tirages"][g]["listes"]
         if x["id"] == DERIVES[f"liste_a_la_borne_basse_minimale_graine{n(g, 0)}"])["par_grappe"]
    for g in ("0", "1")] + [sen["par_grappe"]]
L.append(f"| **repère non aveugle** | `{sen['id']}` | {n(sen['k'], 0)} "
         f"| {n(sen['par_grappe']['mediane'])} "
         f"| [{n(sen['par_grappe']['ic95'][0])} ; "
         f"{n(sen['par_grappe']['ic95'][1])}] |")
L += ["", f"**L'affirmation « Δ est strictement positif pour toutes les listes » "
          f"survit, et il faut dire à quel prix.** Les intervalles à 95 % excluent zéro "
          f"pour toutes les listes testées des deux tirages, aux deux niveaux. Mais la "
          f"borne basse de la liste la plus faible vaut "
          f"{n(DERIVES['borne_basse_minimale_par_grappe_graine0'])} par grappe pour la "
          f"graine {n(ART['0']['graine'], 0)} : à un cheveu de zéro. L'énoncé correct est que "
          f"`Δ` est positif pour toutes les listes testées, et que pour les listes de "
          f"{DERIVES['k_a_la_borne_basse_minimale_graine0']} gènes cette positivité "
          f"tient de justesse.",
      "", f"La version précédente de cette affirmation la fondait sur un multiple "
          f"d'« erreurs types de Monte-Carlo », pris sur le `Δ` **par tissu** sous une "
          f"rubrique annonçant la grappe, et divisé par un dénominateur qui mesurait "
          f"l'erreur type de la pondération A seule. Le fichier d'intervalles publie "
          f"désormais les trois grandeurs sous trois noms distincts : "
          f"« {IC['remplace']} ».",
      "", f"Limite du fichier, écrite dans le fichier lui-même : "
          f"« {IC['limite']} »"]
# Les listes privées de nul apparié : comptées, nommées, jamais complétées.
L += ["", "| Tirage | Liste | k | W par tissu | Tissus sans nul apparié | Écartée ? |",
      "|---|---|---:|---:|---:|---|"]
for g in ("0", "1"):
    perdantes = [x for x in ART[g]["listes"]
                 if x.get("n_tissus_sans_nul_apparie", 0) > 0]
    DERIVES[f"n_listes_sans_nul_apparie_graine{n(g, 0)}"] = len(perdantes)
    for x in perdantes:
        L.append(f"| graine {n(g, 0)} | `{x['id']}` | {n(x['k'], 0)} | {n(x['W'])} "
                 f"| {n(x['n_tissus_sans_nul_apparie'], 0)} | {oui(x.get('ecartee'))} |")
    if not perdantes:
        L.append(f"| graine {n(g, 0)} | aucune | — | — | 0 | — |")
L += ["", f"**Le nul apparié n'existe pas toujours**, et la règle d'écartement est "
          f"celle qui était déclarée avant le calcul : « {ART['0']['regle_d_ecartement']} ». "
          f"C'est une limite du dispositif de nul apparié lui-même, pas un incident de "
          f"calcul : quand une classe d'abondance offre moins de contrôles que la "
          f"liste n'y a de gènes, l'appariement est impossible, et la garde interrompt le tissu au lieu "
          f"de rétrécir le nul en silence.",
      "", f"**L'amendement 1 attribuait ce défaut à « une liste (k = 250) », ce qui est "
          f"faux pour le tirage qu'il décrivait.** Les listes concernées sont celles de "
          f"ce tableau, et leur `W` dit que la perte du nul apparié ne va pas seulement "
          f"aux listes les plus concentrées.",
      "", f"*(Correction du 2026-12-22 : les deux colonnes `W` de cette section portaient "
          f"le même en-tête alors qu'elles ne sont pas au même niveau d'agrégation — par "
          f"grappe dans le premier tableau, par tissu dans celui-ci, l'écart médian entre "
          f"les deux niveaux valant {n(H1['graine_0_mesure_non_un_verdict']['ecart_entre_les_deux_niveaux_de_W'], 4)}. "
          f"Le niveau est désormais nommé dans chaque en-tête, comme il l'est partout "
          f"ailleurs dans ce rapport. Aucune conclusion ne bascule. Constat d'une "
          f"relecture adverse.)*"]
S.append(("l'artefact Δ sur les deux tirages de calibration, avec ses intervalles", L))

# --------------------------------------------------------------------- T4
# H1 : la corrélation partielle, aux deux tirages, aux deux niveaux de W.
s = H1["seuils_de_l_amendement_1"]
g0 = H1["graine_0_mesure_non_un_verdict"]
g1 = H1["graine_1_replication"]
L = ["| | graine 0 | graine 1 (réplication) |", "|---|---:|---:|",
     f"| ρ partiel, W et Δ par grappe | **{n(g0['rho_partiel'])}** "
     f"| **{n(g1['rho_partiel'])}** |",
     f"| ρ partiel, W par tissu (niveau non conforme, publié) "
     f"| {n(g0['rho_partiel_W_par_tissu'])} | {n(g1['rho_partiel_W_par_tissu'])} |",
     f"| Écart entre les deux niveaux de W | {n(g0['ecart_entre_les_deux_niveaux_de_W'])} "
     f"| {n(g1['ecart_entre_les_deux_niveaux_de_W'])} |",
     f"| ρ brut, tailles confondues | {n(g0['rho_brut_tailles_confondues'])} "
     f"| {n(g1['rho_brut_tailles_confondues'])} |",
     f"| ρ entre la taille k et Δ | {n(g0['rho_taille_contre_delta'])} "
     f"| {n(g1['rho_taille_contre_delta'])} |",
     f"| p de permutation (bilatéral) | {sci('p_permutation_g0', g0['p_permutation'])} "
     f"| {sci('p_permutation_g1', g1['p_permutation'])} |",
     f"| Permutations | {mil(g0['n_permutations'])} | {mil(g1['n_permutations'])} |",
     f"| Listes retenues | {n(g0['n_listes_retenues'], 0)} | {n(g1['n_listes_retenues'], 0)} |",
     f"| Statut | **mesure, pas verdict** | **{g1['verdict']}** |",
     "", f"Seuils de l'amendement 1, fixés le {s['fixes_le']} (vrai du second "
             f"tirage ; le premier était déjà mesuré) : atteinte si "
         f"{s['atteinte']}, rejetée si {s['rejetee']}, indéterminée entre les deux.",
     "", f"**Le chiffre de la graine 0 n'est pas un verdict, et le pré-enregistrement "
         f"le dit avant le résultat.** {g0['statut']}",
     "", f"**Et le verdict de la réplication ne confirme pas l'hypothèse.** "
         f"{g1['portee']} L'écart entre les deux ρ vaut "
         f"{n(H1['ecart_entre_les_deux_rho'])}.",
     "", f"Le p de permutation vaut son plancher aux deux tirages : "
         f"« {g0['convention_p']} ». La version précédente publiait `0.0`, un zéro "
         f"qu'aucun tirage de permutation ne peut produire.",
     "", f"La définition exacte de ce qui est corrélé : « {H1['definition']} »",
     "", f"**La corrélation brute, tailles confondues, est bien plus basse que la "
         f"corrélation partielle** : sans contrôle de la taille, `W` seul prédit mal. "
         f"C'est `Δ` qui croît d'abord avec k, et le ρ de la ligne correspondante le "
         f"chiffre."]
if WG:
    L += ["", f"Le `W` par grappe des listes de calibration n'était persisté nulle "
              f"part : il est régénéré depuis la graine par un script dont la garde "
              f"« {WG['garde']} », à la tolérance `{WG['tolerance_de_reproduction']}`. "
              f"Pire écart de reproduction constaté : "
              f"{n(WG['tirages']['0']['pire_ecart_de_reproduction'], 1)} pour la graine 0, "
              f"{n(WG['tirages']['1']['pire_ecart_de_reproduction'], 1)} pour la graine 1."]
S.append(("H1, la corrélation entre la structure W et l'artefact Δ", L))

# --------------------------------------------------------------------- T5
# H2 : rendu seulement quand l'agrégat existe. Sinon, tableau d'attente.
if H2 is None:
    attente = sorted(p.name for p in CKPT.glob("H2_*.json")) if CKPT.exists() else []
    DERIVES["n_unites_H2_deja_sur_disque"] = len(attente)
    S.append(("H2, en attente du calcul", [
        "| | |", "|---|---|",
        "| Fichier attendu | `results/gtex/signatures04_H2.json` |",
        "| État | **absent : la phase est en cours de calcul** |",
        f"| Unités déjà sur disque | {len(attente)} |",
        "", "**Aucune valeur partielle n'est rendue ici.** Le verdict de H2 est rendu "
            "signature par signature, mais la phase n'est pas terminée et les unités "
            "déjà calculées sont celles que l'ordre de passage a servies en premier. "
            "En publier les Δ reviendrait à choisir un sous-ensemble après l'avoir vu. "
            "Le tableau se remplira sans que cette section change, dès que l'agrégat "
            "existera.",
        "", "Ce que le tableau contiendra, puisque les seuils sont pré-enregistrés : "
            "pour chaque signature, son Δ, la médiane et l'écart-type des Δ de ses "
            "listes appariées, la bande 5–95 %, le nombre de listes appariées "
            "réellement obtenues et de candidates tirées, et le verdict — atteinte si "
            "le Δ est dans la bande **et** à moins de 1,5 écart-type de la médiane, "
            "rejetée si les deux échouent, indéterminée sinon.",
    ]))
else:
    s2 = H2["seuils"]
    L = ["| Signature | k | W | Δ signature | Médiane appariées | Bande 5–95 % "
         "| Écart-type | Dans la bande ? | Dans la marge ? | Appariées utilisables "
         "| Candidates tirées | Verdict |",
         "|---|---:|---:|---:|---:|---|---:|---|---|---:|---:|---|"]
    for x in H2["signatures"]:
        if "delta_signature" not in x:
            L.append(f"| {x['nom']} | {n(x['k'], 0)} | {n(x['W'])} | — | — | — | — | — | — "
                     f"| {x.get('n_appariees_utilisables', 0)} "
                     f"| {mil(x.get('n_listes_candidates_tirees', 0))} "
                     f"| **{x['verdict']}** : {x.get('motif', '')} |")
            continue
        bande = (f"[{n(x['q05_appariees'])} ; {n(x['q95_appariees'])}]"
                 if "q05_appariees" in x else "—")
        L.append(f"| {x['nom']} | {n(x['k'], 0)} | {n(x['W'])} "
                 f"| {n(x['delta_signature'])} "
                 f"| {n(x.get('mediane_appariees', float('nan')))} | {bande} "
                 f"| {n(x.get('ecart_type_appariees', float('nan')))} "
                 f"| {oui(x.get('dans_la_bande_5_95'))} "
                 f"| {oui(x.get('dans_la_marge_1_5_sd'))} "
                 f"| {n(x['n_appariees_utilisables'], 0)} "
                 f"| {mil(x['n_listes_candidates_tirees'])} "
                 f"| **{x['verdict']}** |")
    L += ["", f"Seuils de l'amendement 1, fixés le {s2['fixes_le']} : au moins "
              f"{n(s2['n_appariees_min'], 0)} listes appariées, tolérance de ±"
              f"{n(s2['tolerance_k'], 1)} sur k, bande de W de ±{n(s2['bande_W'], 2)}, marge de "
              f"{n(s2['facteur_sd'], 1)} écart-type, graine {n(s2['graine_appariees'], 0)}.",
          "", f"**{H2['avertissement']}.**",
          "", f"**Les listes appariées ne sont pas « au hasard » au sens du brief** : "
              f"{H2['nature_des_listes_appariees']}",
          "", "**Ce texte, écrit par le script de calcul, est inexact sur deux points** "
              "relevés en relecture. Les candidates sont moitié uniformes, moitié à "
              "structure forcée. Et la valeur citée est un maximum par tissu, comparé à "
              "des bandes par grappe : à cette aune, cinq signatures sont hors "
              "d'atteinte d'un tirage uniforme, une sixième est à la limite."]

    # Obligation C2.2 : la clause de marge est-elle inerte dans la branche de rejet ?
    # Elle l'est du côté où la bande empirique s'étend au-delà de 1,5 écart-type.
    vb = []
    for x in H2["signatures"]:
        if "q05_appariees" not in x:
            continue
        m, sd = x["mediane_appariees"], x["ecart_type_appariees"]
        vb.append({"nom": x["nom"],
                   "bord_bas_en_ecarts_types": (m - x["q05_appariees"]) / sd,
                   "bord_haut_en_ecarts_types": (x["q95_appariees"] - m) / sd,
                   "seuil_bas_de_rejet": min(x["q05_appariees"],
                                             m - s2["facteur_sd"] * sd),
                   "seuil_haut_de_rejet": max(x["q95_appariees"],
                                              m + s2["facteur_sd"] * sd),
                   "rang_parmi_les_appariees": int(sum(
                       d < x["delta_signature"] for d in x["deltas_appariees"])),
                   "sous_la_mediane": x["delta_signature"] < m})
    DERIVES["h2_verification_c22"] = vb
    DERIVES["h2_n_marge_active_en_bas"] = sum(
        v["bord_bas_en_ecarts_types"] < s2["facteur_sd"] for v in vb)
    DERIVES["h2_n_marge_active_en_haut"] = sum(
        v["bord_haut_en_ecarts_types"] < s2["facteur_sd"] for v in vb)
    DERIVES["h2_n_sous_la_mediane"] = sum(v["sous_la_mediane"] for v in vb)
    DERIVES["h2_n_jugees"] = len(vb)
    DERIVES["h2_n_seuil_bas_negatif"] = sum(v["seuil_bas_de_rejet"] <= 0 for v in vb)
    for lib in ("atteinte", "rejetee", "indeterminee"):
        DERIVES[f"h2_n_{lib}"] = sum(x["verdict"] == lib for x in H2["signatures"])
    L += ["", "**Ce que la règle pouvait rejeter — vérification exigée par la "
              "correction 2 (C2.2), hors verdict.** Un Δ n'est rejeté qu'en dehors "
              "de l'intervalle des deux dernières colonnes.", "",
          "| Signature | Bord bas de la bande, en écarts-types | Bord haut, en "
          "écarts-types | Appariées de Δ inférieur | Rejet au-dessous de | Rejet "
          "au-dessus de |", "|---|---:|---:|---:|---:|---:|"]
    L += [f"| {v['nom']} | {n(v['bord_bas_en_ecarts_types'], 2)} "
          f"| {n(v['bord_haut_en_ecarts_types'], 2)} "
          f"| {n(v['rang_parmi_les_appariees'], 0)} | {n(v['seuil_bas_de_rejet'])} "
          f"| {n(v['seuil_haut_de_rejet'])} |" for v in vb]

    # Lecture post hoc, hors verdict : taille de l'écart que la règle laisse passer,
    # penchant d'ensemble, et dispersion de Delta à W et k fixés.
    ph = []
    for x in H2["signatures"]:
        if "q05_appariees" not in x:
            continue
        m = x["mediane_appariees"]
        v = next(v for v in vb if v["nom"] == x["nom"])
        ph.append({"nom": x["nom"],
                   "rapport_a_la_mediane": x["delta_signature"] / m,
                   "rejet_bas_sur_mediane": v["seuil_bas_de_rejet"] / m,
                   "rejet_haut_sur_mediane": v["seuil_haut_de_rejet"] / m,
                   "q95_sur_q05": x["q95_appariees"] / x["q05_appariees"]})
    DERIVES["h2_lecture_post_hoc"] = ph
    for cle in ("rapport_a_la_mediane", "rejet_bas_sur_mediane",
                "rejet_haut_sur_mediane", "q95_sur_q05"):
        DERIVES[f"h2_min_{cle}"] = min(v[cle] for v in ph)
        DERIVES[f"h2_max_{cle}"] = max(v[cle] for v in ph)
    rang = float(np.mean([v["rang_parmi_les_appariees"] / x["n_appariees_utilisables"]
                          for v, x in zip(vb, [x for x in H2["signatures"]
                                               if "q05_appariees" in x])]))
    DERIVES["h2_rang_moyen"] = rang
    L += ["", "**Lecture post hoc, hors verdict.** Tout est rapporté à la médiane des "
              "listes appariées de la même signature.", "",
          "| Signature | Δ signature / médiane | Rejet au-dessous de | Rejet au-dessus "
          "de | 95ᵉ / 5ᵉ centile des appariées |", "|---|---:|---:|---:|---:|"]
    L += [f"| {v['nom']} | {n(v['rapport_a_la_mediane'], 2)} "
          f"| {n(v['rejet_bas_sur_mediane'], 2)} | {n(v['rejet_haut_sur_mediane'], 2)} "
          f"| {n(v['q95_sur_q05'], 1)} |" for v in ph]
    L += ["", f"Signatures sous la médiane de leurs appariées : "
              f"{DERIVES['h2_n_sous_la_mediane']} sur {len(vb)}. Rang moyen parmi les "
              f"appariées : {n(rang, 2)} (0,50 attendu sans penchant)."]
    S.append(("H2, les signatures publiées comparées à des listes de structure "
              "appariée", L))

# --------------------------------------------------------------------- T6
s3 = H3["seuils"]
L = ["| Signature | k | W par grappe | W par tissu | 95ᵉ centile interpolé "
     "| Au-dessus ? | Jugeable ? |", "|---|---:|---:|---:|---:|---|---|"]
for x in H3["signatures"]:
    seuil = n(x["seuil_q95_interpole"]) if x["seuil_q95_interpole"] else "—"
    au = "—" if x["au_dessus_du_q95"] is None else oui(x["au_dessus_du_q95"])
    L.append(f"| {x['nom']} | {n(x['k'], 0)} | {n(x['W_median_par_grappe'])} "
             f"| {n(x['W_median_par_tissu'])} | {seuil} | {au} "
             f"| {oui(x['jugeable'])} |")
for x in H3["repere_non_aveugle"]:
    L.append(f"| **{x['nom']}** (repère non aveugle, **hors décompte**) | {n(x['k'], 0)} "
             f"| {n(x['W_median_par_grappe'])} | {n(x['W_median_par_tissu'])} "
             f"| {n(x['seuil_q95_interpole'])} | {oui(x['au_dessus_du_q95'])} "
             f"| {oui(x['jugeable'])} |")
L += ["", f"**Verdict : {H3['verdict']}.** {n(H3['n_au_dessus_du_q95'], 0)} signatures sur "
          f"{n(H3['n_signatures_testees'], 0)} jugeables dépassent le "
          f"{int(s3['quantile'] * 100)}ᵉ centile de `W` des listes uniformes de même "
          f"taille, règle « {s3['regle']} », p binomial "
          f"{sci('p_binomial_h3', H3['p_binomial'])}. "
          f"{n(H3['n_signatures_non_jugeables'], 0)} signatures sont **non jugeables** et "
          f"comptées comme telles.",
      "", f"**Un défaut de mes propres règles, et il n'est pas rattrapé après coup** : "
          f"« {H3['defaut_de_mes_propres_regles']} »"]
for x in H3["signatures_non_jugeables"]:
    L.append(f"- `{x['nom']}` : {x['motif']}")
# Non-indépendance des signatures, mesurée plutôt qu'affirmée.
if PROV:
    retenues = {x["nom"] for x in H3["signatures"]}
    juges = {x["nom"] for x in H3["signatures"] if x["jugeable"]}
    genes = {x["nom"]: set(x["genes"]) for x in PROV["signatures"]
             if x["nom"] in retenues and x.get("genes")}
    inclusions = [(a, b) for a in genes for b in genes
                  if a != b and genes[a] <= genes[b]]
    maximaux = [a for a in genes
                if not any(a != b and genes[a] <= genes[b] for b in genes)]
    max_juges = [a for a in maximaux if a in juges]
    DERIVES["n_inclusions_strictes_entre_signatures_retenues"] = len(inclusions)
    DERIVES["n_signatures_maximales_parmi_les_retenues"] = len(maximaux)
    DERIVES["n_signatures_maximales_parmi_les_jugeables"] = len(max_juges)
    L += ["", f"**Le test binomial suppose les signatures indépendantes, et elles ne le "
              f"sont pas.** Sur les compositions MSigDB telles que téléchargées, "
              f"{len(inclusions)} relations d'inclusion stricte existent entre "
              f"signatures retenues : "
              + " ; ".join(f"`{a}` ⊂ `{b}`" for a, b in sorted(inclusions)) + ".",
          "", f"Le nombre d'unités réellement indépendantes est donc au plus le nombre "
              f"de jeux qu'aucun autre ne contient : "
              f"**{len(maximaux)} sur {len(genes)}** parmi les signatures retenues, "
              f"**{len(max_juges)} sur {len(juges)}** parmi les jugeables. Le p "
              f"binomial est à lire comme **anticonservateur** ; le compte brut, lui, "
              f"est publié dans tous les cas. L'inclusion est calculée sur les "
              f"compositions MSigDB, avant restriction à l'univers GTEx : c'est la "
              f"borne la plus défavorable à l'argument d'indépendance, donc celle qu'il "
              f"faut citer."]
S.append(("H3, les signatures publiées occupent-elles la queue haute de W ?", L))

# --------------------------------------------------------------------- T7
if H4 is None:
    attente = sorted(p.name for p in CKPT.glob("H4_*.json")) if CKPT.exists() else []
    DERIVES["n_unites_H4_deja_sur_disque"] = len(attente)
    S.append(("H4, en attente du calcul", [
        "| | |", "|---|---|",
        "| Fichier attendu | `results/gtex/signatures04_H4.json` |",
        "| État | **absent : la phase est en cours de calcul** |",
        f"| Unités déjà sur disque | {len(attente)} |",
        "", "**Les D_A et D_B des unités déjà calculées existent sur disque et ne sont "
            "délibérément pas rendus ici.** La règle de l'amendement 1 est « rejetée si "
            "une seule liste a D_B >= 1 », et elle porte sur l'ensemble des signatures : "
            "un verdict lu sur les premières servies serait un verdict choisi par "
            "l'ordre de passage. Le contrôle de puissance a la même portée — si D_A "
            "médian ne dépasse pas 2, H4 est déclarée indéterminée par manque de "
            "puissance quoi que vaille D_B, et cette médiane n'a de sens que sur la "
            "collection entière.",
        "", "Ce que le tableau contiendra : par signature, D_A sous la pondération de "
            "scanpy, D_B sous la pondération corrigée, le nombre de tissus privés de "
            "nul apparié ; puis les médianes et les totaux, le contrôle de puissance, "
            "et le verdict.",
    ]))
else:
    s4 = H4["seuils"]
    L = ["| Signature | k | D_A (scanpy) | D_B (corrigée) | Tissus utilisés "
         "| Tissus sans nul apparié |", "|---|---:|---:|---:|---:|---:|"]
    for x in H4["signatures"]:
        L.append(f"| {x['nom']} | {n(x['k'], 0)} | {n(x['D_A_scanpy_bin'], 0)} "
                 f"| {n(x['D_B_pr4373_gene'], 0)} | {n(x['n_tissus_utilises'], 0)} "
                 f"| {n(x['n_tissus_sans_nul_apparie'], 0)} |")
    L += [f"| **médiane** | — | {n(H4['D_A_median'], 1)} | {n(H4['D_B_median'], 1)} "
          f"| — | — |",
          f"| **total** | — | {n(H4['D_A_total'], 0)} | {n(H4['D_B_total'], 0)} | — | — |",
          "", f"**Verdict : {H4['verdict']}.** {H4['motif']}",
          "", f"Seuils de l'amendement 1, fixés le {s4['fixes_le']} : tolérance "
              f"{s4['tolerance']}, contrôle de puissance « "
              f"{s4['controle_de_puissance']} ». D_A est le **contrôle positif** : "
              f"sans discordance détectée sous la pondération fautive, un D_B nul ne "
              f"démontrerait rien."]

    # Décomposition POST HOC des discordances : bascules franches, ou p voisines
    # de part et d'autre de 0,05 ? Aucun verdict n'en dépend.
    paires = {w: [(s["nom"], l["slug"], l[f"{w}__p_apparie"], l[f"{w}__p_uniforme"])
                  for s in H4["signatures"] for l in s["par_tissu"]]
              for w in ("A_scanpy_bin", "B_pr4373_gene")}
    deco = {}
    for w, pp in paires.items():
        disc = [x for x in pp if (x[2] < 0.05) != (x[3] < 0.05)]
        ec = sorted(abs(x[2] - x[3]) for x in disc)
        deco[w] = {
            "n_comparaisons": len(pp), "n_discordances": len(disc),
            "n_significatif_apparie_seul": sum(x[2] < 0.05 for x in disc),
            "n_significatif_uniforme_seul": sum(x[3] < 0.05 for x in disc),
            "ecart_p_median_des_discordances": float(np.median(ec)),
            "ecart_p_max_des_discordances": float(ec[-1]),
            "ecart_p_median_toutes_comparaisons": float(
                np.median([abs(x[2] - x[3]) for x in pp])),
            "p_min_des_discordances": min(min(x[2:]) for x in disc),
            "p_max_des_discordances": max(max(x[2:]) for x in disc)}
    disc_b = sorted((x for x in paires["B_pr4373_gene"]
                     if (x[2] < 0.05) != (x[3] < 0.05)), key=lambda x: (x[0], x[1]))
    if deco["B_pr4373_gene"]["n_discordances"] != H4["D_B_total"] or \
            deco["A_scanpy_bin"]["n_discordances"] != H4["D_A_total"]:
        sys.exit("ARRÊT : la décomposition ne retrouve pas les totaux de H4.")
    DERIVES["decomposition_h4"] = deco
    DERIVES["discordances_residuelles_h4"] = [
        dict(zip(("signature", "tissu", "p_apparie", "p_uniforme"), x)) for x in disc_b]
    da, db = deco["A_scanpy_bin"], deco["B_pr4373_gene"]
    L += ["", "**Décomposition des discordances — lecture post hoc, hors verdict.**", "",
          "| | Pondération scanpy | Pondération corrigée |", "|---|---:|---:|"]
    for lib, cle, f in (
            ("Comparaisons signature × tissu", "n_comparaisons", ent),
            ("Discordances", "n_discordances", ent),
            ("dont significatives sous le nul apparié seul",
             "n_significatif_apparie_seul", ent),
            ("dont significatives sous le nul uniforme seul",
             "n_significatif_uniforme_seul", ent),
            ("Écart médian entre les deux p, discordances seules",
             "ecart_p_median_des_discordances", n),
            ("Écart maximal entre les deux p, discordances seules",
             "ecart_p_max_des_discordances", n),
            ("Écart médian entre les deux p, toutes comparaisons",
             "ecart_p_median_toutes_comparaisons", n)):
        L.append(f"| {lib} | {f(da[cle])} | {f(db[cle])} |")
    L += ["", "Les discordances qui subsistent sous la pondération corrigée, une par "
              "une :", "", "| Signature | Tissu | p apparié | p uniforme |",
          "|---|---|---:|---:|"]
    L += [f"| {a} | `{b}` | {n(pa)} | {n(pu)} |" for a, b, pa, pu in disc_b]
    S.append(("H4, le choix du nul sous la pondération corrigée", L))

# --------------------------------------------------------------------- T8, T9
# Complements de l'amendement 2 : descriptifs, sans verdict.
CP = lire(OUT / "complements04.json")
if CP is None or any("incomplet" in v for v in CP.values() if isinstance(v, dict)):
    raise SystemExit("ARRÊT : complements04.json absent ou incomplet.")
ex = {x["nom"]: x for x in CP["h2_taille_exacte"]["signatures"]}
L = ["| Signature | k | Δ par grappe | IC 95 % par grappe | IC 95 % par tissu "
     "| Tissus où le nul de scanpy est décalé vers le haut | Δ / médiane à taille exacte "
     "| Règle de H2 à taille exacte |", "|---|---:|---:|---|---|---:|---:|---|"]
for x in CP["delta_signatures"]:
    e = ex[x["nom"]]
    b = [f"[{n(x[c][0])} ; {n(x[c][1])}]" for c in ("ic95_par_grappe", "ic95_par_tissu")]
    L.append(f"| {x['nom']} | {n(e['k'], 0)} | {n(x['delta_par_grappe'])} | {b[0]} | {b[1]} "
             f"| {n(x['n_tissus_decalage_A_positif'], 0)} sur {n(x['n_tissus'], 0)} "
             f"| {n(e['rapport_a_la_mediane'])} | {e['resultat_de_la_regle']} |")
c2 = DERIVES["complements"] = {
    "n_h2_exact_atteinte": sum(e["resultat_de_la_regle"] == "atteinte" for e in ex.values()),
    "min_rapport_exact": min(e["rapport_a_la_mediane"] for e in ex.values()),
    "max_rapport_exact": max(e["rapport_a_la_mediane"] for e in ex.values()),
    "n_ic_grappe_excluant_zero": sum(x["ic95_par_grappe"][0] > 0
                                     for x in CP["delta_signatures"]),
    "n_signatures_decalees_vers_le_bas": sum(
        2 * x["n_tissus_decalage_A_positif"] < x["n_tissus"] for x in CP["delta_signatures"])}
rk = CP["rho_decalage_de_k_contre_rapport"]
L += ["", f"Quarante appariées par signature, toutes à la taille exacte. Signatures sous la "
          f"médiane de leurs appariées : {n(CP['h2_taille_exacte']['n_sous_la_mediane'], 0)} sur "
          f"{len(ex)}. Dans le calcul d'origine, l'écart de taille des appariées et la position "
          f"de la signature étaient liés : ρ = {n(rk['rho'], 2)} sur {n(rk['n'], 0)} signatures."]
S.append(("complément à H2 : intervalles des Δ, et appariées de taille exacte", L))

blocs = (("13 signatures publiées", CP["h4_publiees"]),
         ("13 listes uniformes", CP["h4_uniforme"]),
         ("13 listes de structure voisine", CP["h4_appariee"]))
L = ["| | " + " | ".join(b[0] for b in blocs) + " |", "|---|---:|---:|---:|"]
def ligne(lib, f):
    L.append(f"| {lib} | " + " | ".join(f(b) for _, b in blocs) + " |")
ligne("Comparaisons", lambda b: str(b["n_comparaisons"]))
ligne("Désaccords, scanpy → corrigée",
      lambda b: f"{n(b['A']['D_total'], 0)} → **{n(b['B']['D_total'], 0)}**")
ligne("Listes avec au moins un désaccord, scanpy → corrigée",
      lambda b: f"{n(b['A']['n_listes_avec_discordance'], 0)} → {n(b['B']['n_listes_avec_discordance'], 0)}")
for b_ in blocs:
    b_[1]["_r"] = b_[1]["B"]["D_total"] / b_[1]["A"]["D_total"]
ligne("Rapport", lambda b: n(b["_r"]))
for lib, c in (("tissu", "ic95_par_tissu"), ("grappe", "ic95_par_grappe"),
               ("liste", "ic95_par_liste")):
    ligne(f"IC 95 % du rapport, par {lib}",
          lambda b: f"[{n(b[c]['rapport_B_sur_A'][0])} ; {n(b[c]['rapport_B_sur_A'][1])}]")
ligne("Désaccords **après FDR**, scanpy → corrigée",
      lambda b: f"{n(b['A']['D_total_sur_q'], 0)} → **{n(b['B']['D_total_sur_q'], 0)}**")
ligne("Écart médian entre les deux p d'un désaccord, corrigée",
      lambda b: n(b["B"]["ecart_median_des_discordances"]))
ligne("Écart maximal, corrigée", lambda b: n(b["B"]["ecart_max_des_discordances"]))
ligne("p apparié plus grand / plus petit que p uniforme, corrigée",
      lambda b: f"{n(b['B']['n_p_apparie_plus_grand'], 0)} / {n(b['B']['n_p_apparie_plus_petit'], 0)}")
UN = OUT / "complements04_par_unite"
if UN.exists() and len(list(UN.glob("h4_*.json"))) == 26:
    res_ = []
    for f in sorted(UN.glob("h4_*.json")):
        u = lire(f)
        res_ += [{"sorte": u["sorte"], "liste": u["nom"], "tissu": t["slug"],
                  "p_apparie": t["B_pr4373_gene__p_apparie"],
                  "p_uniforme": t["B_pr4373_gene__p_uniforme"]} for t in u["par_tissu"]
                 if (t["B_pr4373_gene__p_apparie"] < .05) != (t["B_pr4373_gene__p_uniforme"] < .05)]
    (OUT / "complements04_residus.json").write_text(
        json.dumps(res_, indent=1, ensure_ascii=False), encoding="utf-8")
res_ = lire(OUT / "complements04_residus.json")
al = [CP["h4_uniforme"], CP["h4_appariee"]]
if res_ is None or len(res_) != sum(b["B"]["D_total"] for b in al):
    raise SystemExit("ARRÊT : désaccords résiduels des listes aléatoires absents ou incomplets.")
c2.update({"D_A_aleatoires": sum(b["A"]["D_total"] for b in al),
           "D_B_aleatoires": len(res_),
           "n_comparaisons_aleatoires": sum(b["n_comparaisons"] for b in al),
           "n_listes_aleatoires": sum(b["n_listes"] for b in al),
           "n_listes_aleatoires_avec_D_B": sum(b["B"]["n_listes_avec_discordance"] for b in al),
           "rapports": [b["_r"] for _, b in blocs]})
for _, b in blocs:
    del b["_r"]
L += ["", f"Au total, sur les listes aléatoires : {n(c2['D_A_aleatoires'], 0)} désaccords sous "
          f"scanpy, {n(c2['D_B_aleatoires'], 0)} sous la pondération corrigée, pour "
          f"{mil(c2['n_comparaisons_aleatoires'])} comparaisons. Les "
          f"{n(c2['D_B_aleatoires'], 0)} qui restent, chaque liste étant nommée d'après la "
          f"signature dont elle a la taille :", "",
      "| Sorte | Liste | Tissu | p apparié | p uniforme |", "|---|---|---|---:|---:|"]
L += [f"| {x['sorte']} | {x['liste']} | `{x['tissu']}` | {n(x['p_apparie'])} "
      f"| {n(x['p_uniforme'])} |" for x in sorted(
          res_, key=lambda x: (x["sorte"] != "uniforme", x["liste"], x["tissu"]))]
S.append(("complément à H4 : listes aléatoires, intervalles et FDR", L))

out = ["<!-- Généré par scripts/tables04.py. Ne pas éditer à la main. -->\n"]
for i, (titre, lignes) in enumerate(S, 1):
    out.append(f"### Tableau {n(i, 0)} — {titre}\n")
    out.extend(lignes)
    out.append("")
(OUT / "tables04.md").write_text("\n".join(out) + "\n", encoding="utf-8")
(OUT / "derives_tables04.json").write_text(
    json.dumps({"nature": "quantités dérivées affichées par les tableaux du rapport "
                          "04 ; persistées pour que la prose n'en recalcule aucune",
                "produit_par": "scripts/tables04.py", **DERIVES},
               indent=2, ensure_ascii=False), encoding="utf-8")
manquants = [nom for nom, obj in (("H2", H2), ("H4", H4)) if obj is None]
print(f"results/gtex/tables04.md ({len(S)} tableaux, "
      f"{len(DERIVES)} quantités dérivées persistées)")
if manquants:
    print(f"ATTENTE : {', '.join(manquants)} rendu(s) en tableau d'attente, "
          f"agrégat absent. Aucune valeur partielle n'a été écrite.")

# Rattache chaque nombre affiché à sa clé, et ARRÊTE si l'un d'eux ne s'y rattache pas :
# une quantité dérivée qu'on affiche doit être persistée, pas seulement calculée dans une
# f-string. C'est ce registre que verifie_rapport04.py recontrôle, clé par clé.
provenance.ecris_manifeste(REGISTRE, OUT, OUT / "tables04.md",
                           "manifeste_nombres04.json", "04")
