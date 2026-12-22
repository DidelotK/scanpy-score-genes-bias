"""Assemble rapport-06-cellules-uniques.md depuis rapport-06-source.md.

Aucun chiffre de resultat n'est tape dans la source : `{{V.S3.rapport|3}}` va
chercher la valeur dans son fichier. Un nombre ne peut donc pas etre faux,
seulement mal choisi : la cle ecrite dans la source dit laquelle c'est, et se
relit. Un nombre tape a la main hors AUTORISES fait echouer, comme une cle
absente.

Fichiers : V verdicts06, D derives06, I inventaire06, U unites06, C cout06,
           X controle_univers06, Y controle_s5_06, T structure06,
           Q verdicts05 (comparateur bulk).
Formats  : n entier, 1..6 decimales, %0..%2 pourcentage.

`--en` : version anglaise, report-06-en-source.md vers report-06-en.md. Elle doit
appeler exactement les memes cles que la source francaise, sinon arret.
`--test` : introduit des fautes et exige qu'elles soient toutes refusees.
"""
import json
import re
import sys
from pathlib import Path

R = Path(__file__).resolve().parent.parent
S6 = R / "results" / "sc06"
G = R / "results" / "gtex"
F = {
    "V": json.loads((S6 / "verdicts06.json").read_text(encoding="utf-8")),
    "D": json.loads((S6 / "derives06.json").read_text(encoding="utf-8")),
    "I": json.loads((S6 / "inventaire06.json").read_text(encoding="utf-8")),
    "U": json.loads((S6 / "unites06.json").read_text(encoding="utf-8")),
    "C": json.loads((S6 / "cout06.json").read_text(encoding="utf-8")),
    "X": json.loads((S6 / "controle_univers06.json").read_text(encoding="utf-8")),
    "T": json.loads((S6 / "structure06.json").read_text(encoding="utf-8")),
    "Y": json.loads((S6 / "controle_s5_06.json").read_text(encoding="utf-8")),
    "Q": json.loads((G / "verdicts05.json").read_text(encoding="utf-8")),
}
# Regles de QUESTION-06.md, dates, numeros d'analyse, de section et de version :
# rien de mesure. Toute autre valeur doit venir d'une cle.
AUTORISES = {
    "0,05", "0,5", "0,40", "0,75", "1,33", "1,5", "0,01", "0,02", "0,10",
    "95", "90", "95ᵉ", "0,005", "1,333",
    "01", "02", "03", "04", "05", "06", "07",
    # Numeros de section, d'analyse et de version. 12 et 13 ont ete RETIRES :
    # le rapport ne va pas au-dela du § 11, et les autoriser laissait passer un
    # nombre invente, ce que l'autotest a montre.
    "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11",
    "20", "21", "22", "24", "25", "30", "40", "49", "50", "60", "80", "100",
    "124", "250", "500", "1 000", "1 500", "2 000", "3 000", "5 000", "10 000",
    "2026", "2025", "2026.2", "3845", "4373", "7.1.0",
    "11", "65",                     # etendue d'age, de l'inventaire, citee telle quelle
    "15",                           # donneurs par tissu de Tabula Sapiens, source externe
    "4.0", "4,0",                   # nom de licence (CC BY 4.0), pas une mesure
}

EN = "--en" in sys.argv


def fr(x, f):
    if EN:
        if f == "n":
            if x != int(x):
                raise ValueError(f"{x} n'est pas entier")
            return f"{int(x):,}"
        if f[0] == "%":
            return f"{100 * x:.{int(f[1:])}f}%"
        return f"{x:.{int(f)}f}".replace("-", "−")
    if f == "n":
        if x != int(x):
            raise ValueError(f"{x} n'est pas entier")
        return f"{int(x):,}".replace(",", " ")
    if f[0] == "%":
        return f"{100 * x:.{int(f[1:])}f}".replace(".", ",") + " %"
    return f"{x:.{int(f)}f}".replace(".", ",").replace("-", "−")


def _trad(t, paires):
    if not EN:
        return t
    for a, b in paires:
        if a not in t:
            raise ValueError(f"libelle absent du tableau : {a}")
        t = t.replace(a, b)
    return t


def table_s1():
    """W des listes aleatoires, cellules uniques contre bulk, par taille."""
    # Les deux moities de la colonne "classes occupees". Celle du bulk vit dans
    # le controle de l'amendement 1 ; elle manquait, et son absence laissait
    # croire que le bulk occupe moins de classes, ce qui est faux.
    lig = ["| Taille de liste | `W` médian bulk | `W` médian cellules uniques "
           "| Écart | IC à 95 % de l'écart | Classes occupées par une liste aléatoire, bulk "
           "| idem, cellules uniques |",
           "|---:|---:|---:|---:|---:|---:|---:|"]
    for k in ("30", "60", "124", "250", "500"):
        s = F["V"]["S1"]["par_taille"][k]
        lig.append(
            f"| {k} | {fr(s['W_median_bulk'], '4')} | "
            f"{fr(s['W_median_sc_median_des_unites'], '4')} | "
            f"{fr(s['ecart_median'], '4')} | "
            f"[{fr(s['ic95'][0], '4')} ; {fr(s['ic95'][1], '4')}] | "
            f"{fr(F['X']['variantes']['A_convention_du_depot'][k]['classes_occupees_mediane'], '1')} | "
            f"{fr(s['classes_occupees_mediane_sc'], '1')} |")
    return _trad("\n".join(lig), [
        ("Taille de liste", "List size"), ("`W` médian bulk", "Median bulk `W`"),
        ("`W` médian cellules uniques", "Median single-cell `W`"),
        ("IC à 95 % de l'écart", "95% CI of the gap"), ("Écart", "Gap"),
        ("Classes occupées par une liste aléatoire, bulk",
         "Bins occupied by a random gene set, bulk"),
        ("idem, cellules uniques", "same, single cells")])


def table_decomposition():
    """Decomposition post hoc de l'ecart de W (amendement 1)."""
    # "A recalcule" et non "A" : cette colonne n'est PAS celle du tableau de S1.
    # Meme grandeur, autre tirage de listes, d'ou des ecarts de l'ordre de 0,001.
    lig = ["| Taille | A, convention du dépôt (recalculée) | B, convention alignée "
           "| C, + taille alignée | Cellules uniques | Part convention | "
           "Part taille | Reste |",
           "|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for k in ("30", "60", "124", "250", "500"):
        d = F["X"]["decomposition"][k]
        lig.append(
            f"| {k} | {fr(d['A_bulk_convention_du_depot'], '4')} | "
            f"{fr(d['B_convention_alignee'], '4')} | "
            f"{fr(d['C_convention_et_taille_alignees'], '4')} | "
            f"{fr(d['cellules_uniques'], '4')} | "
            f"{fr(d['part_convention_A_vers_B'], '4')} | "
            f"{fr(d['part_taille_B_vers_C'], '4')} | "
            f"{fr(d['reste_attribuable_au_regime_C_vers_sc'], '4')} |")
    return _trad("\n".join(lig), [
        ("Taille", "Size"),
        ("A, convention du dépôt (recalculée)", "A, repository convention (recomputed)"),
        ("B, convention alignée", "B, aligned convention"),
        ("C, + taille alignée", "C, + aligned size"),
        ("Cellules uniques", "Single cells"),
        ("Part convention", "Convention share"),
        ("Part taille", "Size share"), ("Reste", "Remainder")])


def table_unites():
    """Une ligne par unite : cellules, donneurs, taux de zeros, classes.

    Pas de colonne de desaccords : D_A et D_B comptent des unites PAR JEU DE
    GENES, ils ne se rangent donc pas dans un tableau par unite.
    """
    lig = ["| Type cellulaire | Cellules | Donneurs | Taux de zéros | "
           "Classes non vides |", "|---|---:|---:|---:|---:|"]
    for t in F["V"]["unites"]:
        u = F["T"]["unites"][t]
        lig.append(f"| {t} | {fr(u['n_cellules'], 'n')} | "
                   f"{fr(u['n_donneurs'], 'n')} | {fr(u['taux_de_zeros'], '%1')} | "
                   f"{fr(u['n_classes_non_vides'], 'n')} |")
    return _trad("\n".join(lig), [
        ("Type cellulaire", "Cell type"), ("Cellules", "Cells"),
        ("Donneurs", "Donors"), ("Taux de zéros", "Zero rate"),
        ("Classes non vides", "Non-empty bins")])


def table_univers():
    """Taille de l'univers de genes selon la regle de detection."""
    cles = [("min_3_cellules", "détecté dans ≥ 3 cellules", "detected in ≥ 3 cells"),
            ("min_1pct", "détecté dans ≥ 1 % des cellules **(règle retenue)**",
             "detected in ≥ 1% of cells **(rule used)**"),
            ("min_5pct", "détecté dans ≥ 5 % des cellules",
             "detected in ≥ 5% of cells"),
            ("min_20pct_regle_bulk",
             "détecté dans ≥ 20 % des cellules *(règle du bulk)*",
             "detected in ≥ 20% of cells *(bulk rule)*")]
    lig = ["| Règle de détection | Gènes retenus |", "|---|---:|"]
    for c, fra, ang in cles:
        v = F["I"]["univers_de_genes_par_regle"][c]["n_genes"]
        lig.append(f"| {ang if EN else fra} | {fr(v, 'n')} |")
    return _trad("\n".join(lig), [("Règle de détection", "Detection rule"),
                                  ("Gènes retenus", "Genes kept")])


def table_verdicts():
    """Les cinq hypotheses et leur verdict."""
    enonces = {
        "S1": ("l'écart structurel entre les deux pondérations est-il plus grand "
               "sur cellules uniques ?",
               "is the structural gap between the two weightings larger on "
               "single cells?"),
        "S2": ("le biais `Δ` du nul apparié est-il plus grand sur cellules "
               "uniques, à jeu de gènes égal ?",
               "is the matched-null bias `Δ` larger on single cells, for the "
               "same gene set?"),
        "S3": ("la correction divise-t-elle au moins par deux les désaccords "
               "entre nuls ?",
               "does the fix at least halve the disagreements between nulls?"),
        "S4": ("le nombre de classes occupées prédit-il le biais d'une unité à "
               "l'autre ?",
               "does the number of occupied bins predict the bias across units?"),
        "S5": ("`W` transfère-t-il d'un régime à l'autre ?",
               "does `W` transfer from one regime to the other?"),
    }
    trad_v = {"atteinte": "met", "rejetee": "rejected",
              "indeterminee": "inconclusive"}
    accent = {"atteinte": "atteinte", "rejetee": "rejetée",
              "indeterminee": "indéterminée"}
    lig = ["| | Question | Verdict |", "|---|---|---|"]
    for q in ("S1", "S2", "S3", "S4", "S5"):
        v = F["V"][q]["verdict"]
        lig.append(f"| **{q}** | {enonces[q][1] if EN else enonces[q][0]} | "
                   f"**{trad_v[v] if EN else accent[v]}** |")
    return "\n".join(lig)


TABLES = {"TABLE_S1": table_s1, "TABLE_DECOMPOSITION": table_decomposition,
          "TABLE_UNITES": table_unites, "TABLE_UNIVERS": table_univers,
          "TABLE_VERDICTS": table_verdicts}


def rend(src):
    nu = re.sub(r"```.*?```|`[^`]*`|\]\([^)]*\)|\{\{.*?\}\}", " ", src, flags=re.S)
    libres = [m.group().strip() for m in re.finditer(
        r"(?<![\wÀ-ÿ])\d(?:[\d., ]*\d)?ᵉ?(?![\wÀ-ÿ])", nu)]
    ok = ({re.sub(r"[ ](?=\d{3})", ",", a.replace(",", ".")) for a in AUTORISES}
          if EN else AUTORISES)
    intrus = sorted({x for x in libres if x not in ok})
    if intrus:
        raise ValueError(f"nombres tapes a la main : {intrus}")

    def val(m):
        if m[1] in TABLES:
            return TABLES[m[1]]()
        cle, f = m[1].split("|")
        o = F[cle.split(".")[0]]
        for p in (q.replace(",", ".") for q in cle.split(".")[1:]):
            o = o[int(p)] if isinstance(o, list) else o[p]
        return fr(o, f)
    return re.sub(r"\{\{(.+?)\}\}", val, src)


src = (R / "rapport-06-source.md").read_text(encoding="utf-8")
if EN:
    francais = src
    src = (R / "report-06-en-source.md").read_text(encoding="utf-8")
    a, b = (sorted(re.findall(r"\{\{.+?\}\}", s)) for s in (francais, src))
    if a != b:
        manque = sorted(set(a) ^ set(b))
        sys.exit("ARRET : les versions francaise et anglaise n'appellent pas les "
                 f"memes chiffres ; divergences : {manque[:8]}")
out = rend(src)   # avant l'autotest : sinon une source deja refusee le fait reussir a vide
if "--test" in sys.argv:
    cas = [src + "\nIl reste 87 jeux.", src + "\nUn rapport de 0,094.",
           src + "\n{{V.S3.absent|3}}", src + "\n{{V.S3.rapport|n}}",
           src + "\nSoit 12 %.", src + "\n{{V.S9.verdict|n}}"]
    for c in cas:
        try:
            rend(c)
        except (ValueError, KeyError):
            continue
        sys.exit(f"ECHEC : faute acceptee : {c.splitlines()[-1]}")
    print(f"{len(cas)} fautes sur {len(cas)} refusees")
(R / ("report-06-en.md" if EN else "rapport-06-cellules-uniques.md")).write_text(
    out, encoding="utf-8", newline="\n")
print("ecrit :", len(re.findall(r"\{\{", src)), "valeurs inserees depuis les resultats")
