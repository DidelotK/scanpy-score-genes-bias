"""Assemble rapport-08-usages-publies.md depuis rapport-08-source.md.

Meme dispositif que le rapport 07 : le generateur RECOIT le chemin de la cle
(`{{U.recensement.scanpy.hitCount|n}}`) au lieu de le faire chercher apres coup.

Fichier : U usages08.
Formats : n entier, 1..5 decimales, %0..%2 pourcentage, s chaine declaree.
Un nombre tape a la main hors AUTORISES fait echouer, comme une cle absente.
`--test` : introduit des fautes et exige qu'elles soient toutes refusees.
"""
import json
import re
import sys
from pathlib import Path

R = Path(__file__).resolve().parent.parent
F = {"U": json.loads((R / "results" / "usages08.json").read_text(encoding="utf-8"))}

# Numeros d'analyse, de section et de rapport : rien de mesure, et rien qui
# vienne de l'API. Chaque entree porte son motif.
AUTORISES = {
    "08", "07", "01",          # numeros d'analyse et de rapport cites
    "1", "2", "3", "4", "5", "6", "7",   # numeros de section
    "4373", "3845",            # la PR et le ticket, cites par le depot
}


def fr(x, f):
    if f == "s":
        if not isinstance(x, str):
            raise ValueError(f"{x!r} n'est pas une chaine")
        return x
    if f == "n":
        if x != int(x):
            raise ValueError(f"{x} n'est pas entier")
        return f"{int(x):,}".replace(",", " ")
    if f[0] == "%":
        return f"{100 * x:.{int(f[1:])}f}".replace(".", ",") + " %"
    return f"{x:.{int(f)}f}".replace(".", ",").replace("-", "−")


# Libelles des lignes du recensement. Les CHAINES de requete viennent du
# fichier de resultats, pas d'ici : c'est ce qui a ete reellement envoye.
LIGNES = [
    ("score_genes", "`scanpy`, la chaine seule"),
    ("score_genes_et_scanpy", "`scanpy`, **compte primaire**"),
    ("score_genes_cell_cycle", "`scanpy`, cycle cellulaire, chaine seule"),
    ("score_genes_cell_cycle_et_scanpy", "`scanpy`, cycle cellulaire"),
    ("scanpy", "le denominateur"),
    ("AddModuleScore", "`Seurat`, chaine seule"),
    ("AddModuleScore_et_Seurat", "`Seurat`, equivalent de `score_genes`"),
    ("CellCycleScoring", "`Seurat`, cycle cellulaire"),
    ("AUCell", "sans temoins"),
    ("UCell", "sans temoins"),
    ("singscore", "sans temoins"),
]


def table_recensement():
    lig = ["| Requête envoyée | Ce que c'est | Documents |", "|---|---|---:|"]
    vus = set()
    for cle, quoi in LIGNES:
        d = F["U"]["recensement"][cle]
        vus.add(cle)
        lig.append(f"| `{d['requete']}` | {quoi} | {fr(d['hitCount'], 'n')} |")
    oubliees = sorted(set(F["U"]["recensement"]) - vus)
    if oubliees:
        raise ValueError(f"requetes executees mais absentes du tableau : "
                         f"{oubliees} ; le pre-enregistrement promet de les "
                         f"rapporter TOUTES")
    return "\n".join(lig)


def table_annees():
    c = F["U"]["par_annee"]["comptes"]
    lig = ["| Année | Documents |", "|---|---:|"]
    for an in sorted(c):
        lig.append(f"| {an} | {fr(c[an], 'n')} |")
    return "\n".join(lig)


def rend(src):
    nu = re.sub(r"```.*?```|`[^`]*`|\]\([^)]*\)|\{\{.*?\}\}", " ", src, flags=re.S)
    libres = [m.group().strip() for m in re.finditer(
        r"(?<![\wÀ-ÿ])\d(?:[\d., ]*\d)?(?![\wÀ-ÿ])", nu)]
    intrus = sorted({x for x in libres if x not in AUTORISES})
    if intrus:
        raise ValueError(f"nombres tapes a la main : {intrus}")

    def val(m):
        if m[1] == "TABLE_RECENSEMENT":
            return table_recensement()
        if m[1] == "TABLE_ANNEES":
            return table_annees()
        cle, f = m[1].split("|")
        o = F[cle.split(".")[0]]
        for p in cle.split(".")[1:]:
            o = o[int(p)] if isinstance(o, list) else o[p]
        return fr(o, f)
    return re.sub(r"\{\{(.+?)\}\}", val, src)


src = (R / "rapport-08-source.md").read_text(encoding="utf-8")
out = rend(src)   # avant l'autotest : sinon une source deja refusee le fait reussir a vide
if "--test" in sys.argv:
    cas = [src + "\nIl reste 277 documents.",
           src + "\nSoit 20,8 fois plus.",
           src + "\n{{U.recensement.absent.hitCount|n}}",
           src + "\n{{U.derives.part_de_scanpy_citant_score_genes|n}}",
           src + "\n{{U.date|n}}",
           src + "\n{{U.recensement.scanpy.hitCount|s}}"]
    for c in cas:
        try:
            rend(c)
        except (ValueError, KeyError, TypeError):
            continue
        sys.exit(f"ECHEC : faute acceptee : {c.splitlines()[-1]}")
    print(f"{len(cas)} fautes sur {len(cas)} refusees")
(R / "rapport-08-usages-publies.md").write_text(out, encoding="utf-8", newline="\n")
print("ecrit :", len(re.findall(r"\{\{", src)), "valeurs inserees depuis les resultats")
