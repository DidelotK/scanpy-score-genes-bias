"""Assemble rapport-07-structure-ne-predit-pas.md depuis rapport-07-source.md.

Aucun chiffre de resultat n'est tape dans la source : `{{R.H1.valeur|3}}` va
chercher la valeur a SA CLE. Le generateur recoit donc le chemin de la cle au
lieu de le faire deviner apres coup -- c'est la forme forte de la provenance,
celle d'`audit-scoring`, et non la recherche de candidats du module
`provenance.py`.

Fichiers : R regle07, V verdicts05.
Formats  : n entier, 1..5 decimales, %0..%2 pourcentage, s chaine declaree,
           c nombre d'elements a la cle, v verdict accentue.
Un nombre tape a la main hors AUTORISES fait echouer, comme une cle absente.
`--test` : introduit des fautes et exige qu'elles soient toutes refusees.
"""
import json
import re
import sys
from pathlib import Path

R = Path(__file__).resolve().parent.parent
G = R / "results" / "gtex"
F = {c: json.loads((G / f"{n}.json").read_text(encoding="utf-8")) for c, n in
     (("R", "regle07"), ("V", "verdicts05"))}

# Seuils pre-enregistres, numeros d'analyse et de section, reperes de lecture :
# rien de mesure. Chaque entree porte son motif.
AUTORISES = {
    "0,05",   # le seuil qui decide dans la litterature concernee
    "0,01",   # la marge qui definit une bascule marginale, section 3
    "0,04", "0,30",  # les deux p d'un exemple de lecture, section 3
    "0,5",    # pile ou face
    "0,70", "0,80", "0,50",  # seuils pre-enregistres de H1, H2 et H4
    "0",      # "au-dessus de 0", seuil de H3
    "95",     # niveau de confiance
    "2",      # "deux variables", "deux choses", "les deux"
    "5",      # les cinq parts du decoupage
    "07", "06", "05", "04", "03", "02", "01",  # numeros d'analyse et de rapport
    "1", "3", "4",  # numeros de section et d'hypothese
    "6", "7",  # sections 6 et 7
}


# Les trois verdicts sont stockes sans accent dans les fichiers de resultats.
# `v` les rend accentues pour un rapport qui en porte partout. La table est ici,
# et un verdict inconnu ARRETE le generateur : on n'affiche pas ce qu'on ne
# reconnait pas.
VERDICTS = {"atteinte": "atteinte", "rejetee": "rejetée",
            "indeterminee": "indéterminée"}


def fr(x, f):
    if f == "v":
        if x not in VERDICTS:
            raise ValueError(f"verdict inconnu : {x!r}")
        return VERDICTS[x]
    if f == "s":
        if not isinstance(x, str):
            raise ValueError(f"{x!r} n'est pas une chaine")
        return x
    if f == "c":
        if not isinstance(x, (list, dict)):
            raise ValueError(f"{x!r} n'a pas d'elements a compter")
        return f"{len(x):,}".replace(",", " ")
    if f == "n":
        if x != int(x):
            raise ValueError(f"{x} n'est pas entier")
        return f"{int(x):,}".replace(",", " ")
    if f[0] == "%":
        return f"{100 * x:.{int(f[1:])}f}".replace(".", ",") + " %"
    return f"{x:.{int(f)}f}".replace(".", ",").replace("-", "−")


def table_sans_mesure():
    lig = ["| Jeu de gènes | Tissu | `W` | Motif, lu dans l'analyse 05 |",
           "|---|---|---:|---|"]
    for c in F["R"]["comparaisons_sans_mesure"]:
        lig.append(f"| {c['liste']} | {c['tissu']} | {fr(c['W'], '3')} | "
                   f"{c['motif']} |")
    if len(lig) == 2:
        lig.append("| — | — | — | aucune : toutes les comparaisons ont une mesure |")
    return "\n".join(lig)


def rend(src):
    nu = re.sub(r"```.*?```|`[^`]*`|\]\([^)]*\)|\{\{.*?\}\}", " ", src, flags=re.S)
    libres = [m.group().strip() for m in re.finditer(
        r"(?<![\wÀ-ÿ])\d(?:[\d., ]*\d)?(?![\wÀ-ÿ])", nu)]
    intrus = sorted({x for x in libres if x not in AUTORISES})
    if intrus:
        raise ValueError(f"nombres tapes a la main : {intrus}")

    def val(m):
        if m[1] == "TABLE_SANS_MESURE":
            return table_sans_mesure()
        cle, f = m[1].split("|")
        o = F[cle.split(".")[0]]
        for p in cle.split(".")[1:]:
            o = o[int(p)] if isinstance(o, list) else o[p]
        return fr(o, f)
    return re.sub(r"\{\{(.+?)\}\}", val, src)


src = (R / "rapport-07-source.md").read_text(encoding="utf-8")
out = rend(src)   # avant l'autotest : sinon une source deja refusee le fait reussir a vide
if "--test" in sys.argv:
    cas = [src + "\nIl reste 87 bascules.",
           src + "\nUne aire de 0,568.",
           src + "\n{{R.H1.absent|3}}",
           src + "\n{{R.H1.valeur|n}}",
           src + "\n{{R.H1.verdict|3}}",
           src + "\n{{R.H1.valeur|s}}",
           src + "\n{{R.H1.valeur|c}}",
           src + "\n{{R.H1.valeur|v}}",
           src + "\n{{R.n_comparaisons|v}}",
           src + "\nSoit 12 %."]
    for c in cas:
        try:
            rend(c)
        except (ValueError, KeyError, TypeError):
            continue
        sys.exit(f"ECHEC : faute acceptee : {c.splitlines()[-1]}")
    print(f"{len(cas)} fautes sur {len(cas)} refusees")
(R / "rapport-07-structure-ne-predit-pas.md").write_text(
    out, encoding="utf-8", newline="\n")
print("ecrit :", len(re.findall(r"\{\{", src)), "valeurs inserees depuis les resultats")
