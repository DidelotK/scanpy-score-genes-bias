"""Assemble rapport-05-listes-publiees.md depuis rapport-05-source.md.

Aucun chiffre de resultat n'est tape dans la source : {{V.K4.rapport|3}} va chercher la
valeur dans son fichier. Un nombre ne peut donc pas etre faux, seulement mal choisi : la
cle ecrite dans la source dit laquelle c'est, et se relit.

Fichiers : V verdicts05, D derives05, E echantillon05.
Formats  : n entier, 1..5 decimales, %0..%2 pourcentage.
Un nombre tape a la main hors AUTORISES fait echouer, comme une cle absente.
`--en` : version anglaise, report-05-en-source.md vers report-05-en.md. Elle doit appeler
exactement les memes cles que la source francaise, sinon arret.
`--test` : introduit des fautes et exige qu'elles soient toutes refusees.
"""
import json
import re
import sys
from pathlib import Path

R = Path(__file__).resolve().parent.parent
G = R / "results" / "gtex"
F = {c: json.loads((G / f"{n}.json").read_text(encoding="utf-8")) for c, n in
     (("V", "verdicts05"), ("D", "derives05"), ("E", "echantillon05"))}
# Regles de QUESTION-05.md, dates, numeros d'analyse et de section : rien de mesure.
AUTORISES = {"0,05", "0,5", "0,40", "0,20", "0,25", "0,75", "0,90", "95", "90", "95ᵉ", "10",
             "100", "40", "160", "400", "5 000", "30", "500", "20", "2026.2", "2026", "21",
             "22", "03", "04", "05", "3845", "4373", "1", "2", "3", "4", "5", "6", "7", "8",
             "9", "13", "49", "25", "50", "01",
             "59", "60", "119", "120", "249", "250",  # bornes des quatre tranches de taille de K2
             "0,3", "0,7", "0,8"}  # coupures descriptives : lecture des p, et les deux rangs
#                                      vrais de l'analyse de puissance, publies tous les deux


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


def table_k1():
    lig = ["| Signature | Gènes | `W` | Listes comparables | `W` médian des comparables | Rang | Incluse dans une autre |",
           "|---|---:|---:|---:|---:|---:|---|"]
    for s in sorted(F["V"]["K1"]["signatures"], key=lambda s: -s["rang"]):
        lig.append(f"| {s['nom']} | {s['k']} | {fr(s['W'], '3')} | {s['n_comparables']} | "
                   f"{fr(s['W_median_comparables'], '3')} | {fr(s['rang'], '3')} | "
                   f"{'oui' if s['contenue_dans_une_autre'] else 'non'} |")
    t = "\n".join(lig)
    if EN:
        for a, b in (("Gènes", "Genes"), ("Signature", "Gene set"),
                     ("Listes comparables", "Comparable gene sets"),
                     ("`W` médian des comparables", "Median `W` of comparables"),
                     ("Rang", "Rank"), ("Incluse dans une autre", "Contained in another"),
                     ("| oui |", "| yes |"), ("| non |", "| no |")):
            if a not in t:
                raise ValueError(f"libelle absent du tableau K1 : {a}")
            t = t.replace(a, b)
    return t


def rend(src):
    nu = re.sub(r"```.*?```|`[^`]*`|\]\([^)]*\)|\{\{.*?\}\}", " ", src, flags=re.S)
    libres = [m.group().strip() for m in re.finditer(
        r"(?<![\wÀ-ÿ])\d(?:[\d., ]*\d)?ᵉ?(?![\wÀ-ÿ])", nu)]
    ok = {re.sub(r"[ ](?=\d{3})", ",", a.replace(",", ".")) for a in AUTORISES} if EN else AUTORISES
    intrus = sorted({x for x in libres if x not in ok})
    if intrus:
        raise ValueError(f"nombres tapes a la main : {intrus}")

    def val(m):
        if m[1] == "TABLE_K1":
            return table_k1()
        cle, f = m[1].split("|")
        o = F[cle.split(".")[0]]
        for p in (q.replace(",", ".") for q in cle.split(".")[1:]):
            o = o[int(p)] if isinstance(o, list) else o[p]
        return fr(o, f)
    return re.sub(r"\{\{(.+?)\}\}", val, src)


src = (R / "rapport-05-source.md").read_text(encoding="utf-8")
if EN:
    francais = src
    src = (R / "report-05-en-source.md").read_text(encoding="utf-8")
    a, b = (sorted(re.findall(r"\{\{.+?\}\}", s)) for s in (francais, src))
    if a != b:
        sys.exit("ARRET : les versions francaise et anglaise n'appellent pas les memes chiffres")
out = rend(src)   # avant l'autotest : sinon une source deja refusee le fait reussir a vide
if "--test" in sys.argv:
    cas = [src + "\nIl reste 87 listes.", src + "\nUn rapport de 0,094.",
           src + "\n{{V.K4.absent|3}}", src + "\n{{V.K4.rapport|n}}", src + "\nSoit 12 %."]
    for c in cas:
        try:
            rend(c)
        except (ValueError, KeyError):
            continue
        sys.exit(f"ECHEC : faute acceptee : {c.splitlines()[-1]}")
    print(f"{len(cas)} fautes sur {len(cas)} refusees")
(R / ("report-05-en.md" if EN else "rapport-05-listes-publiees.md")).write_text(out, encoding="utf-8", newline="\n")
print("ecrit :", len(re.findall(r"\{\{", src)), "valeurs inserees depuis les resultats")
