"""Assemble rapport-10-quatre-ponderations.md depuis rapport-10-source.md.

Aucun chiffre de resultat n'est tape dans la source : `{{D.H1.valeur|3}}` va
chercher la valeur a SA CLE. Le generateur recoit donc le chemin de la cle au
lieu de le faire deviner apres coup -- c'est la forme forte de la provenance,
reprise d'`assemble07.py`.

Fichiers : D dessins10, V accord_variantes (analyse 03, commite bien avant).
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
F = {"D": json.loads((R / "results" / "dessins10.json").read_text(encoding="utf-8")),
     "V": json.loads((R / "results" / "gtex" / "accord_variantes.json")
                     .read_text(encoding="utf-8"))}

# Seuils pre-enregistres, numeros d'analyse et de section, reperes de lecture :
# rien de mesure. Chaque entree porte son motif.
AUTORISES = {
    "0,01",   # le plancher de materialite de QUESTION-10, sect. 5
    "0",      # le seuil de H3 et le seuil de rejet de H2
    "95",     # niveau de confiance
    "5",      # le plafond de 5 % de couples ecartes, QUESTION-10 sect. 3,
              # et les cinq choses que le banc verifie, sect. 6
    "4373",   # le numero de la PR scverse/scanpy
    "3845",   # le numero de l'issue scverse/scanpy
    "10", "06", "05", "04", "03", "01",  # numeros d'analyse et de rapport
    "1", "2", "3", "4", "6", "7", "8", "9", "11",  # numeros de section
    "65",     # la ligne citee de signature_score.py
    "291", "306",  # les lignes citees de fast_utils.pyx
}

# Les trois verdicts sont stockes sans accent dans les fichiers de resultats.
# Un verdict inconnu ARRETE le generateur : on n'affiche pas ce qu'on ne
# reconnait pas.
VERDICTS = {"atteinte": "atteinte", "rejetee": "rejetée",
            "indeterminee": "indéterminée"}

# Noms lisibles des dessins et des paires. Ce sont des ETIQUETTES, pas des
# mesures : aucune ne porte de chiffre.
NOM = {"bin": "`scanpy` (par classe)", "gene": "PR #4373 (par gène)",
       "seurat": "`Seurat` (par gène, dédupliqué)",
       "pegasus": "`pegasus` (par gène, sans tirage)"}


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


def table_accords():
    lig = ["| Paire de pondérations | Accord médian | Minimum | Maximum |",
           "|---|---:|---:|---:|"]
    for k, v in F["D"]["accords"].items():
        d1, d2 = k.split("__")
        lig.append(f"| {NOM[d1]} — {NOM[d2]} | {fr(v['mediane'], '4')} | "
                   f"{fr(v['min'], '4')} | {fr(v['max'], '4')} |")
    return "\n".join(lig)


def table_bruit():
    lig = ["| Pondération | Accord entre ses deux graines | Minimum | Maximum |",
           "|---|---:|---:|---:|"]
    for k, v in F["D"]["bruit"].items():
        lig.append(f"| {NOM[k]} | {fr(v['mediane'], '4')} | "
                   f"{fr(v['min'], '4')} | {fr(v['max'], '4')} |")
    return "\n".join(lig)


def table_hypotheses():
    lig = ["| | Ce qui est mesuré | Médiane | IC à 95 % | Verdict |",
           "|---|---|---:|---|---|"]
    quoi = {"H1": "`pegasus` du côté du tirage par gène",
            "H2": "l'écart dépasse le bruit du tirage",
            "H3": "les trois pondérations par gène se regroupent"}
    for h in ("H1", "H2", "H3"):
        v = F["D"][h]
        lig.append(f"| **{h}** | {quoi[h]} | {fr(v['valeur'], '4')} | "
                   f"[{fr(v['ic'][0], '4')} ; {fr(v['ic'][1], '4')}] | "
                   f"**{fr(v['verdict'], 'v')}** |")
    return "\n".join(lig)


def table_confusion():
    lig = ["| Comparé à | Accord médian | Minimum | Maximum |",
           "|---|---:|---:|---:|"]
    for k, v in F["D"]["hors_verdict"].items():
        cible = k.split("__")[1]
        lig.append(f"| {NOM[cible]} | {fr(v['mediane'], '4')} | "
                   f"{fr(v['min'], '4')} | {fr(v['max'], '4')} |")
    return "\n".join(lig)


TABLES = {"TABLE_ACCORDS": table_accords, "TABLE_BRUIT": table_bruit,
          "TABLE_HYPOTHESES": table_hypotheses,
          "TABLE_CONFUSION": table_confusion}


def rend(src):
    nu = re.sub(r"```.*?```|`[^`]*`|\]\([^)]*\)|\{\{.*?\}\}", " ", src, flags=re.S)
    libres = [m.group().strip() for m in re.finditer(
        r"(?<![\wÀ-ÿ])\d(?:[\d., ]*\d)?(?![\wÀ-ÿ])", nu)]
    intrus = sorted({x for x in libres if x not in AUTORISES})
    if intrus:
        raise ValueError(f"nombres tapes a la main : {intrus}")

    def val(m):
        if m[1] in TABLES:
            return TABLES[m[1]]()
        cle, f = m[1].split("|")
        o = F[cle.split(".")[0]]
        for p in cle.split(".")[1:]:
            o = o[int(p)] if isinstance(o, list) else o[p]
        return fr(o, f)
    return re.sub(r"\{\{(.+?)\}\}", val, src)


src = (R / "rapport-10-source.md").read_text(encoding="utf-8")
out = rend(src)   # avant l'autotest : sinon une source deja refusee le fait
                  # reussir a vide
if "--test" in sys.argv:
    cas = [src + "\nIl reste 87 couples.",
           src + "\nUn accord de 0,9731.",
           src + "\n{{D.H1.absent|3}}",
           src + "\n{{D.H1.valeur|n}}",
           src + "\n{{D.H1.verdict|3}}",
           src + "\n{{D.H1.valeur|s}}",
           src + "\n{{D.H1.valeur|c}}",
           src + "\n{{D.H1.valeur|v}}",
           src + "\n{{D.n_couples|v}}",
           src + "\n{{V.n_tissues|v}}",
           src + "\nSoit 47 %."]
    for c in cas:
        try:
            rend(c)
        except (ValueError, KeyError, TypeError):
            continue
        sys.exit(f"ECHEC : faute acceptee : {c.splitlines()[-1]}")
    print(f"{len(cas)} fautes sur {len(cas)} refusees")
(R / "rapport-10-quatre-ponderations.md").write_text(
    out, encoding="utf-8", newline="\n")
print("ecrit :", len(re.findall(r"\{\{", src)),
      "valeurs inserees depuis les resultats")
