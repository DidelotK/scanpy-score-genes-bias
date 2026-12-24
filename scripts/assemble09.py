"""Assemble rapport-09-calibration-cellules-uniques.md depuis rapport-09-source.md.

Aucun chiffre de resultat n'est tape dans la source : `{{R.C1.rho|3}}` va
chercher la valeur a SA CLE. Le generateur recoit le chemin de la cle au lieu
de le faire deviner apres coup -- meme dispositif qu'`assemble07.py`.

Fichiers : R regle09, B banc_seuils09, S verdicts06 (06), R7 regle07 (07).
Formats  : n entier, 1..5 decimales, %0..%2 pourcentage, s chaine declaree,
           c nombre d'elements a la cle, v verdict accentue.
Un nombre tape a la main hors AUTORISES fait echouer, comme une cle absente.
`--test` : introduit des fautes et exige qu'elles soient toutes refusees.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/assemble09.py
"""
import json
import re
import sys
from pathlib import Path

R = Path(__file__).resolve().parent.parent
F = {c: json.loads((R / n).read_text(encoding="utf-8")) for c, n in
     (("R", "results/sc09/regle09.json"),
      ("B", "results/banc_seuils09.json"),
      ("S", "results/sc06/verdicts06.json"),
      ("R7", "results/gtex/regle07.json"))}

# Seuils pre-enregistres, numeros d'analyse et de section, reperes de lecture :
# rien de mesure. Chaque entree porte son motif.
AUTORISES = {
    "0,30", "0,10",   # seuils pre-enregistres de C1, QUESTION-09.md section 5
    "0",              # « au-dessus de 0 », seuil de C3
    "1",              # « un rapport de 1 », point neutre de la bande
    "95",             # niveau de confiance
    "2",              # « les deux voies », « les deux pondérations »
    "4373",           # numero de la PR amont
    "09", "08", "07", "06", "05", "04", "03", "02", "01",  # numeros d'analyse
    "3", "4", "5", "6", "7", "8",   # numeros de section et d'hypothese
    "23",             # « les 23 autres unités », enonce de la regle C4
    "25",             # les 25 classes d'abondance de scanpy, convention reprise
    "0,05",           # le seuil qui decide dans la litterature concernee
}

# Les trois verdicts sont stockes sans accent dans les fichiers de resultats.
# Un verdict inconnu ARRETE le generateur : on n'affiche pas ce qu'on ne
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


def table_unites():
    """Le rapport observe/predit de chaque unite, sous un ajustement qui ne l'a
    pas vue. C'est la mesure de C4, unite par unite."""
    lig = ["| Unité de travail | Jeux de gènes à `Δ > 0` | Rapport observé/prédit |",
           "|---|---:|---:|"]
    for nom, x in F["R"]["C4"]["par_unite"].items():
        r = (fr(x["rapport_median"], "2") if x["juge"]
             else "— (unité non jugée)")
        lig.append(f"| {nom} | {fr(x['n_jeux_a_delta_positif'], 'n')} | {r} |")
    return "\n".join(lig)


def table_seuils():
    """La distribution de reference de W, aux cinq tailles de la grille 04."""
    lig = ["| Taille de la liste | 5ᵉ centile | 1ᵉʳ quartile | médiane | "
           "3ᵉ quartile | 95ᵉ centile |", "|---:|---:|---:|---:|---:|---:|"]
    for k, q in F["R"]["distribution_de_W"][
            "seuils_aux_tailles_de_la_grille_04"].items():
        lig.append(f"| {fr(int(k), 'n')} | " + " | ".join(
            fr(q[str(x)], "3") for x in ("0.05", "0.25", "0.5", "0.75", "0.95"))
            + " |")
    return "\n".join(lig)


def table_ecartes():
    """Ce que la regle ecarte, compte et nomme : les Delta non positifs et les
    jeux de genes hors de la plage de W du bulk."""
    lig = ["| Jeu de gènes | Écarté de | Motif |", "|---|---|---|"]
    for x in F["R"]["C2"]["jeux_ecartes"]:
        lig.append(f"| {x['nom']} | C2 et C3 | {x['motif']} "
                   f"(`Δ` = {fr(x['delta'], '4')}) |")
    for x in F["R"]["C3"]["jeux_hors_plage"]:
        lig.append(f"| {x['nom']} | C3 | `W` = {fr(x['W_sc'], '3')}, hors de la "
                   f"plage des `W` du bulk ; non extrapolé |")
    if len(lig) == 2:
        lig.append("| — | — | aucun : tous les jeux de gènes sont jugeables |")
    return "\n".join(lig)


TABLES = {"TABLE_UNITES": table_unites, "TABLE_SEUILS": table_seuils,
          "TABLE_ECARTES": table_ecartes}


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


src = (R / "rapport-09-source.md").read_text(encoding="utf-8")
out = rend(src)   # avant l'autotest : sinon une source deja refusee le ferait
                  # reussir a vide
if "--test" in sys.argv:
    cas = [src + "\nIl reste 87 jeux de genes.",
           src + "\nUn rapport de 0,219.",
           src + "\n{{R.C1.absent|3}}",
           src + "\n{{R.C1.rho|n}}",
           src + "\n{{R.C1.verdict|3}}",
           src + "\n{{R.C1.rho|s}}",
           src + "\n{{R.C1.rho|c}}",
           src + "\n{{R.C1.rho|v}}",
           src + "\n{{R.n_jeux|v}}",
           src + "\n{{R.C9.rho|3}}",
           src + "\nSoit 12 %."]
    for c in cas:
        try:
            rend(c)
        except (ValueError, KeyError, TypeError):
            continue
        sys.exit(f"ECHEC : faute acceptee : {c.splitlines()[-1]}")
    print(f"{len(cas)} fautes sur {len(cas)} refusees")
(R / "rapport-09-calibration-cellules-uniques.md").write_text(
    out, encoding="utf-8", newline="\n")
print("ecrit :", len(re.findall(r"\{\{", src)),
      "valeurs inserees depuis les resultats")
