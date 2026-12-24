"""Garde-fou du rapport 07 : chaque nombre vient-il de la cle annoncee ?

Il ne fait PAS confiance a l'assembleur. Pour chaque appel `{{cle|format}}` de
`rapport-07-source.md`, il reparcourt le chemin de la cle, relit la valeur,
refait la mise en forme avec une implementation **ecrite separement** de celle
d'`assemble07.py` -- decoupage manuel des milliers et arithmetique decimale
exacte plutot que f-string -- et exige de retomber sur le meme rendu. Une mise
en forme partagee ferait s'annuler ses propres erreurs des deux cotes.

Puis il tokenise le rapport assemble et n'accepte un nombre que s'il est un
rendu verifie ou une constante declaree avec son motif.

Enfin il rejoue son propre controle negatif : un chiffre perturbe dans le
rapport doit etre refuse. Un controle qui ne refuse rien ne prouve rien.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/verifie_rapport07.py
"""
from __future__ import annotations

import decimal
import json
import random
import re
import sys
from pathlib import Path

# Une console Windows en cp1252 ne sait pas ecrire le signe moins typographique
# « − » que portent nos rendus negatifs. Sans cette ligne, un garde-fou qui veut
# NOMMER un rendu negatif divergent meurt sur UnicodeEncodeError au lieu de dire
# quoi diverge : il echoue, donc il ne passe pas en silence, mais il ne remplit
# pas son office. Defaut mis au jour par un sabotage de l'analyse 09.
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(errors="replace")

R = Path(__file__).resolve().parent.parent
G = R / "results" / "gtex"
SOURCE = R / "rapport-07-source.md"
RAPPORT = R / "rapport-07-structure-ne-predit-pas.md"

F = {c: json.loads((G / f"{n}.json").read_text(encoding="utf-8")) for c, n in
     (("R", "regle07"), ("V", "verdicts05"))}

JETON = re.compile(r"(?<![0-9A-Za-zÀ-ÿ])\d(?:[\d  \u202f]*\d)?(?:[.,]\d+)?"
                   r"(?![0-9A-Za-zÀ-ÿ])")


# --------------------------------------------------------------------------
# Mise en forme : SECONDE implementation, volontairement construite autrement
# --------------------------------------------------------------------------

def _milliers(chiffres: str) -> str:
    """Groupe par trois a la main, sans f-string et sans `:,`."""
    bouts = []
    while len(chiffres) > 3:
        bouts.insert(0, chiffres[-3:])
        chiffres = chiffres[:-3]
    bouts.insert(0, chiffres)
    return " ".join(bouts)


def _decimal(x: float, d: int) -> tuple[bool, str, str]:
    """(negatif, partie entiere, decimales) par arrondi decimal exact."""
    negatif = float(x) < 0
    exact = decimal.Decimal(repr(abs(float(x))))
    pas = decimal.Decimal(1).scaleb(-d)
    arrondi = exact.quantize(pas, rounding=decimal.ROUND_HALF_EVEN)
    brut = str(arrondi).replace(".", "").rjust(d + 1, "0")
    return negatif, (brut[:-d] if d else brut), (brut[-d:] if d else "")


def forme_bis(x, f: str) -> str:
    if f == "v":
        return {"atteinte": "atteinte", "rejetee": "rejetée",
                "indeterminee": "indéterminée"}[x]
    if f == "s":
        return str(x)
    if f == "c":
        return _milliers(str(len(x)))
    if f == "n":
        if float(x) != int(x):
            raise ValueError(f"{x} n'est pas entier")
        neg = int(x) < 0
        return ("−" if neg else "") + _milliers(str(abs(int(x))))
    if f.startswith("%"):
        d = int(f[1:])
        neg, ent, dec = _decimal(float(x) * 100, d)
        corps = _milliers(ent) + ("," + dec if d else "")
        return ("−" if neg else "") + corps + " %"
    d = int(f)
    neg, ent, dec = _decimal(float(x), d)
    corps = _milliers(ent) + ("," + dec if d else "")
    return ("−" if neg else "") + corps


def a_la_cle(cle: str):
    o = F[cle.split(".")[0]]
    for p in cle.split(".")[1:]:
        o = o[int(p)] if isinstance(o, list) else o[p]
    return o


def canon(rendu: str) -> str:
    return (rendu.strip().rstrip("%").strip()
            .replace(" ", "").replace("\u202f", "").replace("\u00a0", "")
            .lstrip("+-−").rstrip(".").rstrip(","))


# --------------------------------------------------------------------------

def rendus_de_la_source() -> tuple[set, list]:
    src = SOURCE.read_text(encoding="utf-8")
    surs, detail = set(), []
    for m in re.finditer(r"\{\{(.+?)\}\}", src):
        appel = m[1]
        if "|" not in appel:
            continue                      # les tableaux sont traites a part
        cle, f = appel.split("|")
        try:
            valeur = a_la_cle(cle)
        except (KeyError, IndexError, TypeError):
            sys.exit(f"ARRET : la cle « {cle} » appelee par la source n'existe "
                     f"pas dans les resultats")
        rendu = forme_bis(valeur, f)
        surs.add(canon(rendu))
        detail.append({"cle": cle, "format": f, "rendu": rendu})
    # le tableau des comparaisons sans mesure, reconstruit ici aussi
    for c in F["R"]["comparaisons_sans_mesure"]:
        surs.add(canon(forme_bis(c["W"], "3")))
        detail.append({"cle": "R.comparaisons_sans_mesure[].W", "format": "3",
                       "rendu": forme_bis(c["W"], "3")})
        # Le motif est une CITATION d'un fichier de l'analyse 05. On le relit a
        # sa source : s'il correspond mot pour mot, les nombres qu'il contient
        # viennent de ce texte-la, et non d'une frappe. S'il ne correspond pas,
        # on s'arrete -- une citation qu'on ne peut pas confronter n'en est pas
        # une.
        f = G / "msigdb05_par_liste" / f"desaccords_{c['liste']}.json"
        if not f.exists():
            sys.exit(f"ARRET : {f.name} absent ; le motif cite pour "
                     f"{c['liste']} / {c['tissu']} n'est pas confrontable")
        source = json.loads(f.read_text(encoding="utf-8"))
        attendu = source.get("tissus_sans_nul_apparie", {}).get(c["tissu"])
        if attendu != c["motif"]:
            sys.exit(f"ARRET : le motif de {c['liste']} / {c['tissu']} ne se "
                     f"relit pas a sa source :\n  rapport : {c['motif']!r}\n"
                     f"  analyse 05 : {attendu!r}")
        for m in JETON.finditer(attendu):
            surs.add(canon(m.group()))
    return surs, detail


def autorises_de_l_assembleur() -> set:
    """Les constantes declarees, lues dans assemble07.py et non recopiees ici."""
    code = (R / "scripts" / "assemble07.py").read_text(encoding="utf-8")
    bloc = re.search(r"AUTORISES = \{(.*?)\n\}", code, re.S)
    if not bloc:
        sys.exit("ARRET : AUTORISES introuvable dans assemble07.py ; un "
                 "garde-fou qui ne trouve pas la liste des constantes "
                 "declarees ne passe pas en silence")
    return {canon(x) for x in re.findall(r'"([^"]+)"', bloc[1])}


def controle(texte: str, surs: set, autorises: set) -> list:
    orphelins = []
    for m in JETON.finditer(texte):
        c = canon(m.group())
        if c and c not in surs and c not in autorises:
            orphelins.append(m.group().strip())
    return sorted(set(orphelins))


def main() -> int:
    if not RAPPORT.exists():
        sys.exit(f"ARRET : {RAPPORT.name} absent ; lancer assemble07.py")
    surs, detail = rendus_de_la_source()
    autorises = autorises_de_l_assembleur()
    texte = RAPPORT.read_text(encoding="utf-8")

    # 1. chaque rendu annonce doit se trouver dans le rapport
    manquants = [d for d in detail if d["rendu"] not in texte]
    if manquants:
        for d in manquants[:10]:
            print(f"  « {d['rendu']} » ({d['cle']}, format {d['format']}) "
                  f"absent du rapport")
        sys.exit(f"ARRET : {len(manquants)} rendu(s) re-derive(s) depuis leur "
                 f"cle ne se retrouvent pas dans le rapport : les deux mises "
                 f"en forme divergent, ou le rapport n'a pas ete reassemble")

    # 2. aucun nombre du rapport hors des rendus verifies et des constantes
    orphelins = controle(texte, surs, autorises)
    if orphelins:
        print(f"ECHEC : {len(orphelins)} nombre(s) sans origine : {orphelins}")
        return 1

    # 3. controle negatif : un chiffre perturbe doit etre refuse
    rng = random.Random(20261223)
    jetons = [m for m in JETON.finditer(texte) if any(c.isdigit() for c in m.group())]
    attrapes = 0
    for m in jetons:
        chiffres = [i for i, c in enumerate(m.group()) if c.isdigit()]
        i = rng.choice(chiffres)
        d = m.group()[i]
        autre = str((int(d) + 1 + rng.randrange(9)) % 10)
        faux = m.group()[:i] + autre + m.group()[i + 1:]
        abime = texte[:m.start()] + faux + texte[m.end():]
        if controle(abime, surs, autorises):
            attrapes += 1
    taux = attrapes / len(jetons) if jetons else 0.0
    print(f"OK : les {len(jetons)} nombres du rapport viennent tous d'une cle "
          f"de results/*.json ({len(surs)} rendus distincts, chacun "
          f"re-derive par une seconde implementation) ou d'une constante "
          f"declaree")
    print(f"controle negatif : {taux:.1%} des chiffres perturbes sont refuses "
          f"({attrapes} sur {len(jetons)})")
    if taux < 0.50:
        print("ECHEC : moins de la moitie des perturbations sont attrapees ; "
              "le controle ne vaut rien")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
