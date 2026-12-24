"""Garde-fou du rapport 08 : chaque nombre vient-il de la cle annoncee ?

Meme dispositif que `verifie_rapport07.py`. Il ne fait pas confiance a
l'assembleur : pour chaque appel `{{cle|format}}` de `rapport-08-source.md`, il
reparcourt le chemin, relit la valeur, refait la mise en forme avec une
implementation ecrite separement -- decoupage manuel des milliers, arithmetique
decimale exacte -- et exige le meme rendu.

Il reconstruit aussi les deux tableaux, et exige que le recensement rapporte
TOUTES les requetes executees : une requete lancee puis absente du rapport
ferait echouer le script. C'est la promesse de QUESTION-08.md section 2.

Enfin il rejoue son controle negatif : un chiffre perturbe doit etre refuse.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/verifie_rapport08.py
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
SOURCE = R / "rapport-08-source.md"
RAPPORT = R / "rapport-08-usages-publies.md"
F = {"U": json.loads((R / "results" / "usages08.json").read_text(encoding="utf-8"))}

JETON = re.compile(r"(?<![0-9A-Za-zÀ-ÿ])\d(?:[\d  \u202f]*\d)?(?:[.,]\d+)?"
                   r"(?![0-9A-Za-zÀ-ÿ])")


def _milliers(chiffres: str) -> str:
    bouts = []
    while len(chiffres) > 3:
        bouts.insert(0, chiffres[-3:])
        chiffres = chiffres[:-3]
    bouts.insert(0, chiffres)
    return " ".join(bouts)


def _decimal(x: float, d: int) -> tuple[bool, str, str]:
    negatif = float(x) < 0
    arrondi = decimal.Decimal(repr(abs(float(x)))).quantize(
        decimal.Decimal(1).scaleb(-d), rounding=decimal.ROUND_HALF_EVEN)
    brut = str(arrondi).replace(".", "").rjust(d + 1, "0")
    return negatif, (brut[:-d] if d else brut), (brut[-d:] if d else "")


def forme_bis(x, f: str) -> str:
    if f == "s":
        return str(x)
    if f == "n":
        if float(x) != int(x):
            raise ValueError(f"{x} n'est pas entier")
        return ("−" if int(x) < 0 else "") + _milliers(str(abs(int(x))))
    if f.startswith("%"):
        d = int(f[1:])
        neg, ent, dec = _decimal(float(x) * 100, d)
        return ("−" if neg else "") + _milliers(ent) + ("," + dec if d else "") + " %"
    d = int(f)
    neg, ent, dec = _decimal(float(x), d)
    return ("−" if neg else "") + _milliers(ent) + ("," + dec if d else "")


def a_la_cle(cle: str):
    o = F[cle.split(".")[0]]
    for p in cle.split(".")[1:]:
        o = o[int(p)] if isinstance(o, list) else o[p]
    return o


def canon(rendu: str) -> str:
    return (rendu.strip().rstrip("%").strip()
            .replace(" ", "").replace("\u202f", "").replace("\u00a0", "")
            .lstrip("+-−").rstrip(".").rstrip(","))


def rendus_de_la_source() -> tuple[set, list]:
    src = SOURCE.read_text(encoding="utf-8")
    surs, detail = set(), []

    def ajoute(cle, f, valeur):
        rendu = forme_bis(valeur, f)
        surs.add(canon(rendu))
        detail.append({"cle": cle, "format": f, "rendu": rendu})

    for m in re.finditer(r"\{\{(.+?)\}\}", src):
        if "|" not in m[1]:
            continue
        cle, f = m[1].split("|")
        try:
            valeur = a_la_cle(cle)
        except (KeyError, IndexError, TypeError):
            sys.exit(f"ARRET : la cle « {cle} » appelee par la source n'existe pas")
        ajoute(cle, f, valeur)
        if f == "s":
            # une chaine citee : les nombres qu'elle contient viennent d'elle
            for j in JETON.finditer(str(valeur)):
                surs.add(canon(j.group()))

    # les deux tableaux, reconstruits ici aussi
    for nom, d in F["U"]["recensement"].items():
        ajoute(f"U.recensement.{nom}.hitCount", "n", d["hitCount"])
    for an, c in F["U"]["par_annee"]["comptes"].items():
        surs.add(canon(an))                       # l'annee est la cle elle-meme
        ajoute(f"U.par_annee.comptes.{an}", "n", c)
    return surs, detail


def toutes_les_requetes_sont_rapportees(texte: str) -> None:
    """Une requete executee et absente du rapport fait echouer le script."""
    absentes = [n for n, d in F["U"]["recensement"].items()
                if d["requete"] not in texte]
    if absentes:
        sys.exit(f"ARRET : {len(absentes)} requete(s) executee(s) ne figurent "
                 f"pas dans le rapport : {absentes}. QUESTION-08.md section 2 "
                 f"promet de les rapporter toutes, y compris celles qui "
                 f"affaiblissent le propos.")


def autorises_de_l_assembleur() -> set:
    code = (R / "scripts" / "assemble08.py").read_text(encoding="utf-8")
    bloc = re.search(r"AUTORISES = \{(.*?)\n\}", code, re.S)
    if not bloc:
        sys.exit("ARRET : AUTORISES introuvable dans assemble08.py")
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
        sys.exit(f"ARRET : {RAPPORT.name} absent ; lancer assemble08.py")
    surs, detail = rendus_de_la_source()
    autorises = autorises_de_l_assembleur()
    texte = RAPPORT.read_text(encoding="utf-8")

    toutes_les_requetes_sont_rapportees(texte)

    manquants = [d for d in detail if d["rendu"] not in texte]
    if manquants:
        for d in manquants[:10]:
            print(f"  « {d['rendu']} » ({d['cle']}, format {d['format']}) absent")
        sys.exit(f"ARRET : {len(manquants)} rendu(s) re-derive(s) depuis leur "
                 f"cle ne se retrouvent pas dans le rapport")

    orphelins = controle(texte, surs, autorises)
    if orphelins:
        print(f"ECHEC : {len(orphelins)} nombre(s) sans origine : {orphelins}")
        return 1

    rng = random.Random(20261224)
    jetons = [m for m in JETON.finditer(texte) if any(c.isdigit() for c in m.group())]
    attrapes = 0
    for m in jetons:
        chiffres = [i for i, c in enumerate(m.group()) if c.isdigit()]
        i = rng.choice(chiffres)
        autre = str((int(m.group()[i]) + 1 + rng.randrange(9)) % 10)
        faux = m.group()[:i] + autre + m.group()[i + 1:]
        if controle(texte[:m.start()] + faux + texte[m.end():], surs, autorises):
            attrapes += 1
    taux = attrapes / len(jetons) if jetons else 0.0
    print(f"OK : les {len(jetons)} nombres du rapport viennent tous d'une cle "
          f"de results/usages08.json ({len(surs)} rendus distincts, chacun "
          f"re-derive par une seconde implementation) ou d'une constante "
          f"declaree, et les {len(F['U']['recensement'])} requetes executees "
          f"sont toutes rapportees")
    print(f"controle negatif : {taux:.1%} des chiffres perturbes sont refuses "
          f"({attrapes} sur {len(jetons)})")
    if taux < 0.50:
        print("ECHEC : moins de la moitie des perturbations sont attrapees")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
