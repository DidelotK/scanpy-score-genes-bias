"""Garde-fou du rapport 10 : chaque nombre vient-il de la cle annoncee ?

Il ne fait PAS confiance a l'assembleur. Pour chaque appel `{{cle|format}}` de
`rapport-10-source.md`, il reparcourt le chemin de la cle, relit la valeur,
refait la mise en forme avec une implementation **ecrite separement** de celle
d'`assemble10.py` -- decoupage manuel des milliers et arithmetique decimale
exacte plutot que f-string -- et exige de retomber sur le meme rendu. Une mise
en forme partagee ferait s'annuler ses propres erreurs des deux cotes. Les
quatre tableaux sont reconstruits ici aussi, en reparcourant les memes cles.

Il verifie en outre que l'empreinte de QUESTION-10.md enregistree au moment de
la mesure correspond encore au fichier sur disque : des seuils qui auraient
bouge entre la mesure et le rapport ARRETENT le controle.

Puis il tokenise le rapport assemble et n'accepte un nombre que s'il est un
rendu verifie ou une constante declaree avec son motif.

Enfin il rejoue son propre controle negatif : un chiffre perturbe dans le
rapport doit etre refuse. Un controle qui ne refuse rien ne prouve rien.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/verifie_rapport10.py
"""
from __future__ import annotations

import decimal
import hashlib
import json
import random
import re
import sys
from pathlib import Path

R = Path(__file__).resolve().parent.parent
SOURCE = R / "rapport-10-source.md"
RAPPORT = R / "rapport-10-quatre-ponderations.md"
QUESTION = R / "QUESTION-10.md"

F = {"D": json.loads((R / "results" / "dessins10.json").read_text(encoding="utf-8")),
     "V": json.loads((R / "results" / "gtex" / "accord_variantes.json")
                     .read_text(encoding="utf-8"))}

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

def empreinte_tenue() -> None:
    """Les seuils n'ont pas bouge entre la mesure et le rapport."""
    if not QUESTION.exists():
        sys.exit("ARRET : QUESTION-10.md absent ; un garde-fou qui ne peut pas "
                 "verifier echoue")
    actuel = hashlib.sha256(QUESTION.read_bytes()).hexdigest()[:16]
    enregistre = F["D"].get("empreinte_question")
    if enregistre is None:
        sys.exit("ARRET : results/dessins10.json ne porte pas l'empreinte du "
                 "pre-enregistrement ; rien ne garantit que les seuils du "
                 "rapport sont ceux qui ont decide")
    if actuel != enregistre:
        sys.exit(f"ARRET : QUESTION-10.md a change depuis la mesure "
                 f"(empreinte {enregistre} enregistree, {actuel} sur disque). "
                 f"Relancer dessins10.py, ou declarer l'amendement et "
                 f"remesurer -- le rapport ne s'assemble pas sur des seuils "
                 f"dont on ne sait pas s'ils ont decide.")


def rendus_de_la_source() -> tuple[set, list]:
    src = SOURCE.read_text(encoding="utf-8")
    surs, detail = set(), []

    def ajoute(cle, f):
        try:
            valeur = a_la_cle(cle)
        except (KeyError, IndexError, TypeError):
            sys.exit(f"ARRET : la cle « {cle} » appelee par la source n'existe "
                     f"pas dans les resultats")
        rendu = forme_bis(valeur, f)
        surs.add(canon(rendu))
        detail.append({"cle": cle, "format": f, "rendu": rendu})

    for m in re.finditer(r"\{\{(.+?)\}\}", src):
        if "|" not in m[1]:
            continue                      # les tableaux sont traites a part
        cle, f = m[1].split("|")
        ajoute(cle, f)

    # Les quatre tableaux, reconstruits ICI en reparcourant les memes cles :
    # leur contenu n'est pas lu dans la sortie de l'assembleur.
    appels = set(re.findall(r"\{\{(TABLE_[A-Z_]+)\}\}", src))
    if "TABLE_ACCORDS" in appels:
        for k in F["D"]["accords"]:
            for champ in ("mediane", "min", "max"):
                ajoute(f"D.accords.{k}.{champ}", "4")
    if "TABLE_BRUIT" in appels:
        for k in F["D"]["bruit"]:
            for champ in ("mediane", "min", "max"):
                ajoute(f"D.bruit.{k}.{champ}", "4")
    if "TABLE_CONFUSION" in appels:
        for k in F["D"]["hors_verdict"]:
            for champ in ("mediane", "min", "max"):
                ajoute(f"D.hors_verdict.{k}.{champ}", "4")
    if "TABLE_HYPOTHESES" in appels:
        for h in ("H1", "H2", "H3"):
            ajoute(f"D.{h}.valeur", "4")
            ajoute(f"D.{h}.ic.0", "4")
            ajoute(f"D.{h}.ic.1", "4")
            ajoute(f"D.{h}.verdict", "v")
    inconnus = appels - {"TABLE_ACCORDS", "TABLE_BRUIT", "TABLE_CONFUSION",
                        "TABLE_HYPOTHESES"}
    if inconnus:
        sys.exit(f"ARRET : tableau(x) appele(s) par la source et non "
                 f"re-derive(s) ici : {sorted(inconnus)}")
    return surs, detail


def autorises_de_l_assembleur() -> set:
    """Les constantes declarees, lues dans assemble10.py et non recopiees ici."""
    code = (R / "scripts" / "assemble10.py").read_text(encoding="utf-8")
    bloc = re.search(r"AUTORISES = \{(.*?)\n\}", code, re.S)
    if not bloc:
        sys.exit("ARRET : AUTORISES introuvable dans assemble10.py ; un "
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
    # La console Windows est en cp1252 : un message qui porte un signe moins
    # typographique la ferait tomber sur UnicodeEncodeError, et un garde-fou
    # qui meurt en annoncant sa trouvaille n'annonce rien.
    for flux in (sys.stdout, sys.stderr):
        if hasattr(flux, "reconfigure"):
            flux.reconfigure(encoding="utf-8", errors="replace")
    if not RAPPORT.exists():
        sys.exit(f"ARRET : {RAPPORT.name} absent ; lancer assemble10.py")
    empreinte_tenue()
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
    rng = random.Random(20261224)
    jetons = [m for m in JETON.finditer(texte)
              if any(c.isdigit() for c in m.group())]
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
    print(f"empreinte du pre-enregistrement tenue : "
          f"{F['D']['empreinte_question']}")
    print(f"controle negatif : {taux:.1%} des chiffres perturbes sont refuses "
          f"({attrapes} sur {len(jetons)})")
    if taux < 0.50:
        print("ECHEC : moins de la moitie des perturbations sont attrapees ; "
              "le controle ne vaut rien")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
