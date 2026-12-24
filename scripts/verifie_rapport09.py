"""Garde-fou du rapport 09 : chaque nombre vient-il de la cle annoncee ?

Il ne fait PAS confiance a l'assembleur. Pour chaque appel `{{cle|format}}` de
`rapport-09-source.md`, il reparcourt le chemin de la cle, relit la valeur,
refait la mise en forme avec une implementation **ecrite separement** de celle
d'`assemble09.py` -- decoupage manuel des milliers et arithmetique decimale
exacte plutot que f-string -- et exige de retomber sur le meme rendu. Une mise
en forme partagee ferait s'annuler ses propres erreurs des deux cotes.

Les trois tableaux generes par code sont reconstruits ici aussi, a partir des
memes cles, par la meme seconde implementation.

Puis il tokenise le rapport assemble et n'accepte un nombre que s'il est un
rendu verifie ou une constante declaree avec son motif, lue dans
`assemble09.py` et non recopiee.

Enfin il rejoue son propre controle negatif : un chiffre perturbe dans le
rapport doit etre refuse. Un controle qui ne refuse rien ne prouve rien.

Rejouer :
    .venv\\Scripts\\python.exe -I scripts/verifie_rapport09.py
"""
from __future__ import annotations

import decimal
import json
import random
import re
import sys
from pathlib import Path

# Les rendus negatifs portent le signe moins typographique, que la console
# Windows (cp1252) ne sait pas ecrire : sans cela, un garde-fou qui VOIT une
# divergence s'arreterait sur une erreur d'encodage au lieu de la nommer.
# Decouvert en sabotant la mise en forme de l'assembleur.
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(errors="replace")

R = Path(__file__).resolve().parent.parent
SOURCE = R / "rapport-09-source.md"
RAPPORT = R / "rapport-09-calibration-cellules-uniques.md"

F = {c: json.loads((R / n).read_text(encoding="utf-8")) for c, n in
     (("R", "results/sc09/regle09.json"),
      ("B", "results/banc_seuils09.json"),
      ("S", "results/sc06/verdicts06.json"),
      ("R7", "results/gtex/regle07.json"))}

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

def _ajoute(surs: set, detail: list, cle: str, f: str, valeur) -> None:
    rendu = forme_bis(valeur, f)
    surs.add(canon(rendu))
    detail.append({"cle": cle, "format": f, "rendu": rendu})


def tableaux(surs: set, detail: list) -> None:
    """Les trois tableaux generes par code, reconstruits depuis les memes cles."""
    for nom, x in F["R"]["C4"]["par_unite"].items():
        _ajoute(surs, detail, f"R.C4.par_unite.{nom}.n_jeux_a_delta_positif",
                "n", x["n_jeux_a_delta_positif"])
        if x["juge"]:
            _ajoute(surs, detail, f"R.C4.par_unite.{nom}.rapport_median", "2",
                    x["rapport_median"])
        elif x["rapport_median"] is not None:
            sys.exit(f"ARRET : {nom} est marquee non jugee mais porte un "
                     f"rapport ; le tableau ne peut pas etre reconstruit")
    grille = F["R"]["distribution_de_W"]["seuils_aux_tailles_de_la_grille_04"]
    for k, q in grille.items():
        _ajoute(surs, detail, f"R.distribution_de_W.(taille {k})", "n", int(k))
        for x in ("0.05", "0.25", "0.5", "0.75", "0.95"):
            _ajoute(surs, detail,
                    f"R.distribution_de_W.seuils_aux_tailles_de_la_grille_04."
                    f"{k}.{x}", "3", q[x])
    for x in F["R"]["C2"]["jeux_ecartes"]:
        _ajoute(surs, detail, f"R.C2.jeux_ecartes.({x['nom']}).delta", "4",
                x["delta"])
    for x in F["R"]["C3"]["jeux_hors_plage"]:
        _ajoute(surs, detail, f"R.C3.jeux_hors_plage.({x['nom']}).W_sc", "3",
                x["W_sc"])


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
        _ajoute(surs, detail, cle, f, valeur)
    tableaux(surs, detail)
    return surs, detail


def autorises_de_l_assembleur() -> set:
    """Les constantes declarees, lues dans assemble09.py et non recopiees ici."""
    code = (R / "scripts" / "assemble09.py").read_text(encoding="utf-8")
    bloc = re.search(r"AUTORISES = \{(.*?)\n\}", code, re.S)
    if not bloc:
        sys.exit("ARRET : AUTORISES introuvable dans assemble09.py ; un "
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
        sys.exit(f"ARRET : {RAPPORT.name} absent ; lancer assemble09.py")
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
    print(f"controle negatif : {taux:.1%} des chiffres perturbes sont refuses "
          f"({attrapes} sur {len(jetons)})")
    if taux < 0.50:
        print("ECHEC : moins de la moitie des perturbations sont attrapees ; "
              "le controle ne vaut rien")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
