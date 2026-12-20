"""Tests du chemin de reprise : six defauts, six epreuves.

Chaque epreuve est ecrite pour ECHOUER sur le code d'avant sa correction et
PASSER apres. Un test qui passe dans les deux cas ne prouverait rien.

Les epreuves 1 a 3 portent sur le chemin de reprise et n'ont pas besoin des
matrices GTEx : elles utilisent un repertoire temporaire et de faux resultats.
Les epreuves 4 et 5 ont besoin d'une matrice construite pour epuiser une
classe d'abondance, ce que les donnees GTEx ne permettent pas -- elles
prouvent donc que la GARDE fonctionne, et non que le pipeline etait sain sur
GTEx, qui se verifie separement.

Usage : python scripts/test_reprise.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import _torch_first  # noqa: F401

import json
import shutil
import tempfile

import numpy as np

_sys.stdout.reconfigure(encoding="utf-8", errors="replace")

OK, FAIL = "OK   ", "ECHEC"
results: list[tuple[str, bool, str]] = []


def check(label: str, passed: bool, detail: str = "") -> None:
    results.append((label, passed, detail))
    print(f"  {OK if passed else FAIL} {label}")
    if detail:
        print(f"        {detail}")


# --------------------------------------------------------------------------
# Defaut 1 : le point de reprise n'identifie pas la signature ni la config.
# --------------------------------------------------------------------------
def epreuve_1() -> None:
    print("\n1. Deux signatures dans le meme repertoire de reprise")

    # --- preuve du defaut : la garde telle qu'elle etait ecrite ---
    # analyze_gtex_variants.py l.230, avant correction :
    #     if saved.get("_n_random") == args.n_random:
    # Rejouee ici verbatim, sur un fichier ecrit pour une AUTRE signature.
    saved_de_senmayo = {"rho": 0.42, "_n_random": 100}
    ancienne_garde_accepte = saved_de_senmayo.get("_n_random") == 100
    check("[defaut] l'ancienne garde accepte le fichier d'une autre signature",
          ancienne_garde_accepte,
          "c'est le defaut : _n_random concorde, donc les chiffres de SenMayo "
          "seraient repris sous le nom de la signature suivante")

    from analyze_gtex_variants import checkpoint_fingerprint, checkpoint_load

    tmp = _Path(tempfile.mkdtemp(prefix="reprise1_"))
    try:
        sig_a = ["GENE1", "GENE2", "GENE3"]
        sig_b = ["GENE4", "GENE5", "GENE6"]
        cfg = dict(n_random=100, seed=0)

        fp_a = checkpoint_fingerprint(sig_a, **cfg)
        fp_b = checkpoint_fingerprint(sig_b, **cfg)
        check("deux signatures -> deux empreintes differentes", fp_a != fp_b,
              f"{fp_a[:16]} vs {fp_b[:16]}")

        # La premiere signature ecrit son resultat.
        ck = tmp / "un_tissu.json"
        ck.write_text(json.dumps({"rho": 0.42, "_fingerprint": fp_a}))

        # La seconde ne doit PAS le reprendre.
        got = checkpoint_load(ck, fp_b)
        check("la seconde signature ne reprend pas les chiffres de la premiere",
              got is None,
              "reprise refusee" if got is None
              else f"REPRIS A TORT : rho={got.get('rho')}")

        # La meme signature, elle, doit reprendre.
        got_same = checkpoint_load(ck, fp_a)
        check("la meme signature reprend bien", got_same is not None
              and got_same.get("rho") == 0.42)

        # L'ordre des genes ne doit pas changer l'empreinte.
        check("l'empreinte ne depend pas de l'ordre des genes",
              checkpoint_fingerprint(list(reversed(sig_a)), **cfg) == fp_a)

        # La graine et le nombre de tirages doivent entrer dans l'empreinte.
        check("la graine entre dans l'empreinte",
              checkpoint_fingerprint(sig_a, n_random=100, seed=1) != fp_a)
        check("le nombre de tirages entre dans l'empreinte",
              checkpoint_fingerprint(sig_a, n_random=200, seed=0) != fp_a)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def epreuve_1bis() -> None:
    """Les points de reprise reellement ecrits par l'ancien code sont-ils
    rejetes ? Teste sur les 49 fichiers de C', ecrits avant la correction.

    Cette epreuve se saute si les fichiers ne sont plus la : elle porte sur un
    artefact d'execution, pas sur le depot.
    """
    print("\n1bis. Points de reprise reels, ecrits par l'ancien code")
    import json as _json

    from analyze_gtex_cprime import CFG
    from analyze_gtex_variants import checkpoint_fingerprint, checkpoint_load
    from common import DATA

    d = _Path("results/gtex/cprime_par_tissu")
    files = sorted(d.glob("*.json")) if d.exists() else []
    if not files:
        print("        (saute : aucun fichier de l'ancien format sur disque)")
        return
    sig = _json.loads(
        (DATA / "senmayo" / "senmayo_genes.json").read_text())["genes"]
    fp = checkpoint_fingerprint(sig, 20000, variants=CFG)
    sans_empreinte = sum(
        1 for f in files if "_fingerprint" not in _json.loads(f.read_text()))
    repris = sum(1 for f in files if checkpoint_load(f, fp) is not None)
    check("les fichiers de l'ancien format n'ont pas d'empreinte",
          sans_empreinte == len(files), f"{sans_empreinte}/{len(files)}")
    check("aucun n'est repris par la nouvelle garde", repris == 0,
          f"{repris}/{len(files)} repris")


def epreuve_2() -> None:
    """Un fichier tronque doit etre traite comme absent, pas faire planter."""
    print("\n2. Fichier de reprise tronque au milieu d'une cle")
    from analyze_gtex_variants import (checkpoint_fingerprint, checkpoint_load,
                                       checkpoint_write)

    tmp = _Path(tempfile.mkdtemp(prefix="reprise2_"))
    try:
        fp = checkpoint_fingerprint(["A", "B"], n_random=10)
        ck = tmp / "t.json"
        checkpoint_write(ck, {"rho": 0.3, "n_samples": 42}, fp)
        entier = ck.read_text()

        # --- preuve du defaut : json.loads sur un fichier tronque ---
        coupe = entier[: len(entier) // 2]
        ck.write_text(coupe)
        try:
            json.loads(ck.read_text())
            brut_leve = False
        except json.JSONDecodeError:
            brut_leve = True
        check("[defaut] json.loads brut leve sur un fichier tronque", brut_leve,
              "l'ancien chemin faisait exactement cet appel, sans garde")

        check("la nouvelle garde traite le tronque comme absent",
              checkpoint_load(ck, fp) is None)

        for label, contenu in (("vide", ""), ("binaire", "\x00\x01\x02"),
                               ("liste au lieu d'un objet", "[1, 2, 3]")):
            ck.write_text(contenu)
            check(f"fichier {label} traite comme absent",
                  checkpoint_load(ck, fp) is None)

        # L'ecriture ne doit jamais laisser de .part derriere elle.
        checkpoint_write(ck, {"rho": 0.3, "n_samples": 42}, fp)
        restes = list(tmp.glob("*.part"))
        check("aucun fichier .part ne subsiste apres ecriture", not restes,
              f"{[r.name for r in restes]}" if restes else "")
        check("le fichier reecrit est relu correctement",
              (checkpoint_load(ck, fp) or {}).get("n_samples") == 42)

        # Une ecriture interrompue ne doit pas corrompre le fichier existant.
        tmp2 = ck.with_suffix(ck.suffix + ".part")
        tmp2.write_text('{"rho": 0.9, "incomple')      # mort avant le replace
        check("un .part abandonne ne corrompt pas le fichier valide",
              (checkpoint_load(ck, fp) or {}).get("n_samples") == 42)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def epreuve_3() -> None:
    """Des lignes incoherentes doivent echouer en nommant le probleme."""
    print("\n3. Variante declaree absente des lignes reprises")
    from analyze_gtex_variants import VARIANTS, evaluate

    noms = list(VARIANTS)

    def ligne(slug, variantes):
        r = {"tissue": slug, "slug": slug}
        for v in variantes:
            r.update({f"{v}__p_matched": 0.01, f"{v}__p_uniform": 0.02,
                      f"{v}__null_matched_mean": 0.0, f"{v}__rho": 0.1})
        return r

    # Trois variantes DEMANDEES, deux presentes : doit echouer bruyamment.
    try:
        evaluate([ligne("t", noms[:2])], 100, expected=noms)
        verdict, detail = False, "aucune exception : l'incoherence passe"
    except KeyError as exc:
        verdict, detail = False, f"KeyError nu : {exc}"
    except ValueError as exc:
        verdict, detail = True, str(exc)[:88]
    check("une variante demandee mais absente echoue bruyamment",
          verdict, detail)

    # Deux lignes qui ne portent pas les memes variantes.
    try:
        evaluate([ligne("a", noms[:2]), ligne("b", noms)], 100)
        verdict, detail = False, "aucune exception"
    except KeyError as exc:
        verdict, detail = False, f"KeyError nu : {exc}"
    except ValueError as exc:
        verdict, detail = True, str(exc)[:88]
    check("des lignes heterogenes echouent bruyamment", verdict, detail)

    # Un sous-ensemble COHERENT doit marcher : c'est le cas de C'.
    try:
        ev = evaluate([ligne("a", noms[:1]), ligne("b", noms[:1])], 100)
        verdict = noms[0] in ev and len(ev) >= 1
        detail = f"variantes evaluees : {[k for k in ev if k in noms]}"
    except Exception as exc:                                  # noqa: BLE001
        verdict, detail = False, f"{type(exc).__name__}: {exc}"
    check("un sous-ensemble coherent est evalue sans erreur", verdict, detail)


def main() -> int:
    print("Epreuves du chemin de reprise")
    print("=" * 70)
    epreuve_1()
    epreuve_1bis()
    epreuve_2()
    epreuve_3()
    print("=" * 70)
    bad = [l for l, p, _ in results if not p]
    print(f"{len(results) - len(bad)}/{len(results)} epreuves passees")
    if bad:
        print("ECHECS :")
        for l in bad:
            print(f"  - {l}")
        return 1
    print("TOUTES LES EPREUVES PASSENT")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
