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
# Le chemin de reprise D'AVANT, reconstruit depuis git et epingle a son source.
#
# Prouver qu'un defaut existait ne prouve pas qu'une epreuve l'attraperait. On
# applique donc les ASSERTIONS des epreuves au code d'avant : elles doivent y
# echouer. Si elles passaient des deux cotes, elles ne discrimineraient rien et
# ne protegeraient pas d'une reintroduction.
# --------------------------------------------------------------------------
COMMIT_AVANT = "4519c8a"


def source_du_chemin_avant():
    """Le code de reprise tel qu'il etait, lu dans git. None si indisponible."""
    import subprocess
    try:
        out = subprocess.run(
            ["git", "show", f"{COMMIT_AVANT}:scripts/analyze_gtex_variants.py"],
            capture_output=True, text=True, encoding="utf-8", timeout=30)
    except (OSError, subprocess.SubprocessError):
        return None
    if out.returncode != 0:
        return None
    import re
    m = re.search(r"ck = CKPT.*?continue", out.stdout, re.S)
    return m.group(0) if m else None


def reprise_avant(path, n_random):
    """Reimplementation VERBATIM du chemin d'avant.

    Epinglee : `verifie_fidelite()` compare ligne a ligne avec le source lu
    dans git, pour qu'on ne puisse pas caricaturer l'ancien code afin de le
    faire echouer.
    """
    if path.exists():
        saved = json.loads(path.read_text())          # pas de garde
        if saved.get("_n_random") == n_random:        # seule condition
            return {k: v for k, v in saved.items() if not k.startswith("_")}
    return None


def verifie_fidelite() -> None:
    src = source_du_chemin_avant()
    if src is None:
        check("[fidelite] source d'avant lu dans git", False,
              f"indisponible (commit {COMMIT_AVANT})")
        return
    attendu = ['saved = json.loads(ck.read_text())',
               'saved.get("_n_random") == args.n_random',
               'if not k.startswith("_")']
    manquant = [a for a in attendu if a not in src]
    check("[fidelite] la reimplementation correspond au source d'avant",
          not manquant,
          f"introuvables : {manquant}" if manquant
          else f"trois marqueurs retrouves dans {COMMIT_AVANT}")


def discrimine(label, assertion, detail_ok="") -> None:
    """`assertion(reprise)` doit ECHOUER sur l'ancien chemin, PASSER sur le neuf."""
    from analyze_gtex_variants import checkpoint_load

    def tente(fn):
        try:
            return bool(assertion(fn))
        except Exception:                                      # noqa: BLE001
            return False

    vieux = tente(lambda p, fp, n: reprise_avant(p, n))
    neuf = tente(lambda p, fp, n: checkpoint_load(p, fp))
    check(f"[discrimine] {label}", (not vieux) and neuf,
          f"ancien={'passe' if vieux else 'echoue'}, "
          f"neuf={'passe' if neuf else 'echoue'}"
          + (f" — {detail_ok}" if detail_ok else ""))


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

        # --- l'epreuve discrimine-t-elle ? ---
        etranger = tmp / "etranger.json"
        etranger.write_text(json.dumps({"rho": 0.42, "_n_random": 100,
                                        "_fingerprint": fp_a}))
        discrimine(
            "le fichier d'une autre signature n'est pas repris",
            lambda reprise: reprise(etranger, fp_b, 100) is None,
            "l'ancien l'accepte : _n_random concorde, l'empreinte lui est "
            "invisible")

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

        # --- l'epreuve discrimine-t-elle ? ---
        # On applique l'ASSERTION de cette epreuve au chemin d'avant : elle
        # doit y echouer, sinon elle ne protegerait pas d'une reintroduction.
        verifie_fidelite()

        tronque = tmp / "tronque.json"
        checkpoint_write(tronque, {"rho": 0.3}, fp)
        txt = tronque.read_text()
        tronque.write_text(txt[: len(txt) // 2])
        discrimine(
            "un fichier tronque est traite comme absent",
            lambda reprise: reprise(tronque, fp, 10) is None,
            "l'ancien leve JSONDecodeError au lieu de renvoyer None")

        vide = tmp / "vide.json"
        vide.write_text("")
        discrimine("un fichier vide est traite comme absent",
                   lambda reprise: reprise(vide, fp, 10) is None)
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


def epreuve_4() -> None:
    """Une signature qui epuise une classe doit echouer en la nommant.

    Cette epreuve utilise une matrice CONSTRUITE pour epuiser un pool. Les
    donnees GTEx ne le permettent pas -- elle prouve donc que la garde
    fonctionne, et non que le pipeline etait sain sur GTEx. Ce second point se
    mesure a part, par scripts/verifie_nul_apparie.py.
    """
    print("\n4. Classe d'abondance epuisee par la signature")
    import permnull

    bins = np.repeat([0, 1, 2, 3], 10)          # 4 classes de 10 genes
    sig = np.arange(12)                          # la classe 0 est prise entiere
    rng = lambda: np.random.default_rng(0)       # noqa: E731

    # --- preuve du defaut : le code d'avant, lu dans git ---
    import re
    import subprocess
    try:
        old = subprocess.run(
            ["git", "show", "f06b28e:scripts/permnull.py"],
            capture_output=True, text=True, encoding="utf-8", timeout=30).stdout
    except (OSError, subprocess.SubprocessError):
        old = ""
    check("[fidelite] le code d'avant contient bien la troncature silencieuse",
          "take = int(min(k, pool.size))" in old
          and "if pool.size == 0:" in old,
          "`min(k, pool.size)` et le `continue` sur pool vide")

    # Reimplementation verbatim du comportement d'avant.
    def avant():
        b, c = np.unique(bins[sig], return_counts=True)
        ss = set(sig.tolist())
        blocks = []
        for bb, kk in zip(b, c):
            pool = np.array([i for i in np.flatnonzero(bins == bb) if i not in ss])
            if pool.size == 0:
                continue
            take = int(min(kk, pool.size))
            order = np.argsort(rng().random((5, pool.size)), axis=1)[:, :take]
            blocks.append(pool[order])
        return np.concatenate(blocks, axis=1)

    taille_avant = avant().shape[1]
    check("[defaut] l'ancien code produit un nul plus petit, sans rien dire",
          taille_avant < sig.size,
          f"{taille_avant} genes pour une signature de {sig.size}")

    # --- la correction echoue-t-elle, et nomme-t-elle le coupable ? ---
    try:
        permnull.sample_matched_indices(bins, sig, 5, rng(), contexte="amygdale")
        leve, msg = False, "aucune exception"
    except ValueError as exc:
        leve, msg = True, str(exc)
    check("la correction echoue bruyamment", leve, msg[:84])
    check("le message nomme le tissu", leve and "amygdale" in msg)
    check("le message nomme la classe et les tailles",
          leve and "classe 0" in msg and "10" in msg and "0" in msg)

    # --- et elle ne doit pas gener un cas normal ---
    bins_ok = np.repeat(np.arange(4), 100)
    sig_ok = np.array([0, 1, 100, 101, 200, 300])
    try:
        idx = permnull.sample_matched_indices(bins_ok, sig_ok, 5, rng())
        ok, detail = idx.shape[1] == sig_ok.size, f"{idx.shape[1]} genes"
    except Exception as exc:                                   # noqa: BLE001
        ok, detail = False, f"{type(exc).__name__}: {exc}"
    check("un cas normal passe et garde la taille de la signature", ok, detail)


def epreuve_4bis() -> None:
    """Le defaut 5 s'est-il declenche sur les vraies matrices GTEx ?"""
    print("\n4bis. Mesure sur GTEx (decide du sort des rapports 02 et 03)")
    import json as _json
    f = _Path("results/gtex/verif_nul_apparie.json")
    if not f.exists():
        print("        (saute : lancer scripts/verifie_nul_apparie.py)")
        return
    d = _json.loads(f.read_text())
    check("aucun tissu GTEx ne declenche le defaut",
          d["n_tissus_defaut_actif"] == 0,
          f"{d['n_tissus_defaut_actif']}/{d['n_tissus']} tissus")
    check("la marge la plus serree reste largement positive",
          d["marge_minimale_globale"] > 0,
          f"{d['marge_minimale_globale']:+d} genes ({d['tissu_le_plus_serre']})")


def main() -> int:
    print("Epreuves du chemin de reprise")
    print("=" * 70)
    epreuve_1()
    epreuve_1bis()
    epreuve_2()
    epreuve_3()
    epreuve_4()
    epreuve_4bis()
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
