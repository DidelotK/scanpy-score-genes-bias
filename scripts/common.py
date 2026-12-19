"""Utilitaires partagés : téléchargement reproductible et parsing des métadonnées GEO.

Aucune donnée n'est commitée : tout atterrit dans data/, qui est gitignoré.
Chaque téléchargement est vérifié par taille + SHA256 enregistré dans
data/checksums.json, pour qu'une réexécution sur une machine vierge soit
détectablement identique.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import re
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"

UA = "recherche-bio-horloges/0.1 (academic replication study; python-urllib)"


def _opener() -> urllib.request.OpenerDirector:
    op = urllib.request.build_opener()
    op.addheaders = [("User-Agent", UA)]
    return op


def download(url: str, dest: Path, *, force: bool = False) -> Path:
    """Télécharge url vers dest si absent. Renvoie dest.

    Lève une exception en cas d'échec : on ne poursuit jamais sur une donnée
    manquante ou tronquée.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and not force:
        print(f"  [cache] {dest.name} ({dest.stat().st_size:,} o)")
        return dest
    print(f"  [get ] {url}")
    tmp = dest.with_suffix(dest.suffix + ".part")
    with _opener().open(url, timeout=180) as r, open(tmp, "wb") as f:
        if r.status != 200:
            raise RuntimeError(f"HTTP {r.status} pour {url}")
        while chunk := r.read(1 << 20):
            f.write(chunk)
    tmp.replace(dest)
    print(f"  [ok  ] {dest.name} ({dest.stat().st_size:,} o)")
    return dest


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def record_checksum(path: Path) -> None:
    """Enregistre taille+sha256 dans data/checksums.json (traçabilité)."""
    reg = DATA / "checksums.json"
    cur = json.loads(reg.read_text()) if reg.exists() else {}
    cur[path.name] = {"bytes": path.stat().st_size, "sha256": sha256(path)}
    reg.write_text(json.dumps(cur, indent=2, sort_keys=True))


def fetch_geo_metadata(gse: str, dest: Path) -> Path:
    """Récupère les métadonnées par échantillon (format SOFT 'brief')."""
    url = (
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
        f"?acc={gse}&targ=gsm&form=text&view=brief"
    )
    return download(url, dest)


def parse_geo_samples(soft_path: Path) -> list[dict]:
    """Parse un SOFT 'brief' en une liste de dicts (un par GSM).

    Chaque dict contient au minimum 'gsm' et 'title', plus une clé par
    caractéristique 'key: value' déclarée dans !Sample_characteristics_ch1.
    """
    samples: list[dict] = []
    cur: dict | None = None
    opener = gzip.open if soft_path.suffix == ".gz" else open
    with opener(soft_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("^SAMPLE"):
                if cur:
                    samples.append(cur)
                cur = {"gsm": line.split("=", 1)[1].strip()}
            elif cur is None:
                continue
            elif line.startswith("!Sample_title"):
                cur["title"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_characteristics_ch1"):
                val = line.split("=", 1)[1].strip()
                if ":" in val:
                    k, v = val.split(":", 1)
                    cur[k.strip().lower()] = v.strip()
            elif line.startswith("!Sample_geo_accession"):
                cur["gsm"] = line.split("=", 1)[1].strip()
    if cur:
        samples.append(cur)
    return samples


_AGE_RE = re.compile(r"(\d+(?:\.\d+)?)")


def parse_age(raw: str | None) -> float | None:
    """Extrait un âge numérique d'une chaîne GEO ('72', '72 years old', ...)."""
    if raw is None:
        return None
    m = _AGE_RE.search(str(raw))
    if not m:
        return None
    age = float(m.group(1))
    # Garde-fou : un âge humain hors de [0, 120] signale un mauvais champ.
    return age if 0 <= age <= 120 else None


def die(msg: str) -> None:
    """Arrêt franc : on ne fabrique jamais un résultat sur donnée manquante."""
    print(f"\nECHEC: {msg}", file=sys.stderr)
    sys.exit(1)
