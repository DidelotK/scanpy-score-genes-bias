"""Télécharge la signature SenMayo depuis MSigDB (source versionnée).

Signature  : SAUL_SEN_MAYO (MSigDB systematic name M45803)
Publication: Saul D, Kosinsky RL, Atkinson EJ, et al. "A new gene set identifies
             senescent cells and predicts senescence-associated pathways across
             tissues." Nature Communications 13, 4827 (2022).
             PMID 35974106 — doi:10.1038/s41467-022-32552-1
Source exacte dans MSigDB : "Supplementary Data 1" de cette publication.

NOTE HONNETE : la publication annonce 125 gènes ; MSigDB en expose 124. L'écart
(1 gène, vraisemblablement un symbole déprécié non remappé) est enregistré dans
le JSON de sortie et mentionné dans le rapport. On n'ajoute aucun gène à la main.

Usage : python scripts/download_senmayo.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
# Execute avec -I (isolation) : le dossier scripts/ n'est pas dans sys.path.
# On l'ajoute explicitement ; il ne contient que le code de ce depot.
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import json

from common import DATA, download, record_checksum, die

MSIGDB_URL = (
    "https://www.gsea-msigdb.org/gsea/msigdb/download_geneset.jsp"
    "?geneSetName=SAUL_SEN_MAYO&fileType=json"
)

# Sous-ensemble inflammatoire de SenMayo (chimiokines, interleukines, TNF et
# leurs recepteurs). Sert au controle descriptif "inflammaging" prevu dans
# QUESTION.md section 6. Defini par prefixe de symbole, de facon mecanique et
# verifiable, pas par jugement cas par cas.
INFLAMMATORY_PREFIXES = ("CCL", "CXCL", "CXCR", "IL", "TNF", "CSF", "MIF", "C3")


def main() -> None:
    raw = DATA / "senmayo" / "SAUL_SEN_MAYO.json"
    download(MSIGDB_URL, raw)
    record_checksum(raw)

    payload = json.loads(raw.read_text())
    if "SAUL_SEN_MAYO" not in payload:
        die("reponse MSigDB inattendue : cle SAUL_SEN_MAYO absente")
    entry = payload["SAUL_SEN_MAYO"]
    genes = sorted(set(entry["geneSymbols"]))
    if not genes:
        die("liste de genes vide renvoyee par MSigDB")

    inflam = [g for g in genes if g.startswith(INFLAMMATORY_PREFIXES)]
    non_inflam = [g for g in genes if g not in set(inflam)]

    out = {
        "name": "SAUL_SEN_MAYO",
        "systematic_name": entry.get("systematicName"),
        "pmid": entry.get("pmid"),
        "exact_source": entry.get("exactSource"),
        "msigdb_url": MSIGDB_URL,
        "n_genes": len(genes),
        "n_genes_claimed_in_paper": 125,
        "genes": genes,
        "n_inflammatory": len(inflam),
        "inflammatory": inflam,
        "non_inflammatory": non_inflam,
        "citation": (
            "Saul D, Kosinsky RL, Atkinson EJ, et al. A new gene set identifies "
            "senescent cells and predicts senescence-associated pathways across "
            "tissues. Nat Commun 13, 4827 (2022). doi:10.1038/s41467-022-32552-1"
        ),
    }
    dest = DATA / "senmayo" / "senmayo_genes.json"
    dest.write_text(json.dumps(out, indent=2))
    print(f"\nSenMayo : {len(genes)} genes ({len(inflam)} inflammatoires, "
          f"{len(non_inflam)} non-inflammatoires) -> {dest}")
    if len(genes) != 125:
        print(f"  ATTENTION : {len(genes)} genes exposes par MSigDB "
              f"contre 125 annonces dans la publication.")


if __name__ == "__main__":
    main()
