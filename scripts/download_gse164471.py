"""GSE164471 — muscle squelettique humain (vastus lateralis), RNA-seq, 53 donneurs.

Accession : GSE164471 (GEO)
Plateforme: GPL16791 (Illumina HiSeq 2500, Homo sapiens)
Citation  : Tumasian RA 3rd, Harish A, Kundu G, et al. "Skeletal muscle
            transcriptome in healthy aging." Nature Communications 12, 2014
            (2021). doi:10.1038/s41467-021-22168-2
            Etude GESTALT (Genetic and Epigenetic Signatures of Translational
            Aging Laboratory Testing), NIA / Baltimore Longitudinal Study.
Donnees   : GSE164471_GESTALT_Muscle_ENSG_counts_annotated.csv.gz (~5 Mo)
            Comptages bruts par gene ENSG + annotation (symbole en colonne
            "HG19en82 Gene Name").

On n'utilise PAS GSE164471_RAW.tar (14 Go) : la matrice de comptages annotee
deposee par les auteurs suffit et rend l'analyse rejouable sur une machine
ordinaire.

Usage : python scripts/download_gse164471.py
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
# Execute avec -I (isolation) : le dossier scripts/ n'est pas dans sys.path.
# On l'ajoute explicitement ; il ne contient que le code de ce depot.
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import gzip

import numpy as np
import pandas as pd

from common import (DATA, die, download, fetch_geo_metadata, parse_age,
                    parse_geo_samples, record_checksum)

GSE = "GSE164471"
COUNTS_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164471/suppl/"
    "GSE164471_GESTALT_Muscle_ENSG_counts_annotated.csv.gz"
)
SYMBOL_COL = "HG19en82 Gene Name"


def main() -> None:
    d = DATA / GSE
    print(f"== {GSE} : muscle squelettique (vastus lateralis) ==")

    counts_gz = download(COUNTS_URL, d / "counts_annotated.csv.gz")
    record_checksum(counts_gz)
    soft = fetch_geo_metadata(GSE, d / f"{GSE}_samples.soft.txt")
    record_checksum(soft)

    # --- metadonnees ---
    rows = []
    for s in parse_geo_samples(soft):
        age = parse_age(s.get("age"))
        if age is None:
            continue
        rows.append({
            "gsm": s["gsm"],
            "title": s.get("title", ""),
            "age": age,
            "sex": s.get("gender", ""),
            "tissue": s.get("tissue", ""),
        })
    meta = pd.DataFrame(rows)
    if meta.empty:
        die(f"{GSE} : aucun age exploitable dans les metadonnees GEO")

    # --- expression ---
    with gzip.open(counts_gz, "rt") as f:
        df = pd.read_csv(f, low_memory=False)
    if SYMBOL_COL not in df.columns:
        die(f"{GSE} : colonne de symboles '{SYMBOL_COL}' absente du fichier")

    sample_cols = [c for c in df.columns if c.endswith("_COUNT")]
    print(f"  matrice : {len(df):,} genes x {len(sample_cols)} echantillons")
    if not sample_cols:
        die(f"{GSE} : aucune colonne d'echantillon (_COUNT) trouvee")

    expr = df[sample_cols].copy()
    expr.index = df[SYMBOL_COL].astype(str).str.strip().values
    expr = expr.apply(pd.to_numeric, errors="coerce")
    # Masque booleen, PAS .loc[liste] : sur un index comportant des doublons,
    # l'indexation par liste de labels est quadratique et sature la memoire.
    idx = pd.Index(expr.index.astype(str))
    expr = expr[~idx.str.lower().isin(["", "nan", "-", "none"])]
    # Plusieurs ENSG peuvent porter le meme symbole : on garde le plus exprime en
    # moyenne. Meme regle que pour les transcrits de GSE113957 et les sondes de
    # GSE53890, fixee a l'avance et appliquee uniformement aux trois jeux.
    n_before = len(expr)
    order = np.argsort(-expr.mean(axis=1).to_numpy())
    expr = expr.iloc[order]
    expr = expr[~expr.index.duplicated(keep="first")]
    print(f"  -> {len(expr):,} genes uniques apres deduplication "
          f"({n_before - len(expr):,} doublons de symbole ecartes)")
    # Colonnes du CSV = "<titre GEO>_COUNT". On retire le suffixe pour apparier
    # au !Sample_title de GEO, qui est la source de verite pour l'age.
    expr.columns = [c[: -len("_COUNT")] for c in sample_cols]

    titles = {t.strip(): t for t in meta["title"]}
    keep, gsms = [], []
    for c in expr.columns:
        t = titles.get(c.strip())
        if t is not None:
            keep.append(c)
            gsms.append(meta.loc[meta["title"] == t, "gsm"].iloc[0])
    missing = len(expr.columns) - len(keep)
    if missing:
        print(f"  {missing} colonne(s) sans metadonnees GEO -> ecartee(s)")
    if len(keep) < 30:
        die(f"{GSE} : seulement {len(keep)} echantillons apparies sur "
            f"{len(sample_cols)} (effectif annonce 53)")

    expr = expr[keep]
    expr.columns = gsms
    meta = meta[meta["gsm"].isin(gsms)].copy()

    expr.to_parquet(d / "expression.parquet")
    meta.to_csv(d / "metadata.csv", index=False)
    print(f"  -> {len(meta)} echantillons, ages {meta['age'].min():.0f}"
          f"-{meta['age'].max():.0f} ans")
    print(f"  -> {d / 'expression.parquet'}")


if __name__ == "__main__":
    main()
