"""GSE113957 — fibroblastes dermiques humains, RNA-seq, 143 donneurs de 1 a 94 ans.

Accession : GSE113957 (GEO)
Plateforme: GPL16791 / GPL18573 (Illumina HiSeq 2500 / NextSeq 500, Homo sapiens)
Citation  : Fleischer JG, Schulte R, Tsai HH, et al. "Predicting age from the
            transcriptome of human dermal fibroblasts." Genome Biology 19, 221
            (2018). doi:10.1186/s13059-018-1599-6
Donnees   : GSE113957_fpkm.txt.gz (matrice FPKM deposee par les auteurs, ~7 Mo)

ATTENTION (limite actee dans QUESTION.md sect. 4) : il s'agit de fibroblastes
MIS EN CULTURE, pas de tissu frais. La culture induit sa propre senescence
replicative, independante de l'age du donneur.

Usage : python scripts/download_gse113957.py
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

GSE = "GSE113957"
FPKM_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113957/suppl/"
    "GSE113957_fpkm.txt.gz"
)


def main() -> None:
    d = DATA / GSE
    print(f"== {GSE} : fibroblastes dermiques (peau, en culture) ==")

    expr_gz = download(FPKM_URL, d / "GSE113957_fpkm.txt.gz")
    record_checksum(expr_gz)
    soft = fetch_geo_metadata(GSE, d / f"{GSE}_samples.soft.txt")
    record_checksum(soft)

    # --- metadonnees ---
    samples = parse_geo_samples(soft)
    rows = []
    for s in samples:
        age = parse_age(s.get("age"))
        if age is None:
            continue
        rows.append({
            "gsm": s["gsm"],
            "title": s.get("title", ""),
            "cell_id": s.get("cell id", ""),
            "age": age,
            "sex": s.get("sex", ""),
            "disease": s.get("disease", ""),
        })
    meta = pd.DataFrame(rows)
    if meta.empty:
        die(f"{GSE} : aucun age exploitable dans les metadonnees GEO")

    # Pre-specifie : on ne garde que les donneurs sains. Les 10 patients
    # Hutchinson-Gilford (progeria) sont exclus car leur age chronologique ne
    # reflete pas leur etat biologique -- c'est le point meme de leur inclusion
    # dans la publication d'origine.
    before = len(meta)
    meta = meta[meta["disease"].str.strip().str.lower() == "normal"].copy()
    print(f"  metadonnees : {before} echantillons ages -> {len(meta)} sains "
          f"(exclusion progeria, prevue)")

    # --- expression ---
    # Le fichier est indexe par transcrit RefSeq (NM_/NR_). Le symbole de gene
    # est le premier champ de la colonne "Annotation/Divergence", de la forme
    # "SYMBOL|alias1|alias2|...|cytoband|biotype".
    with gzip.open(expr_gz, "rt") as f:
        raw = pd.read_csv(f, sep="\t", low_memory=False)
    ANNOT = "Annotation/Divergence"
    if ANNOT not in raw.columns:
        die(f"{GSE} : colonne '{ANNOT}' absente du fichier FPKM")

    annot_cols = ["Transcript ID", "chr", "start", "end", "strand", "Length",
                  "Copies", ANNOT]
    missing_annot = [c for c in annot_cols if c not in raw.columns]
    if missing_annot:
        die(f"{GSE} : colonnes d'annotation attendues absentes : {missing_annot}")

    symbols = raw[ANNOT].astype(str).str.split("|").str[0].str.strip()
    expr = raw.drop(columns=annot_cols)
    expr.index = symbols.values
    print(f"  matrice FPKM : {len(raw):,} transcrits x {expr.shape[1]} echantillons")

    # Plusieurs transcrits par gene : on garde le transcrit le plus exprime en
    # moyenne (meme regle que pour les sondes de GSE53890), fixee a l'avance.
    expr = expr.apply(pd.to_numeric, errors="coerce")
    order = np.argsort(-expr.mean(axis=1).to_numpy())
    expr = expr.iloc[order]
    expr = expr[~expr.index.duplicated(keep="first")]
    # Masque booleen, PAS .loc[liste] (voir note dans download_gse164471.py).
    _idx = pd.Index(expr.index.astype(str))
    expr = expr[~_idx.str.lower().isin(["", "nan", "-", "none"])]
    print(f"  -> {expr.shape[0]:,} genes uniques apres agregation des transcrits")

    # Les colonnes de GSE113957_fpkm.txt.gz sont nommees d'apres les echantillons,
    # pas d'apres les GSM. On apparie via le titre GEO, qui est la source de
    # verite; tout echantillon non appariable est signale et ecarte.
    cols = {c.strip(): c for c in expr.columns}
    meta["col"] = meta["title"].str.strip().map(cols)
    unmatched = meta["col"].isna().sum()
    if unmatched:
        # Repli : appariement par identifiant de lignee cellulaire (AG....).
        fallback = {}
        for c in expr.columns:
            for cid in meta["cell_id"].dropna().unique():
                if cid and cid in c:
                    fallback[cid] = c
        miss = meta["col"].isna()
        meta.loc[miss, "col"] = meta.loc[miss, "cell_id"].map(fallback)
        still = meta["col"].isna().sum()
        print(f"  appariement titre : {unmatched} non apparies -> "
              f"{still} apres repli par cell id")
        if still:
            print("  echantillons non apparies (ecartes) :",
                  meta.loc[meta['col'].isna(), 'title'].tolist()[:10])
        meta = meta.dropna(subset=["col"])

    if len(meta) < 30:
        die(f"{GSE} : seulement {len(meta)} echantillons apparies, "
            f"insuffisant par rapport a l'effectif annonce (143)")

    expr = expr[meta["col"].tolist()]
    expr.columns = meta["gsm"].tolist()

    expr.to_parquet(d / "expression.parquet")
    meta.drop(columns=["col"]).to_csv(d / "metadata.csv", index=False)
    print(f"  -> {len(meta)} echantillons, ages {meta['age'].min():.0f}"
          f"-{meta['age'].max():.0f} ans")
    print(f"  -> {d / 'expression.parquet'}")


if __name__ == "__main__":
    main()
