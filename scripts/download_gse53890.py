"""GSE53890 — cortex frontal humain, microarray Affymetrix U133 Plus 2.0.

Accession : GSE53890 (GEO)
Plateforme: GPL570 (Affymetrix Human Genome U133 Plus 2.0 Array)
Citation  : Lu T, Aron L, Zullo J, et al. "REST and stress resistance in ageing
            and Alzheimer's disease." Nature 507, 448-454 (2014).
            doi:10.1038/nature13163
Donnees   : GSE53890_series_matrix.txt.gz (valeurs normalisees deposees)
            + table de la plateforme GPL570 pour la correspondance
            sonde -> symbole de gene (~86 Mo, telechargee une seule fois).

Seuls les cerveaux non pathologiques sont analyses : les echantillons Alzheimer
de cette serie sont exclus (exclusion prevue -- l'age chronologique d'un cerveau
AD ne mesure pas la meme chose). Les echantillons AD sont identifies par leur
titre GEO.

Usage : python scripts/download_gse53890.py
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

from common import DATA, die, download, parse_age, record_checksum

GSE = "GSE53890"
MATRIX_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53890/matrix/"
    "GSE53890_series_matrix.txt.gz"
)
GPL_URL = (
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
    "?acc=GPL570&targ=self&form=text&view=full"
)


def read_series_matrix(path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Renvoie (expression indexee par sonde, metadonnees par echantillon)."""
    header: dict[str, list[str]] = {}
    rows, cols = [], None
    in_table = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                parts = [p.strip('"') for p in line.split("\t")]
                if cols is None:
                    cols = parts[1:]
                else:
                    rows.append(parts)
            elif line.startswith("!Sample_"):
                key, _, rest = line.partition("\t")
                vals = [v.strip('"') for v in rest.split("\t")]
                header.setdefault(key[1:], []).append(vals)

    if cols is None or not rows:
        die(f"{GSE} : table d'expression absente du series matrix")

    idx = [r[0] for r in rows]
    data = np.array([[np.nan if v in ("", "null", "NA") else float(v)
                      for v in r[1:]] for r in rows], dtype=float)
    expr = pd.DataFrame(data, index=idx, columns=cols)

    gsms = header["Sample_geo_accession"][0]
    titles = header["Sample_title"][0]
    meta = pd.DataFrame({"gsm": gsms, "title": titles})
    for block in header.get("Sample_characteristics_ch1", []):
        if not block:
            continue
        key = block[0].split(":", 1)[0].strip().lower() if ":" in block[0] else None
        if key:
            meta[key] = [v.split(":", 1)[1].strip() if ":" in v else "" for v in block]
    return expr, meta


def load_gpl570_symbols(path) -> pd.Series:
    """Correspondance sonde -> symbole de gene, depuis la table GPL570."""
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                break
        else:
            die("GPL570 : marqueur !platform_table_begin introuvable")
        tbl = pd.read_csv(f, sep="\t", low_memory=False)
    if "Gene Symbol" not in tbl.columns:
        die(f"GPL570 : colonne 'Gene Symbol' absente (colonnes: {list(tbl.columns)[:8]})")
    tbl = tbl[["ID", "Gene Symbol"]].dropna()
    # Une sonde peut pointer plusieurs genes ("A /// B") : on ecarte ces sondes
    # ambigues plutot que d'en choisir une arbitrairement.
    tbl = tbl[~tbl["Gene Symbol"].astype(str).str.contains("///")]
    return pd.Series(tbl["Gene Symbol"].astype(str).values, index=tbl["ID"].astype(str).values)


def main() -> None:
    d = DATA / GSE
    print(f"== {GSE} : cortex frontal (cerveau) ==")

    mat = download(MATRIX_URL, d / "series_matrix.txt.gz")
    record_checksum(mat)
    gpl = download(GPL_URL, DATA / "GPL570" / "GPL570_full.txt")
    record_checksum(gpl)

    expr, meta = read_series_matrix(mat)
    print(f"  matrice : {expr.shape[0]:,} sondes x {expr.shape[1]} echantillons")

    meta["age"] = meta["age"].map(parse_age) if "age" in meta.columns else None
    meta = meta.dropna(subset=["age"])
    if meta.empty:
        die(f"{GSE} : aucun age exploitable")

    # Exclusion prevue des cerveaux Alzheimer.
    before = len(meta)
    is_ad = meta["title"].str.contains("AD", case=True, regex=False)
    meta = meta[~is_ad].copy()
    print(f"  metadonnees : {before} -> {len(meta)} echantillons non-AD "
          f"(exclusion Alzheimer, prevue)")

    expr = expr[meta["gsm"].tolist()]

    # --- sondes -> symboles ---
    sym = load_gpl570_symbols(gpl)
    expr = expr.loc[expr.index.intersection(sym.index)]
    expr.index = sym.loc[expr.index].values
    # Plusieurs sondes par gene : on garde la sonde la plus exprimee en moyenne,
    # regle fixee a l'avance et appliquee uniformement.
    order = np.argsort(-expr.mean(axis=1).to_numpy())
    expr = expr.iloc[order]
    expr = expr[~expr.index.duplicated(keep="first")]
    print(f"  -> {expr.shape[0]:,} genes uniques apres mapping GPL570")

    if expr.shape[0] < 10000:
        die(f"{GSE} : seulement {expr.shape[0]} genes apres mapping, suspect")

    expr.to_parquet(d / "expression.parquet")
    meta.to_csv(d / "metadata.csv", index=False)
    print(f"  -> {len(meta)} echantillons, ages {meta['age'].min():.0f}"
          f"-{meta['age'].max():.0f} ans")
    print(f"  -> {d / 'expression.parquet'}")


if __name__ == "__main__":
    main()
