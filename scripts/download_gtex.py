"""GTEx v8 — telecharge les annotations et decoupe la matrice TPM par tissu.

Source  : GTEx Analysis v8, fichiers publics (aucun acces controle).
          https://gtexportal.org/ — miroir Google Cloud "adult-gtex".
Citation: GTEx Consortium. "The GTEx Consortium atlas of genetic regulatory
          effects across human tissues." Science 369, 1318-1330 (2020).
          doi:10.1126/science.aaz1776

Version v8 et non v10 : c'est celle qu'utilise markeR, dont cette analyse teste
le modele nul (voir QUESTION-02.md).

Fichiers telecharges :
  - GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt   (20 ko ; AGE, SEX)
  - GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt    (11 Mo ; SMTSD, SMAFRZE)
  - GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz  (1,6 Go)

ATTENTION : l'age GTEx n'est publie qu'en tranches de 10 ans. C'est une donnee
ouverte ; l'age exact est sous acces controle dbGaP et n'est PAS utilise ici.

Le gros fichier est lu en flux par blocs de genes et redistribue en un fichier
parquet par tissu, sans jamais charger la matrice entiere en memoire.

Usage : python scripts/download_gtex.py [--chunk 2000]
"""
from __future__ import annotations

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parent))

import argparse
import gzip
import re

import numpy as np
import pandas as pd

from common import DATA, die, download, record_checksum

BASE = "https://storage.googleapis.com/adult-gtex"
ANNOT = f"{BASE}/annotations/v8/metadata-files"
SUBJ_URL = f"{ANNOT}/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"
SAMP_URL = f"{ANNOT}/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
TPM_URL = (f"{BASE}/bulk-gex/v8/rna-seq/"
           "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz")

MIN_SAMPLES = 70            # QUESTION-02.md sect. 3
AGE_MIDPOINT = {"20-29": 25, "30-39": 35, "40-49": 45,
                "50-59": 55, "60-69": 65, "70-79": 75}

GTEX = DATA / "GTEx_v8"


def slugify(tissue: str) -> str:
    s = tissue.lower().replace("-", " ").replace("(", " ").replace(")", " ")
    s = re.sub(r"[^a-z0-9]+", "_", s)
    return s.strip("_")


def build_sample_table() -> pd.DataFrame:
    """Table des echantillons retenus : SAMPID, sujet, tissu, age."""
    subj_p = download(SUBJ_URL, GTEX / "SubjectPhenotypes.txt")
    samp_p = download(SAMP_URL, GTEX / "SampleAttributes.txt")
    record_checksum(subj_p)
    record_checksum(samp_p)

    subj = pd.read_csv(subj_p, sep="\t")
    samp = pd.read_csv(samp_p, sep="\t", low_memory=False)

    for col in ("SAMPID", "SMTSD", "SMAFRZE"):
        if col not in samp.columns:
            die(f"colonne {col} absente de SampleAttributes")

    samp = samp[samp["SMAFRZE"] == "RNASEQ"].copy()
    samp["SUBJID"] = samp["SAMPID"].str.split("-").str[:2].str.join("-")
    samp = samp.merge(subj[["SUBJID", "AGE", "SEX"]], on="SUBJID", how="inner")

    unknown = set(samp["AGE"].unique()) - set(AGE_MIDPOINT)
    if unknown:
        die(f"tranches d'age inattendues : {sorted(unknown)}")
    samp["age"] = samp["AGE"].map(AGE_MIDPOINT).astype(float)

    # Un echantillon par sujet et par tissu (regle fixee a l'avance).
    before = len(samp)
    samp = samp.sort_values("SAMPID").drop_duplicates(["SUBJID", "SMTSD"])
    print(f"  {before:,} echantillons RNASEQ -> {len(samp):,} apres "
          f"deduplication sujet x tissu")

    counts = samp["SMTSD"].value_counts()
    keep = counts[counts >= MIN_SAMPLES].index
    samp = samp[samp["SMTSD"].isin(keep)].copy()
    print(f"  {len(counts)} tissus -> {len(keep)} tissus a >= {MIN_SAMPLES} "
          f"echantillons ({len(samp):,} echantillons retenus)")
    if len(keep) < 40:
        die(f"seulement {len(keep)} tissus retenus, inattendu")

    samp["tissue_slug"] = samp["SMTSD"].map(slugify)
    cols = ["SAMPID", "SUBJID", "SMTSD", "tissue_slug", "age", "AGE", "SEX"]
    out = samp[cols].rename(columns={"SAMPID": "sampid", "SUBJID": "subjid",
                                     "SMTSD": "tissue"})
    out.to_csv(GTEX / "samples.csv", index=False)
    return out


def split_by_tissue(samples: pd.DataFrame, chunk: int) -> None:
    """Lit le GCT en flux et ecrit un parquet de genes x echantillons par tissu."""
    tpm_p = download(TPM_URL, GTEX / "gene_tpm_v8.gct.gz")
    record_checksum(tpm_p)

    tissues = sorted(samples["tissue_slug"].unique())
    done = [t for t in tissues if (GTEX / "tissues" / f"{t}.parquet").exists()]
    if len(done) == len(tissues):
        print(f"  [cache] {len(tissues)} tissus deja decoupes")
        return
    (GTEX / "tissues").mkdir(parents=True, exist_ok=True)

    with gzip.open(tpm_p, "rt") as f:
        if not f.readline().startswith("#1."):
            die("en-tete GCT inattendu (ligne 1)")
        n_genes, n_samples = (int(x) for x in f.readline().split())
        header = f.readline().rstrip("\n").split("\t")
        print(f"  GCT : {n_genes:,} genes x {n_samples:,} echantillons")

        col_of = {s: i for i, s in enumerate(header[2:])}
        wanted = {}
        for t in tissues:
            ids = samples.loc[samples["tissue_slug"] == t, "sampid"]
            idx = [col_of[s] for s in ids if s in col_of]
            if len(idx) < MIN_SAMPLES:
                die(f"{t} : {len(idx)} colonnes trouvees dans le GCT, "
                    f"attendu >= {MIN_SAMPLES}")
            wanted[t] = (np.array(idx), [s for s in ids if s in col_of])

        parts = {t: [] for t in tissues}
        names: list[str] = []
        usecols = [1] + [i + 2 for i in range(n_samples)]
        reader = pd.read_csv(f, sep="\t", header=None, usecols=usecols,
                             chunksize=chunk, low_memory=False,
                             dtype={1: str})
        seen = 0
        for block in reader:
            sym = block[1].astype(str).values
            vals = block.drop(columns=[1]).to_numpy(dtype=np.float32)
            names.extend(sym)
            for t, (idx, _) in wanted.items():
                parts[t].append(vals[:, idx])
            seen += len(block)
            if seen % (chunk * 5) == 0:
                print(f"    {seen:,}/{n_genes:,} genes lus", flush=True)

    print(f"    {seen:,} genes lus, ecriture des {len(tissues)} tissus")
    for t in tissues:
        mat = np.vstack(parts[t])
        df = pd.DataFrame(mat, index=names, columns=wanted[t][1])
        # Doublons de symbole : on garde le plus exprime (regle de l'analyse 01).
        order = np.argsort(-df.mean(axis=1).to_numpy())
        df = df.iloc[order]
        df = df[~df.index.duplicated(keep="first")]
        df.index.name = "gene"
        df.to_parquet(GTEX / "tissues" / f"{t}.parquet")
        parts[t] = []
        print(f"    {t:<48} {df.shape[0]:,} genes x {df.shape[1]} ech.")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--chunk", type=int, default=2000)
    args = ap.parse_args()

    print("== GTEx v8 ==")
    samples = build_sample_table()
    split_by_tissue(samples, args.chunk)
    print(f"\n  -> {GTEX / 'samples.csv'}")
    print(f"  -> {GTEX / 'tissues'}/*.parquet")


if __name__ == "__main__":
    main()
