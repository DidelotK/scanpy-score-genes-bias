# scanpy-score-genes-bias

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25533564.svg)](https://doi.org/10.5281/zenodo.25533564)

**This repository measures a defect of `scanpy.tl.score_genes`, and the effect of the fix proposed
upstream.** It evaluates a **measuring instrument**: it draws no biological or clinical conclusion
about ageing.

`score_genes` compares a gene set with control genes of similar abundance. It draws one group of
controls **per occupied expression bin** instead of one **per gene of the set**
([scverse/scanpy#3845](https://github.com/scverse/scanpy/issues/3845)). When a gene set is unevenly
spread over the bins, the score is biased. [PR #4373](https://github.com/scverse/scanpy/pull/4373)
proposes per-gene sampling; it is not merged.

## Main result

We test whether a score increases with age in 49 GTEx tissues, against two kinds of random gene
lists: matched on abundance (**matched null**) and drawn from all genes (**uniform null**). We count
how often the two disagree on p < 0.05.

| Gene lists | Comparisons | Disagreements, current scanpy | Disagreements, per-gene sampling |
|---|---:|---:|---:|
| 160 gene sets drawn at random from MSigDB | 7,837 | 902 | **85** |
| 13 published senescence/ageing gene sets | 637 | 87 | **17** |
| 26 random lists of the same sizes as those 13 | 1,274 | 61 | **10** |
| 40 of those MSigDB gene sets, on **single cells** (24 immune cell types) | 960 | 44 | **12** |

**The fix removes most of the problem, not all of it.** Most remaining disagreements oppose close
p-values on either side of 0.05, but 3 of the 10 on random lists oppose clearly different ones.

**Read these numbers with their limits:**

- They are **not counts of true associations**: the nulls ignore co-expression, p-values are
  uncorrected, and tissues share donors.
- All these tests are **one-sided**: only an increase with age can be significant. With a two-sided test,
  the MSigDB count goes from 1,123 to 132.
- Brain regions carry 59% of the 902 disagreements for 27% of the comparisons. The reduction ratio
  is 0.094 overall and 0.149 outside the brain.
- "Per-gene sampling" is our reimplementation of the PR's logic, not its code.
- One bulk dataset and one trait for analyses 01 to 05. **Analysis 06 now measures the defect on
  single-cell matrices** (one immune atlas, 1,821,725 cells, 108 donors): the fix cuts
  disagreements there too, but the bias itself is about eight times *smaller* than on bulk, and
  the `W` thresholds calibrated on bulk do **not** transfer. Still one dataset, still one trait,
  and single cells are covered only for blood-borne immune cell types.
- **These counts do not tell any individual reader whether their own result is affected, and
  analysis 07 shows we cannot tell them.** Structure alone — our own `W` statistic included —
  separates verdict flips from non-flips at AUROC 0.568, CI [0.519, 0.613]; catching 90% of the
  flips would mean flagging 86% of everything, and `W` does **worse than the plain size of the
  gene list** (0.666). `W` predicts how far a score moves, not whether a verdict crosses a
  threshold, because that also depends on where the p-value already stood. Three of the four
  pre-registered hypotheses are rejected and the fourth is undetermined.
- **The defect sits in the less used of the two main functions, and analysis 08 counts it.** On
  2026-12-24, Europe PMC indexed 277 documents containing both `score_genes` and `scanpy`, and
  68 containing `score_genes_cell_cycle` — against 5,753 for Seurat's `AddModuleScore` (20.8×)
  and 2,059 for `CellCycleScoring` (30.3×). Seurat samples per gene and is not affected. These
  are counts of a string in indexed text, not of works using the function, and they are lower
  bounds: Europe PMC indexes full text for open access only. The false-positive share is
  unknown and was not estimated.
- **On single-cell data, changing the random seed moves the cell ranking more than changing the
  weighting does.** Analysis 10 measures scanpy's agreement with itself across seeds at 0.9585,
  below its 0.9608 agreement with the per-gene draw; on 69.1% of pairs the two weightings agree
  with each other more closely than scanpy agrees with itself. The pre-registered materiality
  floor of 0.01 is not cleared, so that hypothesis is undetermined, not confirmed.
- **The A/B classification describes a mechanism; it does not predict which tools give similar
  scores.** Both class-B tools that sample agree more closely with scanpy (class A) than with
  pegasus (class B). What separates pegasus is its other settings, not its weighting — and
  analysis 10 does not isolate which setting, which is its heaviest limit.
- **`W` can be recalibrated for single cells, and it is worth doing** (observed/predicted 0.221
  when importing bulk coefficients, 1.132 when recalibrated in regime), **but at the level of a
  single comparison the link drops to rho 0.274** against 0.637 in bulk. Nothing shows the
  calibration holds for a cell type it has not seen.
- **No human outside the project has reviewed this work.**

## Measure it on your own data

Analysis 07 looked for a way to tell you *in advance*, from the structure of your gene set
alone, whether this defect changes your conclusion. **It failed.** So the repository offers
measurement instead of prediction: [`score_par_gene.py`](score_par_gene.py) is a single file
you can copy, depending only on `numpy` and `scipy` (`pandas` for reading a CSV).

```
python -I score_par_gene.py --matrice matrix.csv --liste genes.txt
python -I score_par_gene.py --matrice matrix.csv --liste genes.txt --variable age.txt --nul 2000
```

It scores your gene set both ways and shows the two results side by side — and, if you give it
the variable you are testing, the two correlations with their p-values, optionally against the
abundance-matched null this repository's analyses use.

Its `par_classe` mode is **numerically identical to `scanpy.tl.score_genes`, sampling
included**: `scripts/test_score_par_gene.py` requires agreement to 1e-10 against scanpy itself
(measured deviation 1.8e-15 on scanpy 1.10.4) and against this repository's own replica, by a
separate code path. That identity holds for versions sampling through numpy's global RNG;
1.13.1 changed the mechanism, so agreement there is statistical, not bit-for-bit. The sampling
*domain* — the thing under study — is the same in both.

Its `par_gene` mode is a **reimplementation of PR #4373's logic, not its code**. The tool
draws no biological or clinical conclusion, does not say which weighting is right, and passes
no verdict on your data.

## Reports

| | Report | Pre-registration (French) |
|---|---|---|
| **Analysis 10**, four abundance-matched weightings compared | [French](rapport-10-quatre-ponderations.md) | [`QUESTION-10.md`](QUESTION-10.md) |
| **Analysis 09**, recalibrating `W` for single cells | [French](rapport-09-calibration-cellules-uniques.md) | [`QUESTION-09.md`](QUESTION-09.md) |
| **Analysis 08**, how many published works use `score_genes`? | [French](rapport-08-usages-publies.md) | [`QUESTION-08.md`](QUESTION-08.md) |
| **Analysis 07**, can structure alone tell you in advance? **No** | [French](rapport-07-structure-ne-predit-pas.md) | [`QUESTION-07.md`](QUESTION-07.md) |
| **Analysis 06**, single-cell matrices | [English](report-06-en.md) · [French](rapport-06-cellules-uniques.md) | [`QUESTION-06.md`](QUESTION-06.md) |
| **Analysis 05**, randomly drawn published gene sets | [English](report-05-en.md) · [French](rapport-05-listes-publiees.md) | [`QUESTION-05.md`](QUESTION-05.md) |
| **Analysis 04**, list structure, 13 gene sets, random lists | [English](report-04-en.md) · [French](rapport-04-structure-artefact.md) | [`QUESTION-04.md`](QUESTION-04.md), [brief](BRIEF-04-multi-signatures.md) |
| Analysis 03, three ways of drawing controls | [French](rapport-03-variantes.md) | [`QUESTION-03.md`](QUESTION-03.md) |
| Analysis 02, 49 GTEx tissues (**superseded by 03**) | [French](rapport-02-gtex.md) | [`QUESTION-02.md`](QUESTION-02.md) |
| Analysis 01, SenMayo on three cohorts | [French](rapport-01-replication.md) | [`QUESTION.md`](QUESTION.md) |

The French versions are the reference. Pre-registrations stay in French: they are dated documents,
and amendments are only ever added at the end. Code comments are in French too.

## The three weightings compared

| | Weighting | Role |
|---|---|---|
| **A** | current `scanpy`: one control group per occupied bin | published behaviour |
| **B** | PR #4373, `ctrl_per_gene`: one group per gene of the set | **primary**, the proposed fix |
| **C** | Seurat | external comparator |

Our version of the current score is **numerically identical to `scanpy.tl.score_genes`** (scanpy
1.10.4, maximum difference 1.2·10⁻¹⁴): what is measured is the behaviour of the software.

## What each hypothesis gave

### Analysis 04: 13 published gene sets

The four hypotheses were committed on 20 December 2026, before any computation. Their thresholds were
set the same evening, after a calibration on synthetic lists and **before scoring any published gene
set**. One exception matters: the H1 threshold was set knowing its first measurement. No threshold
moved afterwards.

| | Question | Verdict | Key figure |
|---|---|---|---|
| **H1** | does the size of the bias follow the structure of the list? | **met**, on the replication only | partial ρ 0.661 (measurement, no verdict), then **0.728** on a second draw (threshold 0.40) |
| **H2** | at similar structure, does a published gene set suffer the same bias as a random list? | **met**, weak evidence | 13 out of 13 |
| **H3** | are senescence gene sets unevenly spread over the bins? | met, **serious reservation** | 10 out of the 11 that can be judged, above the 95th percentile |
| **H4** | does the fix remove **every** disagreement between the two nulls? | **rejected** | 87 → **17** out of 637; 7 gene sets out of 13 keep some |

- **H1.** For the 99 lists of both draws, the scanpy null moves further from zero than the corrected
  one, up or down depending on the list and tissue. At controlled size, this shift grows with `W`, a
  quantity computed from the expression matrix alone. `W` is the distance between the two weightings
  compared, so a relation was expected by construction: this is a consistency check, not a discovery.
- **H2.** Only a large deviation would have been seen: a doubled bias would have been rejected for 8
  gene sets out of 13, a halved one for 3. The test was also almost guaranteed to pass by construction.
  Structure and size do not predict the bias of one *particular* list: between similar lists it still
  varies by a factor of 2 to 4.9.
- **H3.** The honest statement is that **annotated gene sets are not uniform draws**. Four of the 13
  gene sets are contained in another one, so there are at most 9 independent units. Analysis 05 then
  showed that this imbalance is common among published gene sets.
- **H4.** We had predicted zero disagreement. Under scanpy the median gap between the two p-values of a
  disagreement is 0.2214; under the fix it is **0.0144**. The matched null keeps slightly larger
  p-values most of the time, so a small systematic shift remains. With an FDR per gene set,
  disagreements go from 70 to 3. These readings were made after seeing the results.

### Analysis 05: published gene sets drawn at random

Rules committed before the computation.

| | Question | Verdict | Key figure |
|---|---|---|---|
| **K1** | are senescence gene sets more imbalanced than comparable ones? | **inconclusive** | mean rank 0.59 [0.35, 0.83], only 9 units |
| **K2** | is imbalance common among published gene sets? | **met**, expected | 84.8% of 5,437 gene sets above the 95th percentile |
| **K3** | does the link between `W` and the bias hold on real gene sets? | **met**, partly by construction | partial ρ 0.637 [0.557, 0.710] |
| **K4** | does the fix at least halve the disagreements? | **met** | 902 → **85** out of 7,837; ratio 0.094 [0.073, 0.120] |
| **K5** | do the remaining disagreements oppose close p-values? | **met**, almost guaranteed | 84 out of 85 |

Against controls of matched abundance, 1,124 comparisons reach p < 0.05 with the current score and
504 with the corrected one.

### Analysis 06: single-cell matrices

Rules committed before the computation, in `QUESTION-06.md`, with two amendments appended and dated
afterwards (both declare post-hoc controls that carry **no verdict**). Data: Human Immune Health
Atlas, 24 cell types of at least 3,000 cells and 50 donors, 1,500 cells each after stratified
sampling, 11,225 genes, and the gene sets already drawn by analysis 05.

| | Question | Verdict | Key figure |
|---|---|---|---|
| **S1** | is the structural gap between the weightings larger on single cells? | **rejected** | `W` is *smaller* at all five sizes; at k = 500, 0.1867 → 0.0833 |
| **S2** | is the matched-null bias `Δ` larger on single cells, same gene sets? | **rejected** | median `Δ` 0.00509 vs 0.04238; 0 of 80 gene sets larger |
| **S3** | does the fix at least halve the disagreements? | **met** | 44 → **12** out of 960; ratio 0.273 [0.133, 0.472] |
| **S4** | do occupied bins predict the bias across units? | **rejected** | ρ = +0.507, the opposite sign to the one declared |
| **S5** | does `W` transfer from one regime to the other? | **rejected** | ratio 0.219 [0.199, 0.264], band 0.75–1.33 |

- **S3 is the useful one.** It bears on what changes a conclusion rather than on the size of a bias.
  A smaller bias with still-frequent disagreements is not a contradiction: what flips a conclusion is
  the bias relative to the spread of the null, not its absolute size. Its interval, [0.133, 0.472],
  does **not** overlap the bulk one, [0.073, 0.120]: the fix removes a smaller share of the
  disagreements on single cells than on bulk, and nothing here attributes that difference, the two
  regimes differing in far more than the weighting.
- **S1 was badly posed, and the first amendment's control says so.** It assumed sparsity would crush
  genes into fewer abundance bins. The opposite holds: scanpy cuts its bins **by rank**, so on single
  cells, where the drawing universe is also the universe the bins are cut on, the bins come out almost
  equal **in size** (468 genes each against 3 to 1,440 on bulk) and a random list is close to uniform
  by construction. The *number* of occupied bins is nearly the same in both regimes — 17/21/23/24/24
  on bulk against 17/22/24/24/24 on single cells — so it is bin size, not bin count, that separates
  them. Decomposing the gap shows it comes almost entirely from that binning convention, not from the
  data regime.
- **`W` is not a property of a gene list alone.** It depends on how the gene universe and the bins were
  built. Within one study the convention is constant, so analyses 04 and 05 stand; but a published `W`
  is not transferable unless its convention is stated. The second amendment's control shows the S5
  rejection is *not* itself a convention artefact: refitting the bulk model on `W` of the aligned
  convention moves the ratio only from 0.221 to 0.208.
- **S4's measurement has little to work with.** Across the 24 units the median number of occupied bins
  spans only 20 to 21. The rule should not have been written on a quantity whose variation had not
  been checked.
- **Secondary per-donor arm, no verdict.** Aggregating per cell rather than per donor changes the
  p < 0.05 conclusion for 91 units out of 960 under the current score and 73 under the fix.

### Earlier analyses, and what became of them

- **Analysis 01** tested whether the SenMayo score is associated with age more strongly than random
  gene lists, on three public cohorts and three tissues.
- **Analysis 02** found that the choice of null took SenMayo from 2 to 25 significant tissues out of
  49. **This result is void**: it measured the `score_genes` defect, not a property of null models.
- **Analysis 03** showed it: with the fix, disagreements between the two nulls go from 17 tissues out of
  49 to **0**, and significant tissues after FDR from **25 to 2**. That zero holds for SenMayo only;
  analysis 04 showed that it does not generalise.

## What this repository does not say

- **Nothing about the biology of ageing or senescence**, and no clinical conclusion. This is not
  medical advice.
- **No judgement on scanpy as software.** The defect is documented publicly by its own maintainers and
  a fix is proposed; this repository measures it.
- **Nothing about which published conclusions should be revised.** We measure a bias, not what it
  invalidates.
- **Nothing about gene sets it did not test.** Excluded ones are named and counted.

## Check the figures without rerunning everything

```powershell
.\.venv\Scripts\python.exe -I scripts\verifie_rapport04.py   # every number of report 04 exists in results/
.\.venv\Scripts\python.exe -I scripts\rederive04c.py         # separate recomputation, complements of analysis 04
.\.venv\Scripts\python.exe -I scripts\rederive05.py          # separate recomputation, verdicts of analysis 05
```

`rederive04c.py` and `rederive05.py` also need the per-list checkpoints, which are not versioned
because of their size. The per-list, per-tissue p-values of analysis 05 are published in
[`p_par_tissu05.csv`](results/gtex/p_par_tissu05.csv).

**The number checker is not a proof.** It verifies that a number *exists* in the results, never that
the sentence attaches it to the *right quantity*. Its negative control alters the last digit of each
number and requires at least 75% of these typos to be rejected. The checker for older reports,
`check_report_figures.py --self-test`, detects 100% of invented integers but **0% of invented
one-decimal numbers**.

In report 05 no result is typed by hand: `scripts/assemble05.py` inserts each one from a named key in
the results files. The English reports stop building if their numbers differ from the French ones.

**Our rule: a reported figure is not a result until it has been re-derived from the files.** A number
coming from prose, be it another session, a commit message or our own memory, is a claim about the files.
It enters a report only after being read again in `results/`, and recomputed if it is derived. This rule
has already caught a standard error that referred to the wrong quantity, a pre-registration correction
that described a rule the wrong way round, and a safeguard test that tested nothing.

## Reproduce

You need Python 3.12 and a network connection. `data/` is not versioned: scripts download everything
and record sizes and SHA-256 in `data/checksums.json`. Seeds are fixed and versions pinned.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

Analyses 02 to 05 are meant for a GPU (`--device cuda`). Install PyTorch separately; an RTX 5090
(Blackwell, sm_120) needs a CUDA 12.8+ build:

```powershell
.\.venv\Scripts\python.exe -m pip install torch --index-url https://download.pytorch.org/whl/cu128
```

### Analysis 01 (about 110 MB of downloads, runs on CPU)

```powershell
.\.venv\Scripts\python.exe -I scripts\download_senmayo.py
.\.venv\Scripts\python.exe -I scripts\download_gse113957.py
.\.venv\Scripts\python.exe -I scripts\download_gse164471.py
.\.venv\Scripts\python.exe -I scripts\download_gse53890.py
.\.venv\Scripts\python.exe -I scripts\analyze.py --device numpy
```

### Analyses 02 and 03

```powershell
.\.venv\Scripts\python.exe -I scripts\download_gtex.py                                        # 1.6 GB, split into 49 parquet files (2.3 GB)
.\.venv\Scripts\python.exe -I scripts\analyze_gtex.py --device cuda --n-random 20000          # ~31 min
.\.venv\Scripts\python.exe -I scripts\explore_mecanisme_nul.py --tendance                     # exploratory
.\.venv\Scripts\python.exe -I scripts\test_ctrlvariants.py                                    # checks the three weightings
.\.venv\Scripts\python.exe -I scripts\analyze_gtex_variants.py --device cuda --n-random 20000 # ~180 min, resumes per tissue
.\.venv\Scripts\python.exe -I scripts\accord_variantes.py
```

Check the figures of these two reports:

```powershell
.\.venv\Scripts\python.exe -I scripts\check_report_figures.py rapport-02-gtex.md results/gtex/resultats_gtex.json results/gtex/tendance_globale.json results/gtex/mecanisme_nul.json
.\.venv\Scripts\python.exe -I scripts\check_report_figures.py rapport-03-variantes.md results/gtex/resultats_variantes.json results/gtex/accord_variantes.json results/tests_variantes_controle.json --self-test
```

### Analysis 04

```powershell
.\.venv\Scripts\python.exe -I scripts\calib_structure04.py                              # distribution of W
.\.venv\Scripts\python.exe -I scripts\calib_artefact04.py --device cuda                 # calibration, seed 0
.\.venv\Scripts\python.exe -I scripts\calib_artefact04.py --device cuda --graine 1      # second draw
.\.venv\Scripts\python.exe -I scripts\w_par_grappe_calib04.py                           # W per tissue cluster
.\.venv\Scripts\python.exe -I scripts\download_signatures04.py                          # gene sets
.\.venv\Scripts\python.exe -I scripts\test_h1_04.py                                     # H1
.\.venv\Scripts\python.exe -I scripts\ic_delta_calib04.py                               # bootstrap intervals
.\.venv\Scripts\python.exe -I scripts\score_signatures04.py --phase H3
.\.venv\Scripts\python.exe -I scripts\score_signatures04.py --phase H4 --device cuda    # ~11 h, resumes per gene set
.\.venv\Scripts\python.exe -I scripts\score_signatures04.py --phase H2 --device cuda
.\.venv\Scripts\python.exe -I scripts\complements04.py --phase composition              # amendment 2
.\.venv\Scripts\python.exe -I scripts\complements04.py --phase signatures --device cuda
.\.venv\Scripts\python.exe -I scripts\complements04.py --phase h4alea --device cuda
.\.venv\Scripts\python.exe -I scripts\complements04.py --phase h2exact --device cuda
.\.venv\Scripts\python.exe -I scripts\complements04.py --phase synthese
.\.venv\Scripts\python.exe -I scripts\tables04.py
.\.venv\Scripts\python.exe -I scripts\assemble04.py
.\.venv\Scripts\python.exe -I scripts\assemble04_en.py                                  # English version
```

Long phases resume where they stopped. Each checkpoint carries a fingerprint of the parameters, gene
universe and gene list; changing one invalidates the checkpoint instead of mixing two computations. The
seed is covered for the calibration and the complements; for H2 and H4 it is fixed in the code and not
covered.

[`scripts/banc_seuils.py`](scripts/banc_seuils.py) looks for pre-registered rules with a verdict that
cannot be reached: a rule that cannot fail tests nothing. For analysis 04 it ran after the fact and
found a flaw in our own H4 rule. It has been mandatory before committing rules since then.

### Analysis 05

The commands are in section 9 of the [report](report-05-en.md).

### Analysis 06

The commands are in section 11 of the [report](report-06-en.md). The single-cell
matrices (`.h5ad`) are downloaded by `scripts/download_iha06.py`, which verifies that the seven
lineage files partition the atlas exactly rather than assuming it, and records each file's SHA-256
and its citation string. The per-unit matrices are not versioned: they regenerate from the `.h5ad`
files and the seed.

### Tests

```powershell
.\.venv\Scripts\python.exe -I scripts\test_concordance.py    # scipy, numpy, torch CPU and torch CUDA agree (max gap 1.1e-16)
```

The equivalence test with scanpy needs a separate environment **without torch**:

```powershell
python -m venv .venv-scanpy-test
.\.venv-scanpy-test\Scripts\python.exe -m pip install -r requirements-scanpy-test.txt
.\.venv-scanpy-test\Scripts\python.exe -I scripts\test_score_genes.py
```

## Technical notes

### `pyarrow` and `torch` conflict at import (Windows)

Observed on Windows 11 with torch 2.11.0+cu128 and pyarrow 18.1.0, and reproducible: importing
`pyarrow` before `torch` fails with `OSError: [WinError 1114]` on `c10.dll`; the reverse order works.
pandas, anndata and scanpy trigger it too, because they import pyarrow.

- Scripts that may use the GPU first import [`scripts/_torch_first.py`](scripts/_torch_first.py).
- Never install torch in `.venv-scanpy-test`, nor scanpy in the main environment.

### What the GPU brings to analysis 01: about 2×

Measured with `scripts/bench_backends.py` (4,000 draws, extrapolated to 100,000):

| Step | numpy (CPU) | torch CUDA (RTX 5090) |
|---|---:|---:|
| Drawing random indices | 4.3 min | 4.3 min (stays on CPU) |
| Scores and correlations | 5.1 min | **0.1 min** |
| **Total** | **9.4 min** | **4.3 min** |

The GPU speeds up its own part by about 85×, but drawing the random indices then dominates. We keep that
step in numpy so that both backends give bit-for-bit identical results. The real gain came earlier, from
vectorising the code: about 2,600× per draw, on CPU.

## Authors, citation, licence

By Kévin and Claude, an AI assistant by Anthropic. [`CONTRIBUTORS.md`](CONTRIBUTORS.md) says who did
what, and [`CITATION.cff`](CITATION.cff) how to cite this work. MIT licence. Only open-access,
de-identified data is used.

The single-cell data of analysis 06 comes from CZ CELLxGENE Discover. Its terms of use name **no
Creative Commons licence**, so this repository does not claim one for it. What is verified: free
access without an account, de-identified data, a published article, and the citation string read
from each file. Its controlled-access raw sequence data is not used.
