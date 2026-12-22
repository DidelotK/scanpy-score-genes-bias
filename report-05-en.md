# Analysis 05 — the `score_genes` defect on randomly drawn published gene sets

> English translation of [`rapport-05-listes-publiees.md`](rapport-05-listes-publiees.md); the French version is the
> reference. Assembled by `scripts/assemble05.py --en` from `report-05-en-source.md`: every figure is
> inserted from the results files.

Rules written before the computation: [`QUESTION-05.md`](QUESTION-05.md) (in French). Previous analysis:
[report 04](report-04-en.md).

## 1. In brief

`scanpy.tl.score_genes` weights its control genes incorrectly
([scanpy#3845](https://github.com/scverse/scanpy/issues/3845)). Analysis 04 had measured this on
13 gene sets that we chose. Here, the gene sets are **drawn at random** from four MSigDB
collections, regardless of their topic.

- **With the current score, the conclusion depends far more often on the choice of controls**:
  902 disagreements out of 7,837 gene set × tissue comparisons,
  against 85 with the weighting proposed in
  [PR #4373](https://github.com/scverse/scanpy/pull/4373).
- **Against controls of matched abundance, the current score gives
  1,124 positive associations with age at p < 0.05, the
  corrected score 504.** Totals read after the fact.
- **The effect is concentrated in the brain**: 59% of the
  disagreements of the current score, for 27% of the
  comparisons. It also exists elsewhere.
- **Nothing allows us to say that senescence gene sets are special**: the test is inconclusive,
  and the imbalance found in them is common among published gene sets.

No biological or clinical conclusion: this work is about a measuring instrument.

## 2. What is compared

**The defect.** The score of a gene set is the mean of its genes minus the mean of control genes of
similar abundance. Genes are sorted into 25 abundance bins. The current score draws 50
controls *per occupied bin*: a bin weighs the same whether it contains one gene of the set or
thirty. The correction draws 50 *per gene of the set*. Our corrected version reproduces this
sampling logic, not the code of the PR, which has not been merged.

**`W`** measures the imbalance of a gene set: `(1/2) · Σ_b |n_b/k − 1/B|`, with `k` genes, `B`
occupied bins and `n_b` genes in bin `b`. **`Δ`** measures how much further from zero the current
score moves the matched null, compared with the corrected score.

**The test.** The score is correlated with age, and this correlation is compared with that of control
gene lists: from the same abundance bins (**matched null**) or drawn from all genes (**uniform
null**). `score_genes` computes no p-value: this test is ours. **It is
one-sided**: only an increase of the score with age can be significant. This choice comes from
analysis 01, where it was justified for one gene set; `QUESTION-05.md` did not restate it.

A **disagreement** is a tissue where one null gives p < 0.05 and the other does not: `D_A` with the
current score, `D_B` with the corrected score. Data: GTEx, 49 tissues.

**The gene sets.** MSigDB 2026.2, collections CGP, Reactome, WikiPathways and GO BP. After excluding
the gene sets of analysis 04 and names suggesting ageing, the population contains
5,437 gene sets of 30 to 500 genes (from 20 genes for the K1 comparators). We draw
100 per collection for `Δ`, 40 of which are used for the disagreements. Each gene set is reduced to
the genes present in all 49 tissues.

## 3. The five verdicts

| | Statement | Verdict | Measurement |
|---|---|---|---|
| **K1** | senescence gene sets are more imbalanced than comparable gene sets | **inconclusive** | mean rank 0.59, 95% CI [0.35, 0.83], on 9 units |
| **K2** | a majority of published gene sets exceed the 95th percentile of `W` of a uniform draw | **met** | from 79.4% to 88.8% depending on the collection |
| **K3** | the relation between `W` and `Δ` holds on real gene sets | **met** | partial ρ 0.637 [0.557, 0.710], on 397 gene sets |
| **K4** | the correction at least halves the disagreements | **met** | ratio 0.094 [0.073, 0.120], on 160 gene sets |
| **K5** | the remaining disagreements are marginal (gap between the p-values < 0.05) | **met** | 84 out of 85, CI of the share [0.963, 1.000] |

**Three of these "met" verdicts were expected.** K2: report 04 announced it. K4: its 13
gene sets already showed a much larger reduction than the chosen threshold. K5: see below.

By collection:

|  | CGP | Reactome | WikiPathways | GO BP |
|---|---:|---:|---:|---:|
| K2, share above the 95th percentile | 88.7% | 88.8% | 88.6% | 79.4% |
| K3, partial ρ | 0.60 | 0.76 | 0.58 | 0.60 |
| K4, disagreements, current score | 320 | 133 | 184 | 265 |
| K4, disagreements, corrected score | 24 | 14 | 21 | 26 |
| of which marginal (K5) | 24 | 14 | 21 | 25 |
| Conclusions changed, matched null | 253 | 94 | 132 | 187 |
| Conclusions changed, uniform null | 99 | 35 | 75 | 102 |

## 4. K4 and K5 — what the correction changes

The totals, the direction of the disagreements and the K5 count were planned. **Everything else in this
section was computed after seeing the verdicts.**

|  | current score | corrected score |
|---|---:|---:|
| Disagreements between the two nulls | 902 | 85 |
| of which gap between the p-values below 0.05 | 78 | 84 |
| of which significant under the matched null only | 862 | 20 |
| of which significant under the uniform null only | 40 | 65 |
| Median gap between the p-values of disagreements | 0.270 | 0.012 |
| Maximum gap | 0.960 | 0.051 |
| Gene sets with at least one disagreement, out of 160 | 132 | 57 |
| Maximum for one gene set, out of 49 tissues | 24 | 5 |

The reduction is not universal: 3 gene sets have
more disagreements after correction.

**K4 withstands the checks requested in review:**

|  | current score | corrected score | Ratio | 95% CI |
|---|---:|---:|---:|---|
| Pre-registered rule | 902 | 85 | 0.094 | [0.073, 0.120] |
| Same computation, gene sets and tissue groups resampled together | 902 | 85 | 0.094 | [0.059, 0.231] |
| Two-sided test | 1,123 | 132 | 0.118 | [0.094, 0.145] |
| Outside the brain | 368 | 55 | 0.149 | — |

**The brain weighs heavily.** Its 13 regions, partly sampled
from the same donors, carry 534 of the
902 disagreements of the current score. We did not look for the cause.

**K5 confirms an observation of analysis 04 on other gene sets**, but it was almost guaranteed:
with the corrected score, the gap between the two p-values is below 0.05 in
99.0% of *all* comparisons. The
criterion is not empty, however: with the current score, only 8.6%
of the disagreements satisfy it. The single exception has a gap of
0.051, barely beyond the limit.

**What remains is not pure sampling noise.** Two nulls of 5,000 lists, with equal true p-values,
would give about 33 disagreements; we
observe 85. The matched null pulls p-values towards 0.5 from both sides: when they
are low (mean below 0.3), the matched one is the larger in
1,906 cases against
644; when
they are high (above 0.7), it is the smaller in
2,248 cases against
419. This is what
a slightly wider matched null would give, which we did not check directly.

## 5. How many conclusions change

With the same null, switching from the current to the corrected score changes the conclusion. This table
was planned, except for its last two rows:

|  | matched null | uniform null |
|---|---:|---:|
| Conclusions changed, out of 7,837 | 666 | 311 |
| Gene sets concerned, out of 160 | 120 | 98 |
| Tissues concerned, out of 49 | 45 | 40 |
| No longer significant | 643 | 32 |
| Newly significant | 23 | 279 |

**The effect therefore reverses depending on the controls**: the current score gives more significant
results than the corrected score with the matched null, and fewer with the uniform null. Part of these
changes simply comes from p-values close to the threshold; we did not quantify it.

Number of significant results, read after the fact:

|  | current score | corrected score |
|---|---:|---:|
| Matched null | 1,124 | 504 |
| Uniform null | 302 | 549 |
| Matched null, two-sided test | 1,218 | 560 |
| Uniform null, two-sided test | 567 | 654 |
| Matched null, FDR at 0.05 per gene set | 464 | 20 |
| Uniform null, FDR at 0.05 per gene set | 14 | 21 |

**What these numbers do not say.** They do not count true associations, even with the
corrected score. The genes of a published set often vary together, those of a control list
much less: the correlation of a published set with age is therefore more dispersed, and this test
can exceed 5% of "significant" results without any specific link with age. Nor is a conclusion that
disappears a demonstrated false positive. Finally, many analyses that use
`score_genes` do not compare their score with random lists.

## 6. K1 and K2 — are senescence gene sets special?

**K2**: 4,612 of the 5,437 gene sets, i.e.
84.8%, exceed the 95th percentile of a uniform draw. The share increases with
size, across the four size bands computed (done after the fact; no band was pre-registered):
77.1% for 30 to 59 genes,
87.5% for 60 to 119,
92.1% for 120 to 249 and
96.6% for 250 to 500. Hypothesis H3 of analysis
04, which found senescence gene sets above this threshold, was therefore describing a common
property of published gene sets.

**K1** compares each senescence or ageing gene set with gene sets of the same collection
and similar size. A rank of 0.5 is the middle.

| Gene set | Genes | `W` | Comparable gene sets | Median `W` of comparables | Rank | Contained in another |
|---|---:|---:|---:|---:|---:|---|
| FRIDMAN_SENESCENCE_UP | 74 | 0.445 | 210 | 0.300 | 0.952 | no |
| DEMAGALHAES_AGING_UP | 53 | 0.393 | 206 | 0.290 | 0.937 | no |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 0.390 | 25 | 0.331 | 0.920 | no |
| GOBP_CELLULAR_SENESCENCE | 78 | 0.325 | 178 | 0.289 | 0.764 | no |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 0.270 | 99 | 0.256 | 0.672 | yes |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 0.265 | 218 | 0.263 | 0.505 | no |
| REACTOME_CELLULAR_SENESCENCE | 127 | 0.358 | 35 | 0.367 | 0.486 | no |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 0.303 | 99 | 0.311 | 0.465 | yes |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 0.258 | 127 | 0.261 | 0.457 | yes |
| LY_AGING_PREMATURE_DN | 29 | 0.244 | 184 | 0.250 | 0.432 | no |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0.278 | 64 | 0.320 | 0.203 | yes |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0.254 | 206 | 0.290 | 0.184 | no |
| KAMMINGA_SENESCENCE | 37 | 0.234 | 210 | 0.271 | 0.140 | no |

Only the 9 gene sets that no other one contains count;
5 are above the middle.

**The rejection branch was evaluated, and it was missed narrowly.** The pre-registered rule rejects
K1 if the 95% CI is below 0.5, **or if the 90% CI lies inside the band running from 0.25 to 0.75**. That 90% CI is
[0.3951, 0.7873]: its upper bound passes above 0.75, so the second condition
is not met — only just. That overshoot is what separates "inconclusive" from "rejected" here, and it
was printed nowhere in the earlier versions of this report.

**An inconclusive verdict is not
evidence of absence**: with the observed dispersion, a true mean rank of 0.7 would have been
detected only about 40% of the time. The same computation
covered a second value, in the same loop: a true mean rank of 0.8 would have been detected
71% of the time. Both are published because the second bounds
what the first suggests: the design is blind to a modest gap at the middle, not to a slightly larger
one. (Computed after the fact; no power analysis was pre-registered, and no written rule singled out
these two values rather than others.)

## 7. K3 — `W` and `Δ` on real gene sets

At controlled size, the more imbalanced a gene set, the more the current score shifts its null.
Analysis 04 had seen this on lists built to spread `W`; the relation holds on
ordinary gene sets, in every collection. `Δ` is positive for 397 gene sets
out of 397, with a median of 0.032.

- **This is a consistency check**: `W` and `Δ` are related by construction.
- **Size matters more than `W`.** Correlations with `Δ`: 0.82
  for size and 0.78 for `W`; each with the other held
  fixed, 0.77 and
  0.64. In these gene sets, size and `W` are linked
  (0.52): without controlling for size, `W` therefore looks more predictive than it is.
- **`Δ` does not give the direction of the shift.** It varies, but it is most often downwards:
  71% of gene set × tissue pairs. A null shifted
  downwards makes an increase with age look rarer than it is, hence the
  862 disagreements that are significant under the matched null only.

3 gene sets are excluded, as the rule provided, because the matched null does not exist in
more than 4 tissues: 19,
22 and
6 tissues. Two concern the respiratory chain,
the third nucleotide metabolism; all three are clearly imbalanced. The
matched null may therefore be missing for some of the gene sets where it matters most.

## 8. Limitations

1. **A single dataset and a single trait**: GTEx, bulk tissues, age. Nothing is measured on
   single cells, scanpy's main use.
2. **A one-sided test and a null that ignores co-expression** (sections 2 and 5).
3. **Dependent comparisons**: same donors in several tissues, gene sets that share genes.
   The intervals set by the rules only treat the tissues of a given gene set as linked;
   they are somewhat optimistic. The one crossing gene sets and tissue groups is in section 4; for K5,
   it is [0.929, 1.000].
4. **Uncorrected p-values** in K4 and K5, as the rule required. With an FDR per gene set, the
   disagreements go from 452 to 5
   (after the fact).
5. **`D_A` and `D_B` measure agreement between two nulls, not correctness.** Two nulls can
   agree and be wrong together.
6. **Excluding by name does not guarantee the absence of a link with ageing**: the sample
   contains, for example, `LAU_APOPTOSIS_CDKN2A_UP`.
7. **Three comparisons are missing**: the matched null does not exist in all tissues for
   `WP_OXIDATIVE_PHOSPHORYLATION`.
8. **No human outside the project has reviewed this work.** An independent reviewer did so on 22
   December, but it is an AI model, like one of the authors. It found no wrong verdict; it
   led us to add the one-sided test, the weight of the brain, co-expression, and results promised
   and then forgotten.

## 9. Reproduce and check

Computed on 22 December 2026. All verdicts were recomputed by a second script, which
imports nothing from the first and stops at the first mismatch. It starts from the p-values and `Δ` per
gene set: it does not re-check their computation, nor that of `W`, which are those of analysis 04.

The `delta` and `desaccords` phases need a GPU (`--device cuda`, the default). To read the
results without rerunning anything, the p-values and mean nulls per gene set and tissue are published
in [`p_par_tissu05.csv`](results/gtex/p_par_tissu05.csv) and
[`delta_par_tissu05.csv`](results/gtex/delta_par_tissu05.csv).

```powershell
.\.venv\Scripts\python.exe -I scripts\msigdb05.py --phase population
.\.venv\Scripts\python.exe -I scripts\msigdb05.py --phase structure
.\.venv\Scripts\python.exe -I scripts\msigdb05.py --phase delta
.\.venv\Scripts\python.exe -I scripts\msigdb05.py --phase desaccords
.\.venv\Scripts\python.exe -I scripts\msigdb05.py --phase verdicts
.\.venv\Scripts\python.exe -I scripts\rederive05.py
.\.venv\Scripts\python.exe -I scripts\assemble05.py --test
```

Results: [`verdicts05.json`](results/gtex/verdicts05.json),
[`derives05.json`](results/gtex/derives05.json),
[`structure05.json`](results/gtex/structure05.json).
