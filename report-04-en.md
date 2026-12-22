# Analysis 04 — Can the size of the weighting artefact be predicted from the structure of a gene list alone?

> English translation of [`rapport-04-structure-artefact.md`](rapport-04-structure-artefact.md); the
> French version is the reference. Assembled by `scripts/assemble04_en.py` from
> `report-04-en-source.md`, which takes every table figure from the same generated tables. The
> pre-registration and the older reports linked below are in French.

All four hypotheses have a verdict: H1, the correlation between structure and artefact; H2,
the equivalence between a published gene set and random lists of the same structure; H3,
the position of published gene sets in the space of structures; H4, the effect of the
correction on the choice of null. **None of these four verdicts can be read alone**:
sections 9 and 10 say what each one is worth.

**Short answer.** The size of the artefact is linked to the
structure of the list, but **only at controlled size**: without that control, `W`
predicts poorly, and list size carries most of the relation. Ten of the
eleven gene sets that can be judged lie in the upper tail of `W`, but this
compares curated lists with a uniform draw, which is much weaker
than the pre-registration suggested. Finally, the H1 relation is measured
over a range of `W` that was **constructed, not encountered**, and on lists **chosen by
decile**, not drawn at random. At similar structure, none of the thirteen gene sets stands
out from random lists, but the test is coarse and its outcome was almost guaranteed by
construction.
The proposed correction strongly reduces the disagreements between the two nulls without removing them all;
on the published gene sets, those that remain oppose neighbouring p-values, with a small
systematic shift. On twenty-six random lists the reduction is of the same order, but
three of the ten remaining disagreements oppose clearly different p-values.

Pre-registration: [`QUESTION-04.md`](QUESTION-04.md), with **two amendments and two
corrections**. The first amendment sets the thresholds, after calibration and before any
published gene set; correction 1, written after two adversarial reviews, says what it
had claimed wrongly; correction 2 follows the threshold test bench; amendment 2, written
after the results and two further reviews, lists the obligations that had not been
carried out. They have been since, and their results, which are descriptive, are in tables 8
and 9. The three criticisms that correction 1 accepts
**without fixing them**, because a pre-registered threshold is not moved after the fact,
are in section 10.

> **This work is about a measuring instrument, not about senescence.** It leads to no
> biological or clinical conclusion, and a gene set that is highly exposed to the artefact
> is not a bad gene set: it is concentrated in abundance, which is often
> a sign that it is coherent.

---

## 1. The question, and the premise that moved

The brief of 19 December asked why the choice of null model took SenMayo
from two to twenty-five significant tissues. [Analysis 03](rapport-03-variantes.md)
answered before analysis 04 began: it was scanpy's weighting defect.
The brief's question therefore no longer has an object, and keeping it would mean looking for the cause
of an effect that does not exist.

What remains open lies elsewhere, and is the subject of this report. The size of the artefact
had only been measured on **a single gene list**. Yet the mechanism of the defect says
it cannot be the same for all: `scanpy.tl.score_genes` draws one set of
controls **per occupied abundance bin**, so each occupied bin weighs the same in
the score, however many genes of the list it contains. A list
spread uniformly over its bins does not suffer from this; a concentrated list suffers
a lot.

The gap between the correct weighting (each gene weighs `1/k`, so bin `b` weighs
`n_b/k`) and scanpy's (each occupied bin weighs `1/B`) is entirely determined
by the structure of the list. The pre-registration summarises it by the total variation
distance `W(L) = (1/2) · Σ_b |n_b/k − 1/B|`, computed from the **expression matrix
alone**: no age, no score, no sampling. It is an *a priori* diagnostic, which is
what makes it interesting if it predicts something.

The measure of the artefact is `Δ(L)`, the median over tissues of `|shift_A| −
|shift_B|`: how much **more** the scanpy weighting shifts the matched null than
the corrected weighting does.

## 2. The scope, and everything that was removed

No data was re-downloaded: the expression scope is that of
[analysis 02](rapport-02-gtex.md), unchanged. The gene sets come from
MSigDB, each with its systematic identifier, its PMID when there is one, its exact
source and its URL recorded in a provenance file.

### Table 1 — scope, sourced gene sets, and everything that was removed

| | |
|---|---|
| Data | GTEx, same as analysis 02, **nothing re-downloaded** |
| Tissues | 49 |
| Anatomical clusters | 29 |
| Genes in the universe common to all tissues | 25,474 |
| Abundance bins | 25 |
| Candidate gene set names | 20 |
| Downloaded with full provenance | 18 |
| Excluded at download | 2 |
| Excluded by the inclusion rule (size in the GTEx universe) | 5 |
| **Gene sets retained** | **13** |
| Excluded in total | 7 |

Exclusions in detail, in the order of the provenance file:

| Excluded gene set | MSigDB genes | Genes in the GTEx universe | Reason |
|---|---:|---:|---|
| GOBP_AGING | — | — | download failed: HTTP Error 400 |
| GOBP_CELL_AGING | — | — | download failed: HTTP Error 400 |
| FRIDMAN_SENESCENCE_DN | 13 | 11 | 11 genes in the GTEx universe, outside 20-600 (inclusion rule 3) |
| GOBP_REPLICATIVE_SENESCENCE | 14 | 13 | 13 genes in the GTEx universe, outside 20-600 (inclusion rule 3) |
| COURTOIS_SENESCENCE_TRIGGERS | 4 | 4 | 4 genes in the GTEx universe, outside 20-600 (inclusion rule 3) |
| DEMAGALHAES_AGING_DN | 16 | 15 | 15 genes in the GTEx universe, outside 20-600 (inclusion rule 3) |
| LY_AGING_OLD_UP | 7 | 6 | 6 genes in the GTEx universe, outside 20-600 (inclusion rule 3) |

**The selection of candidates is a convenience sample, and the pre-registration did not plan it that way.** The provenance file says so: "convenience sample of MSigDB names, not an exhaustive census: MSigDB offers no mechanical enumeration without an account, and the prohibitions of the pre-registration rule out creating one. List committed before the first download." Committing the list of names before the first download prevents choosing it after the fact, but does not make it exhaustive.

The unblinded reference, SAUL_SEN_MAYO, is excluded from the candidates: its figures were known before analysis 04 and it is never used as a test.

Two things to take from this table before any result. First, **the list of candidate
names is a convenience sample**. The provenance file justifies it by
the absence of mechanical enumeration of MSigDB without an account: **this justification is
wrong**, the full collections are openly available, which was discovered afterwards
([`QUESTION-05.md`](QUESTION-05.md)). A census was therefore possible and was not
done. The list was committed before the first download, which prevents choosing it after
the fact, but it is not a census. Second, **the inclusion rule and the calibration
grid did not talk to each other**: the former accepts gene sets of 20 to 600 genes,
the latter only covers 30 to 500. Gene sets that fall in the gap are declared
impossible to judge on H3, counted and reported, never extrapolated.

## 3. The structure `W`, measured before any scoring

Step 1 of the calibration is purely structural: characterising the distribution of
`W` on uniformly drawn lists, for a grid of sizes. No score, no
age, no threshold is involved here.

**The five sizes of that grid have no verifiable priority, and this has to be said.**
The pre-registration declares only the range — "a grid of sizes `k` running from 30 to
500 genes" (section 5) — never the five values retained. Those appear in the repository
only in `scripts/calib_structure04.py`, committed in the same commit as its results file
(`76653cc`), and are quoted in `QUESTION-04.md` only by its amendment 1, written after
the calibration. This matters, because the H3 threshold is **interpolated on that grid**
and two gene sets are declared unjudgeable on the grounds that they fall outside its
edges. This repository knows how to make that declaration elsewhere — three scripts are
explicitly committed before being run — and the exception was not declared. *(Added
2026-12-22, found by an adversarial review.)*

### Table 2 — structure W of uniformly drawn lists, by size

| k | Median W per tissue | Median W per cluster | 5th percentile (cluster) | 95th percentile (cluster) | Min–max per tissue | Occupied bins (median) |
|---:|---:|---:|---:|---:|---|---:|
| 30 | 0.2095 | 0.2095 | 0.2000 | 0.2333 | 0.1784 – 0.2667 | 17.0 |
| 60 | 0.2262 | 0.2262 | 0.2076 | 0.2500 | 0.1944 – 0.2833 | 21.0 |
| 124 | 0.2135 | 0.2139 | 0.1909 | 0.2419 | 0.1653 – 0.2703 | 23.0 |
| 250 | 0.1960 | 0.1986 | 0.1737 | 0.2268 | 0.1497 – 0.2657 | 24.0 |
| 500 | 0.1807 | 0.1867 | 0.1643 | 0.2100 | 0.1347 – 0.2383 | 24.0 |

2,000 lists per size, seed 0. **No score, no age, no threshold**: this calibration is purely structural.

Across all sizes, `W` of uniform lists ranges from **0.1347 to 0.2833**. Amendment 1 announced "0.19 to 0.23", a figure from an uncommitted dry run; correction 1 rectifies it. The error worked against its author: it made the forced-structure pool look more artificial than it is.

The column "Median W per tissue" and the next one differ by aggregation level, not by definition. The three hypotheses that read `W` now use the same level, the cluster, which was not the case before correction 1.

**This table alone justifies the forced-structure pool of the next section.**
Uniformly drawn lists occupy a narrow range of `W`; testing a relation
between `W` and `Δ` on that range alone would have tested nothing, and an absence of correlation
there could not have been interpreted.

## 4. The artefact `Δ`, and a positivity that only just holds

Step 2 is the expensive computation: `Δ` on a subsample of lists covering
the range of `W`, under both weightings, with both nulls. Half of the pool is
drawn with a **forced structure**, sampling around a central abundance bin with
variable width, which extends the range of `W` well beyond that of a
uniform draw and encompasses SenMayo. The content remains random and unrelated to
age; the structure, however, is chosen.

### Table 3 — the artefact Δ on the two calibration draws, with its intervals

| Draw | Lists retained | Excluded | k | W per cluster | Δ per cluster | 95% CI excluding zero (tissue / cluster) |
|---|---:|---:|---|---|---|---|
| seed 0 | 50 | 0 | 30 – 500 | 0.1607 – 0.5403 | 0.0037 – 0.1031 | 50 / 50 out of 50 |
| seed 1 | 49 | 1 | 30 – 500 | 0.1500 – 0.5738 | 0.0078 – 0.1068 | 49 / 49 out of 49 |

1,000 null replicates per list and per tissue, 49 tissues. Intervals are resampled 10,000 times, seed 0, at the two levels required by section 7 of the pre-registration; **the cluster level is the one to cite**.

| Draw | List with the lowest lower bound | k | Median per cluster | 95% CI per cluster |
|---|---|---:|---:|---:|
| seed 0 | `k30_s0` | 30 | 0.0037 | [0.0003, 0.0102] |
| seed 1 | `k30_s1` | 30 | 0.0080 | [0.0026, 0.0134] |
| **unblinded reference** | `senmayo_non_aveugle` | 111 | 0.0327 | [0.0142, 0.0598] |

**The claim "Δ is strictly positive for all lists" survives, and the price must be stated.** The 95% intervals exclude zero for all lists tested in both draws, at both levels. But the lower bound of the weakest list is 0.0003 per cluster for seed 0: a hair's breadth from zero. The correct statement is that `Δ` is positive for all lists tested, and that for lists of 30 genes this is only just the case.

The previous version of this claim rested on a multiple of "Monte Carlo standard errors", taken on the **per-tissue** `Δ` under a heading announcing the cluster, and divided by a denominator that measured the standard error of weighting A alone. The interval file now publishes the three quantities under three distinct names. It states what it replaces: "the field erreur_type_mc_mediane, whose name announced the uncertainty of the median Delta and whose computation returned the median of the per-tissue standard errors of weighting A alone".

Limitation of the file, written in the file itself: "the per-tissue Deltas live only in the checkpoints, which are gitignored: the figures below are committed, their inputs are not, but they can be regenerated".

| Draw | List | k | W per tissue | Tissues without a matched null | Excluded? |
|---|---|---:|---:|---:|---|
| seed 0 | `k500_s2` | 500 | 0.1787 | 2 | no |
| seed 1 | `k250_s2` | 250 | 0.1927 | 1 | no |
| seed 1 | `k500_s9` | 500 | 0.5580 | 6 | **yes** |

**The matched null does not always exist**, and the exclusion rule is the one declared before the computation: "list without a matched null in more than 4 tissues out of 49; excluded and counted, never filled in". This is a limitation of the matched-null design itself, not a computing incident: when an abundance bin offers fewer controls than the list has genes in it, matching is impossible, and the guard stops the tissue instead of silently shrinking the null.

**Amendment 1 attributed this defect to "one list (k = 250)", which is wrong for the draw it described.** The lists concerned are those in this table, and their `W` shows that losing the matched null does not only affect the most concentrated lists.

*(Correction of 2026-12-22: the two `W` columns of this section carried the same header although they are not at the same aggregation level — per cluster in the first table, per tissue in this one, the median gap between the two levels being 0.0043. The level is now named in each header, as it is everywhere else in this report. No conclusion flips. Found by an adversarial review.)*

**What this section establishes.** The scanpy weighting shifts the matched null
more than the corrected weighting does, in median over tissues, for *all* structures
tested, not only for SenMayo. `Δ` is a difference of absolute values:
it says that the null moves **further** from zero, **not in which direction**. Depending on the list and
the tissue, the shift goes one way or the other. And since the corrected null is almost
centred, a positive `Δ` is what one expects as soon as the scanpy null is shifted. The artefact is therefore not a peculiarity of one list.

**What it does not establish, and what had to be corrected.** The previous version of this
claim rested on a multiple of standard errors taken at the wrong aggregation level
and divided by a denominator that did not measure what its name announced. The obligation
of section 7 of the pre-registration, an interval resampled at two levels for
any statistic aggregated over tissues, was not met for `Δ`, and the standard error stood
in for it. Moreover, until 22 December, the per-cluster interval was about the median
of pooled tissues and not about the displayed median of clusters; it has been recomputed. The claim survives its proper test, but only just for
the smallest lists, and the table says so row by row.

## 5. H1 — does structure predict the size of the artefact?

### Table 4 — H1, the correlation between structure W and artefact Δ

|  | seed 0 | seed 1 (replication) |
|---|---:|---:|
| Partial ρ, W and Δ per cluster | **0.6608** | **0.7282** |
| Partial ρ, W per tissue (non-compliant level, published) | 0.6565 | 0.7304 |
| Gap between the two levels of W | 0.0043 | 0.0022 |
| Raw ρ, all sizes pooled | 0.3855 | 0.4250 |
| ρ between size k and Δ | 0.7860 | 0.7169 |
| Permutation p (two-sided) | 9.9990·10⁻⁵ | 9.9990·10⁻⁵ |
| Permutations | 10,000 | 10,000 |
| Lists retained | 50 | 49 |
| Status | **measurement, not a verdict** | **met** |

Thresholds of amendment 1, set on 2026-12-20, before this computation existed (true of the second draw; the first had already been measured): met if rho >= 0.4 and p < 0.01, rejected if rho < 0.2 or p >= 0.05, inconclusive in between.

**The seed 0 figure is not a verdict, and the pre-registration says so before the result.** It is a measurement: the calibration ran the H1 test before its threshold could be set (amendment 1, section A1.2). No threshold is applied to it.

**And the verdict of the replication does not confirm the hypothesis.** It only tests the reproducibility of the draw: the threshold was set knowing the seed 0 measurement. The gap between the two ρ is 0.0674.

The permutation p equals its floor in both draws: "(count + 1) / (N + 1), floor 1/(N+1) = 0.00010; the two-sided one decides". The previous version published `0.0`, a zero that no permutation draw can produce.

The exact definition of what is correlated: "Spearman between W per cluster and Delta per cluster, residuals after regression on log k, p by permutation; both quantities are at the SAME aggregation level, which was not the case before the correction of 21/12".

**The raw correlation, all sizes pooled, is much lower than the partial correlation**: without controlling for size, `W` alone predicts poorly. `Δ` grows with k first, and the ρ in the corresponding row quantifies it.

The per-cluster `W` of the calibration lists was not stored anywhere: it is regenerated from the seed by a script whose guard "fails if the regenerated per-tissue W does not reproduce that of the committed files, list by list", with tolerance `1e-12`. Worst reproduction gap observed: 0.0 for seed 0, 0.0 for seed 1.

**The status of this result must be read before the figure.** Section 5 of the
pre-registration required characterising the distribution of `Δ` on random
lists before setting the thresholds. But H1 **is** that correlation: by running the
calibration, the H1 test was run before its threshold could be set. This cannot
be undone, and setting a threshold afterwards while knowing the measurement would have been
exactly what section 10 of the pre-registration forbids. The seed 0 figure
is therefore reported **as a measurement, not as a verdict**, and the seed 1 replication
only tests the reproducibility of the draw; its own threshold was set knowing the
seed 0 measurement.

**The relation was expected by construction.** `W` is the distance between the two sets of
weights whose effect `Δ` measures: when `W` is zero, the two weightings coincide. H1 checks that
this distance does translate into a measured shift; it is not the discovery of an
unexpected link.

**Three reservations concern what H1 measures, and none comes from a disappointing
result.**

1. **The relation depends heavily on controlling for size.** With all sizes pooled, the
   correlation is clearly weaker, without disappearing. List size carries
   most of the link with `Δ`. An author wanting an *a priori*
   diagnostic therefore needs both quantities, not `W` alone.
2. **The range of `W` is constructed, not encountered.** Half of the pool has a chosen
   structure. Extrapolation outside the covered range is not supported by this result.
3. **The lists are not "drawn at random" in the sense in which H1 is stated.** The ten
   lists per size are not drawn but **chosen one per decile of `W`** among
   four hundred. This is declared in the script, committed in the
   minutes after the run was launched and not before, and it is the choice that
   weighs most on the correlation: it deliberately spreads the explanatory variable. H1
   is stated in section 3 of the pre-registration as concerning "lists drawn
   at random"; none of the fifty is, and it must be stated differently: the
   relation is measured on an experimental design with spread `W`, which is a
   reasonable way to test a relation, but not what was written.

## 6. H2 — are published gene sets ordinary, at equal structure?

H2 asks whether a published gene set, at given `W` and `k`, suffers the same artefact as a
random list of similar `W` and `k`: `k` within ±10%, `W` within ±0.02.

### Table 5 — H2, published gene sets compared with lists of matched structure

| Gene set | k | W | Δ of the gene set | Median of matched lists | 5–95% band | Standard deviation | Within the band? | Within the margin? | Usable matched lists | Candidates drawn | Verdict |
|---|---:|---:|---:|---:|---|---:|---|---|---:|---:|---|
| FRIDMAN_SENESCENCE_UP | 74 | 0.4449 | 0.0404 | 0.0487 | [0.0326, 0.1035] | 0.0272 | **yes** | **yes** | 40 | 1,800 | **met** |
| REACTOME_CELLULAR_SENESCENCE | 127 | 0.3578 | 0.0639 | 0.0580 | [0.0431, 0.1020] | 0.0171 | **yes** | **yes** | 40 | 600 | **met** |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 0.3032 | 0.0278 | 0.0346 | [0.0227, 0.0704] | 0.0157 | **yes** | **yes** | 40 | 600 | **met** |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 0.2698 | 0.0190 | 0.0151 | [0.0061, 0.0300] | 0.0072 | **yes** | **yes** | 40 | 600 | **met** |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0.2778 | 0.0287 | 0.0325 | [0.0213, 0.0701] | 0.0167 | **yes** | **yes** | 40 | 600 | **met** |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 0.2576 | 0.0148 | 0.0194 | [0.0125, 0.0370] | 0.0081 | **yes** | **yes** | 40 | 600 | **met** |
| GOBP_CELLULAR_SENESCENCE | 78 | 0.3252 | 0.0423 | 0.0431 | [0.0220, 0.0758] | 0.0175 | **yes** | **yes** | 40 | 1,200 | **met** |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 0.3905 | 0.0459 | 0.0532 | [0.0370, 0.0980] | 0.0223 | **yes** | **yes** | 40 | 600 | **met** |
| KAMMINGA_SENESCENCE | 37 | 0.2342 | 0.0161 | 0.0137 | [0.0066, 0.0221] | 0.0043 | **yes** | **yes** | 40 | 600 | **met** |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 0.2646 | 0.0186 | 0.0180 | [0.0116, 0.0390] | 0.0083 | **yes** | **yes** | 40 | 600 | **met** |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0.2539 | 0.0229 | 0.0211 | [0.0138, 0.0274] | 0.0051 | **yes** | **yes** | 40 | 600 | **met** |
| DEMAGALHAES_AGING_UP | 53 | 0.3933 | 0.0452 | 0.0350 | [0.0226, 0.0838] | 0.0184 | **yes** | **yes** | 40 | 1,200 | **met** |
| LY_AGING_PREMATURE_DN | 29 | 0.2440 | 0.0155 | 0.0151 | [0.0087, 0.0207] | 0.0036 | **yes** | **yes** | 40 | 600 | **met** |

Thresholds of amendment 1, set on 2026-12-20 (amendment 1): at least 30 matched lists, tolerance of ±0.1 on k, W band of ±0.02, margin of 1.5 standard deviations, seed 2.

**The margin is wide: meeting it is weak evidence, the only available reference being the dispersion of the random lists themselves.**

**The matched lists are not "random" in the sense of the brief**: their structure is CHOSEN, their content RANDOM. According to the computing script, a uniform draw does not exceed W = 0.2833 and could not match six of the thirteen gene sets; candidates are therefore drawn around a central abundance bin with a variable width. The content remains unrelated to age, the only property H2 needs from them.

**This text, written by the computing script, is inaccurate on two points** raised in review. Candidates are half uniform, half forced-structure. And the value quoted is a per-tissue maximum, compared with per-cluster bands: by that measure, five gene sets are out of reach of a uniform draw, and a sixth is borderline.

**What the rule could reject: check required by correction 2 (C2.2), outside the verdict.** A Δ is rejected only outside the interval given by the last two columns.

| Gene set | Lower edge of the band, in standard deviations | Upper edge, in standard deviations | Matched lists with a lower Δ | Rejected below | Rejected above |
|---|---:|---:|---:|---:|---:|
| FRIDMAN_SENESCENCE_UP | 0.59 | 2.01 | 7 | 0.0079 | 0.1035 |
| REACTOME_CELLULAR_SENESCENCE | 0.87 | 2.57 | 31 | 0.0323 | 0.1020 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 0.76 | 2.29 | 9 | 0.0111 | 0.0704 |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 1.26 | 2.07 | 30 | 0.0044 | 0.0300 |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 0.67 | 2.25 | 14 | 0.0075 | 0.0701 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 0.85 | 2.18 | 8 | 0.0072 | 0.0370 |
| GOBP_CELLULAR_SENESCENCE | 1.21 | 1.88 | 19 | 0.0169 | 0.0758 |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 0.73 | 2.02 | 11 | 0.0198 | 0.0980 |
| KAMMINGA_SENESCENCE | 1.63 | 1.92 | 28 | 0.0066 | 0.0221 |
| TANG_SENESCENCE_TP53_TARGETS_UP | 0.77 | 2.55 | 22 | 0.0056 | 0.0390 |
| TANG_SENESCENCE_TP53_TARGETS_DN | 1.43 | 1.24 | 24 | 0.0135 | 0.0287 |
| DEMAGALHAES_AGING_UP | 0.67 | 2.66 | 31 | 0.0074 | 0.0838 |
| LY_AGING_PREMATURE_DN | 1.80 | 1.55 | 21 | 0.0087 | 0.0207 |

**Post hoc reading, outside the verdict.** Everything is relative to the median of the matched lists of the same gene set.

| Gene set | Δ of the gene set / median | Rejected below | Rejected above | 95th / 5th percentile of matched lists |
|---|---:|---:|---:|---:|
| FRIDMAN_SENESCENCE_UP | 0.83 | 0.16 | 2.12 | 3.2 |
| REACTOME_CELLULAR_SENESCENCE | 1.10 | 0.56 | 1.76 | 2.4 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 0.81 | 0.32 | 2.04 | 3.1 |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 1.26 | 0.29 | 1.98 | 4.9 |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 0.88 | 0.23 | 2.15 | 3.3 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 0.76 | 0.37 | 1.91 | 3.0 |
| GOBP_CELLULAR_SENESCENCE | 0.98 | 0.39 | 1.76 | 3.5 |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 0.86 | 0.37 | 1.84 | 2.7 |
| KAMMINGA_SENESCENCE | 1.17 | 0.48 | 1.61 | 3.3 |
| TANG_SENESCENCE_TP53_TARGETS_UP | 1.03 | 0.31 | 2.17 | 3.4 |
| TANG_SENESCENCE_TP53_TARGETS_DN | 1.09 | 0.64 | 1.36 | 2.0 |
| DEMAGALHAES_AGING_UP | 1.29 | 0.21 | 2.40 | 3.7 |
| LY_AGING_PREMATURE_DN | 1.03 | 0.58 | 1.37 | 2.4 |

Gene sets below the median of their matched lists: 6 out of 13. Mean rank among matched lists: 0.49 (0.50 expected without any tendency).

**The verdict is "met" for all thirteen gene sets, and it is weak evidence.** The
pre-registration announced it: the margin is self-scaled on the dispersion of the matched
lists, for lack of another reference. The last table of table 5 says how wide it
is. To be rejected, a gene set would have had to suffer, depending on the case, an artefact below
a fraction between 0.16 and 0.64 of the median of its matched lists, or above
1.36 to 2.40 times that median. **H2 therefore only rules out large deviations**: a
doubled artefact would have been rejected for eight gene sets out of thirteen, a halved
artefact for only three out of thirteen.

**The verdict was almost guaranteed by construction**, which the pre-registration had not
seen. The matched null of a list depends on it only through the distribution of its genes among
abundance bins, and through the exclusion of its own genes. `Δ` is therefore blind to the
co-expression of the genes and to their link with age. H2 could only detect an
atypical distribution at similar `W` and `k`, not a biological peculiarity.

**The gene sets fall on both sides of the median of their matched lists**, with
a mean rank close to the middle, but this after-the-fact reading is not clean. The
candidates are drawn in batches of a single size, and for ten gene sets the forty
matched lists all have the same size, which is that of the gene set in only one case. Yet `Δ` grows with
size. Table 8 therefore repeats the computation at exact size.

### Table 8 — complement to H2: intervals for Δ, and matched lists of exact size

| Gene set | k | Δ per cluster | 95% CI per cluster | 95% CI per tissue | Tissues where the scanpy null is shifted upwards | Δ / median at exact size | H2 rule at exact size |
|---|---:|---:|---|---|---:|---:|---|
| FRIDMAN_SENESCENCE_UP | 74 | 0.0404 | [0.0326, 0.0862] | [0.0381, 0.1134] | 10 out of 49 | 0.8605 | met |
| REACTOME_CELLULAR_SENESCENCE | 127 | 0.0639 | [0.0155, 0.0766] | [0.0485, 0.1116] | 10 out of 49 | 1.0349 | met |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 0.0278 | [0.0166, 0.0570] | [0.0213, 0.0861] | 9 out of 49 | 0.8178 | met |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 0.0190 | [0.0117, 0.0286] | [0.0147, 0.0349] | 10 out of 49 | 1.1956 | met |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0.0287 | [0.0164, 0.0498] | [0.0287, 0.0935] | 8 out of 49 | 0.9329 | met |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 0.0148 | [0.0082, 0.0184] | [0.0146, 0.0446] | 9 out of 49 | 0.8717 | met |
| GOBP_CELLULAR_SENESCENCE | 78 | 0.0423 | [0.0177, 0.0570] | [0.0301, 0.0809] | 11 out of 49 | 0.8595 | met |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 0.0459 | [0.0312, 0.1045] | [0.0359, 0.1186] | 10 out of 49 | 0.9440 | met |
| KAMMINGA_SENESCENCE | 37 | 0.0161 | [0.0070, 0.0262] | [0.0157, 0.0511] | 10 out of 49 | 0.9912 | met |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 0.0186 | [0.0156, 0.0281] | [0.0165, 0.0446] | 10 out of 49 | 1.0472 | met |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0.0229 | [0.0173, 0.0341] | [0.0173, 0.0341] | 43 out of 49 | 0.9700 | met |
| DEMAGALHAES_AGING_UP | 53 | 0.0452 | [0.0278, 0.0652] | [0.0348, 0.0899] | 11 out of 49 | 1.4342 | met |
| LY_AGING_PREMATURE_DN | 29 | 0.0155 | [0.0130, 0.0207] | [0.0141, 0.0368] | 12 out of 49 | 1.1580 | met |

Forty matched lists per gene set, all at the exact size. Gene sets below the median of their matched lists: 8 out of 13. In the original computation, the size mismatch of the matched lists and the position of the gene set were linked: ρ = −0.69 over 13 gene sets.

**At exact size, the rule gives the same result for all thirteen gene sets**: there is no
disagreement with the original computation to publish. The criticism was nevertheless justified: in the
original computation, the larger the matched lists were relative to the gene set, the lower the latter
appeared. The rule remains as undemanding as before, so this agreement does not make H2
any more convincing.

**The artefact of the thirteen gene sets is positive, interval included**, at both levels. For
twelve of them, the scanpy null is shifted *downwards* in the large majority of
tissues. With a test that only looks for increases, a null that is too low manufactures
significant results. The thirteenth, TANG_SENESCENCE_TP53_TARGETS_DN, is shifted upwards.

**The check required by correction 2 proves its suspicion wrong, in one direction
only.** C2.2 feared that the margin clause constrained nothing. This is roughly true
on the upper side, where the empirical band exceeds 1.5 standard deviations for twelve gene sets out of thirteen.
It is false on the lower side: the matched `Δ` are skewed, the lower edge of the band is
less than 1.5 standard deviations away for eleven gene sets out of thirteen, and there the margin decides. It
makes rejection even harder.

**At similar `W` and `k`, the artefact still varies a lot.** Among lists matched to the same
gene set, the 95th percentile of `Δ` is 2.0 to 4.9 times the 5th. `W` and `k` are therefore not
enough to predict the artefact of a *particular* list: they describe a trend. This is
expected: `W` says how imbalanced the list is, not *which* bins it overloads.
The share due to measurement noise in `Δ` has not been separated from the rest.

**The matched lists are drawn with a chosen structure, and they had to be changed
for H2 to be testable.** They were first drawn uniformly; but for
several of the retained gene sets, the lower edge of the required `W` band is above the
maximum that a uniform draw reaches. For those, no matched list existed and
H2 would have come out "inconclusive", all the more surely when H3 succeeds on the
gene set. The two hypotheses were suffocating each other. Candidates are now
half uniform, half drawn around a central abundance bin, like the calibration
pool. The share of uniform lists among the matched ones therefore ranges from all to none depending on
the gene set, and the width of the margin with it.
**No threshold was moved**: the amendment sets the band and the minimum number of
lists, not how to draw them.

## 7. H3 — do published gene sets occupy a particular region?

### Table 6 — H3, do published gene sets occupy the upper tail of W?

| Gene set | k | W per cluster | W per tissue | Interpolated 95th percentile | Above? | Can be judged? |
|---|---:|---:|---:|---:|---|---|
| FRIDMAN_SENESCENCE_UP | 74 | 0.4449 | 0.4344 | 0.2482 | **yes** | **yes** |
| REACTOME_CELLULAR_SENESCENCE | 127 | 0.3578 | 0.3578 | 0.2416 | **yes** | **yes** |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 0.3032 | 0.3032 | 0.2450 | **yes** | **yes** |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 0.2698 | 0.2597 | — | — | no |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0.2778 | 0.2845 | 0.2496 | **yes** | **yes** |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 0.2576 | 0.2657 | 0.2350 | **yes** | **yes** |
| GOBP_CELLULAR_SENESCENCE | 78 | 0.3252 | 0.3154 | 0.2477 | **yes** | **yes** |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 0.3905 | 0.3775 | 0.2448 | **yes** | **yes** |
| KAMMINGA_SENESCENCE | 37 | 0.2342 | 0.2369 | 0.2372 | no | **yes** |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 0.2646 | 0.2646 | 0.2344 | **yes** | **yes** |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0.2539 | 0.2476 | 0.2461 | **yes** | **yes** |
| DEMAGALHAES_AGING_UP | 53 | 0.3933 | 0.3836 | 0.2461 | **yes** | **yes** |
| LY_AGING_PREMATURE_DN | 29 | 0.2440 | 0.2361 | — | — | no |
| **SAUL_SEN_MAYO** (unblinded reference, **not counted**) | 111 | 0.2838 | 0.2767 | 0.2436 | **yes** | **yes** |

**Verdict: met.** 10 of the 11 gene sets that can be judged exceed the 95th percentile of `W` of uniform lists of the same size; rule "strict majority AND binomial p < 0.01", binomial p 1.0254·10⁻¹². 2 gene sets **cannot be judged** and are counted as such.

**A flaw in my own rules, not repaired after the fact**: "inclusion rule 3 accepts 20 to 600 genes, the calibration grid of W only covers 30 to 500: the two were written a day apart without talking to each other. A gene set in the gap is inconclusive for H3, counted and reported, never extrapolated."
- `REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE`: k = 28, outside the calibration grid of W (30 to 500): amendment 1 does not allow extrapolation
- `LY_AGING_PREMATURE_DN`: k = 29, outside the calibration grid of W (30 to 500): amendment 1 does not allow extrapolation

**The binomial test assumes independent gene sets, and they are not.** On the MSigDB compositions as downloaded, 4 strict inclusion relations exist between retained gene sets: `REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE`, `REACTOME_ONCOGENE_INDUCED_SENESCENCE`, `REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE` and `REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP` are each contained in `REACTOME_CELLULAR_SENESCENCE`.

The number of truly independent units is therefore at most the number of sets that no other one contains: **9 out of 13** among the retained gene sets, **8 out of 11** among those that can be judged. The binomial p must be read as **anti-conservative**; the raw count is published in all cases. Inclusion is computed on the MSigDB compositions, before restriction to the GTEx universe: this is the bound least favourable to the independence argument, hence the one to cite.

**What H3 establishes, stated for what it is**: published gene sets are not
uniform draws. This is much weaker than "published gene sets are the most
exposed to the artefact", which section 3 of the pre-registration suggested.
Section 10 says why, and names the missing comparator.

The verdict is "met" in the sense of the pre-registered rule, but its binomial p is
**anti-conservative**: the gene sets are not independent, and the table gives the maximum
number of units they reduce to. The raw count is published in all cases,
as the rule required.

## 8. H4 — under the corrected weighting, does the choice of null still change anything?

H4 asks whether `D_B`, the number of tissues where the conclusion differs between the matched and
uniform nulls, is zero for all lists under the corrected weighting. Analysis 03
had established this for SenMayo only. **The pre-registration said "published as well as
random"; the verdict was given on the thirteen published gene sets alone.** It does not
depend on this, since a single list is enough to reject it. The missing random lists were
scored afterwards (table 9).

### Table 7 — H4, the choice of null under the corrected weighting

| Gene set | k | D_A (scanpy) | D_B (corrected) | Tissues used | Tissues without a matched null |
|---|---:|---:|---:|---:|---:|
| FRIDMAN_SENESCENCE_UP | 74 | 22 | 1 | 49 | 0 |
| REACTOME_CELLULAR_SENESCENCE | 127 | 13 | 4 | 49 | 0 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 11 | 2 | 49 | 0 |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 1 | 0 | 49 | 0 |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0 | 0 | 49 | 0 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 5 | 4 | 49 | 0 |
| GOBP_CELLULAR_SENESCENCE | 78 | 3 | 1 | 49 | 0 |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 19 | 0 | 49 | 0 |
| KAMMINGA_SENESCENCE | 37 | 0 | 0 | 49 | 0 |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 4 | 3 | 49 | 0 |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0 | 0 | 49 | 0 |
| DEMAGALHAES_AGING_UP | 53 | 8 | 2 | 49 | 0 |
| LY_AGING_PREMATURE_DN | 29 | 1 | 0 | 49 | 0 |
| **median** | — | 4.0 | 1.0 | — | — |
| **total** | — | 87 | 17 | — | — |

**Verdict: rejected.** 7 gene sets keep a disagreement under the corrected weighting.

Thresholds of amendment 1, set on 2026-12-20 (amendment 1): tolerance 0, power check "median D_A > 2". D_A is the **positive control**: if no disagreement were detected under the faulty weighting, a zero D_B would demonstrate nothing.

**Breakdown of the disagreements: post hoc reading, outside the verdict.**

|  | scanpy weighting | Corrected weighting |
|---|---:|---:|
| Gene set × tissue comparisons | 637 | 637 |
| Disagreements | 87 | 17 |
| of which significant under the matched null only | 87 | 2 |
| of which significant under the uniform null only | 0 | 15 |
| Median gap between the two p-values, disagreements only | 0.2214 | 0.0144 |
| Maximum gap between the two p-values, disagreements only | 0.8373 | 0.0276 |
| Median gap between the two p-values, all comparisons | 0.0901 | 0.0093 |

The disagreements that remain under the corrected weighting, one by one:

| Gene set | Tissue | Matched p | Uniform p |
|---|---|---:|---:|
| DEMAGALHAES_AGING_UP | `kidney_cortex` | 0.0485 | 0.0629 |
| DEMAGALHAES_AGING_UP | `pituitary` | 0.0503 | 0.0427 |
| FRIDMAN_SENESCENCE_UP | `prostate` | 0.0610 | 0.0450 |
| GOBP_CELLULAR_SENESCENCE | `lung` | 0.0594 | 0.0421 |
| REACTOME_CELLULAR_SENESCENCE | `adipose_subcutaneous` | 0.0753 | 0.0495 |
| REACTOME_CELLULAR_SENESCENCE | `brain_caudate_basal_ganglia` | 0.0511 | 0.0395 |
| REACTOME_CELLULAR_SENESCENCE | `nerve_tibial` | 0.0701 | 0.0426 |
| REACTOME_CELLULAR_SENESCENCE | `whole_blood` | 0.0539 | 0.0464 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | `artery_tibial` | 0.0616 | 0.0443 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | `brain_amygdala` | 0.0516 | 0.0390 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | `cells_ebv_transformed_lymphocytes` | 0.0578 | 0.0471 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | `nerve_tibial` | 0.0689 | 0.0413 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | `brain_cortex` | 0.0712 | 0.0447 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | `brain_frontal_cortex_ba9` | 0.0683 | 0.0489 |
| TANG_SENESCENCE_TP53_TARGETS_UP | `brain_hippocampus` | 0.0525 | 0.0455 |
| TANG_SENESCENCE_TP53_TARGETS_UP | `esophagus_mucosa` | 0.0556 | 0.0463 |
| TANG_SENESCENCE_TP53_TARGETS_UP | `small_intestine_terminal_ileum` | 0.0491 | 0.0502 |

**The verdict is "rejected".** H4 claimed that no disagreement would remain, and some
do. The hypothesis was demanding: zero disagreement over all gene set × tissue
comparisons, at a 0.05 threshold that p-values cross for next to nothing. Correction 2
of the pre-registration (C2.1) judges its "met" branch dead in practice;
**it must be said that it was written when partial H4 results already made
this rejection certain**, which it does not state. The power check, taken on the median, is
passed.

**The size of the effect favours the correction.** Two observations, both descriptive and the
second examined after the fact:

- the number of disagreements is divided by about five, **very unevenly**: two
  gene sets carry nearly half of the initial disagreements, and others only go
  from 5 to 4 or from 4 to 3;
- **those that remain are not of the same nature.** Under the scanpy weighting, the
  two p-values of a disagreeing comparison are clearly different, and the disagreement always goes
  the same way: the matched null declares significant what the uniform null
  does not. This is the mark of a systematic shift. Under the corrected
  weighting, the two p-values are neighbours falling on either side of 0.05, and most
  disagreements go the opposite way. They are neighbouring p-values separated by the
  threshold, not opposite conclusions.

Two nulls built differently have no reason to give exactly the same
p-value, and a residual gap of this size **is not proof that the correction is
insufficient**. But these crossings **are not pure chance**: under the corrected
weighting, the matched null most often gives a slightly larger p than the uniform null.
A small systematic shift therefore remains, whose cause was not investigated. The statement of
analysis 03, "zero disagreement", was true of SenMayo and does not generalise.

**The test is one-sided, and this report did not say so before 22 December**: only an
increase of the score with age can be significant. The choice comes from analysis 01. With a
two-sided test, computed after the fact, disagreements go from 91 to 10 instead of 87 to 17; the verdict
remains "rejected". Brain regions carry 51 of the 87 scanpy disagreements, for 169 of the 637
comparisons.

### Table 9 — complement to H4: random lists, intervals and FDR

|  | 13 published gene sets | 13 uniform lists | 13 lists of similar structure |
|---|---:|---:|---:|
| Comparisons | 637 | 637 | 637 |
| Disagreements, scanpy → corrected | 87 → **17** | 16 → **3** | 45 → **7** |
| Lists with at least one disagreement, scanpy → corrected | 10 → 7 | 11 → 3 | 10 → 4 |
| Ratio | 0.1954 | 0.1875 | 0.1556 |
| 95% CI of the ratio, by tissue | [0.1226, 0.2911] | [0.0000, 0.5457] | [0.0556, 0.3000] |
| 95% CI of the ratio, by cluster | [0.1250, 0.5152] | [0.0000, 0.5000] | [0.0625, 0.5000] |
| 95% CI of the ratio, by list | [0.0806, 0.4098] | [0.0000, 0.4545] | [0.0385, 0.3333] |
| Disagreements **after FDR**, scanpy → corrected | 70 → **3** | 0 → **0** | 17 → **0** |
| Median gap between the two p-values of a disagreement, corrected | 0.0144 | 0.0033 | 0.0279 |
| Maximum gap, corrected | 0.0276 | 0.0042 | 0.1456 |
| Matched p larger / smaller than uniform p, corrected | 401 / 232 | 307 / 326 | 419 / 218 |

In total, on the random lists: 61 disagreements under scanpy, 10 under the corrected weighting, for 1,274 comparisons. The 10 that remain, each list being named after the gene set whose size it shares:

| Kind | List | Tissue | Matched p | Uniform p |
|---|---|---|---:|---:|
| uniform | FRIDMAN_SENESCENCE_UP | `small_intestine_terminal_ileum` | 0.0490 | 0.0509 |
| uniform | GOBP_CELLULAR_SENESCENCE | `brain_nucleus_accumbens_basal_ganglia` | 0.0531 | 0.0489 |
| uniform | REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | `brain_spinal_cord_cervical_c_1` | 0.0475 | 0.0508 |
| similar structure | DEMAGALHAES_AGING_UP | `brain_nucleus_accumbens_basal_ganglia` | 0.0584 | 0.0493 |
| similar structure | FRIDMAN_SENESCENCE_UP | `cells_cultured_fibroblasts` | 0.0292 | 0.0531 |
| similar structure | FRIDMAN_SENESCENCE_UP | `muscle_skeletal` | 0.0392 | 0.0671 |
| similar structure | FRIDMAN_SENESCENCE_UP | `nerve_tibial` | 0.0242 | 0.1289 |
| similar structure | REACTOME_ONCOGENE_INDUCED_SENESCENCE | `ovary` | 0.0502 | 0.0415 |
| similar structure | REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | `adipose_subcutaneous` | 0.0263 | 0.1720 |
| similar structure | REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | `artery_aorta` | 0.0329 | 0.1159 |

**The random lists say the same thing about the size of the effect, and correct one of our sentences.**
For each gene set, two lists of the same size were drawn: one uniformly, the other
with a `W` similar to that of the gene set.

- **The reduction is not specific to published gene sets.** The ratio is of the same order for
  the three kinds of lists. The intervals are wide, especially by cluster: the exact factor
  is not known precisely.
- **The H4 verdict would have been "rejected" with them too**: seven random lists out of
  twenty-six keep at least one disagreement.
- **"The remaining disagreements oppose neighbouring p-values" is not a general rule.** It is
  true of the published gene sets and of the uniform lists. Among the lists of similar structure,
  three disagreements out of seven are not: those of the tibial nerve, the subcutaneous adipose
  tissue and the aorta. The correction can therefore leave real gaps between the
  two nulls.
- **The small remaining shift goes with the structure of the list.** The matched p is more
  often the larger one for concentrated lists, published or not. For uniform lists,
  it is not. This was read after the fact; the comparisons share genes and donors.

**With the per-family FDR promised in section 7 of the pre-registration**, applied per list and
per null, the disagreements of the published gene sets go from 70 to 3. The conclusion is the same as
on raw p-values, which remain the definition of `D`.

## 9. What this report establishes

1. **The artefact exists for all structures tested**, not only for the list
   on which it had been measured: the resampled intervals exclude zero for
   all lists of both draws and for the thirteen gene sets, at both aggregation levels. For the
   smallest lists, this only just holds.
2. **The size of the artefact is linked to structure, at controlled list size.** The
   partial correlation is of the same order in both draws. Without controlling for size,
   the relation weakens clearly.
3. **Ten of the eleven gene sets that can be judged are above the 95th percentile of `W`
   of uniform lists of the same size.** In other words, and this is the only wording that
   this design allows: they are not uniform draws.
4. **At similar structure, the artefact of the thirteen gene sets is within the range of that of
   random lists.** The test is coarse, and `Δ` could not see anything other than the
   distribution of genes among abundance bins.
5. **On these thirteen gene sets, the correction reduces by a factor of about five the gene
   set × tissue pairs where the choice of null changes the conclusion, without removing them all.** The remaining
   disagreements oppose neighbouring p-values, on either side of the threshold. This second point was
   examined after the fact.
6. **On twenty-six random lists, the reduction is of the same order**, but three of the ten
   remaining disagreements oppose clearly different p-values.

## 10. What this report does not establish

**Three criticisms accepted and not fixed**, because a pre-registered threshold is not
moved after seeing the results. They are taken from correction 1 of the
pre-registration, and they weaken the verdicts of this report.

1. **H3 and H4 each have a dead verdict branch, and it is not the same one.** For H3,
   it is **rejection**: with the number of gene sets that can be judged here, it requires
   zero successes, and the binomial clause is implied by the majority clause, so it
   constrains nothing. For H4, it is **"met"**: zero tolerance requires that no
   disagreement appear over all gene set × tissue comparisons. The verdict
   of H3 could hardly be "rejected", that of H4 could hardly be anything else.
   Correction 1 had described H4 the wrong way round; correction 2 rectified it. The thresholds
   stay as they are.
2. **The binomial test of H3 assumes independent gene sets, and they are
   not.** Some of the successes come from a single hierarchy, in which one set entirely
   contains several of the others. Table 6 gives the inclusions and the maximum number
   of independent units. The non-independence reservation that section 7 of the
   pre-registration promised for all p-values reappeared along the gene set
   axis; it is stated here, not hidden.
3. **H3 compares curated lists with a uniform draw.** [Analysis 05](report-05-en.md)
   has since verified it: the large majority of published gene sets exceed this percentile. As we
   wrote before it, any MSigDB set would probably be above the 95th percentile, for the same reason: a curated set gathers
   co-expressed genes, hence of similar abundance. The comparator that would make H3 a real test,
   sets of matched size **unrelated to senescence**, drawn from the same
   collections, does not exist in this repository and was not collected. Adding it now
   would be adding a hypothesis after seeing the result of H3: it was therefore **proposed
   as separate work**, since pre-registered in
   [`QUESTION-05.md`](QUESTION-05.md).

**The other limitations, in the order of the pre-registration.**

4. **H1 does not have the evidential value of the other hypotheses**: its threshold did not precede its
   measurement, the replication only tests the reproducibility of the draw, and the lists on
   which it is measured are chosen by decile of `W`, not drawn at random.
5. **The range of `W` is constructed.** Extrapolation outside the range covered by the
   pool is not supported by these results.
6. **The matched null does not always exist.** For some lists, an abundance bin
   offers fewer controls than the list has genes in it, and the guard stops the tissue. This is a limitation
   of the matched-null design itself, not a computing incident.
7. **Tissues are not independent**: brain regions, skin sites, arteries,
   and the same subjects throughout. An FDR would treat them as independent and would be
   optimistic. This reservation applies to **all** p-values in this report, not
   only to the convenient ones.
8. **The verdicts rest on p-values not corrected for multiplicity.** H4 has one per
   gene set, per tissue, per null and per weighting. The FDR promised in section 7 of the
   pre-registration only came afterwards, for description (table 9).
9. **The sample of gene sets is a convenience sample**, and two candidate gene
   sets could not be downloaded. A selection bias in the candidate names
   cannot be excluded, even though the list was committed before the first download.
10. **The null ignores co-expression.** The genes of a published list often vary together,
    those of a control list much less. A p below 0.05 does not by itself show a specific link
    with age, even under the corrected weighting.
11. **Nothing beyond GTEx**: a single dataset, a single quantification, age in
    ten-year brackets.
12. **Nothing about senescence as a biological phenomenon, nor about the quality of the gene sets
    studied, nor about published analyses by name.** Checking what a given publication
    actually computed would require reading its code, which is out of scope.
13. **H2 is not a powerful test**, and its "met" is not proof of identity:
    section 6 quantifies the deviation it would have let through.
14. **Three obligations of the pre-registration were not met when the verdicts were
    given**: H4 on random lists, the per-family FDR, and the two-level interval
    on the `Δ` of the gene sets and on `D`. Two adversarial reviews found them. The
    computations were done afterwards; they are descriptive and change no verdict.
15. **H2 was computed on two machines, in several processes**, then assembled. Ten
    gene sets out of thirteen come from the second. Equivalence was checked beforehand, by
    the identity of the data and the replay of known values, with no difference.
16. **Durations quoted in amendment 1 are in no file.** The calibration only
    stores its times per list since a commit made after its first draw;
    the cost estimator fails and says so rather than inventing a duration. No duration
    is therefore quoted in this report.

## 11. Reproduction

All figures in this report come from `results/gtex/`, written by the scripts
below. Those of the French version are checked by `scripts/verifie_rapport04.py`. **This check verifies
that a number in the report exists in the results, never that it refers to the right
quantity**; its negative control measures the share of one-digit typos it rejects.
The adversarial reviews of 20 December found three correct figures referring to the
wrong quantity, one of them written the wrong way round: this checker would have caught none of the
three, and it is not presented as a guarantee. This translation is checked against the French
version: `scripts/assemble04_en.py` stops if a section does not contain the same numbers.

```powershell
.venv\Scripts\python.exe -I scripts/calib_structure04.py      # distribution de W, sans score
.venv\Scripts\python.exe -I scripts/calib_artefact04.py       # distribution de Delta, graine 0
.venv\Scripts\python.exe -I scripts/calib_artefact04.py --graine 1   # second tirage
.venv\Scripts\python.exe -I scripts/w_par_grappe_calib04.py   # W au niveau de la grappe
.venv\Scripts\python.exe -I scripts/ic_delta_calib04.py       # intervalles de Delta
.venv\Scripts\python.exe -I scripts/test_h1_04.py             # H1, aux deux tirages
.venv\Scripts\python.exe -I scripts/download_signatures04.py  # signatures et provenance
.venv\Scripts\python.exe -I scripts/score_signatures04.py --phase H3
.venv\Scripts\python.exe -I scripts/score_signatures04.py --phase H2
.venv\Scripts\python.exe -I scripts/score_signatures04.py --phase H4
.venv\Scripts\python.exe -I scripts/complements04.py --phase composition   # amendement 2
.venv\Scripts\python.exe -I scripts/complements04.py --phase signatures
.venv\Scripts\python.exe -I scripts/complements04.py --phase h4alea
.venv\Scripts\python.exe -I scripts/complements04.py --phase h2exact
.venv\Scripts\python.exe -I scripts/complements04.py --phase synthese
.venv\Scripts\python.exe -I scripts/rederive04c.py         # recalcul séparé des compléments
.venv\Scripts\python.exe -I scripts/tables04.py            # tableaux de ce rapport
.venv\Scripts\python.exe -I scripts/assemble04.py          # insertion des tableaux
.venv\Scripts\python.exe -I scripts/verifie_rapport04.py   # contrôle des chiffres
.venv\Scripts\python.exe -I scripts/assemble04_en.py       # this translation
```

**Adversarial review** (obligation 8.5). It took place on 22 December on the full
version, by two agents working separately, who had been told neither the hoped-for conclusions nor the
hypotheses. No results table was found to be wrong, but both
raised the same reading flaws and the same missed obligations, fixed here
or carried out by amendment 2. The complements (tables 8 and 9) came after this
review: they were recomputed by separate code, but no reviewer has read them. **These reviewers are AI models, like one of the authors:
no external human reviewer has read this work yet.**
