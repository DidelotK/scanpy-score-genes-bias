# Analysis 06 — the `score_genes` defect on single-cell matrices

> Assembled by `scripts/assemble06.py --en` from `report-06-en-source.md`, which inserts every
> figure from the results files. The French version is the reference.

Rules written before the computation: [`QUESTION-06.md`](QUESTION-06.md) (French). Previous
analysis: [report 05](report-05-en.md).

## 1. In brief

`scanpy.tl.score_genes` weights its control genes wrongly
([scanpy#3845](https://github.com/scverse/scanpy/issues/3845)). The five previous analyses measured
this on bulk. Here, for the first time, on **single-cell matrices**: {{V.n_unites|n}} cell types
from an immune atlas of {{I.n_donneurs|n}} donors, with the same gene sets as analysis 05.

- **The defect is there on single cells, and the fix clearly helps.** The current score gives
  {{V.S3.D_A_total|n}} disagreements between nulls out of {{V.S3.n_comparaisons|n}}
  gene set × cell type comparisons, the corrected score {{V.S3.D_B_total|n}} — a ratio of
  {{V.S3.rapport|3}}, 95% CI [{{V.S3.ic95.0|3}}, {{V.S3.ic95.1|3}}]. It is the only one of the five
  hypotheses that is met.
- **But the bias is much smaller than on bulk, not larger.** Median `Δ` is
  {{V.S2.delta_median_sc|5}} on single cells against {{V.S2.delta_median_bulk|5}} on bulk,
  for the **same** gene sets. {{V.S2.n_sc_superieur|n}} of the {{V.S2.n_paires|n}} paired gene
  sets have a larger `Δ` on single cells. I expected the opposite.
- **`W`, calibrated on bulk, does not transfer.** The bulk model overpredicts single-cell `Δ` by a
  factor near five: median ratio {{V.S5.rapport_median|3}}, 95% CI
  [{{V.S5.ic95.0|3}}, {{V.S5.ic95.1|3}}], against an equivalence band of 0.75 to 1.33.
- **One result contradicts the project, and it is about my own rule.** S1 assumed that the sparsity
  of single cells would crush genes into fewer abundance bins. That is false: the bins there are in
  fact **almost perfectly even**, and the `W` gap S1 measured comes almost entirely from a binning
  convention, not from the data regime (§ 7). `W` is not a property of a gene list alone.

No biological or clinical conclusion: this work is about a measuring instrument.

## 2. Why this analysis

All five previous analyses measure the same defect on **bulk**: GTEx, 49 tissues, one sample per
donor and tissue. The README said plainly that this was the work's most serious limitation —
nothing was measured on single cells, scanpy's main use. A single-cell matrix is sparse, and its
genes spread very differently across abundance bins. The defect could therefore be worse there,
comparable, or near nil.

## 3. What is compared

**The defect.** The score of a gene set is the mean of its genes minus the mean of control genes of
similar abundance. Genes are sorted into 25 abundance bins. scanpy's current score draws 50
controls *per occupied bin*: a bin weighs the same whether it holds one gene of the set or thirty
([scanpy#3845](https://github.com/scverse/scanpy/issues/3845)). The proposed fix draws 50 *per gene
of the set* ([PR #4373](https://github.com/scverse/scanpy/pull/4373), unmerged). Our version
reproduces that sampling logic, not the PR's code.

**`W`** measures how unevenly a gene set is spread over the abundance bins:
`(1/2) · Σ_b |n_b/k − 1/B|`, with `k` genes, `B` bins and `n_b` genes in bin `b`. It is computed
without ever looking at age. **`Δ`** measures how much further from zero the current score pushes
the mean of the matched null, compared with the corrected score.

**The test.** The score is correlated with age (Spearman), and that correlation is compared with
the one obtained from control gene sets: of matched abundance bins (**matched null**) or drawn from
all genes (**uniform null**). `score_genes` computes no p-value: this test is ours, and it is
one-sided, by continuity with analysis 01. A **disagreement** is a unit where one null gives
p < 0.05 and the other does not: `D_A` with the current score, `D_B` with the corrected one.

## 4. The data

**Human Immune Health Atlas**, Allen Institute for Immunology (Gong *et al.*, *Nature* 2025,
[`doi:10.1038/s41586-025-09686-5`](https://doi.org/10.1038/s41586-025-09686-5)), published on CZ
CELLxGENE Discover, schema 7.1.0, 10x 3′ v3. {{I.n_cellules|n}} cells from
{{I.n_donneurs|n}} healthy donors, {{I.n_types_cellulaires|n}} annotated cell types, ages 11 to 65.
The seven lineage files downloaded partition the atlas exactly: their counts sum to the published
total, which `scripts/download_iha06.py` verifies rather than assumes.

**Choice of dataset.** Tabula Sapiens covers more tissues but has 3 to 15 donors per tissue, too
few for a question about age; its deposit page also carries a publication-restriction clause. The
immune atlas was chosen for its {{I.n_donneurs|n}} donors and for age being carried per cell.

**Licence: what is verified and what is not.** CELLxGENE's terms of use mention no Creative Commons
licence: they describe a permission granted to the Biohub to host and derive, not a licence to the
reuser. **This repository therefore does not claim "CC BY 4.0".** What is verified: free access
without an account, de-identified data (the schema forbids direct identifiers), a published
article, and the citation string read from `uns/citation` in each file. The controlled-access raw
sequence data (dbGaP phs003841) is not used.

**The units.** The analogue of a GTEx tissue here is a **cell type**. A type is kept if it has at
least 3,000 cells and 50 donors: {{V.n_unites|n}} types out of
{{I.n_types_cellulaires|n}} pass, all with the full age range of 11 to 65. The others are named in
`results/sc06/unites06.json`. Each unit is cut down to 1,500 cells by a stratified draw per donor,
proportional, with at least one cell per donor.

**The gene universe.** The bulk rule — detected in ≥ 20% of samples — would leave only
{{I.univers_de_genes_par_regle.min_20pct_regle_bulk.n_genes|n}} genes out of
{{I.univers_de_genes_par_regle.min_3_cellules.n_genes|n}} detected, and would erase precisely the
regime we want to measure. The rule used is single-cell practice, ≥ 1% of cells, which gives
{{I.univers_de_genes_par_regle.min_1pct.n_genes|n}} genes. All four candidate sizes are published:

{{TABLE_UNIVERS}}

**The gene sets.** No new selection: these are the MSigDB gene sets already drawn at random
(seed 5) and pre-registered by analysis 05, reduced to the genes present in the single-cell
universe. `Δ` is therefore a **paired** bulk / single-cell comparison, gene set by gene set.

## 5. The five verdicts

{{TABLE_VERDICTS}}

**S1 — is the structural gap larger on single cells? Rejected, and the rule was badly posed.**
`W` of random gene sets is **smaller** on single cells at each of the five sizes, and the gap widens
with size:

{{TABLE_S1}}

**What the "occupied bins" column counts here, and what it does not.** It is the median number of
bins a **randomly drawn** gene set of that size occupies, measured on the first
{{T.n_listes_sous_echantillon_classes_occupees|n}} of the
{{T.n_listes_par_taille|n}} gene sets drawn at each size — a cost subsample, declared neither here
nor in the pre-registration. It is **not** the quantity S4 correlates below: that one is about the
**real** gene sets scored in each unit. The two series are not comparable and until now carried the
same name. *(Clarifications added on 22 December 2026, found by an adversarial review.)*

The mechanism is now clear, and it has nothing to do with sparsity. `scanpy` cuts its abundance bins
**by rank**: on single cells, where the drawing universe is also the universe the bins are cut on,
the {{I.univers_de_genes_par_regle.min_1pct.n_genes|n}}
genes spread into bins of almost equal size. A randomly drawn gene set is therefore close to uniform
by construction, and its `W` is small. On bulk, analyses 02 to 05 cut the bins on all the genes of
the tissue and then draw gene sets from the intersection of the 49 tissues: bin occupancy is uneven
in the drawing universe, which inflates the `W` of random gene sets. § 7 decomposes this.

**"Uneven" means uneven in bin size, not in number of bins** — a clarification added on 22 December 2026,
because the bulk column was missing from the table above. The two regimes occupy roughly the same
number of bins at every size; what separates them is bin size in the drawing universe. On bulk the
smallest bin holds {{X.variantes.A_convention_du_depot.500.effectif_classe_min_max.0|n}} genes and
the largest {{X.variantes.A_convention_du_depot.500.effectif_classe_min_max.1|n}}; on single cells
the largest holds {{T.unites.Be cell.plus_grande_classe|n}} for
{{T.unites.Be cell.n_classes_non_vides|n}} non-empty bins, an almost exactly even split. *(The
missing half-column was the comparator's, and the mechanism stated just above leaned on it without
showing it. Found by an adversarial review.)*

**S2 — is the bias `Δ` larger on single cells, for the same gene sets? Rejected, plainly, and in the
other direction.** Median difference {{V.S2.difference_mediane|5}}, 95% CI
[{{V.S2.ic95.0|5}}, {{V.S2.ic95.1|5}}]; the median ratio is
{{V.S2.rapport_median|3}}. {{V.S2.n_sc_superieur|n}} of the {{V.S2.n_paires|n}} paired gene sets
have a larger `Δ` on single cells. None was discarded for want of a
matched null ({{V.S2.n_ecartes_faute_de_nul_apparie|n}}).

**S3 — does the fix at least halve the disagreements? Met.** It is the only verdict met, and the
most useful one: it bears on what changes a conclusion, not on the size of a bias. On single cells,
{{V.S3.D_A_total|n}} disagreements become
{{V.S3.D_B_total|n}}. On bulk, analysis 05 measured
{{V.S3.bulk_analyse_05.D_A_total|n}} → {{V.S3.bulk_analyse_05.D_B_total|n}} out of
{{V.S3.bulk_analyse_05.n_comparaisons|n}} comparisons, a ratio of
{{V.S3.bulk_analyse_05.rapport|3}}, 95% CI
[{{V.S3.bulk_analyse_05.ic95.0|3}}, {{V.S3.bulk_analyse_05.ic95.1|3}}]. **The two intervals do not
overlap**: the single-cell lower bound sits above the bulk upper bound. The fix therefore removes a
smaller share of the disagreements here than on bulk. What produces that gap is not isolated by this
analysis — the two regimes differ in tissue, technology, gene universe and number of comparisons as
much as in sparsity — and nothing here lets it be attributed. What is established is that the fix
helps in both cases. Of the
{{V.S3.D_B_total|n}} disagreements left after the fix,
{{V.S3.D_B_marginales|n}} are marginal, meaning the two p-values differ by less than 0.05.

A smaller bias with still-frequent disagreements is not a contradiction: what flips a conclusion is
not the absolute size of the bias, it is its size relative to the spread of the null.

**S4 — do the occupied bins of the real gene sets predict the bias across units? Rejected, and the
measurement has little to work with.** The rule required a negative link of at least 0.40; the correlation observed is
**positive**, ρ = {{V.S4.rho_classes_occupees_delta|3}}, permutation p
{{V.S4.p_permutation|3}}, 95% CI [{{V.S4.ic95.0|3}}, {{V.S4.ic95.1|3}}]. One reservation weighs more
than the verdict: across the {{V.S4.n_unites|n}} units, the median number of occupied bins only
spans {{V.S4.classes_occupees_min_max.0|n}} to
{{V.S4.classes_occupees_min_max.1|n}}. There is almost no variation to correlate with, and I should
not have written a correlation rule on a quantity whose variation I had not checked.
The zero rate, by contrast, varies a great deal — from {{V.S4.taux_de_zeros_min_max.0|%1}} to
{{V.S4.taux_de_zeros_min_max.1|%1}} — and its correlation with `Δ` is
{{V.S4.rho_taux_de_zeros_delta_sans_verdict|3}}, with no verdict attached: the rule was not about
it.

**S5 — does `W` transfer from one regime to the other? Rejected.** The model `log(Δ) ~ 1 + W + log(k)`
fitted on the {{Y.n_listes_bulk|n}} bulk gene sets of analysis 05
(r² = {{V.S5.ajustement_bulk.r2|3}}) overpredicts single-cell `Δ`: median ratio
{{V.S5.rapport_median|3}}, 95% CI [{{V.S5.ic95.0|3}}, {{V.S5.ic95.1|3}}] over
{{V.S5.n_jugeables|n}} gene sets. {{V.S5.n_hors_plage_de_W|n}} gene sets fall outside the model's
`W` range and are not judged; they are named in the results rather than extrapolated.

**Those exclusions are all on one side, and that needs saying.** The bulk model's `W` range runs
from {{V.S5.ajustement_bulk.W_min_max.0|4}} to {{V.S5.ajustement_bulk.W_min_max.1|4}}; the
{{V.S5.n_hors_plage_de_W|n}} excluded gene sets all fall **below the lower bound**, none above, and
they are long gene sets. The exclusion rule was pre-registered and has not moved; but a reader of
"outside the range" assumes departures on both sides, and that is not the case. What this
one-sidedness does to the median ratio has not been computed and is not guessed here.
*(Clarification added on 22 December 2026, found by an adversarial review.)*

## 6. The per-donor arm

A cell's age is its donor's age: the main arm is therefore pseudoreplicated. Both nulls share that
pseudoreplication exactly, which leaves `D_A` and `D_B` comparable — that is why S3 remains
readable. A secondary arm reduces each donor to one observation, with no verdict attached.

Out of {{V.bras_par_donneur_sans_verdict.n_comparaisons|n}} comparisons, the p < 0.05 conclusion
changes between the two levels of aggregation for
{{V.bras_par_donneur_sans_verdict.total_par_ponderation.A_scanpy_bin|n}} units with the current
score and {{V.bras_par_donneur_sans_verdict.total_par_ponderation.B_pr4373_gene|n}} with the
corrected one. In other words, aggregating per cell rather than per donor changes the conclusion
about one time in ten. That is not the subject of this analysis, but it is an order of magnitude
worth knowing for anyone reading a signature score on single cells.

## 7. The binning convention, and what it carries away

The two controls declared by amendment after the fact, with no verdict, answer the same question:
is the gap measured between bulk and single cells a fact about the data, or an effect of the way
the abundance bins were built?

**For `W` (amendment 1).** The decomposition separates three shares: the binning convention
(A→B), the size of the universe (B→C), and the remainder, the only part attributable to the data
regime.

{{TABLE_DECOMPOSITION}}

**Why column A of this table does not exactly reproduce the bulk `W` of § 5.** It is the same
quantity, measured twice with two different draws of gene sets: § 5 reads `calib_structure04.json`,
this table reads the control's recomputation, whose guard only requires reproduction to within
{{X.garde_reproduction_de_A.tolerance|3}}, not exactly. The observed gaps are
{{X.garde_reproduction_de_A.ecarts.124|4}} at k = 124 and
{{X.garde_reproduction_de_A.ecarts.250|4}} at k = 250 — hence, at those two sizes, three shares that
do not quite sum to the gap in § 5. A reader adding up the columns needs to know. *(Clarification
added on 22 December 2026, found by an adversarial review.)*

The convention carries away almost the whole gap; the size of the universe takes only a crumb; there
is next to nothing left for the regime. **S1, as it was posed, did not separate the regime from its
plumbing.** I say this as a defect of my rule, not as a result: the rule was written believing `W`
to be defined by the gene set alone, which is false. Variant A recomputed reproduces the file
committed by analysis 04, failing which the control would have failed.

**For `Δ` (amendment 2).** The same confusion threatened S5, which fits its model on `W` of the
repository convention and predicts from a `W` of the single-cell convention. The control recomputes
the {{Y.n_listes_bulk|n}} bulk `W` under the aligned convention and refits the model.
Result: **the convention moves almost nothing here.** On these real gene sets, the two
conventions give `W` correlated at {{Y.W_bulk.correlation_de_spearman_A_B|3}} (Spearman), with
medians {{Y.W_bulk.A_convention_du_depot.median|4}} and
{{Y.W_bulk.B_convention_des_cellules_uniques.median|4}}, and S5's ratio moves from
{{Y.comparaisons.0.rapport_median|4}} to {{Y.comparaisons.1.rapport_median|4}}. **The rejection of
S5 is therefore not a convention artefact.**

Why does the convention matter a great deal for S1 and almost not at all for S5? Because S1 measures
gene sets **drawn at random**, whose `W` is dominated by bin occupancy in the drawing universe,
while S5 is about **real** gene sets, shorter and genuinely unbalanced, whose `W` is dominated by
that imbalance. The control's guard passed: the `W` of convention A recomputed falls exactly back on
the one analysis 05 had committed (median gap
{{Y.garde_reproduction_de_W_A.ecart_median|n}}).

## 8. What this changes for the previous analyses

**Analyses 04 and 05 are not called into question.** Within one study the convention is constant, so
comparisons between gene sets remain valid, and that is all their conclusions needed.

**A published `W`, however, is not transferable as it stands.** It depends on how the gene universe
and the abundance bins were built. The `W` thresholds calibrated by analysis 04 hold for this
repository's convention and for bulk; S5 shows they do not predict the bias on another regime.
Anyone wanting to reuse `W` must therefore state their convention.

## 9. What this analysis says about `scanpy`

Nothing about `scanpy` as software, and no biological conclusion. About the instrument: the
weighting defect does show up on single-cell matrices, and the fix proposed in PR #4373 clearly
reduces the number of conclusions that depend on the choice of controls. Its size there is, on the
other hand, smaller than on bulk, and the numerical landmarks established on bulk are not valid
there.

## 10. Limits

**One dataset, one tissue of origin.** An immune atlas of peripheral blood. The cell types are many
but they share one compartment; nothing here holds for a dissociated solid tissue, for isolated
nuclei, or for a technology other than 10x 3′ v3.

**One trait only, age**, as in every previous analysis in this repository. Nothing here says what
another outcome variable would give.

**The units are not independent, so the S1 and S4 intervals are optimistic.** The
{{V.n_unites|n}} cell types come from the same {{I.n_donneurs|n}} donors, and several are neighbouring
states of one lineage — four CD4 T cell subtypes, three monocyte subtypes. Resampling by unit treats
them as exchangeable, which they are not. This bears in particular on the very tight intervals in the
S1 table.

**The gene sets overlap**, and resampling by gene set does not treat related sets as bound together:
its intervals are a little optimistic too. Same reservation as K4 of analysis 05.

**The p-values are not corrected** for multiplicity, and a disagreement between nulls is not an error
in any given publication.

**`W` and `Δ` are related by construction**: S5 checks a transport between regimes, not a law.

**One normalisation protocol.** CP10K then log2(x+1) from raw counts. The base of the logarithm has
no effect on abundance bins or on Spearman, but another protocol — SCTransform, for instance — was
not tried.

**An outcome variable with acknowledged pseudoreplication.** See § 6. The per-donor arm shows that
the choice of aggregation level changes the conclusion about one time in ten.

**No donor in their forties.** The 40–49 age band is absent from the atlas: age does run from 11 to
65, but with that hole.

**A subsample of 1,500 cells per unit.** Stratified per donor, proportional, at least one cell per
donor, fixed seed. It makes the units comparable with one another and the computation finishable,
but it throws information away: the {{V.n_unites|n}} units hold from 3,000 to several hundred
thousand cells before the draw.

**`Δ` was not decomposed the way `W` was.** The amendment 2 control recomputes only the bulk `W`
under the aligned convention; the {{Y.n_listes_bulk|n}} bulk `Δ` remain those of analysis 05,
produced under the repository convention. A full decomposition of `Δ` would require redoing all of
analysis 05's GPU computations. That is not done.

**The S1 and S4 rules were badly posed, and I say so rather than rewrite them.** S1 confused regime
with convention; S4 posed a correlation on a quantity whose variation I had not checked. The two
verdicts stated are those of the pre-registered rules, with no rescue. The two controls that shed
light on these defects were declared by dated amendment, appended at the end of `QUESTION-06.md`,
before being run.

**{{V.n_jeux_ecartes|n}} gene sets discarded, {{V.n_jeux_retenus|n}} kept** by the size
criterion after reduction to the single-cell universe: a gene set pre-registered by analysis 05 can
fall below 30 genes here. The criterion was fixed in advance. The starting population is the sum of
the two, that of analysis 05. *(Wording corrected on 22 December 2026: "discarded **out of** …
kept" read as "out of a total of", and so made the reader compute an attrition of one half where it
is one third. The two numbers are the same; the word joining them was wrong. Found by an adversarial
review.)*

## 11. Reproduce and check

```
python scripts/download_iha06.py          # 7 h5ad files, SHA-256 and citation
python scripts/inventaire06.py            # counts, ages, gene universe
python scripts/test_sc06.py               # tests of the new code
python scripts/banc_seuils06.py           # no dead verdict branch
python scripts/sc06.py --phase unites     # matrices per cell type
python scripts/sc06.py --phase structure  # W, bins, zero rate
python scripts/sc06.py --phase delta --device cuda
python scripts/sc06.py --phase desaccords --device cuda
python scripts/sc06.py --phase verdicts
python scripts/controle_univers06.py      # amendment 1
python scripts/controle_s5_06.py          # amendment 2
python scripts/rederive06.py              # independent re-derivation
python scripts/assemble06.py --en         # this report
```

The `delta` and `desaccords` phases accept `--part i/6` to run in parallel, and resume where they
left off thanks to a fingerprint covering the parameters, the composition of the gene universe and
that of the gene set. The per-unit matrices are not committed: they regenerate from the `h5ad`
files and the seed.


**Where to find the detail this report does not print, and what is missing.** Section 5 of
`QUESTION-06.md` announces as published without verdict "the results by collection and by unit". The
**per-unit** detail is in `results/sc06/verdicts06.json`, key `unites`, and in
`results/sc06/structure06.json`; the discarded gene sets and the out-of-range ones are named there
with their reason. The **per-collection** detail, by contrast, exists only as a label on each gene
set: **no per-collection aggregate was computed**, and this report therefore publishes none. That is
a promise of the pre-registration that is not kept, and it is better written down than left to be
hunted for. *(Found on 22 December 2026 by an adversarial review; the per-unit detail pointed to no
file either.)*
**A reported figure is not a result until it has been re-derived from the files.**
`scripts/rederive06.py` imports neither `sc06.py` nor `verdicts06.py`: it reimplements
`W` naively, recounts `D_A` and `D_B` from the per-unit p-values instead of reading the stored
field, recomputes the medians, and rewrites the five rules. It stops at the first discrepancy.
It has run: {{D.n_ecarts|n}} discrepancy.
