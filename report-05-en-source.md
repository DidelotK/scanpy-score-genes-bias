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
  {{V.K4.D_A_total|n}} disagreements out of {{V.K4.n_comparaisons|n}} gene set × tissue comparisons,
  against {{V.K4.D_B_total|n}} with the weighting proposed in
  [PR #4373](https://github.com/scverse/scanpy/pull/4373).
- **Against controls of matched abundance, the current score gives
  {{D.apres_coup.significatifs.A_apparie|n}} positive associations with age at p < 0.05, the
  corrected score {{D.apres_coup.significatifs.B_apparie|n}}.** Totals read after the fact.
- **The effect is concentrated in the brain**: {{D.apres_relecture.cerveau.part_D_A|%0}} of the
  disagreements of the current score, for {{D.apres_relecture.cerveau.part_comparaisons|%0}} of the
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
{{D.K2.n_total|n}} gene sets of 30 to 500 genes (from 20 genes for the K1 comparators). We draw
100 per collection for `Δ`, 40 of which are used for the disagreements. Each gene set is reduced to
the genes present in all 49 tissues.

## 3. The five verdicts

| | Statement | Verdict | Measurement |
|---|---|---|---|
| **K1** | senescence gene sets are more imbalanced than comparable gene sets | **inconclusive** | mean rank {{V.K1.rang_moyen|2}}, 95% CI [{{D.K1.ic95.0|2}}, {{D.K1.ic95.1|2}}], on {{V.K1.n_unites|n}} units |
| **K2** | a majority of published gene sets exceed the 95th percentile of `W` of a uniform draw | **met** | from {{V.K2.par_collection.GOBP.proportion|%1}} to {{V.K2.par_collection.REACTOME.proportion|%1}} depending on the collection |
| **K3** | the relation between `W` and `Δ` holds on real gene sets | **met** | partial ρ {{V.K3.rho_partiel|3}} [{{V.K3.ic95.0|3}}, {{V.K3.ic95.1|3}}], on {{V.K3.n_listes|n}} gene sets |
| **K4** | the correction at least halves the disagreements | **met** | ratio {{V.K4.rapport|3}} [{{V.K4.ic95.0|3}}, {{V.K4.ic95.1|3}}], on {{V.K4.n_listes|n}} gene sets |
| **K5** | the remaining disagreements are marginal (gap between the p-values < 0.05) | **met** | {{V.K5.D_B_marginales|n}} out of {{V.K5.D_B_total|n}}, CI of the share [{{V.K5.ic95.0|3}}, {{V.K5.ic95.1|3}}] |

**Three of these "met" verdicts were expected.** K2: report 04 announced it. K4: its 13
gene sets already showed a much larger reduction than the chosen threshold. K5: see below.

By collection:

|  | CGP | Reactome | WikiPathways | GO BP |
|---|---:|---:|---:|---:|
| K2, share above the 95th percentile | {{V.K2.par_collection.CGP.proportion|%1}} | {{V.K2.par_collection.REACTOME.proportion|%1}} | {{V.K2.par_collection.WIKIPATHWAYS.proportion|%1}} | {{V.K2.par_collection.GOBP.proportion|%1}} |
| K3, partial ρ | {{D.K3.rho_partiel_par_collection.CGP|2}} | {{D.K3.rho_partiel_par_collection.REACTOME|2}} | {{D.K3.rho_partiel_par_collection.WIKIPATHWAYS|2}} | {{D.K3.rho_partiel_par_collection.GOBP|2}} |
| K4, disagreements, current score | {{D.apres_coup.par_collection.CGP.D_A|n}} | {{D.apres_coup.par_collection.REACTOME.D_A|n}} | {{D.apres_coup.par_collection.WIKIPATHWAYS.D_A|n}} | {{D.apres_coup.par_collection.GOBP.D_A|n}} |
| K4, disagreements, corrected score | {{D.apres_coup.par_collection.CGP.D_B|n}} | {{D.apres_coup.par_collection.REACTOME.D_B|n}} | {{D.apres_coup.par_collection.WIKIPATHWAYS.D_B|n}} | {{D.apres_coup.par_collection.GOBP.D_B|n}} |
| of which marginal (K5) | {{D.apres_relecture.K5_par_collection.CGP.0|n}} | {{D.apres_relecture.K5_par_collection.REACTOME.0|n}} | {{D.apres_relecture.K5_par_collection.WIKIPATHWAYS.0|n}} | {{D.apres_relecture.K5_par_collection.GOBP.0|n}} |
| Conclusions changed, matched null | {{D.apres_relecture.changements.apparie.CGP|n}} | {{D.apres_relecture.changements.apparie.REACTOME|n}} | {{D.apres_relecture.changements.apparie.WIKIPATHWAYS|n}} | {{D.apres_relecture.changements.apparie.GOBP|n}} |
| Conclusions changed, uniform null | {{D.apres_relecture.changements.uniforme.CGP|n}} | {{D.apres_relecture.changements.uniforme.REACTOME|n}} | {{D.apres_relecture.changements.uniforme.WIKIPATHWAYS|n}} | {{D.apres_relecture.changements.uniforme.GOBP|n}} |

## 4. K4 and K5 — what the correction changes

The totals, the direction of the disagreements and the K5 count were planned. **Everything else in this
section was computed after seeing the verdicts.**

|  | current score | corrected score |
|---|---:|---:|
| Disagreements between the two nulls | {{V.K4.D_A_total|n}} | {{V.K4.D_B_total|n}} |
| of which gap between the p-values below 0.05 | {{D.apres_coup.D_A_marginales|n}} | {{V.K5.D_B_marginales|n}} |
| of which significant under the matched null only | {{D.apres_coup.D_A_apparie_seul|n}} | {{D.apres_coup.D_B_apparie_seul|n}} |
| of which significant under the uniform null only | {{D.apres_coup.D_A_uniforme_seul|n}} | {{D.apres_coup.D_B_uniforme_seul|n}} |
| Median gap between the p-values of disagreements | {{D.apres_coup.ecart_p_median_desaccords_A|3}} | {{D.apres_coup.ecart_p_median_desaccords_B|3}} |
| Maximum gap | {{D.apres_coup.ecart_p_max_desaccords_A|3}} | {{D.apres_coup.ecart_p_max_desaccords_B|3}} |
| Gene sets with at least one disagreement, out of 160 | {{D.apres_coup.listes_avec_D_A|n}} | {{D.apres_coup.listes_avec_D_B|n}} |
| Maximum for one gene set, out of 49 tissues | {{D.apres_coup.D_A_max_par_liste|n}} | {{D.apres_coup.D_B_max_par_liste|n}} |

The reduction is not universal: {{D.apres_coup.listes_D_B_superieur_a_D_A|n}} gene sets have
more disagreements after correction.

**K4 withstands the checks requested in review:**

|  | current score | corrected score | Ratio | 95% CI |
|---|---:|---:|---:|---|
| Pre-registered rule | {{V.K4.D_A_total|n}} | {{V.K4.D_B_total|n}} | {{V.K4.rapport|3}} | [{{V.K4.ic95.0|3}}, {{V.K4.ic95.1|3}}] |
| Same computation, gene sets and tissue groups resampled together | {{V.K4.D_A_total|n}} | {{V.K4.D_B_total|n}} | {{V.K4.rapport|3}} | [{{D.apres_relecture.ic95_K4_listes_x_grappes.0|3}}, {{D.apres_relecture.ic95_K4_listes_x_grappes.1|3}}] |
| Two-sided test | {{D.apres_relecture.bilateral.D_A|n}} | {{D.apres_relecture.bilateral.D_B|n}} | {{D.apres_relecture.bilateral.rapport|3}} | [{{D.apres_relecture.bilateral.ic95_par_liste.0|3}}, {{D.apres_relecture.bilateral.ic95_par_liste.1|3}}] |
| Outside the brain | {{D.apres_relecture.hors_cerveau.D_A|n}} | {{D.apres_relecture.hors_cerveau.D_B|n}} | {{D.apres_relecture.hors_cerveau.rapport|3}} | — |

**The brain weighs heavily.** Its {{D.apres_relecture.cerveau.n_tissus|n}} regions, partly sampled
from the same donors, carry {{D.apres_relecture.cerveau.D_A|n}} of the
{{V.K4.D_A_total|n}} disagreements of the current score. We did not look for the cause.

**K5 confirms an observation of analysis 04 on other gene sets**, but it was almost guaranteed:
with the corrected score, the gap between the two p-values is below 0.05 in
{{D.apres_coup.part_toutes_comparaisons_B_ecart_sous_0,05|%1}} of *all* comparisons. The
criterion is not empty, however: with the current score, only {{D.apres_coup.part_D_A_marginales|%1}}
of the disagreements satisfy it. The single exception has a gap of
{{D.apres_coup.ecart_p_max_desaccords_B|3}}, barely beyond the limit.

**What remains is not pure sampling noise.** Two nulls of 5,000 lists, with equal true p-values,
would give about {{D.apres_coup.D_B_attendus_du_seul_hasard_des_nuls|0}} disagreements; we
observe {{V.K4.D_B_total|n}}. The matched null pulls p-values towards 0.5 from both sides: when they
are low (mean below 0.3), the matched one is the larger in
{{D.apres_relecture.p_B_apparie_plus_grand_que_uniforme.p_moyen_sous_0_3.plus_grand|n}} cases against
{{D.apres_relecture.p_B_apparie_plus_grand_que_uniforme.p_moyen_sous_0_3.plus_petit|n}}; when
they are high (above 0.7), it is the smaller in
{{D.apres_relecture.p_B_apparie_plus_grand_que_uniforme.p_moyen_sur_0_7.plus_petit|n}} cases against
{{D.apres_relecture.p_B_apparie_plus_grand_que_uniforme.p_moyen_sur_0_7.plus_grand|n}}. This is what
a slightly wider matched null would give, which we did not check directly.

## 5. How many conclusions change

With the same null, switching from the current to the corrected score changes the conclusion. This table
was planned, except for its last two rows:

|  | matched null | uniform null |
|---|---:|---:|
| Conclusions changed, out of {{V.K4.n_comparaisons|n}} | {{D.apres_coup.changements_A_vers_B_nul_apparie|n}} | {{D.apres_coup.changements_A_vers_B_nul_uniforme|n}} |
| Gene sets concerned, out of 160 | {{D.apres_relecture.changements.apparie.listes|n}} | {{D.apres_relecture.changements.uniforme.listes|n}} |
| Tissues concerned, out of 49 | {{D.apres_relecture.changements.apparie.tissus|n}} | {{D.apres_relecture.changements.uniforme.tissus|n}} |
| No longer significant | {{D.apres_coup.dont_perdus_nul_apparie|n}} | {{D.apres_relecture.changements_nul_uniforme_perdus|n}} |
| Newly significant | {{D.apres_coup.dont_gagnes_nul_apparie|n}} | {{D.apres_relecture.changements_nul_uniforme_gagnes|n}} |

**The effect therefore reverses depending on the controls**: the current score gives more significant
results than the corrected score with the matched null, and fewer with the uniform null. Part of these
changes simply comes from p-values close to the threshold; we did not quantify it.

Number of significant results, read after the fact:

|  | current score | corrected score |
|---|---:|---:|
| Matched null | {{D.apres_coup.significatifs.A_apparie|n}} | {{D.apres_coup.significatifs.B_apparie|n}} |
| Uniform null | {{D.apres_coup.significatifs.A_uniforme|n}} | {{D.apres_coup.significatifs.B_uniforme|n}} |
| Matched null, two-sided test | {{D.apres_relecture.bilateral.significatifs.A_apparie|n}} | {{D.apres_relecture.bilateral.significatifs.B_apparie|n}} |
| Uniform null, two-sided test | {{D.apres_relecture.bilateral.significatifs.A_uniforme|n}} | {{D.apres_relecture.bilateral.significatifs.B_uniforme|n}} |
| Matched null, FDR at 0.05 per gene set | {{D.apres_coup.BH_par_liste.significatifs.A_apparie|n}} | {{D.apres_coup.BH_par_liste.significatifs.B_apparie|n}} |
| Uniform null, FDR at 0.05 per gene set | {{D.apres_coup.BH_par_liste.significatifs.A_uniforme|n}} | {{D.apres_coup.BH_par_liste.significatifs.B_uniforme|n}} |

**What these numbers do not say.** They do not count true associations, even with the
corrected score. The genes of a published set often vary together, those of a control list
much less: the correlation of a published set with age is therefore more dispersed, and this test
can exceed 5% of "significant" results without any specific link with age. Nor is a conclusion that
disappears a demonstrated false positive. Finally, many analyses that use
`score_genes` do not compare their score with random lists.

## 6. K1 and K2 — are senescence gene sets special?

**K2**: {{D.K2.n_au_dessus_total|n}} of the {{D.K2.n_total|n}} gene sets, i.e.
{{D.K2.proportion_totale|%1}}, exceed the 95th percentile of a uniform draw. The share increases with
size, across the four size bands computed (done after the fact; no band was pre-registered):
{{D.apres_relecture.K2_par_taille.30_59|%1}} for 30 to 59 genes,
{{D.apres_relecture.K2_par_taille.60_119|%1}} for 60 to 119,
{{D.apres_relecture.K2_par_taille.120_249|%1}} for 120 to 249 and
{{D.apres_relecture.K2_par_taille.250_500|%1}} for 250 to 500. Hypothesis H3 of analysis
04, which found senescence gene sets above this threshold, was therefore describing a common
property of published gene sets.

**K1** compares each senescence or ageing gene set with gene sets of the same collection
and similar size. A rank of 0.5 is the middle.

{{TABLE_K1}}

Only the {{V.K1.n_unites|n}} gene sets that no other one contains count;
{{D.K1.n_unites_au_dessus_de_la_mediane|n}} are above the middle.

**The rejection branch was evaluated, and it was missed narrowly.** The pre-registered rule rejects
K1 if the 95% CI is below 0.5, **or if the 90% CI lies inside the band running from 0.25 to 0.75**. That 90% CI is
[{{D.K1.ic90.0|4}}, {{D.K1.ic90.1|4}}]: its upper bound passes above 0.75, so the second condition
is not met — only just. That overshoot is what separates "inconclusive" from "rejected" here, and it
was printed nowhere in the earlier versions of this report.

**An inconclusive verdict is not
evidence of absence**: with the observed dispersion, a true mean rank of 0.7 would have been
detected only about {{D.apres_relecture.K1_puissance.0,7|%0}} of the time. The same computation
covered a second value, in the same loop: a true mean rank of 0.8 would have been detected
{{D.apres_relecture.K1_puissance.0,8|%0}} of the time. Both are published because the second bounds
what the first suggests: the design is blind to a modest gap at the middle, not to a slightly larger
one. (Computed after the fact; no power analysis was pre-registered, and no written rule singled out
these two values rather than others.)

## 7. K3 — `W` and `Δ` on real gene sets

At controlled size, the more imbalanced a gene set, the more the current score shifts its null.
Analysis 04 had seen this on lists built to spread `W`; the relation holds on
ordinary gene sets, in every collection. `Δ` is positive for {{V.K3.n_delta_positifs|n}} gene sets
out of {{V.K3.n_listes|n}}, with a median of {{V.K3.delta_quantiles.0,5|3}}.

- **This is a consistency check**: `W` and `Δ` are related by construction.
- **Size matters more than `W`.** Correlations with `Δ`: {{D.apres_relecture.correlations_avec_delta.taille_brut|2}}
  for size and {{D.apres_relecture.correlations_avec_delta.W_brut|2}} for `W`; each with the other held
  fixed, {{D.apres_relecture.correlations_avec_delta.taille_partiel_a_W_fixe|2}} and
  {{V.K3.rho_partiel|2}}. In these gene sets, size and `W` are linked
  ({{D.K3.rho_taille_W|2}}): without controlling for size, `W` therefore looks more predictive than it is.
- **`Δ` does not give the direction of the shift.** It varies, but it is most often downwards:
  {{D.apres_relecture.part_decalages_A_negatifs|%0}} of gene set × tissue pairs. A null shifted
  downwards makes an increase with age look rarer than it is, hence the
  {{D.apres_coup.D_A_apparie_seul|n}} disagreements that are significant under the matched null only.

{{V.K3.n_ecartees|n}} gene sets are excluded, as the rule provided, because the matched null does not exist in
more than 4 tissues: {{D.K3.ecartees.0.n_tissus_sans_nul_apparie|n}},
{{D.K3.ecartees.1.n_tissus_sans_nul_apparie|n}} and
{{D.K3.ecartees.2.n_tissus_sans_nul_apparie|n}} tissues. Two concern the respiratory chain,
the third nucleotide metabolism; all three are clearly imbalanced. The
matched null may therefore be missing for some of the gene sets where it matters most.

## 8. Limitations

1. **A single dataset and a single trait**: GTEx, bulk tissues, age. Nothing is measured on
   single cells, scanpy's main use.
2. **A one-sided test and a null that ignores co-expression** (sections 2 and 5).
3. **Dependent comparisons**: same donors in several tissues, gene sets that share genes.
   The intervals set by the rules only treat the tissues of a given gene set as linked;
   they are somewhat optimistic. The one crossing gene sets and tissue groups is in section 4; for K5,
   it is [{{D.apres_relecture.ic95_K5_listes_x_grappes.0|3}}, {{D.apres_relecture.ic95_K5_listes_x_grappes.1|3}}].
4. **Uncorrected p-values** in K4 and K5, as the rule required. With an FDR per gene set, the
   disagreements go from {{D.apres_coup.BH_par_liste.D_A|n}} to {{D.apres_coup.BH_par_liste.D_B|n}}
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
