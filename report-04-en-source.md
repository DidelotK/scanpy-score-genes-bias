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

<!--T1-->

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

<!--T2-->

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

<!--T3-->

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

<!--T4-->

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

<!--T5-->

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

<!--T8-->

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

<!--T6-->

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

<!--T7-->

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

<!--T9-->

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
