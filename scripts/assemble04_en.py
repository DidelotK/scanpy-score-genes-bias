"""Version anglaise du rapport 04 : report-04-en-source.md + tableaux traduits -> report-04-en.md.

Les tableaux ne sont pas retapes : ce script part de results/gtex/tables04.md, traduit les
libelles et reprend chaque chiffre de la ligne francaise ({0} = son premier nombre). Une cellule
ou une phrase inconnue arrete le script, comme un nombre perdu ou ajoute. La prose est comparee
section par section a rapport-04-source.md : memes nombres, ou arret.
Ce controle ne voit pas un nombre ecrit en lettres ni deux nombres echanges.

  python -I scripts/assemble04_en.py
"""
from __future__ import annotations

import re
import sys
from collections import Counter
from pathlib import Path

R = Path(__file__).resolve().parent.parent
NB = re.compile(r"(?<![\w.,])(?:\d{1,3}(?:[\u202f ]\d{3})+(?!\d)|\d+(?:[.,]\d+)?)(?!\w)")

CELLULES = dict(l.split(" => ") for l in """
Données => Data
GTEx, celles de l'analyse 02, **rien de retéléchargé** => GTEx, same as analysis 02, **nothing re-downloaded**
Tissus => Tissues
Grappes anatomiques => Anatomical clusters
Gènes de l'univers commun aux tissus => Genes in the universe common to all tissues
Classes d'abondance => Abundance bins
Noms de signatures candidats => Candidate gene set names
Téléchargées avec provenance complète => Downloaded with full provenance
Écartées au téléchargement => Excluded at download
Écartées par la règle d'inclusion (taille dans l'univers GTEx) => Excluded by the inclusion rule (size in the GTEx universe)
**Signatures retenues** => **Gene sets retained**
Écartées au total => Excluded in total
Signature écartée => Excluded gene set
Gènes MSigDB => MSigDB genes
Gènes dans l'univers GTEx => Genes in the GTEx universe
Motif => Reason
telechargement impossible : HTTP Error 400: => download failed: HTTP Error 400
W médian par tissu => Median W per tissue
W médian par grappe => Median W per cluster
5ᵉ centile (grappe) => 5th percentile (cluster)
95ᵉ centile (grappe) => 95th percentile (cluster)
min–max par tissu => Min–max per tissue
Classes occupées (médiane) => Occupied bins (median)
Tirage => Draw
Listes retenues => Lists retained
Écartées => Excluded
Δ par grappe => Δ per cluster
IC 95 % excluant zéro (tissu / grappe) => 95% CI excluding zero (tissue / cluster)
graine 0 => seed 0
graine 1 => seed 1
graine 1 (réplication) => seed 1 (replication)
Liste à la borne basse la plus faible => List with the lowest lower bound
Médiane par grappe => Median per cluster
IC 95 % par grappe => 95% CI per cluster
IC 95 % par tissu => 95% CI per tissue
**repère non aveugle** => **unblinded reference**
Liste => List
W par grappe => W per cluster
W par tissu => W per tissue
Tissus sans nul apparié => Tissues without a matched null
Écartée ? => Excluded?
non => no
**oui** => **yes**
ρ partiel, W et Δ par grappe => Partial ρ, W and Δ per cluster
ρ partiel, W par tissu (niveau non conforme, publié) => Partial ρ, W per tissue (non-compliant level, published)
Écart entre les deux niveaux de W => Gap between the two levels of W
ρ brut, tailles confondues => Raw ρ, all sizes pooled
ρ entre la taille k et Δ => ρ between size k and Δ
p de permutation (bilatéral) => Permutation p (two-sided)
Permutations => Permutations
Statut => Status
**mesure, pas verdict** => **measurement, not a verdict**
**atteinte** => **met**
atteinte => met
Signature => Gene set
Δ signature => Δ of the gene set
Médiane appariées => Median of matched lists
Bande 5–95 % => 5–95% band
Écart-type => Standard deviation
Dans la bande ? => Within the band?
Dans la marge ? => Within the margin?
Appariées utilisables => Usable matched lists
Candidates tirées => Candidates drawn
Verdict => Verdict
Bord bas de la bande, en écarts-types => Lower edge of the band, in standard deviations
Bord haut, en écarts-types => Upper edge, in standard deviations
Appariées de Δ inférieur => Matched lists with a lower Δ
Rejet au-dessous de => Rejected below
Rejet au-dessus de => Rejected above
Δ signature / médiane => Δ of the gene set / median
95ᵉ / 5ᵉ centile des appariées => 95th / 5th percentile of matched lists
W par grappe => W per cluster
W par tissu => W per tissue
95ᵉ centile interpolé => Interpolated 95th percentile
Au-dessus ? => Above?
Jugeable ? => Can be judged?
**SAUL_SEN_MAYO** (repère non aveugle, **hors décompte**) => **SAUL_SEN_MAYO** (unblinded reference, **not counted**)
D_A (scanpy) => D_A (scanpy)
D_B (corrigée) => D_B (corrected)
Tissus utilisés => Tissues used
**médiane** => **median**
**total** => **total**
Pondération scanpy => scanpy weighting
Pondération corrigée => Corrected weighting
Comparaisons signature × tissu => Gene set × tissue comparisons
Discordances => Disagreements
dont significatives sous le nul apparié seul => of which significant under the matched null only
dont significatives sous le nul uniforme seul => of which significant under the uniform null only
Écart médian entre les deux p, discordances seules => Median gap between the two p-values, disagreements only
Écart maximal entre les deux p, discordances seules => Maximum gap between the two p-values, disagreements only
Écart médian entre les deux p, toutes comparaisons => Median gap between the two p-values, all comparisons
Tissu => Tissue
p apparié => Matched p
p uniforme => Uniform p
Tissus où le nul de scanpy est décalé vers le haut => Tissues where the scanpy null is shifted upwards
Δ / médiane à taille exacte => Δ / median at exact size
Règle de H2 à taille exacte => H2 rule at exact size
Comparaisons => Comparisons
Désaccords, scanpy → corrigée => Disagreements, scanpy → corrected
Listes avec au moins un désaccord, scanpy → corrigée => Lists with at least one disagreement, scanpy → corrected
Rapport => Ratio
IC 95 % du rapport, par tissu => 95% CI of the ratio, by tissue
IC 95 % du rapport, par grappe => 95% CI of the ratio, by cluster
IC 95 % du rapport, par liste => 95% CI of the ratio, by list
Désaccords **après FDR**, scanpy → corrigée => Disagreements **after FDR**, scanpy → corrected
Écart médian entre les deux p d'un désaccord, corrigée => Median gap between the two p-values of a disagreement, corrected
Écart maximal, corrigée => Maximum gap, corrected
p apparié plus grand / plus petit que p uniforme, corrigée => Matched p larger / smaller than uniform p, corrected
13 signatures publiées => 13 published gene sets
13 listes uniformes => 13 uniform lists
13 listes de structure voisine => 13 lists of similar structure
Sorte => Kind
uniforme => uniform
appariee => similar structure
""".strip().split("\n"))
MOTIFS = [(r"(\d+) genes dans l'univers GTEx, hors de 20-600 \(regle d'inclusion 3\)",
           r"\1 genes in the GTEx universe, outside 20-600 (inclusion rule 3)"),
          (r"(\d+ / \d+) sur (\d+)", r"\1 out of \2"), (r"(\d+) sur (\d+)", r"\1 out of \2")]

TITRES = {
    "1": "scope, sourced gene sets, and everything that was removed",
    "2": "structure W of uniformly drawn lists, by size",
    "3": "the artefact Δ on the two calibration draws, with its intervals",
    "4": "H1, the correlation between structure W and artefact Δ",
    "5": "H2, published gene sets compared with lists of matched structure",
    "6": "H3, do published gene sets occupy the upper tail of W?",
    "7": "H4, the choice of null under the corrected weighting",
    "8": "complement to H2: intervals for Δ, and matched lists of exact size",
    "9": "complement to H4: random lists, intervals and FDR"}

# Debut de la phrase francaise -> phrase anglaise. {i} = i-eme nombre de la ligne francaise.
PHRASES = [
("Le détail des exclusions", "Exclusions in detail, in the order of the provenance file:"),
("**La sélection des candidats", "**The selection of candidates is a convenience sample, and the pre-registration did not plan it that way.** The provenance file says so: \"convenience sample of MSigDB names, not an exhaustive census: MSigDB offers no mechanical enumeration without an account, and the prohibitions of the pre-registration rule out creating one. List committed before the first download.\" Committing the list of names before the first download prevents choosing it after the fact, but does not make it exhaustive."),
("Le repère non aveugle,", "The unblinded reference, SAUL_SEN_MAYO, is excluded from the candidates: its figures were known before analysis {0} and it is never used as a test."),
("2\u202f000 listes par taille", "{0} lists per size, seed {1}. **No score, no age, no threshold**: this calibration is purely structural."),
("Sur l'ensemble des tailles", "Across all sizes, `W` of uniform lists ranges from **{0} to {1}**. Amendment {2} announced \"{3} to {4}\", a figure from an uncommitted dry run; correction {5} rectifies it. The error worked against its author: it made the forced-structure pool look more artificial than it is."),
("*(Correction du 2026-12-22 : les deux colonnes", "*(Correction of {0}-{1}-{2}: the two `W` columns of this section carried the same header although they are not at the same aggregation level \u2014 per cluster in the first table, per tissue in this one, the median gap between the two levels being {3}. The level is now named in each header, as it is everywhere else in this report. No conclusion flips. Found by an adversarial review.)*"),
("La colonne « W médian par tissu »", "The column \"Median W per tissue\" and the next one differ by aggregation level, not by definition. The three hypotheses that read `W` now use the same level, the cluster, which was not the case before correction {0}."),
("1\u202f000 réplicats nuls", "{0} null replicates per list and per tissue, {1} tissues. Intervals are resampled {2} times, seed {3}, at the two levels required by section {4} of the pre-registration; **the cluster level is the one to cite**."),
("**L'affirmation « Δ est", "**The claim \"Δ is strictly positive for all lists\" survives, and the price must be stated.** The {0}% intervals exclude zero for all lists tested in both draws, at both levels. But the lower bound of the weakest list is {1} per cluster for seed {2}: a hair's breadth from zero. The correct statement is that `Δ` is positive for all lists tested, and that for lists of {3} genes this is only just the case."),
("La version précédente de cette affirmation la", "The previous version of this claim rested on a multiple of \"Monte Carlo standard errors\", taken on the **per-tissue** `Δ` under a heading announcing the cluster, and divided by a denominator that measured the standard error of weighting A alone. The interval file now publishes the three quantities under three distinct names. It states what it replaces: \"the field erreur_type_mc_mediane, whose name announced the uncertainty of the median Delta and whose computation returned the median of the per-tissue standard errors of weighting A alone\"."),
("Limite du fichier", "Limitation of the file, written in the file itself: \"the per-tissue Deltas live only in the checkpoints, which are gitignored: the figures below are committed, their inputs are not, but they can be regenerated\"."),
("**Le nul apparié n'existe", "**The matched null does not always exist**, and the exclusion rule is the one declared before the computation: \"list without a matched null in more than {0} tissues out of {1}; excluded and counted, never filled in\". This is a limitation of the matched-null design itself, not a computing incident: when an abundance bin offers fewer controls than the list has genes in it, matching is impossible, and the guard stops the tissue instead of silently shrinking the null."),
("**L'amendement 1 attribuait", "**Amendment {0} attributed this defect to \"one list (k = {1})\", which is wrong for the draw it described.** The lists concerned are those in this table, and their `W` shows that losing the matched null does not only affect the most concentrated lists."),
("Seuils de l'amendement 1, fixés le 2026-12-20, avant", "Thresholds of amendment {0}, set on {1}-{2}-{3}, before this computation existed (true of the second draw; the first had already been measured): met if rho >= {4} and p < {5}, rejected if rho < {6} or p >= {7}, inconclusive in between."),
("**Le chiffre de la graine 0", "**The seed {0} figure is not a verdict, and the pre-registration says so before the result.** It is a measurement: the calibration ran the H1 test before its threshold could be set (amendment {1}, section A1.2). No threshold is applied to it."),
("**Et le verdict de la réplication", "**And the verdict of the replication does not confirm the hypothesis.** It only tests the reproducibility of the draw: the threshold was set knowing the seed {0} measurement. The gap between the two ρ is {1}."),
("Le p de permutation vaut", "The permutation p equals its floor in both draws: \"(count + {0}) / (N + {1}), floor {2}/(N+{3}) = {4}; the two-sided one decides\". The previous version published `0.0`, a zero that no permutation draw can produce."),
("La définition exacte", "The exact definition of what is correlated: \"Spearman between W per cluster and Delta per cluster, residuals after regression on log k, p by permutation; both quantities are at the SAME aggregation level, which was not the case before the correction of {0}/{1}\"."),
("**La corrélation brute", "**The raw correlation, all sizes pooled, is much lower than the partial correlation**: without controlling for size, `W` alone predicts poorly. `Δ` grows with k first, and the ρ in the corresponding row quantifies it."),
("Le `W` par grappe des listes", "The per-cluster `W` of the calibration lists was not stored anywhere: it is regenerated from the seed by a script whose guard \"fails if the regenerated per-tissue W does not reproduce that of the committed files, list by list\", with tolerance `1e-12`. Worst reproduction gap observed: {0} for seed {1}, {2} for seed {3}."),
("Seuils de l'amendement 1, fixés le 2026-12-20 (amendement 1) : au moins", "Thresholds of amendment {0}, set on {1}-{2}-{3} (amendment {4}): at least {5} matched lists, tolerance of ±{6} on k, W band of ±{7}, margin of {8} standard deviations, seed {9}."),
("**la marge est large", "**The margin is wide: meeting it is weak evidence, the only available reference being the dispersion of the random lists themselves.**"),
("**Les listes appariées ne sont", "**The matched lists are not \"random\" in the sense of the brief**: their structure is CHOSEN, their content RANDOM. According to the computing script, a uniform draw does not exceed W = {0} and could not match six of the thirteen gene sets; candidates are therefore drawn around a central abundance bin with a variable width. The content remains unrelated to age, the only property H2 needs from them."),
("**Ce texte, écrit par", "**This text, written by the computing script, is inaccurate on two points** raised in review. Candidates are half uniform, half forced-structure. And the value quoted is a per-tissue maximum, compared with per-cluster bands: by that measure, five gene sets are out of reach of a uniform draw, and a sixth is borderline."),
("**Ce que la règle pouvait", "**What the rule could reject: check required by correction {0} (C2.2), outside the verdict.** A Δ is rejected only outside the interval given by the last two columns."),
("**Lecture post hoc, hors", "**Post hoc reading, outside the verdict.** Everything is relative to the median of the matched lists of the same gene set."),
("Signatures sous la médiane", "Gene sets below the median of their matched lists: {0} out of {1}. Mean rank among matched lists: {2} ({3} expected without any tendency)."),
("**Verdict : atteinte.**", "**Verdict: met.** {0} of the {1} gene sets that can be judged exceed the 95th percentile of `W` of uniform lists of the same size; rule \"strict majority AND binomial p < {2}\", binomial p {3}·{4}⁻¹². {5} gene sets **cannot be judged** and are counted as such."),
("**Un défaut de mes", "**A flaw in my own rules, not repaired after the fact**: \"inclusion rule {0} accepts {1} to {2} genes, the calibration grid of W only covers {3} to {4}: the two were written a day apart without talking to each other. A gene set in the gap is inconclusive for H3, counted and reported, never extrapolated.\""),
("- `REACTOME_DNA_DAMAGE", "- `REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE`: k = {0}, outside the calibration grid of W ({1} to {2}): amendment {3} does not allow extrapolation"),
("- `LY_AGING", "- `LY_AGING_PREMATURE_DN`: k = {0}, outside the calibration grid of W ({1} to {2}): amendment {3} does not allow extrapolation"),
("**Le test binomial suppose", "**The binomial test assumes independent gene sets, and they are not.** On the MSigDB compositions as downloaded, {0} strict inclusion relations exist between retained gene sets: `REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE`, `REACTOME_ONCOGENE_INDUCED_SENESCENCE`, `REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE` and `REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP` are each contained in `REACTOME_CELLULAR_SENESCENCE`."),
("Le nombre d'unités", "The number of truly independent units is therefore at most the number of sets that no other one contains: **{0} out of {1}** among the retained gene sets, **{2} out of {3}** among those that can be judged. The binomial p must be read as **anti-conservative**; the raw count is published in all cases. Inclusion is computed on the MSigDB compositions, before restriction to the GTEx universe: this is the bound least favourable to the independence argument, hence the one to cite."),
("**Verdict : rejetee.**", "**Verdict: rejected.** {0} gene sets keep a disagreement under the corrected weighting."),
("Seuils de l'amendement 1, fixés le 2026-12-20 (amendement 1) : tolérance", "Thresholds of amendment {0}, set on {1}-{2}-{3} (amendment {4}): tolerance {5}, power check \"median D_A > {6}\". D_A is the **positive control**: if no disagreement were detected under the faulty weighting, a zero D_B would demonstrate nothing."),
("**Décomposition des", "**Breakdown of the disagreements: post hoc reading, outside the verdict.**"),
("Les discordances qui subsistent", "The disagreements that remain under the corrected weighting, one by one:"),
("Quarante appariées", "Forty matched lists per gene set, all at the exact size. Gene sets below the median of their matched lists: {0} out of {1}. In the original computation, the size mismatch of the matched lists and the position of the gene set were linked: ρ = −{2} over {3} gene sets."),
("Au total, sur les listes", "In total, on the random lists: {0} disagreements under scanpy, {1} under the corrected weighting, for {2} comparisons. The {3} that remain, each list being named after the gene set whose size it shares:"),
]


def stop(m):
    sys.exit("ARRÊT : " + m)


def masque(l):
    return re.sub(r"`[^`]*`|\]\([^)]*\)", lambda m: "\x01" * len(m.group()), l)


def anglais(x):
    if re.fullmatch(r"\d{1,3}(?:[\u202f ]\d{3})+", x):
        return re.sub(r"[\u202f ]", ",", x)
    return x.replace(",", ".")


def convertit(l):
    return NB.sub(lambda m: anglais(m.group()), l).replace(" ; ", ", ").replace(" %", "%")


def nombres(t, en=False):
    t = masque(re.sub(r"```.*?```", " ", t, flags=re.S))
    if en:   # 1,274 -> 1274 ; 95% inchange
        t = re.sub(r"(?<=\d),(?=\d{3}(?!\d))", "", t)
        return Counter(re.findall(r"(?<![\w.])\d+(?:\.\d+)?(?!\w)", t))
    return Counter(re.sub(r"[\u202f ]", "", x).replace(",", ".") for x in NB.findall(t))


def cellule(c):
    c = c.strip()
    if c in CELLULES:
        return CELLULES[c]
    for a, b in MOTIFS:
        if re.fullmatch(a, c):
            return re.sub(a, b, c)
    if (re.fullmatch(r"(?:[\d.,;:\[\]\u202f \-–—/*→·]|[⁰¹²³⁴⁵⁶⁷⁸⁹⁻])*", c)
            or re.fullmatch(r"`\w+`|\**[A-Z][A-Z0-9_]{5,}\**|k|W", c)):
        return convertit(c)
    stop(f"cellule non traduite : {c!r}")


def ligne(l):
    if not l.strip():
        return l
    if l.startswith("|"):
        if not set(l) - set("|-: "):
            return l
        return "| " + " | ".join(cellule(c) for c in l.strip().strip("|").split("|")) + " |"
    bons = [en for debut, en in PHRASES if l.startswith(debut)]
    if len(bons) != 1:
        stop(f"{len(bons)} traductions pour : {l[:70]}")
    vals = [anglais(x) for x in NB.findall(masque(l))]
    if {int(i) for i in re.findall(r"\{(\d+)\}", bons[0])} != set(range(len(vals))):
        stop(f"nombres oublies dans la traduction de : {l[:70]}")
    r = re.sub(r"\{(\d+)\}", lambda m: vals[int(m[1])], bons[0])
    return r


def main():
    blocs = re.split(r"(?m)^### Tableau (\d+) — ",
                     (R / "results/gtex/tables04.md").read_text(encoding="utf-8"))[1:]
    tab = {}
    for num, corps in zip(blocs[::2], blocs[1::2]):
        lignes = corps.rstrip().split("\n")[1:]
        tab[num] = f"### Table {num} — {TITRES[num]}\n" + "\n".join(map(ligne, lignes))
    fr = (R / "rapport-04-source.md").read_text(encoding="utf-8")
    en = (R / "report-04-en-source.md").read_text(encoding="utf-8")
    if re.findall(r"<!--T\d+-->", fr) != re.findall(r"<!--T\d+-->", en):
        stop("marqueurs de tableaux differents")
    if re.findall(r"<!--T(\d+)-->", en) and set(re.findall(r"<!--T(\d+)-->", en)) != set(tab):
        stop("tableaux manquants ou en trop")
    sf, se = re.split(r"(?m)^## ", fr), re.split(r"(?m)^## ", en)
    if len(sf) != len(se):
        stop(f"{len(sf)} sections en francais, {len(se)} en anglais")
    for a, b in zip(sf, se):
        x, y = nombres(a), nombres(b, True)
        if x != y:
            stop(f"section {a[:30]!r} : perdus {dict(x - y)}, ajoutes {dict(y - x)}")
    for num, b in tab.items():
        en = en.replace(f"<!--T{num}-->", b)
    (R / "report-04-en.md").write_text(en, encoding="utf-8", newline="\n")
    print(f"report-04-en.md : {len(tab)} tableaux, {len(se)} sections, memes nombres")


if __name__ == "__main__":
    main()
