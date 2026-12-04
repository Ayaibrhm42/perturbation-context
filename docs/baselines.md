# Predicting one cell line's response from another's

> **Note, 4 December 2026: guide pairs are now matched explicitly.** Genes
> with two transcription start sites were targeted by separate guide pairs
> (P1, P2, P1P2), each its own row. `align` used to keep whichever row came
> last in the file, which happened to give the same pair in both lines. It
> now picks a pair both lines share, the one whose weaker-measured line has
> the most cells (`pertctx.deltas.match_rows`). That changed the row used for
> 56 of 2,055 perturbations. Rerunning, every number in this document moves
> by 0.5 points or less (for example the well-powered interaction share is
> 21.8% from 450 perturbations, previously 22.1% from 430) and no conclusion
> changes. The tables below are the earlier run.

Phase 2, 3 December 2026. Reproduce with:

```bash
python scripts/fit_transfer.py \
  K562=data/raw/replogle2022/K562_essential_raw_bulk_01.h5ad \
  RPE1=data/raw/replogle2022/rpe1_raw_bulk_01.h5ad
```

## Setup

Predict a cell line's response to a perturbation from the other line's
response to the same perturbation. 2,055 perturbations shared between
Replogle's K562 and RPE1 CRISPRi screens, 2,883 expressed genes, each
perturbation's own target gene excluded throughout — a knockdown lowering its
own target is free to predict and would flatter everything.

Perturbations are split three ways: models are fitted on one third,
regularisation is chosen on the second, and the third is scored once. Every
baseline is fitted on the same first third, so all rows are comparable.

`vs zero` is the share of squared error removed relative to predicting no
change. Negative means worse than saying nothing happened.

| model | prediction | needs |
|---|---|---|
| `zero` | no change | nothing |
| `source_mean` | average response in the source line | no target data |
| `target_mean` | average response in the **target** line | target perturbation data |
| `transfer` | the source line's response, unchanged | perturbation identity |
| **M0** | that, times one global scale | as above |
| **M1** | that, times a scale **per gene** | target perturbation data |
| **M1b** | per-gene scale **and offset** | target perturbation data |
| **M2** | per-gene scale predicted from **baseline expression** | only unperturbed target cells |

M2 is the one that could be applied to a cell line nobody has screened, since
unperturbed expression can always be measured.

## Result

**K562 → RPE1**, 685 held-out perturbations:

| model | MSE | vs zero | r (all) | r (med) | frac r>0 |
|---|---|---|---|---|---|
| `zero` | 0.03492 | 0.0% | – | – | – |
| `source_mean` | 0.03360 | 3.8% | 0.219 | 0.254 | 0.84 |
| `target_mean` | 0.02600 | 25.5% | 0.506 | 0.616 | 0.87 |
| `transfer` | 0.03586 | **−2.7%** | 0.282 | 0.166 | 0.88 |
| M0 global ×0.403 | 0.03214 | 8.0% | 0.282 | 0.166 | 0.88 |
| M1 per-gene | 0.03060 | 12.4% | 0.351 | 0.229 | 0.82 |
| **M1b per-gene affine** | **0.02362** | **32.3%** | **0.569** | **0.652** | 0.88 |
| M2 from expression | 0.03201 | 8.3% | 0.289 | 0.177 | 0.88 |

**RPE1 → K562**:

| model | MSE | vs zero | r (all) | r (med) | frac r>0 |
|---|---|---|---|---|---|
| `zero` | 0.01311 | 0.0% | – | – | – |
| `source_mean` | 0.02072 | −58.0% | 0.099 | 0.107 | 0.80 |
| `target_mean` | 0.01202 | 8.3% | 0.221 | 0.236 | 0.82 |
| `transfer` | 0.03586 | **−173.5%** | 0.282 | 0.166 | 0.88 |
| M0 global ×0.156 | 0.01206 | 8.0% | 0.282 | 0.166 | 0.88 |
| M1 per-gene | 0.01167 | 11.0% | 0.318 | 0.197 | 0.87 |
| **M1b per-gene affine** | **0.01091** | **16.8%** | **0.369** | **0.280** | 0.86 |
| M2 from expression | 0.01198 | 8.6% | 0.292 | 0.174 | 0.88 |

## What it says

**Copying the other line's response is worse than predicting nothing.**
Unscaled transfer removes −2.7% of the error one way and −173.5% the other.
The two lines respond with different magnitudes, so transplanting one into the
other adds error.

**Direction transfers; magnitude does not.** The transfer correlates
*positively* for **88%** of perturbations, yet still loses to predicting zero
on squared error. It knows which way genes move and not how far. This is the
cleanest statement of the problem in the whole project, and it is why any claim
about this task has to name its metric: correlation ranks `transfer` above
`M0`, MSE ranks it below `zero`.

**A scale per gene genuinely helps, and the right scales vary a lot.** M1
roughly halves M0's remaining gap, and the fitted scales run from 0.08 at the
10th percentile to 0.71 at the 90th, median 0.29. So some genes' responses
transfer eight times better than others — a real biological signal.

**M1b is the best model and it beats the strong baseline.** Adding a per-gene
offset to the per-gene scale removes 32.3% of the error, against 25.5% for
`target_mean` — the "perturbed mean" that Systema found hard to beat. The
offset and the slope carry different information: the offset is what the
perturbation does to this gene in this line on average, the slope is how much
of the source line's specific response to keep.

**M2 barely beats one global number, and the reason is visible.** Predicting
the per-gene scale from baseline expression gets 8.3%, against M0's 8.0%. The
fitted weights say why: beside an intercept of +0.388, target expression is
+0.083, source expression −0.031 and divergence +0.013. The first two are
consistent in sign across both directions (+0.066 and −0.047 the other way),
so there is a real and sensible effect — a gene expressed more highly in the
*target* line keeps more of the source line's response, one expressed highly
in the *source* line keeps less — but it is far too weak to matter. M2's
predicted scales span only 0.34 to 0.45, where the scales that actually fit
span 0.08 to 0.71.

**The divergence hypothesis specifically is not supported.** The idea behind
M2 was that a gene's response should transfer in proportion to how *similarly*
it is expressed in the two lines. That weight is the smallest of the three and
it flips sign between directions (+0.013 and −0.011), so it carries nothing.
How well a gene's response transfers varies eightfold and is real, but it is
not written in how alike its baseline levels are. What does determine it is
the open question this leaves.

A caveat on reading those weights at all: the first version of these features
included `min(src, tgt)` alongside the other three, which is redundant, since
`src + tgt = |src − tgt| + 2·min(src, tgt)` holds exactly. The design matrix
was rank 4 of 5, so the individual weights were not identified and only the
ridge penalty chose among equally good solutions — which is what made the
weights look like noise with arbitrary signs. Predictions were unaffected (the
fitted scale vector lies in the same column space either way), and every MSE in
the tables above is identical before and after the fix. Only the interpretation
changed, from "no signal" to "a weak but consistent one".

**Validation chose almost no shrinkage** (0.0 and 0.1), so 685 perturbations
are enough to fit per-gene scales directly without pooling.

## A correction

An earlier version of this document reported that "for 60% of perturbations the
transfer correlates non-positively." **That was wrong** — the true figure is
that 88% correlate *positively*. The cause was a duplicate copy of the scoring
code in a separate script, one line of which used `.mean()` where it needed
`nanmean()`; since every row has one excluded gene, that produced an all-NaN
row and the fraction silently counted those as failures. The figure was also
internally inconsistent with the median correlation reported beside it, which
was positive.

The duplicate script has been deleted and scoring now lives only in
`pertctx.metrics`, used by every model and baseline alike.

## What this does not establish

- Two cell lines only, so "cell-line specific" cannot be separated from "RPE1
  is atypical". Nadig's HepG2 and Jurkat screens would settle that.
- M1 and M1b need perturbation data in the target line, so they address unseen
  *perturbations*, not an unseen *cell line*. M2 is the only one that would
  transfer to a new line, and it barely beats a single global number.
- Scored against published pseudobulk, so the ceiling caveat in
  `docs/replicate-structure.md` applies: there is no trustworthy upper bound
  here to say how much of the remaining error is even reducible.
- One split, one seed, not repeated.

## Weighting the fit by measurement quality does not help

Added 4 December 2026. Reproduce with `--precision-weights` or
`--reliability-weights` on `scripts/fit_transfer.py`. Scoring is unweighted in
every run, so the three are graded on the same test perturbations.

Since some perturbations are measured from 20 cells and others from 500, it
seemed obvious that the well-measured ones should count for more in the fit.
Two versions were tried, and both made the best model worse:

| M1b, error removed vs zero | equal weight | by cell count | by signal share |
|---|---|---|---|
| K562 -> RPE1 | **32.3%** | 29.9% | 28.9% |
| RPE1 -> K562 | **16.8%** | 15.9% | 8.2% |

**Weighting by cell count** gives each perturbation a say proportional to
1 / its noise. It fails because breaking an important gene kills cells, so the
best-covered perturbations are the ones that did least: transferability
correlates -0.32 with cell count. This upweights the uninformative ones.

**Weighting by signal share** (reliability, `pertctx.reliability`) fixes that
and upweights strong perturbations instead. It fails worse, and the reason is
the more useful lesson. Weighting is only a noise fix if every perturbation
shares the same true per-gene scale and offset. They do not: a strong
perturbation moves a gene further than a weak one does. Weighting toward strong
perturbations makes the model learn what strong perturbations do, and then it
is scored on mostly weak ones, so it overshoots them. Weighting traded noise for
bias, and here the bias is larger.

So measurement noise is not what limits prediction. It explains why raw
correlations look low (see `docs/interaction-measurement.md`), but the models'
real limit is that one scale and one offset per gene cannot describe how
responses differ between perturbations. A model would need to know something
about the perturbation, not just the gene, to do better -- which is the
argument for adding perturbation-level features such as DepMap essentiality.

## Knowing which gene was knocked down: DepMap essentiality (M3)

Added 4 December 2026. Reproduce with `scripts/fit_transfer.py` (add
`--seed 0` to `--seed 4` for the five splits below). Output for seed 0 is in
`results/transfer_k562_rpe1_depmap.txt`.

Every model above uses the same per-gene rule for every perturbation, so none
of them knows which gene was knocked down. M3 is M1b plus two knobs per
perturbation, one on the per-gene offset and one on the per-gene scale, set
from DepMap 24Q4 Chronos scores of the knocked-down gene
(`pertctx.essentiality`, `EssentialityAffine`). Both knobs start at 1, so a
perturbation with no DepMap score falls back to M1b. It adds 2 numbers per
feature to M1b, so there is little to overfit.

Two versions, to test whether the cell-line-specific part matters:

- **line**: essentiality in the target line, and target minus source.
- **all-line** (the control): the mean over all 1,178 DepMap lines.

RPE1 is not in DepMap. Its five CRISPR-screened RPE1-ss clones, derived from
hTERT RPE-1 with different whole-chromosome changes, are averaged as a
stand-in. They agree with each other at r = 0.89 on these targets, against
0.84 with a typical other line.

Error removed vs zero, five random splits:

| split | K562 -> RPE1: M1b | M3 line | M3 all-line | RPE1 -> K562: M1b | M3 line | M3 all-line |
|---|---|---|---|---|---|---|
| 0 | 32.3% | **38.5%** | 37.2% | 16.8% | 17.8% | 17.9% |
| 1 | 31.6% | **36.7%** | 35.8% | 16.1% | 17.0% | 17.2% |
| 2 | 31.0% | **36.4%** | 35.5% | 16.2% | 17.3% | 17.3% |
| 3 | 33.2% | **38.1%** | 37.2% | 15.5% | 16.4% | 16.2% |
| 4 | 31.5% | **38.0%** | 36.6% | 16.5% | 17.1% | 17.3% |

On the quarter of test perturbations whose gene differs most in essentiality
between the two lines (median |difference| 0.66):

| split | K562 -> RPE1: M1b | M3 line | M3 all-line | RPE1 -> K562: M1b | M3 line | M3 all-line |
|---|---|---|---|---|---|---|
| 0 | 27.2% | **37.0%** | 32.6% | 19.5% | 20.8% | 20.6% |
| 1 | 29.2% | **36.8%** | 34.1% | 18.4% | 20.8% | 20.3% |
| 2 | 27.9% | **35.5%** | 32.7% | 15.2% | 16.3% | 16.0% |
| 3 | 28.8% | **35.9%** | 33.7% | 13.2% | 14.6% | 14.2% |
| 4 | 28.0% | **37.7%** | 33.4% | 14.4% | 14.6% | 15.1% |

**What holds in every split.**

1. Knowing how essential the knocked-down gene is improves transfer in both
   directions: +5 to +6.5 points K562 -> RPE1, about +1 point RPE1 -> K562.
   This is the first model here to beat M1b, and it does so with a handful of
   parameters that each mean something.
2. Most of that gain is general essentiality, which the all-line control
   already captures. The fitted knobs read sensibly: one standard deviation
   *less* essential in the target line scales the shared response by about
   0.57 and the perturbation's own response by 0.68-0.78. Knocking down a
   gene the cell depends on produces a bigger response, of both kinds.
3. Line-specific essentiality adds a little overall (+0.9 to +1.4 points) and
   more where the lines differ most: on that quarter, +2.2 to +4.4 points over
   the all-line control, K562 -> RPE1, in all five splits.

**What does not hold.** In the RPE1 -> K562 direction line-specific
essentiality adds nothing over the all-line mean, even on the most-different
quarter. It is not clear why. It is not the RPE1 stand-in failing, since the
line-specific gain appears in the direction where RPE1 is the target. K562
responses are smaller and leave less to explain (16-18% is removed by any
reasonable model), which may be all it is. HepG2 and Jurkat are both in DepMap
directly, so the four-line comparison can tell these apart.

**What this does not establish.** All five splits reuse the same 2,055
perturbations, so they are not independent experiments; they show the result
is not one lucky split, not that it generalises. The quartiles have 165
perturbations each.

## Overfitting or too simple?

Added 4 December 2026. Reproduce with `scripts/check_bias_variance.py`;
output in `results/bias_variance_k562_rpe1.txt`.

A model that memorises noise (high variance) scores much better on the
perturbations it was fitted on than on new ones. A model that is too simple
(high bias) scores about the same on both, and more training data does not
help it. Fitting M1b and M3 on 25%, 50% and all of the fit third, three splits:

| | training perturbations | M3 on training | M3 on test |
|---|---|---|---|
| K562 -> RPE1 | 171 | 37.5-40.3% | 35.8-38.2% |
| | 685 | 36.9-38.6% | 36.4-38.5% |
| RPE1 -> K562 | 171 | 18.6-22.2% | 15.3-16.9% |
| | 685 | 16.4-18.8% | 17.0-17.8% |

K562 -> RPE1 shows almost no gap between training and test, and four times the
training data leaves the test score where it was. RPE1 -> K562 has a gap of up
to 7 points at 171 perturbations that closes by 685, and the shrinkage chosen
on validation is correspondingly stronger at the small sizes. So at full size
neither model is overfitting. Both are limited by their form: more
perturbations of the same kind would not help, and new information about each
perturbation (as DepMap was) is what moves the score.

Two risks this check cannot see:

- **Related perturbations on both sides of the split.** Knockdowns of
  subunits of the same complex give similar responses. If some are fitted and
  others tested, the test is easier than "unseen perturbation" implies, for
  every model. Splitting by complex would measure how much this inflates the
  numbers.
- **Reuse of the test perturbations.** M0-M3 and the weighting runs were all
  scored on the same test thirds, and choices were made after seeing them.
  HepG2 and Jurkat have not been looked at, so they are a clean test.

## Related perturbations on both sides of the split

The first risk above, measured. Perturbations are grouped by shared protein
complex, using the EMBL-EBI Complex Portal (release 2026-11-20, human,
`complextab/9606.tsv`; Balu et al. 2025, Nucleic Acids Res 53(D1):D644-D650,
doi:10.1093/nar/gkae1085). Participants are mapped from UniProt to Ensembl
through DepMap's Gene.csv. Two perturbations share a group if any chain of
complexes links them, so a subunit shared by two complexes joins both.

Of the 2,055 K562/RPE1 perturbations, 1,129 share a complex with at least one
other; there are 1,089 groups. The largest has 244 perturbations (12%,
spanning 181 complexes: MYC/MAX, RB1-E2F, chromatin remodellers and others),
then 54, 38, 37, 33. With random splits, 84% of test perturbations that
belong to a complex have a partner in the fit set.

Grouped splits keep every group on one side: groups are placed largest first
into whichever third is smallest, and the thirds are then assigned to fit,
validate and test at random. Everything else is as in `fit_transfer.py`, same
five seeds. Reproduce with

```
python scripts/check_leakage.py \
  data/raw/replogle2022/K562_essential_raw_bulk_01.h5ad \
  data/raw/replogle2022/rpe1_raw_bulk_01.h5ad
```

% error removed vs zero on the test third, mean over seeds 0-4:

| | | random | grouped | drop |
|---|---|---|---|---|
| K562 -> RPE1 | M1b | 31.8 | 30.4 | 1.5 |
| | M3 line | 37.3 | 35.5 | 1.8 |
| | M3 all-line | 36.2 | 34.2 | 2.0 |
| RPE1 -> K562 | M1b | 16.3 | 14.4 | 1.9 |
| | M3 line | 17.2 | 15.1 | 2.1 |
| | M3 all-line | 17.2 | 15.0 | 2.2 |

On test perturbations that belong to a complex the drop is 2.5-2.9 points; on
those that do not it is -0.9 to +1.8. So the leakage is real and confined
mostly to where it should be, but small: about 2 points out of 15-37.

What does not change: M3 still beats M1b in both directions under grouped
splits (by 5.1 and 0.7 points, against 5.5 and 0.9 with random splits), and
the line-specific knob still beats the all-line one into RPE1 (by 1.3 points,
against 1.1). Grouped scores vary more from seed to seed (e.g. M1b K562 ->
RPE1 26.4-32.0, against 30.7-33.0), mostly depending on which third the
244-perturbation group lands in.

Every earlier number in this file used random splits and is about 2 points
high as a measure of transfer to genuinely new perturbations.
