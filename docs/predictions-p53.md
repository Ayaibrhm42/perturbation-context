# Predictions for the four-line run: does p53 explain the one-way result?

Written 4 December 2026, **before any HepG2 or Jurkat Perturb-seq data has
been analysed**. Both files were downloaded and checksum-verified only. The
commit that adds this file fixes the predictions and the analysis; anything
changed afterwards will be reported as a change.

## Where this comes from

On K562 and RPE1, the DepMap essentiality knob (M3, `docs/baselines.md`)
improves transfer into RPE1 but not into K562. An "oracle" check, letting
each test perturbation set its own best knobs, removes 55% of error into RPE1
and 44% into K562. So knobs could help in both directions; DepMap only says
how to set them when the target is RPE1.

One candidate reason: RPE1 has a working p53 response and K562 does not. If
the response to losing an essential gene is partly p53 being triggered in
proportion to the damage, essentiality would predict response size where p53
works and not where it is absent.

## p53 status of the four lines, from DepMap

Reproduce with `python scripts/p53_status.py`. Read from CRISPR scores, not
annotation: where p53 works, knocking out TP53 speeds growth and knocking out
MDM2 (which keeps p53 off) is lethal.

| line | TP53 | MDM2 | PPM1D | USP7 | CDKN1A | p53 working |
|---|---|---|---|---|---|---|
| RPE1 (5 RPE1-ss clones) | +1.85 | -1.76 | -0.86 | -1.28 | +1.15 | yes |
| HepG2 | +0.97 | -1.63 | -0.72 | -1.44 | +0.56 | yes |
| K562 | +0.16 | -0.32 | -0.16 | -0.63 | +0.02 | no |
| Jurkat | +0.10 | -0.17 | +0.16 | -0.43 | +0.11 | no |

Across all 1,178 DepMap lines TP53 runs from -0.01 (10th percentile) to +1.10
(90th), so RPE1 and HepG2 are at the p53-working end and K562 and Jurkat at
the other.

**The main limitation, stated up front.** p53 status here coincides exactly
with lineage: the two p53-working lines are adherent, non-blood lines and the
two without are blood cancer lines. Predictions 1 and 2 cannot tell p53 apart
from lineage. Prediction 3 looks at p53's own target genes and is the only one
that points at p53 specifically. A fifth line where p53 status and lineage
disagree would be needed to separate them.

## What is frozen

Models, features, metrics, the split procedure and the regularisation grids
are as in `scripts/fit_transfer.py` and `src/pertctx/` at this commit. Five
splits, seeds 0-4. New code may only load and align HepG2 and Jurkat (single
cell to pseudobulk via `pertctx.scperturb`), not change how anything is fitted
or scored. The p53 target genes are MSigDB `HALLMARK_P53_PATHWAY` (M5939,
Liberzon et al. 2015, Cell Systems, PMID 26771021, CC BY 4.0), 200 genes,
saved as `configs/genesets/HALLMARK_P53_PATHWAY.json` (downloaded 4 December
2026 from gsea-msigdb.org, MD5 `8ae500379223ea1aaa6c922e357468cd`).

K562 <-> RPE1 is where the idea came from, so it is reported but not counted
as confirmation. The confirmatory set is the 10 directed pairs involving
HepG2 or Jurkat.

## Prediction 1: the line-specific knob helps only into p53-working lines

For each directed pair, **L** = (M3 line-specific) minus (M3 all-line), in %
error removed vs zero, on the quarter of test perturbations whose
essentiality differs most between the two lines, averaged over the 5 splits.

- Into a p53-working target (5 pairs): K562->HepG2, Jurkat->HepG2,
  RPE1->HepG2, Jurkat->RPE1, HepG2->RPE1.
- Into a p53-absent target (5 pairs): HepG2->K562, Jurkat->K562,
  K562->Jurkat, RPE1->Jurkat, HepG2->Jurkat.

**Supported** if mean L is higher into p53-working targets than into
p53-absent targets, and L > 0 in at least 4 of the 5 p53-working pairs.
**Refuted** if mean L into p53-absent targets is equal or higher.

## Prediction 1b: HepG2 separates p53 from noise

The other explanation is that K562's DepMap score comes from one screen and
RPE1's from an average of five, so the K562 knob-setter is noisier. HepG2 has
one screen and working p53, so the two explanations disagree about it:

- p53 predicts mean L over the three pairs into HepG2 is above +1 point.
- Single-screen noise predicts it is near zero, like K562.

## Prediction 2: lines with the same p53 status transfer better

For each target line, M1b's % error removed vs zero from each of the three
possible source lines, averaged over the 5 splits. **Predicted:** for every
target, the best source is the one with the same p53 status (K562 for Jurkat,
Jurkat for K562, RPE1 for HepG2, HepG2 for RPE1). Confounded with lineage, see
above; reported, but not evidence for p53 over lineage.

## Prediction 3: p53 target genes track essentiality only where p53 works

Within each line separately, no transfer. For each perturbation, the p53
score is the mean delta over Hallmark p53 genes expressed in that line,
excluding the perturbed gene. Perturbations of TP53, MDM2, PPM1D and USP7 are
left out, since they act on p53 directly rather than through damage.

ρ_p53 is the Spearman correlation, across perturbations, between the p53
score and the line's own Chronos score for the perturbed gene. Because
essential knockdowns move many genes, the same is computed for 1,000 random
sets of expressed genes of the same size (seed 0), and

    S = median(ρ_random) - ρ_p53

so S > 0 means p53 targets rise with essentiality more than genes in general.

**Supported** if both p53-working lines have higher S than both p53-absent
lines: min(S_RPE1, S_HepG2) > max(S_K562, S_Jurkat).
**Refuted** otherwise.

This is blind for HepG2 and Jurkat only. K562 and RPE1 have been analysed
before, though never this way.

## How the results will be read

- 3 supported: p53 is a specific mechanism, whatever 1 and 2 show.
- 1 and 2 supported, 3 refuted: lines split by lineage or something
  correlated with it, not shown to be p53.
- 1b near zero: single-screen noise is the simpler explanation, and the
  DepMap knob should be built from more than one screen where possible.
- 1 refuted: the one-way result was specific to K562 and RPE1.

All outcomes will be reported, including refutations.

## Amendment 1: cleaning rules (4 December 2026)

Written before any HepG2 or Jurkat response has been looked at. To decide
them, only two things were inspected in all four lines: each knockdown's
effect on its own target gene, which every analysis masks out, and cell
counts.

**How well knockdowns worked.** Remaining fraction = the target gene's mean
count in the perturbation profile divided by its mean over control profiles.
For K562 this matches Replogle's published `fold_expr` at r = 0.992 (median
difference 0.008), so the measurement is sound.

| line | target measured | remaining, median | half or more left | 80% or more left |
|---|---|---|---|---|
| K562 | 1,970 of 2,176 (91%) | 0.17 | 208 | 84 |
| RPE1 | 2,242 of 2,544 (88%) | 0.10 | 170 | 68 |
| HepG2 | 2,303 of 2,544 (91%) | 0.11 | 201 | 82 |
| Jurkat | 2,293 of 2,544 (90%) | 0.13 | 304 | 126 |

Targets not measured are genes below the files' expression cut.

**Rules, applied to all four lines the same way:**

1. A perturbation profile is dropped if its target gene is measured and half
   or more of it remains. It did not happen, so it cannot show what happens.
2. Profiles whose target is not measured are kept, since most measured
   knockdowns work (87-92% leave less than half).
3. The rule is applied before guide pairs are matched, so a gene whose P1
   pair failed but P2 worked is compared using P2.
4. No minimum cell count in the main analysis, as in every K562/RPE1 result
   so far; noise is handled by the measured noise floors.
5. Two sensitivity analyses are reported alongside every prediction: without
   rule 1, and requiring at least 25 cells in both lines. A conclusion that
   only holds in one of the three is reported as fragile.
6. K562 <-> RPE1 is rerun under these rules so all 12 directions are
   comparable; its earlier numbers stay in `docs/baselines.md`.

## Amendment 2: two stricter checks (4 December 2026)

Also written before any HepG2 or Jurkat response has been looked at. Both
were suggested in review: each closes a way the original predictions could
pass for the wrong reason. Predictions 1-3 stay as written and remain the
primary tests; these are reported beside them.

### 1-gap: score the knob against what was possible

Lines differ in how much room a knob has to help. On K562 and RPE1 the
perfect-knob ceiling is 55% into RPE1 but 44% into K562, and M1b starts at
32% and 16%. A line with less room could fail Prediction 1 for that reason
alone, with p53 playing no part.

For each directed pair, on the same most-different quarter as Prediction 1,
each score averaged over the 5 splits first:

    G = (M3 line - M3 all-line) / (oracle - M1b)

where oracle is `pertctx.transfer.oracle_knobs`: each test perturbation's
best possible knobs, given M1b's per-gene terms from the same split. G is the
share of the achievable gain that line-specific essentiality adds.

**Supported** if mean G into p53-working targets exceeds mean G into
p53-absent targets, and G > 0 in at least 4 of the 5 p53-working pairs.

**1b on the same scale:** p53 predicts mean G over the three pairs into HepG2
above 0.05. That is close to the original +1 point threshold, given a gap of
about 20 points on K562 -> RPE1.

If Prediction 1 passes and 1-gap fails, the difference between lines is
better explained by room to improve than by p53.

### 3b: p53 targets against other stress programs, not only random genes

Knocking down an essential gene stops division and stresses the cell in
several ways at once. p53 targets beating random genes could just mean they
are part of that general response. So the same statistic is computed for five
other MSigDB Hallmark programs (Liberzon et al. 2015, PMID 26771021), pinned
in `configs/genesets/` with their MD5s:

| set | systematic name | genes | MD5 |
|---|---|---|---|
| HALLMARK_E2F_TARGETS | M5925 | 200 | `8038aa701f7443a3cbbb89954cf8bd79` |
| HALLMARK_G2M_CHECKPOINT | M5901 | 200 | `930c545cd1a090949d8a314557cc6f92` |
| HALLMARK_UNFOLDED_PROTEIN_RESPONSE | M5922 | 113 | `76f765a3f2ed34f73f0857479904194c` |
| HALLMARK_MTORC1_SIGNALING | M5924 | 200 | `52f4830dd59b565b5621a2024c55b1ff` |
| HALLMARK_OXIDATIVE_PHOSPHORYLATION | M5936 | 200 | `f11cf2feb4451ba16e1d7968894e2985` |

Downloaded 4 December 2026 from gsea-msigdb.org. Genes also in the p53 set
(1-11 per set) are removed from each, so no gene counts for both.

For each set X and line, S_X is computed exactly as S in Prediction 3,
against random sets the size of X. Perturbations of TP53, MDM2, MDM4, PPM1D,
USP7 and CDKN1A are left out, adding MDM4 and CDKN1A to Prediction 3's list.
The separation between p53-working and p53-absent lines is

    D_X = mean(S_X in RPE1, HepG2) - mean(S_X in K562, Jurkat)

**Supported** if D_p53 > 0 and D_p53 > D_X for all five other sets: p53
targets separate the lines by p53 status more than any other program does.

Expected either way, as a sanity check rather than a test: E2F and G2M
targets should track essentiality with the same sign in all four lines,
since division stops whether or not p53 works.

If Prediction 3 passes and 3b fails, p53 targets are moving as part of a
general stress response, and the result does not point at p53 specifically.

## Amendment 3: splits that keep protein complexes together (4 December 2026)

Written before any HepG2 or Jurkat response has been looked at, after the
leakage check on K562 and RPE1 (`docs/baselines.md`, "Related perturbations
on both sides of the split"). There, random splits put a complex partner of
84% of test complex members in the fit set, and keeping complexes together
lowered every score by about 2 points without changing any conclusion.

**What is added.** Every prediction that uses a train/test split
(Predictions 1, 1b, 2 and 1-gap) is also scored with grouped splits, as a
fourth sensitivity version beside the two in Amendment 1. Predictions 3 and
3b fit nothing and use no split, so they are unaffected.

**How the groups are made.** For each pair of lines, the perturbations
aligned between them (after the Amendment 1 cleaning rules) are grouped with
`pertctx.complexes.complex_groups`, using the EMBL-EBI Complex Portal release
2026-11-20 (human), as pinned in `configs/data_sources.yaml`. Perturbations
linked by any chain of shared complexes form one group. Splits use
`pertctx.complexes.group_thirds` with seeds 0-4; models, grids and scoring are
otherwise exactly as in the main analysis.

**How it is read.** The random-split result stays primary, since that is what
was frozen. A conclusion that holds with random splits but not with grouped
splits is reported as fragile, as in Amendment 1 rule 5. Because grouped
scores vary more from seed to seed, each grouped result is reported with its
range over the five seeds as well as its mean.
