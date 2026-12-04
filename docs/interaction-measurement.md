# How much of the perturbation response is cell-line specific?

First measurement, 3 December 2026. Reproduce with:

```bash
python scripts/measure_interaction.py \
  data/raw/replogle2022/K562_essential_raw_bulk_01.h5ad \
  data/raw/replogle2022/rpe1_raw_bulk_01.h5ad
```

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

## The question

If the same gene is knocked down in two different cell lines, how much of the
transcriptional response is shared between them, and how much is specific to
the line? The specific part — the cell-line x perturbation interaction — is the
component that current models are reported to miss, so the first thing worth
knowing is whether it is large enough to be worth modelling at all.

## Data

Replogle et al. 2022 CRISPRi essential-gene screens, published pseudobulk
(one profile per perturbation):

| | K562 | RPE1 |
|---|---|---|
| perturbations | 2,188 | 2,566 |
| control profiles | 97 | 113 |
| genes | 8,563 | 8,749 |

Shared across both lines: **7,226 genes** and **2,055 perturbation targets**.

Both lines use the same CRISPRi design, which is what makes the comparison
meaningful. The matrix is raw-scale pseudobulk (median 0.46, max 570), so it is
`log1p`-transformed before differencing; a difference in log space is a log
fold change.

## Method

For each line, the response is the perturbed profile minus that line's own
control mean, so any constant difference in baseline expression between the two
lines cancels. Writing `s` for the conserved component, `i` for the
interaction, `e` for measurement noise with variance `v`:

```
d_K562 = s + i + e_K          d_RPE1 = s - i + e_R

half-sum  = (d_K + d_R)/2 = s + (e_K + e_R)/2   ->  var = var(s) + v/2
half-diff = (d_K - d_R)/2 = i + (e_K - e_R)/2   ->  var = var(i) + v/2
```

so `var(s)` and `var(i)` are each recovered by subtracting `v/2`.

**The noise floor is measured, not assumed.** Control profiles carry no true
perturbation effect, so their spread around the control mean is measurement
noise at the relevant number of cells. That gives `v = 0.00294`
(K562 0.00279, RPE1 0.00308). Reporting the raw variance of the half-difference
without this subtraction would count noise as biology.

Each perturbation's own target gene is masked, since a knockdown lowering its
own target is trivially conserved and would inflate `var(s)`.

## Result

| Subset | conserved | **interaction** | noise | corr(K562, RPE1) |
|---|---|---|---|---|
| all 7,226 shared genes | 50.3% | **29.4%** | 20.3% | 0.238 |
| expressed genes (2,883) | 55.8% | **32.2%** | 12.0% | 0.273 |
| expressed + >=100 cells (430 perts) | 50.4% | **22.1%** | 27.5% | 0.317 |

The third row is the number to trust — see the validity check below.

**Two things stand out.** The interaction is roughly a quarter of the response
and it survives a measured noise floor: 62-84% of the raw half-difference is
real signal rather than noise. And the correlation between the two lines'
responses to the *same* perturbation is only **0.24-0.32** as measured, so
knocking down a given gene in K562 appears to tell you little about what it
does in RPE1.

That second figure is substantially an artefact of measurement noise. See
"Correcting for measurement noise" below: once the noise is divided out, the
correlation is **0.42-0.47**, and the reading above understates how much is
conserved.

For comparison, a published variance decomposition reports the interaction term
at 23.5%. This measurement reaches 22.1% on the well-powered subset by a
different route and from a measured rather than modelled noise floor. The
agreement is reassuring but should not be read as exact: that decomposition also
includes a cell-line template term, which the control-relative differencing here
removes by construction.

## Validity checks

**Cell counts are matched between controls and perturbations**, which is what
makes the control-derived noise floor applicable:

| | controls (median cells) | perturbations (median cells) |
|---|---|---|
| K562 | 105 | 116 |
| RPE1 | 98 | 70 |

K562 is well matched. In RPE1 the controls are *better* powered than the median
perturbation, so the RPE1 noise term is an underestimate and the interaction in
the first two rows is correspondingly inflated. Restricting to perturbations
with at least 100 cells in both lines removes that mismatch, which is why the
third row is the headline.

Noise rises to 27.5% of the total in that subset not because those measurements
are noisier but because their total variance is smaller: perturbations with many
surviving cells are enriched for weaker effects, since a strong essential-gene
knockdown kills cells. That selection effect is worth keeping in mind.

## What this does not establish

- **The noise floor is probably an underestimate, so 22.1% should be read as an
  upper bound.** The control profiles it is derived from are non-targeting guides
  from the same transduction pool, so if shared clones make them look more alike
  than independent replicates would, the floor is too low and the interaction is
  overstated. See `docs/replicate-structure.md`; the direction of this bias is
  known, its size is not.

- **Two cell lines cannot separate a genuine interaction from one unusual
  line.** With only K562 and RPE1, "cell-line specific" could mean RPE1 behaves
  differently from everything, not that each line has its own response. Three or
  more lines are needed, which is the argument for adding the Nadig et al. 2025
  HepG2 and Jurkat screens.
- The decomposition has not been stress-tested against the normalisation
  choice. `log1p` on raw-scale pseudobulk is defensible but the numbers will
  move somewhat under other transforms.
- Only the published pseudobulk is used. Single-cell data would give a
  within-line variance estimate that does not depend on control profiles.
- Nothing here is a prediction. It establishes that the quantity worth
  predicting is large; it does not show that it can be predicted.

## Correcting for measurement noise

Added 4 December 2026. Reproduce with:

```bash
python scripts/measure_reliability.py \
  data/raw/replogle2022/K562_essential_raw_bulk_01.h5ad \
  data/raw/replogle2022/rpe1_raw_bulk_01.h5ad
```

Cross-line correlation rose steadily with how hard a perturbation hit, which
reads as a finding: strongly deleterious perturbations trigger a shared
response, so they agree across lines. Two candidate explanations, both tested.

**It is not the shared stress program.** Every perturbation drags the same set
of genes in the same direction: proliferation down (MKI67, CENPF, TOP2A, STMN1,
TPX2, PRC1, ASPM, BIRC5, CDC20, histones) and stress response up (MDM2,
GADD45A, RPS27L, SQSTM1, MAP1LC3B, GABARAP, NEAT1). If the agreement between
lines were that program, removing each gene's mean response should collapse it.
It does not:

| | pooled r | median per-perturbation | share positive |
|---|---|---|---|
| raw deltas | +0.269 | +0.153 | 88% |
| gene means removed | +0.260 | +0.190 | 92% |

The agreement is perturbation-specific and it *improves* once the common
program is taken out. So cross-line conservation is not a dying-cell artefact.

**It is measurement noise.** A pseudobulk profile is a mean over a finite
number of cells, so two noisy measurements of the same biology correlate less
than the biology does, by `sqrt(reliability_a * reliability_b)` where
reliability is the share of a profile's variance that is real. The noise floor
comes from the control profiles and is rescaled per perturbation by cell count,
since the variance of a mean goes as 1/n.

| strength quartile | reliability | r observed | r corrected | n correctable |
|---|---|---|---|---|
| weakest | 0.00 | +0.044 | +0.435 | 65 of 514 |
| 2nd | 0.30 | +0.132 | +0.466 | 217 of 513 |
| 3rd | 0.64 | +0.240 | +0.422 | 371 of 514 |
| strongest | 0.76 | +0.312 | +0.453 | 446 of 514 |

Correlation between agreement and response strength: **+0.505 observed,
-0.023 corrected**. The gradient was entirely signal-to-noise. Weak
perturbations are not less conserved, they are less well measured.

Correction is withheld below reliability 0.25, because dividing by
`sqrt(0.01)` multiplies by ten and amplifies noise rather than removing it. An
earlier version of this analysis without that guard reported +0.698 for the
weakest quartile, which was an artefact of the correction itself. Only 65 of
the weakest 514 perturbations are correctable at all, and those agree with the
rest.

**The two bounds point the same way.** The noise floor is probably an
underestimate (see `docs/replicate-structure.md`). That makes the 22.1%
interaction an *upper* bound, and it also makes reliability look too high, so
the correction is too small and 0.42-0.47 is a *lower* bound. Both caveats say
conservation between these lines is stronger than the raw numbers suggest,
which is a consistency check the measurement passes rather than a convenience.

**What this changes.** The honest summary is no longer "cross-line agreement is
weak at 0.24-0.32". It is that roughly half the perturbation-specific response
is shared between two lineages as different as a myeloid leukaemia line and a
near-diploid retinal epithelial line, and that the apparent weakness was
measurement. Predicting it remains hard for a separate reason: magnitudes and
per-gene offsets differ between lines, which is what `docs/baselines.md` shows.

**What this does not establish.** The correction assumes the noise is
independent between the two lines and that reliability is estimated well
enough to divide by, which is weakest exactly where it matters most. The flat
corrected column across quartiles 2-4 is the evidence for it, not the formula.
