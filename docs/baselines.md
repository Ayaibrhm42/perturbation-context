# How well does the other cell line's answer work?

First baseline run, 3 December 2026. Reproduce with:

```bash
python scripts/baselines.py \
  K562=data/raw/replogle2022/K562_essential_raw_bulk_01.h5ad \
  RPE1=data/raw/replogle2022/rpe1_raw_bulk_01.h5ad
```

## Setup

Predict one cell line's response to a perturbation without having seen that
line's response to it. 2,055 perturbations shared between Replogle's K562 and
RPE1 CRISPRi screens, 2,883 expressed genes, each perturbation's own target
gene excluded. Anything a baseline fits — a mean response, a scale factor — is
fitted on a random half of the perturbations and every baseline is scored on
the other half, so none sees its own evaluation data.

| baseline | prediction | uses |
|---|---|---|
| `zero` | no change | nothing |
| `source_mean` | average response in the source line | no target data |
| `transfer` | the source line's response to this perturbation | perturbation identity |
| `transfer_scaled` | that, times a factor fitted on the fit half | as above |
| `target_mean` | average response in the **target** line | target perturbation data |

`target_mean` is marked because it uses data a zero-shot model would not have.
It is reported because Systema found this "perturbed mean" hard to beat.

## Result

All 2,055 perturbations, expressed genes:

| | MSE | r (all) | r (median) | frac. r>0 |
|---|---|---|---|---|
| **K562 → RPE1** | | | | |
| `zero` | 0.03515 | – | – | – |
| `source_mean` | 0.03386 | 0.218 | 0.210 | 0.39 |
| `transfer` | 0.03611 | 0.276 | 0.119 | 0.40 |
| `transfer_scaled` (×0.437) | **0.03243** | 0.276 | 0.119 | 0.40 |
| `target_mean` | 0.02648 | 0.497 | 0.547 | 0.40 |
| **RPE1 → K562** | | | | |
| `zero` | 0.01277 | – | – | – |
| `source_mean` | 0.02044 | 0.095 | 0.065 | 0.35 |
| `transfer` | 0.03611 | 0.276 | 0.119 | 0.40 |
| `transfer_scaled` (×0.161) | **0.01178** | 0.276 | 0.119 | 0.40 |
| `target_mean` | 0.01175 | 0.215 | 0.152 | 0.36 |

`zero` has no correlation because its prediction is constant.

Restricting to the 430 well-powered perturbations (at least 100 cells in both
lines) changes the magnitudes but not the ordering: K562 → RPE1 gives `zero`
0.01385 against `transfer_scaled` 0.01320, and RPE1 → K562 gives `zero`
0.00588 against `transfer_scaled` 0.00564.

## What it says

**Transferring the other line's answer unscaled is worse than predicting
nothing happened.** `transfer` has MSE 0.03611 against `zero`'s 0.01277 for
RPE1 → K562 — nearly three times worse. The two lines respond with different
magnitudes, so copying one into the other adds error.

**Fitting the scale shows how little transfers.** The least-squares factor is
**0.437** one way and **0.161** the other, so most of the source line's
response has to be thrown away before it helps. After that rescaling the
baseline only just clears doing nothing: 0.01178 against 0.01277, an 8%
reduction in MSE, falling to 4% on the well-powered subset.

That is the interaction problem stated as a cost. Knowing exactly what a
perturbation does in K562 buys **under a tenth** of the error for predicting
RPE1, relative to assuming nothing happens at all.

**For 60% of perturbations the transfer correlates non-positively.** `frac r>0`
is 0.40: for most perturbations, the other line's response points the wrong way
or nowhere.

**Correlation and MSE rank the baselines in opposite orders.** `transfer` has
the best correlation of the non-target baselines (0.276) and the worst MSE
(0.03611). A metric that rewards getting the direction right flatters a
prediction whose magnitude is badly wrong. Any claim about this task has to
say which metric it means — which is the concrete form of the complaint that
benchmark scores flatter models.

**`target_mean` wins on correlation**, reproducing Systema's result that the
perturbed mean is a strong baseline — while using data a zero-shot model would
not have.

## Sanity checks

- `transfer` scores identically in both directions (MSE 0.03611, r 0.276), as
  it must: both the squared difference and the correlation are symmetric.
- `transfer_scaled` has exactly the same correlation as `transfer`, as it must:
  Pearson correlation is scale-invariant. It differs only on MSE.
- The two fitted scales are not reciprocal (0.437 and 0.161, product 0.07).
  That is expected rather than wrong: when correlation is low, least squares
  shrinks towards the mean in both directions.

## What this does not establish

- Two cell lines only, so "cell-line specific" cannot be separated from "RPE1
  is atypical". Nadig's HepG2 and Jurkat screens would settle it.
- No learned model yet. These are the baselines a model has to beat, and the
  bar that matters is `transfer_scaled`, not `zero` or `transfer`.
- Scored on published pseudobulk, so no within-line variance estimate, and the
  ceiling caveat in `docs/replicate-structure.md` applies throughout.
- One random fit/evaluate split with a fixed seed; the split is not repeated.
