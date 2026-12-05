# Prediction: does a CRISPRi growth screen make a better knob for M3?

Written 5 December 2026, **before any model has been fitted with the growth
screen as its knob**. The commit that adds this file fixes the question, the
analysis and the reading rules. Anything changed afterwards is reported as a
change.

## Where this comes from

- M3 sets two numbers per perturbation (a knob) from DepMap essentiality.
  It captures 47% of the target line's real response, against 43% for M1b.
  A "perfect knob", set from the test data itself, reaches 88%
  (`docs/report.md`, Section 2). So the knob form has room; the setter is
  weak.
- The same-stock test found that K562's own CRISPRi growth screen (Horlbeck
  et al. 2016, gamma) matches K562's Perturb-seq response size far better
  than DepMap's K562 (partial Spearman −0.53 against −0.10). Exploratory
  follow-ups found it also matches RPE1, HepG2 and Jurkat better than
  DepMap's all-line average does (−0.27 to −0.32)
  (`docs/predictions-same-stock.md`, `docs/four-line-results.md`).

That matching was about response *size*. This test asks whether the better
match carries into *prediction*: if gamma sets M3's knob, does M3 capture
more of each line's real response?

This is not a clean held-out test. All four lines and the gamma table have
been analysed before. What has not been seen is any model fitted with gamma.

## The analysis

Everything is as in `scripts/measure_capture.py` (main version: cleaning
rules, random splits, seeds 0–4, all 12 directions, same ridge grid chosen
on the validation third). Only the knob's input changes. Four M3 knobs:

| knob | input | status |
|---|---|---|
| `line` | DepMap target line, and target minus source | as before |
| `all-line` | DepMap all-line average | as before |
| `growth` | K562 CRISPRi gamma | **new** |
| `growth + all-line` | gamma and DepMap all-line average | **new** |

- Gamma is K562's, used for every direction. Into RPE1, HepG2 and Jurkat it
  is a cross-line hint, as DepMap's all-line average is.
- Genes are matched by symbol to Ensembl, as in `check_same_stock.py`. A
  perturbation with no gamma gets a neutral knob, as the model already does
  for missing DepMap values. The number matched is reported per direction.
- Score: the share of the target's real (noise-free) response captured,
  pooled over the 5 seeds within a direction, as in `capture.csv`.

## Reading rules

**Primary: G = mean over the 12 directions of capture(M3 growth) −
capture(M3 line)**, in percentage points. W = the number of directions where
M3 growth is higher.

- **Better knob:** G ≥ 0.5 points and W ≥ 9.
- **Worse knob:** G ≤ −0.5 points and W ≤ 3.
- **No clear difference:** anything else.

**Secondary (does gamma add to DepMap?):** H = mean over 12 directions of
capture(M3 growth + all-line) − capture(M3 all-line), and the number of
directions where it is higher. Read with the same thresholds.

**Reported, no rule:** the three directions into K562, where gamma is the
target line's own same-stock screen, and the share of M3 line's gap to the
perfect knob that M3 growth closes.

## What I expect

A small gain, not a large one. Gamma matched response size well, but M3's
gain over M1b from DepMap was only about 4 points, and the knob changes the
size of a response more than its shape. My guess: G between 0 and 3 points,
largest into K562. Most of the 88% ceiling will stay out of reach.
