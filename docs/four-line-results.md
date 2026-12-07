# Four-line results: K562, RPE1, HepG2, Jurkat

Run 4 December 2026, after the predictions in `docs/predictions-p53.md` and
its three amendments were committed. This is the first time any HepG2 or
Jurkat response was analysed. Every outcome is reported, including the
failures.

Reproduce with:

```bash
python scripts/make_depth_factors.py    # one depth scale (rule 8), needed first
python scripts/run_four_lines.py        # models, 12 directions x 4 versions x 5 seeds
python scripts/run_programs.py          # Predictions 3 and 3b
python scripts/score_predictions.py     # applies the written rules
```

Results go to `results/four_lines/` (`scores.csv`, `programs.csv`,
`verdicts.txt`). The interaction measurement is
`python scripts/measure_interaction.py --clean <a> <b>` for each pair.

## Rerun on one depth scale (7 December 2026)

Rule 8 of `docs/qc-rules.md` puts every line on one depth scale before any
delta is taken: each line's profiles are multiplied by a factor so that its
control total, over the 6,638 genes all five lines measure, equals K562's
(`scripts/make_depth_factors.py`; factors RPE1 1.194, HepG2 0.824, Jurkat
1.172). Everything in this document was rerun on that scale. **The numbers in
the sections below are the original ones (old scale).** This section gives
the new numbers next to them. Setting `PERTCTX_RULER=raw` reproduces the old
ones; the old outputs are kept in `results/_old_ruler/`. The figures in
`docs/figures/` are drawn from the new numbers.

**No conclusion changes.** All verdicts (Predictions 1, 1-gap, 1b, 2, 3, 3b,
in all four versions, and every pre-registered follow-up) read the same. One
primary rule now passes only at its minimum (below), so that result is
fragile.

| result | old scale | new scale |
|---|---|---|
| knob gain L into RPE1, main version (3 sources) | +2.49 to +3.74 | +2.49 to +3.77 |
| knob gain L into HepG2, main version (3 sources) | +0.05 to +0.80 | +0.03 to +0.82 |
| mean L into p53-working / 1b mean L into HepG2 | +1.37 / +0.38 | +1.37 / +0.38 |
| Prediction 2, best source into Jurkat, K562, HepG2, RPE1 | K562, Jurkat, K562, K562 | same |
| Prediction 3, S for RPE1 / HepG2 / K562 / Jurkat | +0.449 / +0.293 / +0.091 / +0.000 | +0.430 / +0.294 / +0.091 / +0.003 |
| p53 target genes expressed, RPE1 / HepG2 / Jurkat | 66 / 98 / 50 | 76 / 91 / 55 |
| one RPE1 clone's share of the five-clone knob gain | 66% | 66% |
| RPE1 with HepG2's noise keeps, of the knob gain | 79% | 85% |
| RPE1 DepMap match, clean / with HepG2's noise | −0.258 / −0.258 | −0.260 / −0.259 |
| same-stock test, K562 CRISPRi gamma / difference from DepMap | −0.53 / −0.43 | −0.53 / −0.43 |
| captured, mean of 12: copy source / M1b / M3 line / perfect knob | −14.5 / 43.4 / 46.6 / 87.9 | −19.5 / 43.2 / 46.5 / 87.7 |
| growth knob vs M3 line (primary) | +1.2 points, 9 of 12 | +1.1 points, 9 of 12 |
| growth + all-line | 48.9% | 48.8% |
| other knobs, + both (primary) | +0.7 points, 10 of 12 | +0.68 points, **9 of 12** |
| other knobs, + expression / + source size | +0.47, 11 of 12 / +0.3, 8 of 12 | +0.46, 11 of 12 / +0.28, 8 of 12 |

Line-specific share of signal, well-powered perturbations (the table under
"How much of the response is specific to the line"):

| pair | old scale | new scale |
|---|---|---|
| K562-RPE1 | 31% | 31% |
| RPE1-Jurkat | 25% | 24% |
| HepG2-Jurkat | 21% | 22% |
| RPE1-HepG2 | 17% | 19% |
| K562-Jurkat | 17% | 17% |
| K562-HepG2 | 16% | 17% |

What moved, and why:

- **"+ both" other knobs now passes at the edge.** The rule needs a gain of
  at least 0.5 points in at least 9 of 12 directions; it gets +0.68 in
  exactly 9. Under the old scale it was 10. Read it as "helps, just, and
  fragile".
- **HepG2 looks less noisy and RPE1 a little noisier.** HepG2 was the deepest
  line and is scaled down, RPE1 up. In log space a smaller count is pulled
  more towards the pseudocount, so its scatter shrinks. HepG2's noise per
  value falls from about 0.015 to 0.013, RPE1's rises from 0.0086 to 0.0097.
  So RPE1 with HepG2's noise keeps more of the knob gain (85% instead of 79%),
  which makes "noise is not the explanation" stronger.
- **Which genes count as expressed changed** (control mean above 0.5 UMI per
  cell, now on one scale). That is why the p53 program has a different
  number of genes per line and why RPE1's S drops a little (+0.449 to
  +0.430). It is still far above the p53-absent lines.
- **Copying the source response straight across got worse** (−14.5 to
  −19.5% captured). Copying uses the source's deltas at their raw size, so it
  is the comparison most sensitive to the scale. It was already the worst
  model and stays the worst.

Not rerun: the earlier two-line K562–RPE1 analyses (`transfer_*`,
`reliability_*`, `bias_variance_*`, `leakage.txt`, and
`docs/interaction-measurement.md`) are still on the old scale. The
interaction numbers for K562–RPE1 above suggest they would move by about a
point.

## Summary

| prediction | what it tested | result | holds in every version? |
|---|---|---|---|
| 1 | line-specific DepMap knob helps more into p53-working lines | supported | no: fails in the 25-cell version |
| 1-gap | same, scaled by the room each line had | supported | no: fails in the 25-cell version |
| 1b | knob helps into HepG2 (p53 working, one DepMap screen) | **no**: noise side | yes |
| 2 | lines with the same p53 status transfer best to each other | **refuted** | yes |
| 3 | p53 targets rise with essentiality only where p53 works | supported | yes |
| 3b | ... more than five other stress and division programs | supported | yes |

Read with the rules written in advance ("How the results will be read"):

- **3 and 3b supported:** p53 is a specific part of how these lines respond
  to losing an essential gene. In RPE1 and HepG2, p53 target genes go up in
  proportion to how essential the lost gene is; in K562 and Jurkat they do
  not.
- **1b on the noise side:** p53 does **not** explain why the DepMap knob
  helps in only one direction. The knob helps into RPE1 from every source
  (+2.5 to +3.7 points) and barely into HepG2 (+0.05 to +0.8), although both
  have working p53. Prediction 1 passes only because two of its five
  "p53-working" pairs go into RPE1. The simpler explanation, as written in
  advance, is single-screen noise: RPE1's DepMap score is the average of
  five screens, HepG2's, K562's and Jurkat's are one each.
- **2 refuted:** which line is the best source is not decided by p53 status.
  K562 is the best source for HepG2 and, in the main version, for RPE1.

So the two questions come apart. p53 shapes the biology, but it is not why
the essentiality knob works one way.

## Prediction 1, 1-gap and 1b

L = (M3 line-specific) − (M3 all-line), in % error removed vs predicting no
change, on the quarter of test perturbations whose essentiality differs most
between the two lines; mean of seeds 0-4. G divides L by the room between
M1b and the perfect-knob ceiling. Main version:

| direction | L | G | M1b | M3 line | M3 all-line | perfect knob |
|---|---|---|---|---|---|---|
| **into p53-working** | | | | | | |
| K562 -> HepG2 | +0.05 | +0.002 | 23.9 | 27.7 | 27.6 | 44.5 |
| Jurkat -> HepG2 | +0.80 | +0.035 | 15.2 | 17.9 | 17.0 | 38.1 |
| RPE1 -> HepG2 | +0.29 | +0.013 | 20.4 | 22.7 | 22.5 | 42.7 |
| Jurkat -> RPE1 | +3.23 | +0.119 | 29.7 | 37.5 | 34.2 | 56.8 |
| HepG2 -> RPE1 | +2.49 | +0.117 | 30.4 | 37.1 | 34.6 | 51.6 |
| **into p53-absent** | | | | | | |
| HepG2 -> K562 | -0.47 | -0.019 | 20.3 | 20.9 | 21.4 | 45.6 |
| Jurkat -> K562 | +0.25 | +0.012 | 23.7 | 23.9 | 23.6 | 44.8 |
| K562 -> Jurkat | -1.03 | -0.027 | 27.1 | 27.7 | 28.7 | 64.9 |
| RPE1 -> Jurkat | -0.10 | -0.002 | 20.3 | 19.8 | 19.9 | 60.4 |
| HepG2 -> Jurkat | -0.06 | -0.001 | 17.2 | 17.8 | 17.8 | 63.0 |
| **K562 <-> RPE1 (not counted)** | | | | | | |
| K562 -> RPE1 | +3.74 | +0.156 | 30.9 | 39.6 | 35.8 | 54.8 |
| RPE1 -> K562 | +0.46 | +0.018 | 16.1 | 17.8 | 17.3 | 41.4 |

- **Prediction 1:** mean L +1.37 into p53-working vs −0.28 into p53-absent,
  L > 0 in 5 of 5: supported. Same verdict without the knockdown rule
  (+1.09 vs +0.01, 4 of 5) and with grouped splits (+1.08 vs −0.39, 4 of 5).
  With at least 25 cells, L > 0 in only 3 of 5 (both failures go into HepG2):
  not supported. **Fragile.**
- **1-gap:** mean G +0.057 vs −0.008, 5 of 5: supported, with the same
  pattern across versions as Prediction 1. **Fragile.**
- **1b:** mean L into HepG2 +0.38 points (threshold +1), mean G +0.017
  (threshold 0.05). Below both thresholds in all four versions, between
  −0.13 and +0.38 points.

The "M3 all-line" column matters too. The knob set from essentiality across
all DepMap lines beats M1b in 10 of 12 directions, by 1.8-4.9 points into
RPE1 and HepG2 but at most 1.6 into K562 and Jurkat (and slightly worse
than M1b for Jurkat -> K562 and RPE1 -> Jurkat). So knowing how essential a
gene is in general helps most into the p53-working lines; knowing how
essential it is in the target line itself adds to that only into RPE1.

## Prediction 2

M1b, % error removed vs zero on all test perturbations, mean of seeds 0-4,
main version:

| into | best source | then | then | predicted best |
|---|---|---|---|---|
| Jurkat | K562 29.3 | RPE1 23.0 | HepG2 20.0 | K562 (yes) |
| K562 | Jurkat 22.7 | HepG2 18.6 | RPE1 17.4 | Jurkat (yes) |
| HepG2 | K562 22.9 | RPE1 19.3 | Jurkat 15.1 | RPE1 (**no**) |
| RPE1 | K562 33.3 | HepG2 31.0 | Jurkat 30.0 | HepG2 (**no**) |

Refuted in all four versions (into RPE1, HepG2 is the best source in the
25-cell and grouped versions, but HepG2 never prefers RPE1). The two blood
lines are each other's best source; the two p53-working lines are not.
K562, the best-measured screen (median 118 cells per perturbation), is the
best or second-best source for each of the other three lines, so measurement quality of the
source seems to matter more here than p53 status.

## Predictions 3 and 3b

S = median(ρ for random gene sets) − ρ for the program, where ρ is the
Spearman correlation across perturbations between the program score and the
line's own DepMap score for the knocked-down gene. S > 0 means the
program's genes rise with essentiality more than genes in general. Main
version; the other two versions differ by at most 0.04.

| set | RPE1 | HepG2 | K562 | Jurkat | D (working − absent) |
|---|---|---|---|---|---|
| **p53 pathway** | **+0.449** | **+0.293** | +0.091 | +0.000 | **+0.326** |
| E2F targets | −0.483 | −0.292 | −0.132 | −0.030 | −0.307 |
| G2M checkpoint | −0.467 | −0.255 | −0.117 | −0.008 | −0.299 |
| unfolded protein response | −0.118 | −0.043 | −0.062 | −0.009 | −0.045 |
| mTORC1 signalling | −0.167 | −0.150 | −0.148 | −0.048 | −0.061 |
| oxidative phosphorylation | +0.109 | +0.008 | −0.056 | −0.036 | +0.105 |

p53 genes expressed and used: RPE1 66, HepG2 98, K562 55, Jurkat 50.
Perturbations: 1,861-2,215 per line.

- **Prediction 3:** min(RPE1, HepG2) +0.293 > max(K562, Jurkat) +0.091:
  supported, in all three versions.
- **3b:** D for p53 (+0.326) is above zero and above every other set (next
  highest +0.105): supported, in all three versions.
- **Sanity check:** E2F and G2M have the same sign in all four lines, as
  expected.

**A caveat on 3b.** The rule compared signed values, and p53 passes it. But
the division programs (E2F, G2M) separate the lines by nearly as much in the
opposite direction (D about −0.30): in p53-working lines, division genes fall
with essentiality much more than elsewhere. That fits p53 too, since p53
stops division through p21, which switches off E2F and G2M genes. But it
also fits a less specific reading: RPE1 and HepG2 simply respond to
essential-gene loss with a stronger, more coordinated program in general.
These data cannot separate the two, and p53 status still coincides with
lineage in these four lines.

Two choices the pre-registration left open were fixed in
`scripts/run_programs.py` before it was run: a gene targeted by several
guide pairs is represented by the pair with the most cells, and random sets
are drawn from the line's expressed genes. MDM4 and CDKN1A are not
perturbed in any of the four screens, so 3b's longer exclusion list changes
nothing.

## How much of the response is specific to the line (all 6 pairs)

Not a prediction; measured with the cleaning rules applied. Shares of the
variance on expressed genes, for perturbations with at least 100 cells in
both lines, the subset where noise is smallest. "Line-specific share of
signal" leaves noise out: interaction / (conserved + interaction).

| pair | perturbations | conserved | line-specific | noise | line-specific share of signal |
|---|---|---|---|---|---|
| K562-RPE1 | 406 | 50.6% | 22.3% | 27.1% | 31% |
| RPE1-Jurkat | 477 | 49.9% | 16.9% | 33.1% | 25% |
| HepG2-Jurkat | 157 | 48.6% | 13.2% | 38.1% | 21% |
| K562-Jurkat | 465 | 56.6% | 12.0% | 31.5% | 17% |
| RPE1-HepG2 | 133 | 59.8% | 12.6% | 27.6% | 17% |
| K562-HepG2 | 122 | 56.1% | 10.4% | 33.4% | 16% |

K562 and RPE1, the pair everything so far was built on, turn out to be the
most different pair of the six. HepG2 pairs rest on only 122-157
well-measured perturbations, since HepG2 has few cells per perturbation; the
noise caveat in `docs/interaction-measurement.md` (no independent replicates,
so noise is probably underestimated) applies to all rows.

## What this suggests next (not pre-registered)

- **Test the noise explanation directly.** Into RPE1, rebuild the knob from a
  single RPE1-ss clone instead of the average of five. If the gain into RPE1
  shrinks toward what HepG2 gets, the one-way result is about how many
  screens the DepMap score averages, not about the cell line.
- **p53 or lineage** for Predictions 3 and 3b still needs a line where the
  two disagree (`docs/project-map.md`, part C).
- These follow-ups are exploratory and will be labelled as such.

## Exploratory test: is the one-way knob about how many screens are averaged?

Written 4 December 2026 before running. Exploratory: the idea came from the
results above, so it is not a confirmatory test, but the expectation and the
reading rule are fixed here first.

**Idea.** RPE1's DepMap score averages five screens (RPE1-ss6, ss48, ss51,
ss77, ss119; whole-genome agreement between them r = 0.87-0.93); the other
lines have one each. Averaging cancels screen noise, which could be why the
line-specific knob helps only into RPE1.

**Test.** For the three directions into RPE1 (K562, Jurkat, HepG2 -> RPE1),
refit M3 with the line-specific knob built from each single clone in turn,
instead of the mean of five. Everything else as in the main version: cleaning
rules, random splits, seeds 0-4, same grids. L is computed as before on the
most-different quarter, which is now cut using the single-clone scores.

**Reading rule.**
- Noise explanation supported if L with one clone, averaged over the five
  clones and the three directions, is at most half of L with the five-clone
  mean.
- RPE1-specific biology supported if it stays at +2 points or more.
- In between: partly both.

A caveat fixed in advance: the five clones are separate single-cell-derived
lines, not repeat screens of one line, so averaging them removes biological
clone-to-clone variation as well as technical noise.

### Result

Run with `python scripts/check_clone_knob.py`; per-seed numbers in
`results/four_lines/clone_knob.csv`. The five-clone rows reproduce the main
run exactly (L +3.74, +3.23, +2.49).

L, in points, on the most-different quarter, mean of seeds 0-4:

| RPE1 score from | K562 -> RPE1 | Jurkat -> RPE1 | HepG2 -> RPE1 | mean |
|---|---|---|---|---|
| mean of 5 clones | +3.74 | +3.23 | +2.49 | **+3.15** |
| RPE1-ss77 | +3.75 | +3.98 | +2.62 | +3.45 |
| RPE1-ss48 | +2.94 | +3.29 | +1.53 | +2.59 |
| RPE1-ss51 | +2.52 | +2.34 | +1.44 | +2.10 |
| RPE1-ss6 | +0.96 | +2.95 | +0.78 | +1.56 |
| RPE1-ss119 | +0.79 | +1.01 | +0.43 | +0.75 |
| **single clone, mean** | | | | **+2.09** |

**By the rule written in advance: RPE1-specific biology supported, narrowly.**
One clone keeps 66% of the five-clone gain (+2.09, just above the +2.00
line), not half or less.

What that means:

- **Averaging helps, but is not the main reason.** Going from five screens
  to one removes about a third of the gain. Into HepG2, with its single
  screen, L was +0.38; even the weakest RPE1 clone (+0.75) does better than
  that, and four of five do at least four times better.
- **Clones differ a lot.** One clone's scores give +3.45, another's +0.75.
  Which screen you happen to use matters nearly as much as how many you
  average, so a single DepMap screen is a fragile basis for the knob.
- **Caveat.** The most-different quarter is cut from each clone's own
  scores, so each row is scored on a slightly different set of
  perturbations; M1b on that quarter ranges 28.5-32.9 across rows.

So the one-way puzzle is narrower but still open: RPE1 gets more from its
own essentiality scores than HepG2 does, even with one screen each. Neither
p53 (Prediction 1b) nor averaging explains it. Candidates not yet tested:
HepG2's Perturb-seq data is the noisiest of the four (about 4x K562's noise
floor, few cells), which could hide a knob effect on the target side; and
RPE1 is a near-normal line rather than a cancer line.

## Exploratory test: does HepG2's measurement noise hide the knob?

Written 4 December 2026 before running. Exploratory, like the clone test.

**Idea.** HepG2's Perturb-seq data is the noisiest of the four lines (about
4x K562's noise floor; median 43 cells per perturbation and 37 per control,
against RPE1's 98 per control). A knob that changes how strongly a gene's
response transfers needs a clean target to be seen. Perhaps the knob works
into HepG2 as well, and the noise hides it.

**Test.** Make RPE1 as noisy as HepG2 and see whether the knob's gain into
RPE1 disappears. For every perturbation and gene, the noise variance of a
profile is estimated in each line as that gene's spread across control
profiles, scaled by control cells / perturbation cells (the 1/n rule in
`pertctx.reliability.profile_noise`, applied per gene). Where HepG2's
profile for the same perturbation and gene is noisier than RPE1's, Gaussian
noise with the difference in variance is added to RPE1's delta. RPE1 is
then the target for K562, Jurkat and HepG2, refitted exactly as in the main
version (cleaning rules, random splits, seeds 0-4), with three noise draws.

To compare like with like, both the clean and the noisy runs use only
perturbations measured in RPE1 and HepG2 and genes shared by all three lines
involved. L is computed on the most-different quarter, as before.

**Reading rule.** With L_clean and L_noisy each averaged over the three
directions (and the noise draws):
- Noise explains the HepG2 result if L_noisy is at most half of L_clean.
- Noise is not the explanation if L_noisy is at least two thirds of L_clean.
- In between: partly.

**Caveat fixed in advance.** Added noise is Gaussian on the log scale and
independent across genes. Real noise is count-based and partly correlated
between genes, so this matches the amount of noise per gene but not its
shape.

### Result

Run with `python scripts/check_hepg2_noise.py`; per-seed numbers in
`results/four_lines/hepg2_noise.csv`. The added noise roughly doubled RPE1's
per-value noise (about 0.0086 to 0.017), to HepG2's level (about 0.015).

Most-different quarter, mean of seeds 0-4 (noisy: also mean of 3 draws):

| direction | RPE1 | M1b | M3 line | M3 all-line | perfect knob | L | G |
|---|---|---|---|---|---|---|---|
| K562 -> RPE1 | clean | 29.4 | 38.4 | 34.7 | 53.3 | +3.75 | 0.157 |
| | HepG2 noise | 23.2 | 30.3 | 27.4 | 41.9 | +2.93 | 0.157 |
| Jurkat -> RPE1 | clean | 30.0 | 38.8 | 35.3 | 57.2 | +3.55 | 0.131 |
| | HepG2 noise | 24.0 | 31.1 | 28.3 | 45.9 | +2.87 | 0.131 |
| HepG2 -> RPE1 | clean | 30.4 | 37.1 | 34.6 | 51.6 | +2.49 | 0.117 |
| | HepG2 noise | 23.7 | 28.9 | 27.0 | 40.2 | +1.95 | 0.118 |

Mean L: clean +3.26, with HepG2's noise +2.58 (79%).

**By the rule written in advance: noise is not the explanation.** HepG2-level
noise lowers every score by about 6-7 points, but the knob keeps 79% of its
gain, far above the +0.38 seen into HepG2. On the gap scale nothing changes
at all: G is the same to the third decimal, because noise shrinks the room
to improve and the knob's gain in proportion.

### Where the one-way puzzle stands

Three explanations tested, none is the main one:

| explanation | test | verdict |
|---|---|---|
| p53 works in RPE1 | HepG2 also has working p53 (Prediction 1b) | no |
| RPE1's DepMap score averages five screens | one clone keeps 66% of the gain | about a third at most |
| HepG2's Perturb-seq data is too noisy | RPE1 with HepG2's noise keeps 79% | no |

So RPE1's own DepMap essentiality says something about its response that
HepG2's does not say about HepG2's. What is left is about the lines and their
DepMap screens themselves, for example how far each line's essentiality
profile departs from the average line (RPE1 is near-normal; the others are
cancer lines), or how closely the DepMap stock of each line matches the one
screened by Perturb-seq. Neither has been tested.

## Exploratory check: what is different about RPE1's DepMap profile?

Written 4 December 2026 before running. Exploratory and descriptive: no
models are fitted.

The line-specific knob adds, on top of the all-line knob, how a gene's
essentiality in the target line departs from its average over all DepMap
lines: the residual, line minus all-line mean. It can only help if that
residual is (a) large enough to carry information and (b) related to how the
line actually responds in Perturb-seq. Two checks per line, on that line's
own screen (cleaning rules, one guide pair per gene as in
`scripts/run_programs.py`):

- **Spread:** the standard deviation of the residual across the screened
  genes. If RPE1's is at least 1.5 times every other line's, RPE1 is simply
  more unusual, and that is the leading explanation.
- **Relevance:** the Spearman correlation between the residual and the size
  of the response in that line. Size is the mean squared delta over
  expressed genes, own target excluded, minus the noise expected for a
  profile with that many cells. Chronos is negative for essential genes, so
  a relevant residual gives a negative correlation. If RPE1's correlation
  is at least 0.1 more negative than HepG2's while their spreads are within
  1.5 times of each other, the explanation is that HepG2's DepMap residual
  does not match how the screened HepG2 cells respond.

Both, or neither, can happen; each is reported. RPE1 is also shown for each
single clone, since averaging five clones shrinks noise in the residual.

### Result

Run with `python scripts/check_depmap_profiles.py`; table in
`results/four_lines/depmap_profiles.csv`.

| line | genes | spread of residual (SD) | Spearman: size vs all-line Chronos | size vs line Chronos | **size vs residual** |
|---|---|---|---|---|---|
| RPE1 (mean of 5) | 2,215 | 0.230 | −0.549 | −0.596 | **−0.256** |
| HepG2 | 2,192 | 0.272 | −0.445 | −0.427 | −0.039 |
| K562 | 1,862 | 0.307 | −0.521 | −0.491 | −0.008 |
| Jurkat | 2,076 | 0.303 | −0.325 | −0.293 | +0.013 |
| RPE1 single clones | 2,215 | 0.237-0.461 | −0.549 | −0.555 to −0.581 | −0.115 to −0.261 |

**Spread: RPE1 is not more unusual.** Its residual has the smallest spread of
the four (0.230, against 0.272-0.307), so the "RPE1 is simply more
unusual" explanation is rejected.

**Relevance: by the rule written in advance, mismatch supported.** RPE1's
residual correlates with how strongly RPE1 responds (−0.256); HepG2's does
not (−0.039), and the spreads are within 1.5 times of each other. K562 and
Jurkat also show nothing (−0.008, +0.013). Every single RPE1 clone, even
the weakest (RPE1-ss119, −0.115), shows more than any of the other three
lines. RPE1-ss119 was also the clone that gave the smallest knob gain in
the single-clone test.

**What this means.** In all four lines, a gene's general essentiality
(across all DepMap lines) predicts how strongly its knockdown changes
expression (−0.33 to −0.55). But only in RPE1 does the line's own departure
from that average add anything. For K562, HepG2 and Jurkat, DepMap's
line-specific essentiality is unrelated to how the screened cells respond.
That is why the line-specific knob helps only into RPE1.

Why RPE1's DepMap profile matches its Perturb-seq cells and the other three
do not is not settled by these data. Two possibilities: the DepMap and
Perturb-seq stocks of the cancer lines may have drifted apart, while the
RPE1-ss clones are close relatives of the screened RPE1; or, in cancer
lines, departures from average essentiality may come from things (such as
growth-rate differences) that do not show up as a larger transcriptional
response. A direct check would need DepMap and Perturb-seq from the same
stock of the same line.

### The one-way puzzle, summarised

| explanation | verdict |
|---|---|
| p53 works in RPE1 | no (Prediction 1b) |
| RPE1's score averages five screens | about a third at most |
| HepG2's Perturb-seq is too noisy | no |
| RPE1's essentiality profile is more unusual | no: it is the least unusual |
| DepMap's line-specific scores match the screened cells only for RPE1 | **supported** (exploratory) |

Practical consequence: line-specific DepMap scores should not be assumed to
describe a Perturb-seq line just because the names match. Whether they do
can be checked before using them, with the size-vs-residual correlation
above, without fitting any model.

### Error bars

`python scripts/check_profile_uncertainty.py`: 2,000 bootstrap resamples of
perturbations, seed 0, 95% intervals. Repeated on the 1,660 genes screened in
all four lines (resamples paired across lines), so the differences cannot
come from which genes each screen included.

| line | own screen | 1,660 shared genes |
|---|---|---|
| RPE1 | −0.256 [−0.293, −0.216] | −0.273 [−0.315, −0.228] |
| HepG2 | −0.039 [−0.082, +0.005] | −0.061 [−0.109, −0.015] |
| K562 | −0.008 [−0.052, +0.037] | −0.021 [−0.071, +0.025] |
| Jurkat | +0.013 [−0.031, +0.058] | +0.023 [−0.026, +0.072] |

| difference | own screen | shared genes |
|---|---|---|
| RPE1 − HepG2 | −0.22 [−0.28, −0.16] | −0.21 [−0.28, −0.14] |
| RPE1 − K562 | −0.25 [−0.30, −0.19] | −0.25 [−0.32, −0.18] |
| RPE1 − Jurkat | −0.27 [−0.33, −0.21] | −0.30 [−0.36, −0.23] |

Every difference excludes zero by a wide margin, on either gene set. On the
shared genes HepG2's own value is just below zero (−0.06), so its DepMap
residual is not entirely unrelated to its response, only far weaker than
RPE1's.

Not yet ruled out: HepG2 has the fewest cells per perturbation (median 44,
against RPE1 70, Jurkat 84, K562 117), and noise in the response size
weakens a rank correlation. The noise test above was about the knob, not
this correlation, so the same check should be repeated here.

### Sources checked for the next steps

Checked 4 December 2026 against Europe PMC, the Replogle et al. 2022 full
text and arXiv:

- Replogle et al. 2022 (Cell, doi:10.1016/j.cell.2022.05.013) ran their own
  CRISPRi growth screens (Figure S1). The K562 growth screen used the same
  dCas9-KRAB K562 line as their Perturb-seq. The RPE1 growth screen did
  **not**: it used an older dCas9-KRAB RPE1 line (Jost et al. 2017), while
  RPE1 Perturb-seq used a newly made ZIM3-KRAB RPE1 line. They also report
  that transcriptional response strength correlates with growth phenotype
  in K562 (Spearman −0.51), the same kind of link we see with all-line
  DepMap essentiality.
- Ben-David et al. 2018 (Nature, doi:10.1038/s41586-018-0409-3) documents
  genetic and transcriptional drift between strains of the same cancer cell
  line. Whether K562, HepG2 and Jurkat were among the lines compared has not
  been checked yet.
- Dempster et al. 2021 (Genome Biology, doi:10.1186/s13059-021-02540-7) is
  the Chronos paper.
- Nadig et al. 2025 (Nature Genetics, doi:10.1038/s41588-025-02169-3,
  PMC13063516) is confirmed.
- A preprint on "escaping" cells diluting responses unequally across cell
  types, cited by an assistant as a ResearchGate preprint from October 2026,
  could not be found in Europe PMC and is not relied on.

### Does HepG2's low cell count weaken the match? (written before running)

**Main check.** Add HepG2-level noise to RPE1, exactly as in the knob noise
test (per perturbation and gene, Gaussian, variance = how much noisier
HepG2's profile is), then recompute RPE1's Spearman(response size,
residual). Size is corrected for each profile's total expected noise, RPE1's
own plus the added part. Clean and noisy RPE1 use the same perturbations
(those measured in both RPE1 and HepG2) and genes; three noise draws.

Reading rule, with ρ_clean and ρ_noisy as RPE1's values:
- Noise explains HepG2's weak match if |ρ_noisy| is at most half of
  |ρ_clean|.
- Noise is not the explanation if |ρ_noisy| is at least two thirds of
  |ρ_clean|.
- In between: partly.

**Side check, not decisive.** Within HepG2, the same correlation on
perturbations with at least 70 cells (RPE1's median). Knocking down an
essential gene kills cells, so this subset leans toward less essential
genes; it is reported but not read against a rule.

#### Result

`python scripts/check_profile_noise.py` (output in `results/profile_noise.log`).

**Main check, by the rule written in advance: noise is not the explanation.**
On the 2,137 perturbations measured in both lines, RPE1's correlation is
−0.258 clean and −0.258 with HepG2's noise added (all three draws; 100%).
The reason is simple: response size is an average over about 3,660 genes,
so extra noise in each gene averages out almost completely once its expected
size is subtracted. Few cells per perturbation cannot by themselves hide a
match like RPE1's.

**Side check, not read against a rule.** The same correlation split at 70
cells, in every line for comparison:

| line | 70 cells or more | fewer than 70 |
|---|---|---|
| RPE1 | −0.19 [−0.24, −0.14] (n 1,113) | −0.15 [−0.21, −0.09] (n 1,102) |
| HepG2 | −0.11 [−0.20, −0.03] (n 499) | −0.04 [−0.09, +0.01] (n 1,693) |
| K562 | −0.03 [−0.07, +0.02] (n 1,474) | +0.05 [−0.05, +0.15] (n 388) |
| Jurkat | +0.02 [−0.04, +0.08] (n 1,280) | +0.00 [−0.07, +0.07] (n 796) |

Splitting weakens RPE1 in both halves, since cell count itself tracks
essentiality and each half covers a narrower range. Among well-covered
perturbations HepG2 does show a weak match (−0.11), about 60% of RPE1's in
the same subset, with overlapping intervals. K562 and Jurkat show nothing in
either half.

So the picture is graded rather than all-or-nothing: RPE1 matches clearly,
HepG2 weakly and mainly in its well-covered perturbations, K562 and Jurkat
not at all. Why HepG2's poorly covered perturbations (most of them) show no
match is open. Measurement noise in response size is ruled out above; what
is left includes how the surviving cells of a strongly essential knockdown
differ from the rest.

### Same-stock test for K562 (pre-registered)

First set aside, then run as a pre-registered test
(`docs/predictions-same-stock.md`). The question was why K562's DepMap
scores do not match its Perturb-seq. Is it the source (A: DepMap's K562 is
a different stock, screened by Cas9 cutting) or the line (B: in K562,
essentiality does not show up as a bigger response)?

**Data.** Replogle et al. 2022 publish no growth-phenotype file. Their two
supplementary tables were checked: one is the guide library, the other
Perturb-seq summary statistics. Amendment 1, made before any growth data was
seen, switched to Horlbeck et al. 2016 (eLife, supplementary file 8). That
screen is a genome-wide CRISPRi growth screen from the same lab, in the same
engineered K562 line (from Gilbert et al. 2014), at an earlier time.
Replogle report r = 0.85 between their gammas and Horlbeck's.

**Method.** A single screen has no all-line average to subtract, so the
test uses a partial Spearman. It correlates response size with each
essentiality score after taking out what the DepMap all-line average
predicts about both. 2,000 bootstrap resamples, paired.

Reproduce with `python scripts/check_same_stock.py`:

| statistic | essentiality score | n | partial Spearman | 95% interval |
|---|---|---|---|---|
| P_rpe1 (positive control) | DepMap RPE1 | 2,215 | −0.28 | −0.31 to −0.24 |
| **P_growth** | **Horlbeck K562 CRISPRi gamma** | 1,861 | **−0.53** | −0.57 to −0.49 |
| P_depmap | DepMap K562 | 1,861 | −0.10 | −0.15 to −0.05 |
| P_growth − P_depmap | | 1,861 | −0.43 | −0.49 to −0.37 |

The reading check passed: the raw Spearman of gamma with response size is
−0.65 (Replogle report −0.51 for their own response measure). The positive
control holds (rule 0). **Rule 1 applies: A is supported.** K562's own
CRISPRi growth screen matches its Perturb-seq strongly, more strongly than
RPE1's DepMap scores match RPE1. DepMap's K562 barely does. (In this partial
form, DepMap's K562 shows a small match, −0.10, that the earlier
residual-based check did not, −0.01. Both are small next to −0.53.)

**Follow-up 1 (exploratory, rule written first): knockdown strength.** A
gene knocked down well might show both a stronger growth phenotype and a
bigger response. This was tested by also controlling for the fraction of
the target's own mRNA left in its Perturb-seq profile, on the 1,259 targets
whose own mRNA is measurable. Result: −0.51 (−0.56 to −0.46), against −0.53
without that control. Knockdown strength does not explain it
(`python scripts/check_same_stock_knockdown.py`).

**Follow-up 2 (exploratory, rule written first): is it specific to K562?**
The same partial Spearman, with *K562's* gamma, but each other line's
response size (`python scripts/check_same_stock_crossline.py`):

| line whose response is predicted | n | partial Spearman, K562 gamma | 95% interval |
|---|---|---|---|
| K562 (own line) | 1,886 | −0.53 | −0.57 to −0.50 |
| HepG2 | 2,217 | −0.32 | −0.36 to −0.28 |
| RPE1 | 2,240 | −0.32 | −0.36 to −0.27 |
| Jurkat | 2,101 | −0.27 | −0.31 to −0.23 |

By the rule written first, the match is **largely general**. K562's CRISPRi
growth screen predicts response size in every line, beyond DepMap's
all-line average, at least half as strongly as in K562 itself. It does
predict K562 best: its interval does not overlap any other line's. So about
three fifths of the K562 match would be there in any of these lines. The
rest, about −0.2, is specific to K562.

**What this changes.**

- The pre-registered question is answered for K562. Essentiality measured
  in the Perturb-seq line by CRISPRi does match its responses. So K562's
  DepMap mismatch comes from the source, not the line.
- But most of the gain is not about matching the cells' own stock. A
  CRISPRi growth screen predicts transcriptional response size better than
  DepMap's Cas9 average in all four lines. Why is open. Candidates are the
  method (knockdown vs cutting, the same kind of perturbation as
  Perturb-seq), the timing of the screens, or how Chronos is scaled. The
  data here cannot tell them apart.
- For the one-way knob puzzle: DepMap scores help only where they match the
  screened cells, and a CRISPRi screen matches better everywhere. A knob set
  from CRISPRi growth screens, rather than DepMap, is the obvious next model
  to try. It was tried next (below).

### Growth-screen knob for M3 (pre-registered)

The same-stock test was about response size. This test asks whether the
better match carries into prediction: M3 with its knob set from K562's
CRISPRi gamma instead of DepMap. Question, analysis and reading rules were
committed before any model was fitted with gamma
(`docs/predictions-growth-knob.md`). It is not a clean held-out test: all
four lines and the gamma table had been analysed before.

Everything else is as in `measure_capture.py`, and M1b, both DepMap M3s and
the perfect knob reproduce `capture.csv` exactly. Gamma is matched for 1,792
to 2,220 perturbations per direction (all but 5 or 6). Reproduce with
`python scripts/check_growth_knob.py`.

% of the target's real (noise-free) response captured, 5 seeds pooled:

| direction | M1b | M3 line (DepMap) | M3 growth | M3 growth + all-line | perfect knob |
|---|---|---|---|---|---|
| HepG2 → Jurkat | 38.2 | 39.0 | 40.2 | 40.5 | 104.3 |
| HepG2 → K562 | 37.8 | 38.6 | **41.2** | 41.4 | 74.5 |
| HepG2 → RPE1 | 46.0 | **49.5** | 48.0 | 49.3 | 73.7 |
| Jurkat → HepG2 | 40.7 | 46.6 | 50.0 | 51.6 | 99.0 |
| Jurkat → K562 | 46.1 | 46.7 | **50.1** | 50.2 | 76.5 |
| Jurkat → RPE1 | 43.5 | **50.9** | 48.3 | 50.8 | 83.0 |
| K562 → HepG2 | 54.0 | 59.4 | 59.5 | 62.2 | 97.7 |
| K562 → Jurkat | 54.3 | 55.4 | 55.6 | 56.7 | 105.5 |
| K562 → RPE1 | 45.4 | **52.3** | 49.6 | 52.4 | 75.5 |
| RPE1 → HepG2 | 45.9 | 49.9 | 52.1 | 53.2 | 93.6 |
| RPE1 → Jurkat | 40.1 | 41.1 | 43.5 | 43.5 | 101.1 |
| RPE1 → K562 | 28.5 | 30.4 | **35.6** | 35.5 | 70.4 |
| **mean of 12** | 43.4 | 46.6 | 47.8 | 48.9 | 87.9 |

- **Primary rule: better knob.** M3 growth beats M3 line by 1.2 points on
  average, and in 9 of 12 directions.
- **Secondary rule: better knob.** Gamma added to DepMap's all-line average
  beats the average alone by 2.5 points, in all 12 directions. The two
  together are the best model here, at 48.9%.
- **Where gamma loses: the three directions into RPE1** (by 1.5 to 2.7
  points). There DepMap's RPE1 scores already match the screened cells.
- **Where it gains most: the three directions into K562**, where gamma is the
  target's own screen (by 2.6, 3.4 and 5.2 points).
- **The gain is small next to the room left.** The perfect knob reaches
  87.9%. Gamma closes about 2% of M3 line's gap to it.

**What this means.** Each line is predicted best by essentiality measured in
cells that match it: DepMap for RPE1, the same-stock CRISPRi screen for
K562. That is the source finding of the last two tests, now seen in
prediction. But the knob as built, two numbers set from one essentiality
score, cannot get far: better essentiality data moves prediction by up to
five points, while a perfect knob would move it by forty. Most of what is
missing needs something other than essentiality to set it.

### Knobs that are not essentiality (pre-registered)

Every knob so far was an essentiality score. This test adds two different
kinds of input to the best model (gamma plus DepMap's all-line average),
with rules committed before any model was fitted with them
(`docs/predictions-other-knobs.md`):

- **expression:** how much of the knocked-down gene each line normally
  makes, from control cells (target line, and target minus source);
- **source size:** how strongly the source line responded, noise-corrected.

Everything else is as in `check_growth_knob.py`, and the baseline models
reproduce it exactly. Expression is known for 1,588 to 1,925 perturbations
per direction (the rest get a neutral knob), source size for all. Reproduce
with `python scripts/check_other_knobs.py`.

| knob (mean of 12 directions) | captured | gain | higher in | rule |
|---|---|---|---|---|
| growth + all-line (baseline) | 48.9% | | | |
| + expression | 49.4% | +0.5 | 11 of 12 | no clear difference (+0.47, below 0.5) |
| + source size | 49.2% | +0.3 | 8 of 12 | no clear difference |
| **+ both (primary)** | **49.6%** | **+0.7** | **10 of 12** | **helps** |
| perfect knob | 87.9% | | | |

- **Primary rule: helps, just.** Both new inputs together add 0.7 points,
  in 10 of 12 directions. That clears the 0.5-point threshold, but by little.
- Neither kind alone clears the rule. Expression misses the threshold by a
  hair (+0.47) while being higher in 11 of 12. Source size helps in some
  directions (+2.9 points for RPE1 → Jurkat) and hurts in others (−2.2 for
  Jurkat → K562).
- **They close 1.5% of the gap to the perfect knob.**

**What this means.** Four kinds of information have now set the knob:
DepMap essentiality, a CRISPRi growth screen, the gene's expression, and the
strength of the source response. Together they take the share captured from
43.4% (no knob) to 49.6%. The perfect knob, two numbers per perturbation,
reaches 87.9%. So the right two numbers exist, but no summary of the
knocked-down gene or of the source response tried here predicts them.
They seem to depend on how the *target* line responds to that particular
knockdown, which is the line-specific part this project set out to measure.

## How much of each line's real response do the models get right?

`python scripts/measure_capture.py` (`pertctx.capture`), main version, all
12 directions, 5 seeds pooled. "Captured" is the share of the target's
noise-free response a prediction gets right: the noise-corrected version of
% error removed.

| | copy source | M1b | M3 all-line | M3 line | perfect knob |
|---|---|---|---|---|---|
| mean of 12 directions | −15% | 43% | 46% | 47% | 88% |

- Copying the other line unchanged is worse than predicting nothing.
- Per-gene transfer (M1b) gets about 43% of the real response; the DepMap
  knob adds about 3 points, winning back 6% of what M1b misses (up to 13%
  into RPE1).
- So **roughly half of each line's real response is still unexplained**.
  That is where the line-specific part lives, and these models do not reach
  it. The perfect knob shows that much of it is reachable in principle with
  two numbers per perturbation, if something could set them.

**Caveat.** The perfect knob exceeds 100% in some directions into HepG2 and
Jurkat (up to 112%), which is impossible: the noise estimated from those
lines' control profiles must be too high there. So absolute numbers for
HepG2 and Jurkat targets are rough; those into K562 and RPE1 (perfect knob
70-83%) look sound.

A first version of this measure split the response into shared and
line-specific parts directly. It gave impossible values (below −100%)
because it assumed both lines respond with the same overall strength, and
was replaced; see the note in `src/pertctx/capture.py`.
