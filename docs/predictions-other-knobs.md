# Prediction: can something other than essentiality set M3's knob?

Written 5 December 2026, **before any model has been fitted with these
knobs**. The commit that adds this file fixes the question, the analysis and
the reading rules. Anything changed afterwards is reported as a change.

## Where this comes from

The growth-screen test (`docs/predictions-growth-knob.md`) found that better
essentiality data sets M3's knob better, but only by a few points. The best
model, M3 with K562 CRISPRi gamma plus DepMap's all-line average, captures
48.9% of the target line's real response. A perfect knob reaches 87.9%.
Every knob so far has been an essentiality score. This test tries two
different kinds of information, both listed as open in `docs/project-map.md`
and both already in hand, so no download is needed.

- **Expression of the knocked-down gene.** How much of the gene each line
  normally makes, from that line's control cells: its log mean expression in
  the target line, and target minus source. A gene the target line barely
  makes should matter less there when knocked down. Control cells carry no
  perturbation response, so this uses nothing from the test answers.
- **How strongly the source line responded.** The noise-corrected size of
  the source response: the square root of its mean squared delta, minus its
  expected noise, over the scored genes (the knocked-down gene left out),
  clipped at 0. The source response is already the model's input, so this
  is not new data. It lets the knob change with response strength, so that,
  for example, very large source responses can be scaled differently from
  small ones.

## The analysis

Everything is as in `scripts/check_growth_knob.py` (main version, cleaning
rules, random splits, seeds 0–4, all 12 directions, ridge chosen on the
validation third, capture pooled over seeds). The baseline is the best
model so far. Knobs:

| knob | inputs |
|---|---|
| `growth + all-line` | gamma, DepMap all-line (the best so far, the baseline) |
| `+ expression` | gamma, all-line, target-line expression, target minus source expression |
| `+ source size` | gamma, all-line, source response size |
| `+ both` | gamma, all-line, and all three new inputs |

A perturbation with a missing input gets a neutral value for it, as before.

## Reading rules

**Primary: G = mean over the 12 directions of capture(`+ both`) −
capture(`growth + all-line`)**, in points. W = directions where `+ both` is
higher.

- **Helps:** G ≥ 0.5 points and W ≥ 9.
- **Hurts:** G ≤ −0.5 points and W ≤ 3.
- **No clear difference:** anything else.

**Secondary:** the same for `+ expression` and for `+ source size`, each
against `growth + all-line`, to say which kind does the work.

**Reported, no rule:** the share of the gap from `growth + all-line` to the
perfect knob that `+ both` closes.

## What I expect

- Expression: little. The cleaning rules already drop knockdowns that
  failed, which removes many genes a line barely makes. My guess is under 1
  point.
- Source size: more, perhaps 1 to 3 points. Response size tracks
  essentiality closely (Spearman −0.65 with gamma in K562), and it is
  measured by the same method as the target.
- Together: still far from the perfect knob. If neither helps, the
  conclusion is that the knob form (two numbers per perturbation) is set by
  something not captured by any per-gene summary tried here.
