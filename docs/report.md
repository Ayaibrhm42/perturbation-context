# How differently do cell lines respond to the same knockdown, and can one predict another?

Final report, 4 December 2026; growth-screen and other knobs added 5 December 2026. Every number links to the document that
holds its method and reproduction command; none is typed by hand from
memory. A one-page map of the project is in `docs/project-map.md`.

## Summary

- **About a fifth to a third of the response is specific to the line.**
  Across the six pairs of four CRISPRi lines (K562, RPE1, HepG2, Jurkat),
  16-31% of the measured signal differs between lines, above a noise floor
  measured from control profiles. K562 and RPE1 are the most different pair.
- **Simple transfer models get about half of a line's real response.**
  A per-gene scale and offset (M1b) captures about 43% of the target line's
  noise-free response; adding a DepMap essentiality knob per perturbation
  (M3) raises that to about 47%, and M3 beats M1b in all 12 directions. The
  other half, where the line-specific part lives, is not reached.
- **Pre-registered test of a p53 explanation: partly confirmed, partly
  refuted.** p53 target genes rise with the essentiality of the lost gene
  only in the two lines with working p53, which is expected biology and shows
  the analysis finds real signal. But p53 does not explain why the
  line-specific knob helps only when predicting RPE1.
- **The likely reason, found in follow-up (exploratory):** only RPE1's own
  DepMap essentiality profile matches how its Perturb-seq cells respond
  (Spearman −0.26, against −0.04 to +0.01 for the other lines, all
  differences clear of zero). A line's DepMap scores should not be assumed
  to describe a Perturb-seq screen of a line with the same name; the
  correlation used here checks that in advance, without fitting a model.
- **A pre-registered follow-up confirms that the source matters.** For K562,
  a CRISPRi growth screen in the same engineered line matches its
  Perturb-seq strongly (partial Spearman −0.53), where DepMap's K562 barely
  does (−0.10). But most of that match is general, which was found
  afterwards and is exploratory. The same K562 screen also predicts the
  other three lines' responses (−0.27 to −0.32), beyond what DepMap's
  average predicts. A CRISPRi growth screen predicts how strongly cells
  respond to a knockdown better than DepMap's Cas9-based scores do.
- **A pre-registered model test carries that into prediction, by a little.**
  Setting M3's knob from the K562 CRISPRi screen instead of DepMap raises
  the share captured from 46.6% to 47.8% (better in 9 of 12 directions), and
  to 48.9% when combined with DepMap's average (better in all 12). It loses
  only into RPE1, whose DepMap scores already match, and gains most into
  K562 (up to 5 points). Each line is predicted best by essentiality
  measured in matching cells. But a perfect knob would reach 88%, so most
  of the missing response needs something other than essentiality.
- **Knobs that are not essentiality add almost nothing** (pre-registered).
  The knocked-down gene's expression and the strength of the source
  response together add 0.7 points (49.6%, better in 10 of 12 directions),
  which just passes the written rule. Neither passes alone. The right knob
  values exist (88%), but nothing tried predicts them.

**Rerun on one depth scale (7 December 2026).** The lines were sequenced to
different depths, and the pseudocount in log(1 + x) shrinks responses more
in shallower data. Every number above was recomputed with all lines scaled to
K562's depth (rule 8 of `docs/qc-rules.md`). No conclusion changes; numbers
move by up to about a point (for example, line-specific share 16-31% becomes
17-31%; M1b 43.4% becomes 43.2%, M3 46.6% becomes 46.5%). One result became
fragile: the two non-essentiality knobs together now pass their rule in
exactly 9 of 12 directions, the minimum, instead of 10 (+0.68 points). The
numbers above and in the sections below are the original ones; old and new
are side by side in `docs/four-line-results.md` ("Rerun on one depth scale").

## Data

| source | what | used for |
|---|---|---|
| Replogle et al. 2022, Cell (doi:10.1016/j.cell.2022.05.013) | CRISPRi Perturb-seq, essential genes, K562 and RPE1, published pseudobulk | responses |
| Nadig et al. 2025, Nat Genet (doi:10.1038/s41588-025-02169-3), via scPerturb (Peidli et al. 2024) | same design, HepG2 and Jurkat, single cell, pseudobulked here | responses |
| DepMap 24Q4 (Dempster et al. 2021, Genome Biol, doi:10.1186/s13059-021-02540-7) | Chronos gene-effect scores | essentiality knob, p53 status |
| MSigDB Hallmark (Liberzon et al. 2015, Cell Syst, PMID 26771021) | p53 and five other programs | Predictions 3 and 3b |
| Horlbeck et al. 2016, eLife (doi:10.7554/eLife.19760) | CRISPRi growth screen, genome-wide, K562 (same engineered line as Replogle) | same-stock test |
| EMBL-EBI Complex Portal (Balu et al. 2025, Nucleic Acids Res, doi:10.1093/nar/gkae1085) | human protein complexes | leakage check |

Every file is pinned by size and checksum in `configs/data_sources.yaml`,
generated from each source's API. The Replogle screens record no independent
biological replicates (`docs/replicate-structure.md`), so every noise floor
here is probably too low and every "real signal" figure an upper bound.

## 1. How much of the response is line-specific?

Each response is split, gene by gene, into a part shared by two lines and a
part specific to each, after subtracting noise measured from control
profiles (`docs/interaction-measurement.md`). On well-measured
perturbations (100 or more cells in both lines), the line-specific share of
the signal is:

| pair | line-specific share of signal |
|---|---|
| K562-RPE1 | 31% |
| RPE1-Jurkat | 25% |
| HepG2-Jurkat | 21% |
| K562-Jurkat | 17% |
| RPE1-HepG2 | 17% |
| K562-HepG2 | 16% |

Raw agreement between two lines' responses looks weak (r 0.24-0.32 for
K562-RPE1), but it is mostly measurement noise: corrected for noise it is
0.42-0.47.

## 2. Predicting one line from another

Models are fitted on a third of the perturbations, tuned on a third and
scored once on the last third, over five random splits
(`docs/baselines.md`, `docs/four-line-results.md`).

- Copying the other line's response is worse than predicting no change.
- **M1b**, one scale and offset per gene learned from other perturbations,
  is the strong simple baseline.
- **M3** adds two numbers per perturbation, set from DepMap essentiality of
  the knocked-down gene: either in the target line ("line-specific") or
  averaged over all DepMap lines ("all-line"). It beats M1b in all 12
  directions.
- Checks: no overfitting (training and test scores match; more data does not
  help, so the models are too simple rather than overfit). Keeping protein
  complexes on one side of the split lowers every score by about 2 points
  and changes no conclusion. Weighting by measurement quality makes things
  worse.

Noise-corrected, the share of the target's real response each model gets
right, mean of 12 directions: copy source −15%, M1b 43%, M3 47%. A
"perfect knob" that sets M3's two numbers from the test data itself reaches
88%, so most of what M3 misses is in principle reachable with two numbers
per perturbation, if something could set them. (In some directions into
HepG2 and Jurkat the perfect knob exceeds 100%, which means the noise
estimate for those lines is too high; their absolute numbers are rough.)

## 3. The pre-registered four-line test

On K562 and RPE1 the line-specific knob helped only when predicting RPE1. A
p53 explanation was written down, with pass/fail rules, before any HepG2 or
Jurkat response was analysed (`docs/predictions-p53.md`, three amendments,
all committed before the run). Results (`docs/four-line-results.md`):

| prediction | result |
|---|---|
| 3: p53 targets rise with essentiality only where p53 works | supported, in every version |
| 3b: more than five other stress and division programs | supported, in every version |
| 1: the line-specific knob helps more into p53-working lines | supported but fragile, and only through the pairs into RPE1 |
| 1b: it helps into HepG2 (p53 working, one DepMap screen) | no |
| 2: lines with the same p53 status predict each other best | refuted |

![p53 programs](figures/p53_programs.png)

*S: how much more than random genes a program rises with the essentiality of
the knocked-down gene, within each line. Main version.*

Prediction 3 is expected biology: losing an essential gene stresses the cell,
and p53 responds where it works. Its value here is as a check that the
analysis recovers known signal from data it had never seen. The caveat
stated in advance holds: p53 status coincides with lineage in these four
lines (the p53-working lines are the two non-blood ones), and the division
programs separate the lines almost as strongly in the opposite direction,
so "p53 specifically" and "a stronger general arrest program" cannot be
fully separated here.

![knob by direction](figures/knob_by_direction.png)

*Gain from the line-specific knob over the all-line knob, on the quarter of
test perturbations whose essentiality differs most between the two lines;
mean of 5 seeds.*

## 4. Why does the knob help only into RPE1? (exploratory)

Each explanation was tested with its reading rule committed before running:

| explanation | test | verdict |
|---|---|---|
| p53 works in RPE1 | Prediction 1b: HepG2 also has working p53 | no |
| RPE1's DepMap score averages five screens | knob from one RPE1 clone keeps 66% of the gain | a third at most |
| HepG2's Perturb-seq is too noisy | RPE1 made as noisy as HepG2 keeps 79% | no |
| RPE1's essentiality profile is more unusual | its departure from average is the smallest of the four | no |
| DepMap's line-specific scores match the screened cells only for RPE1 | correlation with response size | **supported** |
| K562's mismatch comes from DepMap, not from K562 | same-line CRISPRi growth screen, pre-registered | **supported** |

![DepMap match](figures/depmap_match.png)

*Spearman correlation, across knocked-down genes, between response size in
the line's Perturb-seq and the line's own DepMap score minus the all-line
average. Negative means a match (essential genes score negative). Bars: 95%
bootstrap intervals, 2,000 resamples.*

General essentiality, averaged over all DepMap lines, predicts response size
in every line (Spearman −0.33 to −0.55). Only for RPE1 does the line's own
departure from that average add anything. RPE1 minus each other line is
−0.21 to −0.30, with all 95% intervals well clear of zero, on each line's
own screen and on the 1,660 genes screened in all four. Low cell counts do
not explain HepG2's weak match: RPE1 with HepG2's noise keeps its full
correlation. Among HepG2's well-covered perturbations there is a weak match
(−0.11); K562 and Jurkat show none.

Why the cancer lines' DepMap scores do not match their screened cells is
open. Possible reasons: the DepMap and Perturb-seq stocks have drifted
apart (such drift between strains of the same cancer line is documented by
Ben-David et al. 2018, Nature, doi:10.1038/s41586-018-0409-3, though whether
these three lines were among those compared was not checked); DepMap uses
Cas9 cutting while the screens use CRISPRi; or, in cancer lines, departures
from average essentiality reflect things that do not show up as a larger
transcriptional response. The test below rules out the last of these for
K562.

### The same-stock test for K562 (pre-registered)

This test asks whether essentiality measured in the Perturb-seq line itself,
by the same method, matches where DepMap does not
(`docs/predictions-same-stock.md`, with the rules committed before the data
was fetched).

Replogle et al. do not publish their growth phenotypes, so an amendment,
also made before any data was seen, switched to Horlbeck et al. 2016. That
screen is a genome-wide CRISPRi growth screen from the same lab, in the same
engineered K562 line, a few years earlier. A single screen has no all-line
average to subtract, so the test uses a partial Spearman. It correlates
response size with an essentiality score after taking out what DepMap's
all-line average predicts about both.

![same stock](figures/same_stock.png)

*Partial Spearman between response size and each essentiality score,
controlling for the DepMap all-line average. Bars: 95% bootstrap intervals,
2,000 resamples.*

- **Pre-registered result:** K562's CRISPRi screen gives −0.53, DepMap's
  K562 −0.10, a paired difference of −0.43 (−0.49 to −0.37). The positive
  control, RPE1's DepMap, gives −0.28 as before. So K562's mismatch comes
  from the source, not the line.
- **Not knockdown strength** (exploratory): controlling also for how much of
  the target's mRNA is left gives −0.51.
- **Mostly general** (exploratory, with its rule written first): the same
  K562 screen predicts HepG2, RPE1 and Jurkat responses at −0.32, −0.32 and
  −0.27. It predicts K562 best, with no overlap in the intervals, but about
  three fifths of the match would be there in any line.

So the sharper statement is this. A CRISPRi growth screen measures what
makes a knockdown produce a large transcriptional response better than
DepMap's Cas9-based scores do, in every line tested. On top of that, it
matches its own line best. Whether the reason is the method (knockdown, as
in Perturb-seq, rather than cutting), the timing, or how Chronos is scaled
cannot be told from these data.

### Setting M3's knob from the CRISPRi screen (pre-registered)

The next model was then tested, with its rules committed before any model
was fitted with the growth screen (`docs/predictions-growth-knob.md`). M3 is
refitted with its knob set from K562's CRISPRi gamma, used in every
direction, and scored exactly as in Section 2 (`docs/four-line-results.md`).

![growth knob](figures/growth_knob.png)

*Points of the target's real response gained by setting M3's knob from the
K562 CRISPRi screen instead of the target line's DepMap scores, 5 seeds
pooled.*

| model (mean of 12 directions) | captured |
|---|---|
| M1b | 43.4% |
| M3, DepMap line-specific knob | 46.6% |
| M3, CRISPRi growth knob | 47.8% |
| M3, growth + DepMap all-line | 48.9% |
| perfect knob (ceiling) | 87.9% |

- **Both pre-registered rules read "better knob".** Growth beats DepMap's
  line-specific knob in 9 of 12 directions; growth plus the DepMap average
  beats the average alone in all 12.
- It loses only into RPE1 (by 1.5 to 2.7 points), where DepMap matches the
  screened cells, and gains most into K562 (2.6 to 5.2 points), where the
  screen is the target's own.
- It closes about 2% of the gap to the perfect knob.

So the source finding holds in prediction: each line is best served by
essentiality measured in cells that match it. But the gain is a few points
against forty still reachable in principle. A knob set from one
essentiality score cannot get much further; something else has to set it.

### Knobs that are not essentiality (pre-registered)

Two other kinds of input were then added to the best knob, with rules
committed first (`docs/predictions-other-knobs.md`): how much of the
knocked-down gene each line normally makes, and how strongly the source line
responded (`docs/four-line-results.md`).

| model (mean of 12 directions) | captured |
|---|---|
| M3, growth + DepMap all-line | 48.9% |
| + gene expression | 49.4% |
| + source response size | 49.2% |
| + both | 49.6% |
| perfect knob (ceiling) | 87.9% |

Together they pass the primary rule, just: +0.7 points, better in 10 of 12
directions. Neither passes alone. They close 1.5% of the gap to the perfect
knob.

So four kinds of information (DepMap, a CRISPRi screen, expression, source
response strength) take the share captured from 43% to about 50%. The right
two numbers per perturbation exist, since the perfect knob reaches 88%, but
nothing about the knocked-down gene or the source response predicts them.
They appear to depend on how the target line itself responds to that
knockdown: the line-specific part measured in Section 1.

## How this sits against other work

- Simple linear models are hard to beat for perturbation prediction
  (Ahlmann-Eltze, Huber and Anders 2025, Nat Methods,
  doi:10.1038/s41592-025-02772-6). This project stays with simple, readable
  models throughout and reports what they cannot do.
- DepMap gene effect is already used as a perturbation feature (PRESAGE,
  Littman et al. 2025, bioRxiv, doi:10.1101/2025.06.03.657653). The finding
  here adds a caution: line-specific DepMap scores helped only where they
  matched the screened cells, and that can be checked beforehand. A
  CRISPRi growth screen matched transcriptional response size better than
  DepMap in all four lines.
- Decomposing perturbation responses to generalise to unseen cell contexts
  is the subject of Molina and Zhang (2026, bioRxiv,
  doi:10.64898/2026.07.24.740459), and zero-shot transfer across these
  lines with control-copy baselines of Fan et al. (NeurIPS 2026). Measurement
  reliability and calibrated evaluation are addressed by Wang et al. (2026,
  bioRxiv, doi:10.64898/2026.08.11.744177) and Gallone et al. (2026,
  bioRxiv, doi:10.64898/2026.10.12.758706).

What this project adds is narrower: a pre-registered test with its
failures reported, measured leakage and noise, and a specific, checkable
reason why one external data source helps in one direction only.

## Limitations

- No independent biological replicates; noise floors are probably too low.
- p53 status and lineage coincide in the four lines.
- RPE1 is not in DepMap under that name; five RPE1-ss clones stand in.
- The K562/RPE1 test perturbations were looked at many times. HepG2 and
  Jurkat were the clean test and have been used for it once; everything
  after Section 3 is exploratory.
- The noise estimate for HepG2 and Jurkat appears too high in the capture
  measure (Section 2).
- The same-stock test uses a screen of the same engineered K562 line from
  a few years earlier, not the very cells profiled. Only K562 could be
  tested this way. Its two follow-ups are exploratory.
- Norman et al. 2019 (CRISPRa, K562) was downloaded and audited but not
  modelled.

## Reproduce

```bash
python scripts/make_depth_factors.py     # one depth scale for all lines, first
python scripts/run_four_lines.py         # 12 directions x 4 versions x 5 seeds
python scripts/run_programs.py           # Predictions 3 and 3b
python scripts/score_predictions.py      # applies the written rules
python scripts/check_clone_knob.py       # follow-ups, Section 4
python scripts/check_hepg2_noise.py
python scripts/check_depmap_profiles.py
python scripts/check_profile_uncertainty.py
python scripts/check_profile_noise.py
python scripts/check_same_stock.py       # pre-registered, Section 4
python scripts/check_same_stock_knockdown.py
python scripts/check_same_stock_crossline.py
python scripts/check_growth_knob.py
python scripts/check_other_knobs.py
python scripts/measure_capture.py        # Section 2
python scripts/make_figures.py           # docs/figures/
```
