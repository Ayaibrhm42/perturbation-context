# Project map

Where the project stands, what is finished, and what is left. Updated
4 December 2026. Each finished item links to the write-up that holds its
numbers and how to reproduce them.

## The goal

When the same gene is knocked down in two cell lines, the response is partly
shared and partly specific to the line. **The aim is to measure that
difference honestly, find out what explains it, and test whether it can be
predicted, using only public data and simple, readable models.**

Three questions, in order:

1. **How different are the lines, really?** (measurement)
2. **What explains the difference?** (biology)
3. **Can we predict one line from another, and where does that fail?** (models)

## Done

### Data and provenance

| | finding | where |
|---|---|---|
| Every data file pinned to its source with size and checksum | 12 sources, generated from each source's API, never typed | `configs/data_sources.yaml`, `scripts/make_data_sources.py` |
| Downloads resume after a dropped connection | needed for the 1.3 GB Jurkat file | `src/pertctx/data/download.py` |
| Replogle 2022 has no independent replicate experiments | only sequencing lanes (GEM groups), so any noise ceiling is optimistic | `docs/replicate-structure.md` |
| HepG2 and Jurkat (Nadig 2025) metadata checked | same CRISPR library as Replogle; already filtered; raw counts; 2,053 perturbations in all four lines; HepG2 has few cells (median 45) | this map, below |
| Guide pairs matched explicitly across lines | changed 56 rows; results move by 0.5 points or less | `src/pertctx/deltas.py` |
| HepG2 and Jurkat pseudobulked in Replogle's format | one profile per guide pair (2,549) and per control guide (130); Ensembl gene ids; all six pairs of lines align with the same guide pair on both sides; HepG2's noise floor is about 4x K562's, mostly because its controls average 37 cells, not 105 | `scripts/pseudobulk_nadig.py` |

### Measurement (K562 and RPE1)

| | finding | where |
|---|---|---|
| Share of the response specific to the line | about 22% on well-measured perturbations, above a measured noise floor | `docs/interaction-measurement.md` |
| Cross-line agreement | looks weak (r 0.24-0.32) but is mostly measurement noise; corrected it is 0.43-0.47 | same |
| Agreement is not just "sick cells look alike" | survives removing the shared stress program | same |

### Models (K562 and RPE1)

| model | idea | K562->RPE1 | RPE1->K562 |
|---|---|---|---|
| copy the other line | | worse than guessing "no change" | |
| M1b | one scale and offset per gene | 31-33% | 16-17% |
| M2b | the same, predicted from baseline expression only | 9% | 13% |
| **M3** | M1b plus a DepMap essentiality knob per perturbation | **36-38.5%** | **16.4-18%** |

(% of error removed compared with guessing "no change"; five random splits.)
Details in `docs/baselines.md`.

### Checks on the models

| | finding | where |
|---|---|---|
| Weighting by measurement quality | makes things worse | `docs/baselines.md` |
| Overfitting | none: training and test scores match; more data does not help, so the models are too simple, not overfit | same |
| Leakage from related perturbations | complexes split across fit and test inflate scores by about 2 points; conclusions unchanged | `docs/baselines.md` |
| Perfect-knob test | knobs could reach 55% and 44%; DepMap sets them well only when predicting RPE1 | `docs/predictions-p53.md` |
| p53 status from DepMap | working in RPE1 and HepG2, absent in K562 and Jurkat | `scripts/p53_status.py` |
| Predictions written down before the four-line run | three tests with pass/fail rules, plus three amendments (cleaning rules, stricter checks, complex-grouped splits) | `docs/predictions-p53.md` |

## Left to do, in order

### A. Before running HepG2 and Jurkat (must)

1. ~~Fix the HepG2/Jurkat loader.~~ Done, see above.
2. ~~Decide the cleaning rules and write them down.~~ Done: drop knockdowns
   that leave half or more of their target (7-13% of those measurable), plus
   two sensitivity versions. Amendment 1 in `docs/predictions-p53.md`,
   `src/pertctx/qc.py`. Keeps 1,798-2,225 perturbations per pair of lines.
3. ~~Add the two stricter checks to the predictions.~~ Done: score the knob
   as a share of the perfect-knob gap; compare p53 targets with five other
   Hallmark stress and division programs. Amendment 2 in
   `docs/predictions-p53.md`; perfect knobs in `pertctx.transfer.oracle_knobs`.
4. ~~Leakage check.~~ Done: keeping each protein complex (EMBL-EBI Complex
   Portal) on one side of the split lowers every score by about 2 points;
   M3 still beats M1b and the model order is unchanged. `docs/baselines.md`,
   `scripts/check_leakage.py`, `src/pertctx/complexes.py`. Grouped splits
   are added to the four-line run as a sensitivity version (Amendment 3 in
   `docs/predictions-p53.md`).

### B. The four-line run (done)

5. ~~Measure the line-specific share for all 6 pairs.~~ 16-31% of the
   signal; K562-RPE1 is the most different pair.
6. ~~Fit M1b and M3 for all 12 directions.~~ In 4 versions, 5 seeds each.
7. ~~Score the predictions.~~ p53 targets track essentiality only where p53
   works (3 and 3b supported, robust). But p53 does not explain the one-way
   DepMap knob: it helps into RPE1 from every source and barely into HepG2
   (1b on the noise side; 1 supported only through the RPE1 pairs, and
   fragile). Same p53 status does not make the best source (2 refuted).
   All in `docs/four-line-results.md`.

### C. Open questions (after B)

- ~~Is the one-way knob about how many screens DepMap averages?~~ Partly:
  one clone keeps 66% of the gain into RPE1, still far above HepG2. Not the
  main reason (`docs/four-line-results.md`).
- ~~Does HepG2's noisy Perturb-seq data hide the knob?~~ No: RPE1 made as
  noisy as HepG2 keeps 79% of the gain.
- ~~Is RPE1's DepMap profile different?~~ Not more unusual, but it is the
  only line whose own departure from average essentiality relates to how its
  Perturb-seq cells respond (Spearman −0.26; others −0.04 to +0.01). This is
  the best current explanation of the one-way result (exploratory). Error
  bars: RPE1 minus every other line is −0.21 to −0.30, all intervals well
  away from zero. Open: why the cancer lines' DepMap scores do not match
  their screened cells. HepG2's low cell counts ruled out as the reason
  (noise in response size averages out); among its well-covered
  perturbations HepG2 matches weakly (−0.11), K562 and Jurkat not at all.
  ~~Same-stock test for K562~~ Done, pre-registered
  (`docs/predictions-same-stock.md`). A CRISPRi growth screen of K562's own
  engineered line (Horlbeck 2016; Replogle publish no growth file) matches
  K562's Perturb-seq at −0.53, against −0.10 for DepMap's K562. So the
  mismatch is the source. Exploratory: the same screen predicts the other
  lines too (−0.27 to −0.32), so most of the gain is general.
- ~~Next model: set M3's knob from CRISPRi growth screens.~~ Done,
  pre-registered (`docs/predictions-growth-knob.md`). Better knob by both
  rules: 47.8% captured against 46.6% for DepMap's line knob, 48.9% with
  DepMap's average added (all 12 directions). Loses only into RPE1, gains
  most into K562. Still far below the 88% perfect knob.
- ~~Set the knob from something other than essentiality.~~ Done,
  pre-registered (`docs/predictions-other-knobs.md`). Gene expression and
  source response strength together add 0.7 points (49.6%), just passing
  the rule; neither passes alone. Nothing tried predicts the perfect knob.
- **p53 or lineage?** In our four lines they coincide. A knockdown screen in a
  blood line with working p53 (MOLM-13) or a non-blood line without it
  (MDA-MB-231) would separate them. None found yet.
- ~~Other ways to set the knob~~ (source response strength, gene
  expression): tried above, almost no gain.
- **Predicting a line never screened** (leave one line out), using DepMap and
  baseline expression only.

### D. Write-up (done)

- ~~Refresh `README.md`.~~ Done.
- ~~Position against the 2026 papers.~~ In `docs/report.md`, citing only
  sources checked against Europe PMC or arXiv.
- ~~Figures and a short final report.~~ `docs/report.md`, figures in
  `docs/figures/` from `scripts/make_figures.py`.

## Caveats that apply throughout

- No independent replicate experiments, so noise floors are probably too low.
- RPE1 is not in DepMap; five RPE1-ss clones stand in for it.
- p53 status and lineage coincide in these four lines.
- The K562/RPE1 test perturbations have been looked at many times. HepG2 and
  Jurkat were the clean test, and have now been used for it once; anything
  further on them is exploratory.
- HepG2 has few cells per perturbation, so it is the noisiest line.
