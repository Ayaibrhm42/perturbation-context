# perturbation-context

[![tests](https://github.com/Ayaibrhm42/perturbation-context/actions/workflows/tests.yml/badge.svg)](https://github.com/Ayaibrhm42/perturbation-context/actions/workflows/tests.yml)

How differently do cell lines respond to the same CRISPRi knockdown, what
explains the difference, and can one line predict another? Public data,
simple readable models, and every number traceable to its source.

**Read first:** [docs/report.md](docs/report.md) (findings, figures,
limitations) and [docs/project-map.md](docs/project-map.md) (what was done,
in order).

## Findings

- **16-31% of the response is specific to the line**, across six pairs of
  four CRISPRi lines (K562, RPE1, HepG2, Jurkat), above a noise floor
  measured from control profiles.
- **Simple transfer models get about half of a line's real response**: a
  per-gene scale and offset about 43%, plus a DepMap essentiality knob about
  47%, beating the baseline in all 12 directions. The other half, where the
  line-specific part lives, is not reached.
- **A pre-registered p53 explanation was partly confirmed, partly refuted.**
  p53 targets rise with essentiality only where p53 works (expected
  biology, recovered from unseen data), but p53 does not explain why the
  essentiality knob helps only into RPE1.
- **The likely reason (exploratory): only RPE1's own DepMap profile matches
  how its Perturb-seq cells respond** (Spearman −0.26 against −0.04 to +0.01).
  Line-specific DepMap scores should be checked against the screened cells
  before use; the check needs no model.
- **A pre-registered same-stock test confirmed that the source matters.**
  A CRISPRi growth screen in K562's own engineered line matches its
  Perturb-seq (−0.53) where DepMap's K562 does not (−0.10). It also predicts
  the other lines better than DepMap does (−0.27 to −0.32; exploratory).
- **Used as M3's knob, that screen predicts a little better than DepMap**
  (pre-registered): 47.8% against 46.6% captured, 48.9% combined with
  DepMap's average, better in all 12 directions. Each line is predicted
  best by essentiality from matching cells, but a perfect knob would reach
  88%, so essentiality alone cannot close the gap.
- **Knobs that are not essentiality add almost nothing** (pre-registered):
  the gene's expression and the source response's strength add 0.7 points
  (49.6%). The right knob values exist, but nothing about the knocked-down
  gene or the source response predicts them.

## How the work was done

- Predictions and pass/fail rules committed before the held-out lines were
  analysed ([docs/predictions-p53.md](docs/predictions-p53.md)); every
  outcome reported, including refutations
  ([docs/four-line-results.md](docs/four-line-results.md)).
- Leakage from related perturbations measured with protein-complex-grouped
  splits (about 2 points); overfitting checked; noise floors measured, not
  assumed.
- Replogle 2022 records no independent biological replicates, so every noise
  floor is probably too low ([docs/replicate-structure.md](docs/replicate-structure.md)).

## Data

Every file is fetched from its original source by
[`pertctx data download`](src/pertctx/data/download.py), which verifies size
and MD5 against [configs/data_sources.yaml](configs/data_sources.yaml) before
the file is kept. No data is committed, and no value in that manifest is typed
by hand — [scripts/make_data_sources.py](scripts/make_data_sources.py)
regenerates it from each source's API (figshare, Zenodo, EBI FTP and others).

| Dataset | Perturbation | Cell line(s) |
|---|---|---|
| Replogle et al. 2022 | CRISPRi, essential genes | K562, RPE1 |
| Norman et al. 2019 | CRISPRa, single and paired | K562 |
| Nadig et al. 2025 (via scPerturb) | CRISPRi, essential genes | HepG2, Jurkat |

Also: DepMap 24Q4 for essentiality, MSigDB Hallmark gene sets, the EMBL-EBI
Complex Portal for protein complexes, GENCODE v44 for gene identifiers.
Norman 2019 was audited but not modelled.

## Main scripts

| script | what it does |
|---|---|
| [`make_depth_factors.py`](scripts/make_depth_factors.py) | puts every line on K562's depth before any response is computed (run first) |
| [`run_four_lines.py`](scripts/run_four_lines.py) | fits M1b and M3 in 12 directions, 4 versions, 5 seeds |
| [`run_programs.py`](scripts/run_programs.py), [`score_predictions.py`](scripts/score_predictions.py) | pre-registered p53 tests, scored by the written rules |
| [`measure_interaction.py`](scripts/measure_interaction.py) | shared vs line-specific share, with a measured noise floor |
| [`measure_capture.py`](scripts/measure_capture.py) | share of each line's real response a model gets right |
| [`check_*.py`](scripts/) | leakage, overfitting and the follow-up checks |
| [`make_figures.py`](scripts/make_figures.py) | figures in `docs/figures/`, from the result tables |

## Evaluation principles

- Simple baselines (mean, linear) reported alongside every model.
- Noise floors measured, never assumed; results stated as bounds when the data
  cannot support a point estimate.
- What a result does *not* establish is written down with it.

## Installation

Requires [Miniforge](https://github.com/conda-forge/miniforge). The lockfile
pins every package to an exact version (macOS Apple Silicon and Linux):

```bash
conda install -n base -c conda-forge conda-lock
conda-lock install -n pertctx conda-lock.yml
conda activate pertctx
python -m pip install -e . --no-deps --no-build-isolation
```

## Development

```bash
pre-commit install   # once per clone: lint and safety checks run on every commit
python -m pytest     # run the tests
```

Commit with the `pertctx` environment active: the commit checks use its `ruff`.
Every push is tested on Linux and macOS by GitHub Actions.

## License

Apache-2.0. See [LICENSE](LICENSE).
