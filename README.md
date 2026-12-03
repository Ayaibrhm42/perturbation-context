# perturbation-context

[![tests](https://github.com/Ayaibrhm42/perturbation-context/actions/workflows/tests.yml/badge.svg)](https://github.com/Ayaibrhm42/perturbation-context/actions/workflows/tests.yml)

Predicting transcriptome-wide responses to CRISPR perturbations using biological
context: cell state, chromatin, protein sequence and structure, pathways, and
gene essentiality.

> **Status:** early development (project setup). Nothing here is ready for use yet.

## The question

Given a genetic perturbation (one or two genes activated with CRISPRa or
repressed with CRISPRi) in a cell of a given type and state, predict the change
in expression of every measured gene relative to unperturbed control cells.

## Planned data

| Dataset | Perturbation | Cell line(s) | Source |
|---|---|---|---|
| Norman et al. 2019 | CRISPRa, single and paired genes | K562 | GEO GSE133344 |
| Replogle et al. 2022 | CRISPRi, essential-gene screens | K562, RPE1 | figshare (Replogle et al. 2022 processed Perturb-seq datasets) |
| Nadig et al. 2025 | CRISPRi, essential-gene screens (same design as Replogle) | HepG2, Jurkat | original source to be confirmed in Phase 1 |

The four CRISPRi essential-gene screens share one experimental design, which allows
leave-one-cell-line-out evaluation: train on three cell lines, test on the fourth.

Reference data: GENCODE v44 (gene IDs, including non-coding genes) and DepMap 24Q4
(CRISPR gene essentiality).

Data files are not stored in this repository. Each will be downloaded from its
original source by a script, with its URL and checksum recorded.

## Planned evaluation

- Simple baselines (mean, linear) alongside every model
- Held-out perturbations that the model never saw during training
- Cross-cell-line transfer (train on one cell line, test on another)
- Ablation of each context layer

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
