# perturbation-context

[![tests](https://github.com/Ayaibrhm42/perturbation-context/actions/workflows/tests.yml/badge.svg)](https://github.com/Ayaibrhm42/perturbation-context/actions/workflows/tests.yml)

How much of a cell's response to a genetic perturbation is specific to *that*
cell type — and can we trust the yardstick we measure predictions against?

> **Status:** early development. The provenance tooling works and two
> measurements are in; no model has been trained yet.

## The question

Knock a gene down in two different cell lines and the transcriptional response
is partly shared and partly specific to the line. The specific part — the
cell-line x perturbation interaction — is the component current models are
reported to miss, and it is the part that matters, because the point of a
predictive model is to work in contexts nobody has measured.

Two things need establishing before any model is worth training:

1. **Is the interaction large enough to be worth predicting?**
   Measured: roughly a quarter of the response, and it survives a noise floor
   estimated from control profiles rather than assumed. The two cell lines'
   responses to the *same* perturbation correlate only 0.24-0.32.
   See [docs/interaction-measurement.md](docs/interaction-measurement.md).

2. **Can the data support an honest measurement at all?**
   A reproducibility ceiling is only meaningful between genuinely independent
   replicates. Replogle 2022 — the field's most-reused perturbation resource —
   records no unit of biological replication in any of its three screens, and
   the GEARS-processed Norman file that many pipelines train on is down to five
   metadata columns. See
   [docs/replicate-structure.md](docs/replicate-structure.md).

The second finding is why the first number should be read as an upper bound,
and why dataset auditing is part of the work rather than preparation for it.

## Data

Every file is fetched from its original source by
[`pertctx data download`](src/pertctx/data/download.py), which verifies size
and MD5 against [configs/data_sources.yaml](configs/data_sources.yaml) before
the file is kept. No data is committed, and no value in that manifest is typed
by hand — [scripts/make_data_sources.py](scripts/make_data_sources.py)
regenerates it from the figshare, Dataverse and GENCODE APIs.

| Dataset | Perturbation | Cell line(s) |
|---|---|---|
| Replogle et al. 2022 | CRISPRi, essential genes | K562, RPE1 |
| Norman et al. 2019 | CRISPRa, single and paired | K562 |
| Nadig et al. 2025 | CRISPRi, essential genes | HepG2, Jurkat |

Reference: GENCODE v44 for gene identifiers, DepMap 24Q4 for essentiality.

## Tools

- [`scripts/measure_interaction.py`](scripts/measure_interaction.py) —
  decomposes the response into conserved and cell-line-specific components,
  subtracting a noise floor measured from control observations.
- [`scripts/audit_replicate_structure.py`](scripts/audit_replicate_structure.py)
  — reports whether a dataset records a replicate unit that could support an
  honest evaluation ceiling.
- [`src/pertctx/remote.py`](src/pertctx/remote.py) — reads a remote `.h5ad`'s
  metadata over HTTP range requests, so auditing a 65 GB dataset costs a few
  megabytes instead of a download.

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
