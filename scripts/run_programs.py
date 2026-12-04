"""Compute S for the p53 program and five other Hallmark programs, in each line.

Predictions 3 and 3b in docs/predictions-p53.md. Within each line, no
transfer, no fitting. The statistic is in pertctx.programs.

Decisions the pre-registration left open, fixed here before any result:
  * each line's own screen is used, after the Amendment 1 cleaning rules;
  * a gene targeted by several guide pairs is represented by the pair with
    the most cells;
  * "expressed" is the cut used everywhere else: control mean above 0.5
    counts (log1p scale), in that line;
  * Hallmark symbols are mapped to Ensembl through DepMap's Gene.csv;
  * random sets are drawn from the line's expressed genes, a fresh
    generator with seed 0 for each line and program.

Three versions, as Amendment 1 requires: main, no_knockdown_rule, and min25
(at least 25 cells in the line itself, since there is no second line here).

Usage:
    python scripts/run_programs.py [--out results/four_lines]
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from pertctx.config import load_config
from pertctx.deltas import load_pseudobulk
from pertctx.essentiality import ensembl_to_entrez, essentiality, line_models, load_gene_effect
from pertctx.programs import (
    load_gene_set,
    own_target_masked,
    program_s,
    symbol_to_ensembl,
)
from pertctx.qc import clean

sys.path.insert(0, str(Path(__file__).parent))
from run_four_lines import screens  # noqa: E402

P53 = "HALLMARK_P53_PATHWAY"
OTHERS = [
    "HALLMARK_E2F_TARGETS",
    "HALLMARK_G2M_CHECKPOINT",
    "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
    "HALLMARK_MTORC1_SIGNALING",
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
]
# Perturbations left out because they act on p53 directly.
EXCLUDE_3 = ["TP53", "MDM2", "PPM1D", "USP7"]
EXCLUDE_3B = EXCLUDE_3 + ["MDM4", "CDKN1A"]
VERSIONS = {
    "main": {"knockdown": True, "min_cells": 0},
    "no_knockdown_rule": {"knockdown": False, "min_cells": 0},
    "min25": {"knockdown": True, "min_cells": 25},
}
CUT = np.log1p(0.5)


def one_row_per_target(bulk):
    """Perturbation row indices, the best-covered guide pair per target."""
    best = {}
    for i, (t, c, n) in enumerate(zip(bulk.targets, bulk.is_control, bulk.n_cells, strict=True)):
        if c or not t:
            continue
        if t not in best or n > bulk.n_cells[best[t]]:
            best[t] = i
    return np.array(sorted(best.values()))


def main(args):
    out = Path(args[args.index("--out") + 1]) if "--out" in args else Path("results/four_lines")
    out.mkdir(parents=True, exist_ok=True)
    data = load_config().paths.data_dir
    dm = data / "raw" / "depmap_24q4"
    ge = load_gene_effect(dm / "CRISPRGeneEffect.csv")
    e2z = ensembl_to_entrez(dm / "Gene.csv")
    s2e = symbol_to_ensembl(dm / "Gene.csv")

    sets = dict(load_gene_set(Path("configs/genesets") / f"{n}.json") for n in [P53, *OTHERS])
    p53 = set(sets[P53])
    for n in OTHERS:  # Amendment 2: genes also in the p53 set count only there
        sets[n] = [g for g in sets[n] if g not in p53]
    unmapped = {n: [g for g in s if g not in s2e] for n, s in sets.items()}
    for n, u in unmapped.items():
        print(f"{n}: {len(sets[n])} genes, {len(u)} not mapped to Ensembl {u}")

    rows = []
    for name, path in screens(data).items():
        raw = load_pseudobulk(path, name)
        chronos_models = line_models(dm / "Model.csv", ge, name)
        for version, rules in VERSIONS.items():
            bulk = clean(raw, **rules)
            base = bulk.log_expr[bulk.is_control].mean(axis=0)
            expressed = np.flatnonzero(base > CUT)
            col = {g: j for j, g in enumerate(bulk.genes)}
            r = one_row_per_target(bulk)
            targets = bulk.targets[r]
            delta = own_target_masked(bulk.log_expr[r] - base, targets, bulk.genes)
            chronos = essentiality(targets, ge, e2z, chronos_models)
            for test, excl in (("3", EXCLUDE_3), ("3b", EXCLUDE_3B)):
                drop = {s2e[s] for s in excl}
                keep = np.array([t not in drop for t in targets])
                names = [P53] if test == "3" else [P53, *OTHERS]
                for setname in names:
                    ens = {s2e[g] for g in sets[setname] if g in s2e}
                    cols = [col[e] for e in ens if e in col and base[col[e]] > CUT]
                    res = program_s(
                        delta[keep], chronos[keep], cols, expressed, np.random.default_rng(0)
                    )
                    rows.append(
                        {"version": version, "test": test, "line": name, "set": setname, **res}
                    )
                    print(
                        f"{version:18s} {test:3s} {name:7s} {setname:36s} "
                        f"k={res['k']:3d} n={res['n']:5d} S={res['S']:+.3f}",
                        flush=True,
                    )
    pd.DataFrame(rows).to_csv(out / "programs.csv", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
