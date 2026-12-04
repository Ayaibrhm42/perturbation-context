"""Does the line-specific knob help into RPE1 only because RPE1's DepMap score
averages five screens? Exploratory; the expectation and reading rule are in
docs/four-line-results.md, written before this was run.

For K562, Jurkat and HepG2 -> RPE1, M3 is refitted with RPE1's essentiality
taken from each single RPE1-ss clone in turn, and from the mean of all five
(which reproduces the main run). Main version: cleaning rules, random
splits, seeds 0-4.

Usage:
    python scripts/check_clone_knob.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from run_four_lines import most_different, one_split, pct, screens, split  # noqa: E402

from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import align, load_pseudobulk  # noqa: E402
from pertctx.essentiality import (  # noqa: E402
    ensembl_to_entrez,
    essentiality,
    line_models,
    load_gene_effect,
)
from pertctx.qc import clean  # noqa: E402

SOURCES = ["K562", "Jurkat", "HepG2"]
NAMES = ["chronos_src", "chronos_tgt", "chronos_tgt_minus_src", "chronos_all_lines"]


def main():
    data = load_config().paths.data_dir
    dm = data / "raw" / "depmap_24q4"
    ge = load_gene_effect(dm / "CRISPRGeneEffect.csv")
    e2z = ensembl_to_entrez(dm / "Gene.csv")
    names = pd.read_csv(dm / "Model.csv").set_index("ModelID").CellLineName
    clones = line_models(dm / "Model.csv", ge, "RPE1")
    choices = {"mean of 5": clones} | {names[c]: [c] for c in clones}

    files = screens(data)
    rpe1 = clean(load_pseudobulk(files["RPE1"], "RPE1"))
    rows = []
    for src in SOURCES:
        al = align(clean(load_pseudobulk(files[src], src)), rpe1)
        e = al.expressed
        x, y, mask = al.delta_a[:, e], al.delta_b[:, e], al.target_gene_mask[:, e]
        s = essentiality(al.targets, ge, e2z, line_models(dm / "Model.csv", ge, src))
        pan = essentiality(al.targets, ge, e2z)
        for label, models in choices.items():
            t = essentiality(al.targets, ge, e2z, models)
            ess = np.column_stack([s, t, t - s, pan])
            for seed in range(5):
                i_fit, i_val, i_test = split(len(x), None, "random", seed)
                preds = one_split(x, y, mask, ess, NAMES, i_fit, i_val, i_test)
                top = most_different(ess, NAMES, i_test)
                r = i_test[top]
                rows.append(
                    {"source": src, "rpe1_score": label, "seed": seed}
                    | {m: pct(p[top], y[r], mask[r]) for m, p in preds.items()}
                )
            print(f"{src} -> RPE1, {label} done", flush=True)

    df = pd.DataFrame(rows)
    out = Path("results/four_lines")
    df.to_csv(out / "clone_knob.csv", index=False)
    m = df.groupby(["source", "rpe1_score"]).mean(numeric_only=True)
    m["L"] = m["M3 line"] - m["M3 all-line"]
    m["G"] = m["L"] / (m["oracle"] - m["M1b"])
    print()
    print(m[["M1b", "M3 line", "M3 all-line", "oracle", "L", "G"]].round(3).to_string())
    five = m.xs("mean of 5", level="rpe1_score").L.mean()
    single = m.drop("mean of 5", level="rpe1_score").L.mean()
    print()
    print(f"mean L, five-clone mean : {five:+.2f}")
    print(f"mean L, single clone    : {single:+.2f}  ({single / five:.0%} of five-clone)")
    per_clone = m.drop("mean of 5", level="rpe1_score").groupby("rpe1_score").L.mean()
    print("mean L per single clone : " + ", ".join(f"{k} {v:+.2f}" for k, v in per_clone.items()))
    if single <= five / 2:
        verdict = "noise explanation supported"
    elif single >= 2:
        verdict = "RPE1-specific biology supported"
    else:
        verdict = "in between: partly both"
    print(f"-> {verdict}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
