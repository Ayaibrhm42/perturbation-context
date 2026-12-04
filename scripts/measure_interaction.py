"""Measure the cell-line x perturbation interaction in a pair of screens.

Splits the perturbation response into a conserved component and a
cell-line-specific one, subtracting a noise floor measured from the control
observations rather than assumed.

    d_A = s + i + e_A          d_B = s - i + e_B

    half-sum  = (d_A + d_B)/2 = s + (e_A + e_B)/2   ->  var = var(s) + v/2
    half-diff = (d_A - d_B)/2 = i + (e_A - e_B)/2   ->  var = var(i) + v/2

so var(s) and var(i) are each recovered by subtracting v/2. Controls carry no
true perturbation effect, so their spread about the control mean gives v.

Findings and caveats are written up in docs/interaction-measurement.md -- in
particular, v is an underestimate where controls are better powered than the
perturbations, which makes the interaction share an upper bound.

Usage:
    python scripts/measure_interaction.py [--clean] <screen_a.h5ad> <screen_b.h5ad>

--clean applies the cleaning rules of docs/predictions-p53.md (Amendment 1)
to both screens first: knockdowns that left half or more of their target are
dropped.
"""

import sys

import numpy as np

from pertctx.deltas import align, load_pseudobulk
from pertctx.qc import clean


def report(label, half_sum, half_diff, d_a, d_b, v):
    var_hs = half_sum.var()
    var_hd = half_diff.var()
    var_s = var_hs - v / 2
    var_i = var_hd - v / 2
    total = var_s + var_i + v

    print(f"  --- {label}")
    print(f"    values                 : {half_sum.size:,}")
    print(f"    var(half-sum)  raw     : {var_hs:.5f}")
    print(f"    var(half-diff) raw     : {var_hd:.5f}")
    print(f"    noise floor v          : {v:.5f}")
    print(f"    var(conserved)  s      : {var_s:.5f}")
    print(f"    var(interaction) i     : {var_i:.5f}")
    if var_s > 0 and var_i > 0:
        print(f"    ratio  i/s             : {var_i / var_s:.3f}")
    if total > 0:
        print(f"    share conserved        : {100 * var_s / total:.1f}%")
        print(f"    share interaction      : {100 * var_i / total:.1f}%")
        print(f"    share noise            : {100 * v / total:.1f}%")
    if var_hd > 0:
        print(f"    var(half-diff) - v/2   : {100 * var_i / var_hd:.1f}% of raw half-diff is real")
    cc = np.corrcoef(d_a.ravel(), d_b.ravel())[0, 1]
    print(f"    corr(d_A, d_B)         : {cc:.3f}")


def main(path_a, path_b, cleaned=False):
    a = load_pseudobulk(path_a)
    b = load_pseudobulk(path_b)
    if cleaned:
        a, b = clean(a), clean(b)
        print("=== cleaning rules applied (Amendment 1)")
    al = align(a, b)

    half_sum = (al.delta_a + al.delta_b) / 2.0
    half_diff = (al.delta_a - al.delta_b) / 2.0
    mask = al.target_gene_mask
    v = al.noise_var

    print(f"=== screen A            : {a.name}")
    print(f"=== screen B            : {b.name}")
    print(f"=== genes shared        : {len(al.genes):,}")
    print(f"=== targets shared      : {len(al.targets):,}")
    print(f"=== noise floor         : {v:.5f}  (A {al.noise_var_a:.5f} / B {al.noise_var_b:.5f})")
    print(f"=== target genes masked : {int((~mask).sum())}")
    print(
        f"=== cells/pert          : A median {np.nanmedian(al.n_cells_a):.0f}, "
        f"B median {np.nanmedian(al.n_cells_b):.0f}"
    )
    print()

    print("ALL shared genes")
    report(
        "all genes, target gene masked",
        half_sum[mask],
        half_diff[mask],
        al.delta_a,
        al.delta_b,
        v,
    )
    print()

    expressed = al.expressed
    print(
        f"EXPRESSED subset ({int(expressed.sum()):,} of {len(al.genes):,} genes, "
        f"control mean > 0.5 in both lines)"
    )
    m2 = mask & expressed[None, :]
    report(
        "expressed genes, target masked",
        half_sum[m2],
        half_diff[m2],
        al.delta_a[:, expressed],
        al.delta_b[:, expressed],
        v,
    )
    print()

    powered = al.well_powered(100)
    print(
        f"WELL-POWERED subset ({int(powered.sum()):,} of {len(al.targets):,} "
        f"perturbations with >=100 cells in both lines)"
    )
    m3 = mask[powered][:, expressed]
    report(
        "expressed genes, >=100 cells, target masked",
        half_sum[powered][:, expressed][m3],
        half_diff[powered][:, expressed][m3],
        al.delta_a[powered][:, expressed],
        al.delta_b[powered][:, expressed],
        v,
    )
    return 0


if __name__ == "__main__":
    args = sys.argv[1:]
    cleaned = "--clean" in args
    args = [a for a in args if a != "--clean"]
    if len(args) != 2:
        print(__doc__)
        sys.exit(1)
    sys.exit(main(args[0], args[1], cleaned))
