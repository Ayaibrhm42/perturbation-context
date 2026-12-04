"""Pseudobulk the Nadig 2025 HepG2 and Jurkat screens into Replogle's format.

Replogle publishes pseudobulk; Nadig's screens come single cell (via
scPerturb). This builds the same kind of profile from them, one per guide pair
and one per non-targeting guide, and writes it in the layout of Replogle's own
`*_raw_bulk_01.h5ad` files, so every script reads K562, RPE1, HepG2 and Jurkat
the same way:

  * X is the mean UMI count per cell (raw scale, not logged),
  * obs index is the Replogle-format label, e.g. 4360_KIAA1143_P1P2_ENSG...,
    and `control_<guide>` for non-targeting profiles,
  * obs `core_control` and `num_cells_filtered`, as Replogle's,
  * var index is the Ensembl gene id.

Raw downloads are only read. Output goes to <data_dir>/processed/nadig2025/.

Usage:
    python scripts/pseudobulk_nadig.py
"""

import sys

import anndata as ad
import numpy as np
import pandas as pd

from pertctx.config import load_config
from pertctx.scperturb import pseudobulk_scperturb

SCREENS = {
    "HepG2": "NadigOConner2024_hepg2.h5ad",
    "Jurkat": "NadigOConner2024_jurkat.h5ad",
}


def write_replogle_style(bulk, path):
    # Controls are named by guide; the prefix keeps them from ever parsing as
    # a target, and marks them for a human reader.
    index = [
        f"control_{name}" if ctrl else name
        for name, ctrl in zip(bulk.labels, bulk.is_control, strict=True)
    ]
    obs = pd.DataFrame(
        {"core_control": bulk.is_control, "num_cells_filtered": bulk.n_cells},
        index=index,
    )
    ad.AnnData(
        X=np.expm1(bulk.log_expr).astype(np.float32),
        obs=obs,
        var=pd.DataFrame(index=bulk.genes),
    ).write_h5ad(path)


def main():
    data = load_config().paths.data_dir
    out_dir = data / "processed" / "nadig2025"
    out_dir.mkdir(parents=True, exist_ok=True)
    for line, fname in SCREENS.items():
        bulk, rep = pseudobulk_scperturb(
            data / "raw" / "nadig2025" / fname,
            name=line,
            label_column="gene_transcript",
            gene_column="ensembl_id",
        )
        out = out_dir / f"{line.lower()}_raw_bulk.h5ad"
        write_replogle_style(bulk, out)
        pert = ~bulk.is_control
        cells = bulk.n_cells[pert]
        print(f"{line}: {rep.n_cells:,} cells, {rep.n_cells_used:,} used")
        print(f"  profiles        : {rep.n_profiles:,} ({rep.n_control_profiles} control)")
        print(f"  controls        : {rep.control_grouping}")
        print(
            f"  perturbations   : {rep.n_perturbations_mapped:,} with an Ensembl id, "
            f"{rep.n_perturbations_unmapped} without"
        )
        print(f"  dropped combos  : {rep.dropped_multi_perturbation}")
        print(
            f"  cells/profile   : median {np.median(cells):.0f}, "
            f"10th {np.percentile(cells, 10):.0f}, 90th {np.percentile(cells, 90):.0f}"
        )
        print(f"  genes           : {len(bulk.genes):,}")
        print(f"  written         : {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
