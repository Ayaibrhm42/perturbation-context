# Does Replogle 2022 record a unit of genuine biological replication?

Checked 3 December 2026. **No.**

This matters because a reproducibility ceiling — the upper bound on how well any
model could score — is only honest if it is computed between genuinely
independent replicates. Arc's `cell-eval` computes it between two random halves
of the cells for each perturbation. A recent preprint
([arXiv 2610.32962](https://arxiv.org/abs/2610.32962)) shows that this inflates
the ceiling, because cells descended from the same transduced clone land in both
halves and make them agree more than independent replicates would. In a primary
T-cell screen, null perturbations agreed between random halves almost always,
but between independent replicates only half the time. Their recommendation is
to judge reproducibility across separate transductions instead.

So: does Replogle's data let us do that?

## What the file actually contains

Read from the remote 10.66 GB file over HTTP range requests, pulling **8.4 MB
in 8 requests** rather than downloading it — h5py accepts any file-like object,
so only the HDF5 metadata blocks were fetched. (Note that figshare's signed URL
expires after about 10 seconds and must be re-resolved mid-read.)

`K562_essential_raw_singlecell_01.h5ad`, 310,385 cells, **11 obs columns**:

```
gem_group  gene  gene_id  transcript  gene_transcript  sgID_AB
mitopercent  UMI_count  z_gemgroup_UMI  core_scale_factor
core_adjusted_UMI_count
```

There is **no clone barcode, no transduction identifier and no replicate
column**. The only batch-like variable is `gem_group`.

## Why gem_group will not substitute

| | |
|---|---|
| gem groups | 48 (values 1–48) |
| cells per gem group | 3,075 – 7,838, median 6,631 |
| distinct guides | 2,273, over 2,058 genes |
| **gem groups per guide** | **min 4, median 43, max 48** |

The last row settles it. A typical guide appears in **43 of the 48 gem groups**,
so the gem groups are 10x lanes that one transduced cell pool was split across,
not independent infections. Cells carrying the same guide in different gem
groups can still descend from the same transduced clone, so splitting by
gem_group does not remove clone sharing — it only removes lane-level technical
effects, which is a different confound.

The TCR trick used in the T-cell screen does not transfer either: K562 is an
immortalised line and has no T-cell receptor to serve as a natural clone
barcode.

## This weakens our own interaction estimate

`docs/interaction-measurement.md` derives its noise floor from the spread of
control profiles. Those controls are non-targeting guides **from the same
transduction pool**, so they are exposed to the same objection: if shared clones
make control profiles look more alike than independent replicates would, the
noise floor is an underestimate and the 22.1% interaction figure is
correspondingly overstated. The direction of the bias is known; its size is not.

That is not a reason to discard the measurement, but the figure should be read as
an upper bound until it can be recomputed against a dataset with real replicates.

## What this implies for the project

The reason nobody has published a clone-corrected ceiling across methods is
plausibly that the metadata needed to identify independent replicates is not
recorded in the field's most-used datasets. Replogle is the single most reused
perturbation resource, and it does not carry that information.

That turns the dataset audit from housekeeping into the substance of the work:
**which public perturbation datasets record a unit of genuine biological
replication, and what do corrected ceilings look like for the ones that do?**
Datasets would then be chosen for their replicate structure rather than for
their cell-line count.
