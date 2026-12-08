# Cleaning rules for the five-line comparison

Written 7 December 2026, before any of these rules has been applied to the
re-downloaded HCT116 files and before any response or correlation has been
computed under them. The commit that adds this file fixes the rules. A change
made later is reported as a change, with the reason and what it altered.

The rules follow the recipe in `docs/qc-methods-review.md`, which gives the
sources. Each rule is either **primary** (used for the main results) or a
**sensitivity analysis** (rerun alongside, and reported next to the primary
result). A conclusion that changes under a sensitivity analysis is reported
as fragile.

## What had already been seen

To be honest about what was not blind:

- **How many HCT116 cells the candidate filters would remove.** While
  researching, the cell table was used to count cells removed per rule
  (`docs/qc-methods-review.md`, table under "Four lines were filtered by
  eye"). That count is all that was seen. No rule's effect on knockdown,
  responses or correlations has been looked at.
- **The unfiltered HCT116 results.** Its knockdown (32.5% of the target left)
  and its agreement with the other lines (check 1.11) were computed on the
  unfiltered cells (`docs/data-quality.md`).
- **The flagged batches** (checks 1.6 and 1.10).

To limit the room this leaves for choosing, the mitochondrial ceiling (rule
4) is derived from the source labs' own ceilings by a fixed formula, not
read off a plot.

## Primary rules

**1. Genes.** Genes are matched by Ensembl id (version removed). Analyses of
two lines use the genes both measure; analyses of all five use the genes all
five measure.

**2. HCT116 guides.** Cells are used as released: all carry both guides of
the expected pair. The single-guide cells that Replogle and Nadig kept are
not in the release, so this difference stays and is noted.

**3. HCT116 UMI floor, as Replogle.** In each batch (GEM group), a factor is
computed that scales the batch's mean UMI per non-targeting cell to the mean
over all batches. A cell is removed if its adjusted UMI count is below 3,000.

**4. HCT116 mitochondrial ceiling.** The four source ceilings are 20% (K562),
11% (RPE1), 18% (HepG2) and 14% (Jurkat). Their median, **16%**, is used: a
cell is removed if 16% or more of its UMIs are mitochondrial. A plot of UMI
against mitochondrial % is made and kept, but not used to move the
threshold.

**5. Doublet test, run before deciding on a UMI ceiling.** Superloaded
batches leave doublets whose partner's guides went undetected. Such a
doublet mixes an unperturbed transcriptome into the guide pair, so the
knockdown target looks less reduced. The test:

- in each batch, a cell is "high-UMI" if its UMI count is more than twice
  the batch median;
- for each guide pair with at least 25 cells in each stratum, the remaining
  fraction of the target is computed separately in high-UMI and other cells:
  the target's counts per 10,000 UMI, divided by the same quantity in
  non-targeting cells **of the same stratum**. Using the same stratum
  cancels depth and cell cycle (G2/M cells also have high UMI, but a
  correctly knocked-down G2/M cell has the same remaining fraction);
- the high-UMI minus other difference is taken per guide pair. **If its
  median is above 0.05 and a Wilcoxon signed-rank test gives p < 0.01,**
  doublets are judged to matter. A UMI ceiling then becomes primary: cells
  more than 3 median absolute deviations above their batch's median log UMI
  are removed. Otherwise the ceiling is a sensitivity analysis only.

Transcriptome-based doublet scores (scDblFinder, Scrublet) are not used.
They do poorly when all cells are one cell line. The release also has no
cells with two different guide pairs to train them on, and none of the four
other lines used them.

**6. Ambient RNA: measured, not corrected.** Released files have no empty
droplets, so SoupX and CellBender cannot run, and no other line was
corrected. For each line, the floor on measurable knockdown is reported: the
10th percentile of remaining fraction among targets with a control mean of
at least 5 UMI per cell.

**7. Pseudobulk.** HCT116 is rebuilt from the cells passing rules 3–5: per
guide pair, the mean raw UMI per cell over all batches, as in Replogle's
`raw_bulk`; controls are one profile per non-targeting guide pair. For every
profile in every line, the total UMI relative to its line's controls is kept
as a separate "total RNA" readout, as Replogle reported it.

**8. One depth scale for all lines.** Before any delta, each line's
profiles are multiplied by a factor so that its control total over the
shared genes equals K562's. Deltas are then log(1 + scaled perturbed) −
log(1 + scaled control), the same pseudocount in every line. The
expression cut (control mean above 0.5 UMI per cell) is applied on this
common scale. This removes the depth bias described in the review (a
true halving reads as 26% of its size in shallow data, 36% in deeper data,
under the old deltas).

**9. Controls.** K562 and RPE1 use Replogle's `core_control` profiles. For
HepG2, Jurkat and HCT116, which have no core set, a non-targeting profile is
dropped if its distance from the other controls is beyond 5 median absolute
deviations of all controls' distances. The distance is the root mean square
of its leave-one-out delta over expressed genes, using profiles of at least
50 cells. This is a pseudobulk stand-in for Replogle's single-cell
procedure, not a copy of it. The remaining controls are pooled.

**10. Perturbations.** A perturbation needs at least 25 cells, and must leave
less than 50% of its target (the project's existing rule, unchanged by the
depth scaling because it is a ratio). How many are removed is reported per
line.

**11. Null and shared-response checks.** Non-targeting profiles are run
through the same pipeline as if they were perturbations, giving the
correlation expected from noise alone. Every cross-line correlation is also
reported after subtracting each line's mean perturbation response, so a
generic "something was perturbed" response shared by all perturbations
cannot pass as line-to-line agreement.

## Sensitivity analyses

| # | what changes | why |
|---|---|---|
| S1 | HCT116 filters per batch by the Bioconductor (OSCA) rule: 3 MADs low on log UMI and log genes, 3 MADs high on mito % | the stricter general guide |
| S2 | HCT116 filters by sc-best-practices: 5 MADs both sides on log UMI and log genes; mito removed only if beyond 3 MADs and above 8% | the more permissive general guide |
| S3 | the UMI ceiling of rule 5, if it is not primary (or without it, if it is) | doublets |
| S4 | HCT116 without batches 96, 18, 66, 7, 8, 54 and 89 | checks 1.6 and 1.10 |
| S5 | perturbations kept at 30% knockdown instead of 50% | Replogle's and Orion's cut |
| S6 | for HepG2, Jurkat and HCT116: summed counts per batch, fold changes from a negative binomial model with batch as a factor (DESeq2, as TRADE) | the field's standard for fold changes; K562 and RPE1 cannot follow it |
| S7 | controls taken only from the same batches as each perturbation (HepG2, Jurkat, HCT116) | batch-matched controls |
| S8 | K562 chromatin from ENCFF080DPJ instead of ENCFF616PUW | check 3.5 (already declared) |

For each filter (rules 3–5, S1–S3), the share of cells removed is reported
per perturbation, not only overall. A filter that removes far more cells from
some perturbations than others is removing biology (for example knockdowns
that raise mitochondrial transcription), and this is reported.

## The four lines already analysed

Rule 8 also applies to K562, RPE1, HepG2 and Jurkat, so every earlier
four-line number (`docs/four-line-results.md`, `docs/report.md`) is
recomputed under it. Old and new numbers are reported side by side, and any
conclusion that changes is stated.

## What is not done, and why

- **Removing cells that escaped knockdown** (Mixscape and similar). It was
  built for knockouts; CRISPRi knockdown is graded, and choosing cells
  because they look perturbed inflates the effect being measured. None of
  the source labs did it.
- **Regressing out cell cycle.** It would erase the response of cell-cycle
  genes. Phase composition per guide pair is reported instead.
- **Separating fixation from the other differences.** HCT116 differs from
  the other lines in fixation, chemistry (5′), Cell Ranger version,
  reference, loading density and guide rule at once. No rule here can
  separate them, and every HCT116 result carries that caveat.

## If something fails

Any rule that cannot be applied as written (a column missing, a step that
gives no profiles) **stops** the run. The rule is then amended in this file,
in a dated section below, before the run continues.

## Amendment 1 (8 December 2026): nothing is deleted

Written before any rule above was applied to the HCT116 cells. Reason: what
a filter removes is often called noise without being looked at, and some of
it later turns out to be biology (much of the non-coding genome was long
treated that way). So every rule above now **marks** cells, genes and
perturbations instead of deleting them, and what is set aside is analysed
in its own right. The primary results are unchanged in definition: they
still use the cells, genes and perturbations that pass.

**Cells.** Every one of the 3,409,169 cells is kept in a per-cell table, with
one column per rule (3, 4, the UMI ceiling of rule 5, S1, S2, S4) saying
whether it passes. Two pseudobulks are built per guide pair: the cells that
pass the primary rules ("kept") and the cells that do not ("set aside").
Their sum is the unfiltered profile. For the set-aside cells:

- per perturbation, the share set aside by each rule is reported (as
  already required above), and perturbations more than 5 median absolute
  deviations above the median share are listed by name;
- for each perturbation with at least 25 set-aside cells, its set-aside
  response (against set-aside non-targeting cells of the same rule) is
  correlated with its kept response, over expressed genes with the target
  masked. The same is done for non-targeting guide pairs, which gives the
  correlation expected from noise. If the perturbations' median clearly
  exceeds that null, the set-aside cells carry the perturbation's biology
  (for example, a knockdown that stresses cells), and this is reported
  together with which perturbations drive it.

**Genes.** All 38,606 genes of the release are kept in every HCT116 file,
labelled with their GENCODE v44 type. The expression cut (control mean above
0.5 UMI per cell) selects a labelled subset; it deletes nothing. Analyses
across lines still use the genes all lines share (rule 1). HCT116 responses
are also reported on all genes, with non-coding genes (lncRNA and other
non-coding types) reported separately.

**Perturbations.** All 18,293 targeted genes (20,845 guide pairs, minus
non-targeting) are summed, not only the targets the other four lines share.
(The first HCT116 pseudobulk summed only those.) Perturbations that fail
rule 10 (25 cells, less than 50% of the target left) are kept and marked,
and the weak-knockdown set is described: whether its targets are expressed
at all, and whether it responds.

**Clarification of rule 5.** "Median absolute deviation" is the raw MAD, not
scaled by 1.4826, as in the project's other MAD rules
(`scripts/audit_hct116.py`). "Counts per 10,000 UMI" for a set of cells is
the mean of each cell's own value. The doublet test uses the cells that pass
rules 3 and 4, since it decides whether the ceiling is added to them.

**What cannot be kept, because it was removed before the data reached
here:**

- cells without exactly the two expected guides: Orion released only cells
  that pass its guide filter (all 3,409,169 have `pass_guide_filter` = 1
  and two guides). Recovering them would need the raw reads;
- most genes of the other four lines: the published files hold 8,563
  (K562), 8,749 (RPE1), 9,624 (HepG2) and 8,882 (Jurkat) genes, of which
  214 to 339 are lncRNAs, against 18,551 lncRNAs in HCT116's release. The
  source labs kept only genes above an expression cut. Recovering them
  would need their full count matrices, a separate download that is not
  made without asking.
