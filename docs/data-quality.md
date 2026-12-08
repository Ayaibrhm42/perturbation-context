# Data quality checks for the fifth line and the cell-context layers

Written 5 December 2026, **before any value in these files has been looked
at**. Only the file layouts were read (column names from the X-Atlas/Orion
README, file lists from each source's API). The commit that adds this file
fixes the checks and what happens when one fails. Results go in a section
added below, and any change to a check is reported as a change.

Each check says what it tests, the threshold, and the action if it fails:
**stop** (nothing downstream runs until it is understood and fixed),
**drop** (the item is removed and counted), or **note** (kept, reported as
a caveat).

## 1. HCT116 Perturb-seq (X-Atlas/Orion, Huang et al. 2025)

Pseudobulk is built exactly as for HepG2 and Jurkat (`pertctx.scperturb`):
the mean raw UMI count per cell, one profile per perturbation, one control
profile per non-targeting guide. Only perturbations whose target is in the
union of the four current lines' targets are kept, plus all non-targeting
cells. Each raw file is deleted after it is read; per-cell metadata for
every cell is kept.

| # | check | threshold | if it fails |
|---|---|---|---|
| 1.1 | each of the 109 files' SHA-256 matches its Hugging Face LFS record | exact | stop |
| 1.2 | counts are raw: non-negative integers | every value | stop |
| 1.3 | total cells, and cells per perturbation, agree with the paper (median of at least 140 per perturbation) | within 5% | stop |
| 1.4 | gene ids map to Ensembl through the dataset's own gene table, and are in GENCODE v44 (the base of the 10x 2024-A reference used) | at least 99% of measured genes | stop |
| 1.5 | a cell is kept only if `pass_guide_filter` is true (both guides of one pair) | rule | applied before pseudobulk |
| 1.6 | per-cell UMI totals and mitochondrial % are reported per batch; batches whose median differs from the others by more than 5 median absolute deviations are listed | 5 MAD | note, then rerun everything without them as a check |
| 1.7 | non-targeting control profiles exist, enough to measure a noise floor | at least 20 profiles of at least 50 cells | stop |
| 1.8 | how many of the four lines' targets are present | report | note |
| 1.9 | knockdown worked: the project's existing rule (target below 50% of control) is applied, and the median remaining fraction is compared with the paper's 75.4% median knockdown | within 10 points | drop failed knockdowns; stop if the median disagrees |
| 1.10 | the control profile of each batch correlates with the pooled control profile | Spearman over expressed genes; batches beyond 5 MAD listed | note |
| 1.11 | responses agree with the other lines: for shared targets, HCT116's delta correlates with each other line's about as well as those lines correlate with each other | HCT116's median pairwise correlation is not below the lowest existing pair's | stop |
| 1.12 | chemistry: Orion is fixed and cryopreserved cells (FiCS), not fresh cells as in Replogle and Nadig | report | note |

## 2. DepMap 24Q4 cell-context layers

Files: expression (log2 TPM+1), gene copy number, damaging mutations, and
the profile tables that map them to models.

| # | check | threshold | if it fails |
|---|---|---|---|
| 2.1 | size and MD5 match figshare | exact | stop |
| 2.2 | each of the five lines has a default profile in every layer; line names are matched through Model.csv, never typed as ids | all present | stop |
| 2.3 | RPE1 uses the near-diploid clones only (RPE1-ss48 and ss77, averaged), because the others carry trisomies that would distort copy number | both present | stop |
| 2.4 | identity: in each line, its DepMap baseline expression correlates with the control expression of the same line's Perturb-seq screen better than with any other line's screen | for each line | stop; this is the same kind of mismatch that broke the DepMap knob |
| 2.5 | known biology: TP53 damaging mutation in K562 and Jurkat, none in HCT116 and RPE1; ABL1 copy number raised in K562 (BCR-ABL amplification) | as stated | stop if two or more fail |
| 2.6 | gene coverage: share of the screens' expressed genes with a value in each layer | at least 90% | note |

## 3. ENCODE Hi-C compartments

| # | check | threshold | if it fails |
|---|---|---|---|
| 3.1 | size and MD5 match ENCODE; status released; GRCh38 | exact | stop |
| 3.2 | the cells were untreated and unmodified | rule | prefer another file; if none, note |
| 3.3 | ENCODE's own audit: no ERROR or NOT_COMPLIANT on the file or the matrix it came from | rule | drop the file if an alternative exists; otherwise note |
| 3.4 | the eigenvector's sign is arbitrary per chromosome; each chromosome is oriented so that higher values mean the gene-dense (A) compartment | positive correlation with gene density on every chromosome | flip; drop a chromosome that cannot be oriented |
| 3.5 | where a line has two candidate files, they agree | Spearman of gene values at least 0.8 | note, and use the one from more replicates |
| 3.6 | lines differ but are mostly alike: the correlation of gene values between lines is between 0.4 and 0.95 | per pair | note; outside the range means a likely processing problem, so stop |
| 3.7 | gene coverage: share of expressed genes with a value | at least 90% | note |

Already known before this was written, from the file records:

- **HCT116:** every ENCODE Hi-C experiment is in a RAD21 degron line (an
  inserted tag, most also treated with auxin). The only untreated one is
  ENCSR123UVP. Check 3.2 will note it, since no unmodified HCT116 exists.
- **HepG2:** the in situ Hi-C (ENCSR194SRI) is NOT_COMPLIANT, with 0% of
  reads carrying the ligation motif. An untreated intact Hi-C experiment
  (ENCSR888DEJ, micrococcal nuclease) has no audit flags. By check 3.3 it is
  used instead, and the protocol difference is noted.

## Results

### Sections 2 and 3, run 5 December 2026

`python scripts/audit_context.py`. Tables are in `results/context_audit/`.
HCT116's screen is still being streamed, so it is not yet in check 2.4.

| check | result | action |
|---|---|---|
| 2.1, 3.1 integrity | all 14 files match their published size and MD5 | pass |
| 2.2 lines present | all five lines are in all three DepMap layers | pass |
| 2.3 RPE1 clones | RPE1-ss48 and ss77 both present | pass, but see 2.5 |
| 2.4 identity | each line's DepMap expression matches its own screen best (Spearman 0.61 to 0.69, against 0.42 to 0.59 for other screens) | pass for 4 of 4 |
| 2.5 known biology | TP53 damaging in K562 and Jurkat, none in HCT116, ABL1 copy number in K562's top 0.5% of genes. **But RPE1-ss77 carries a damaging TP53 mutation**; ss48 and the other four clones do not | one failure: note, and change (below) |
| 2.6 coverage | expression 97.8%, copy number 98.9%, damaging mutations **89.6%** (1,250 genes in that file have no Entrez id) | note |
| 3.2 untreated | HCT116 only from a RAD21 degron line (inserted tag, no auxin) | note, as expected |
| 3.3 audits | HepG2 in situ Hi-C NOT_COMPLIANT | drop; the intact Hi-C files are used |
| 3.4 orientation | 0 to 5 chromosomes flipped per file; 1 dropped in RPE1 (chr4) and in each HepG2 intact file (chrX, chr22) | as designed |
| 3.5 same line | Jurkat 0.81, HepG2 intact 0.84, **K562 0.63** | K562 below 0.8: note |
| 3.6 between lines | 0.32 to 0.78; **RPE1 vs HepG2 0.32** | outside 0.4–0.95: **stop** |
| 3.7 coverage | 96% to 99.7% | pass |

**Change 1 (from check 2.5): RPE1 uses ss48 alone.** RPE1-ss77 has a
damaging TP53 mutation in DepMap, while the parental RPE1 screened by
Replogle has working p53. Averaging it in would mix a p53-mutant clone into
a p53-wild-type line. ss48 is near-diploid and has no TP53 mutation. (The
earlier DepMap knob, Section 3 of the report, averaged all five RPE1 clones,
including ss77. That is recorded here and not changed retroactively.)

**Stop (check 3.6): the published compartment tracks are not consistent
enough to use.** Compared chromosome by chromosome, the disagreement is
concentrated in a few chromosomes rather than spread evenly (K562's two
files: chr22 −0.19, chr17 0.35, against 0.6 to 0.9 elsewhere; RPE1 vs
HepG2: chr14, chr17, chr22 and chr9 near 0). The two K562 files come from
the same experiment processed by different pipeline versions (1.2.1 and
1.15.0), and the five lines' files span pipeline versions 1.2.1 to 1.15.1.
So the disagreement is at least partly processing, not biology: the
eigenvector on some chromosomes tracks something other than A/B
compartments (chromosome arms, or K562's 9;22 translocation). Using these
tracks as a cell-context layer would feed processing differences into the
model as if they were differences between lines. Not used until fixed.

### Amendment 1: recompute the compartments with one method (5 December 2026)

Written after the stop above and **before any recomputed value was seen**.
The published tracks are replaced by eigenvectors computed here, the same
way for every line, from ENCODE's own contact matrices.

**Matrices.** For each line, one GRCh38, mapping-quality-thresholded
(MAPQ ≥ 30), all-replicates `.hic` file, from the experiment chosen by
checks 3.2 and 3.3. Each is read over the network, only at 500 kb, so the
files (2 to 37 GB) are not downloaded.

| line | experiment | matrix | pipeline |
|---|---|---|---|
| K562 | ENCSR545YBD (in situ) | ENCFF616PUW | 1.15.0 |
| RPE1 | ENCSR846DUS (in situ) | ENCFF274QIY | 1.14.3 |
| HepG2 | ENCSR888DEJ (intact) | ENCFF807IRK | 1.10.0 |
| Jurkat | ENCSR763IRD (in situ) | ENCFF754PFX | 1.15.1 |
| HCT116 | ENCSR123UVP (in situ, RAD21 degron, untreated) | ENCFF750AOC | 1.2.1 |

Two more matrices are read only for check 3.5: K562 ENCFF080DPJ (same
experiment, pipeline 1.2.1) and Jurkat ENCFF716LNI (the other experiment,
ENCSR510GJG).

**Method**, per chromosome (chr1–22 and chrX):

1. intra-chromosomal contacts at 500 kb, SCALE-normalised (VC_SQRT if a
   file has no SCALE vector; which one was used is recorded);
2. bins whose total contacts are below 10% of the chromosome's median bin
   are removed;
3. observed/expected: each diagonal divided by its mean;
4. Pearson correlation between rows, then its first three principal
   components;
5. the phasing track is gene density: GENCODE v44 gene start sites per 500
   kb bin. Of the three components, the one with the largest |Spearman|
   with gene density is kept, and signed so that it is positive. This
   copes with chromosomes whose first component tracks the two arms
   rather than A/B compartments;
6. a chromosome is dropped if that largest |Spearman| is below 0.3.

A gene's value is that of the 500 kb bin holding its start site.

**Integrity.** A partial read cannot be checked against the whole file's
MD5 (check 3.1). Instead, each file's header must report the hg38 genome
and chromosome lengths equal to GENCODE v44's.

**Checks rerun on the recomputed values, with the thresholds unchanged:**
3.4 (chromosomes dropped, listed), 3.5 (K562 across pipeline versions,
Jurkat across experiments, each at least 0.8), 3.6 (between lines, 0.4 to
0.95) and 3.7 (coverage).

### Section 1 (HCT116), run 7 December 2026

`python scripts/audit_hct116.py`, after the 109 files had been streamed by
`scripts/pseudobulk_orion.py`. Tables are in `results/context_audit/hct116_*.csv`.

**What was compared against.** At first the paper's full text could not be
read (bioRxiv refuses automated access; Europe PMC has only the abstract), so
the first run compared checks 1.3 and 1.9 with the dataset card on Hugging
Face. Aya then supplied the paper (Huang et al. 2025, bioRxiv
10.1101/2025.06.11.659105), and both checks were rerun against its Table 1,
with the thresholds unchanged. The table below is that rerun. The paper
counts cells per guide pair, not per target gene, so 1.3 now counts the same
way; the per-gene count (median 150) is kept for reference.

| check | result | action |
|---|---|---|
| 1.1 integrity | 109 of 109 files match their SHA-256 | pass |
| 1.2 raw counts | 0 non-integer or negative values; 0 gene tokens out of range | pass |
| 1.3 cell numbers | 3,409,169 cells in 109 batches, exactly the paper's cells with the expected guide pair and its 109 GEM groups; median 141 cells per guide pair (paper: 141) | pass |
| 1.4 gene ids | 38,606 genes, no duplicated Ensembl id, 99.94% in GENCODE v44 | pass |
| 1.5 guide filter | every cell in the release already passes it (0 fail) | applied |
| 1.6 batches | median 17,292 UMI per cell. Batch 96 has about twice the UMI of the others (median 34,725); batches 18 and 66 have high mitochondrial % (5.5, 6.2) | note; rerun without these three as a check |
| 1.7 controls | 1,024 non-targeting guide-pair profiles, 925 of them with at least 50 cells | pass |
| 1.8 targets | 2,331 of the 2,392 four-line targets have an HCT116 profile; 2,004 are in all five lines | note |
| 1.9 knockdown | median remaining fraction 32.5% (paper: 24.6%, i.e. 75.4% knockdown); 461 of 2,455 profiles keep at least 50% of their target and are dropped | pass (within 10 points) |
| 1.10 batch controls | each batch's control profile against the pooled one: Spearman median 0.985, lowest 0.918; batches 7, 8, 54 and 89 lie beyond 5 MAD | note |
| 1.11 agreement | HCT116's median correlation with the other lines is 0.113; the lowest existing pair (K562–RPE1) is 0.104 | pass, narrowly |
| 1.12 chemistry | fixed and cryopreserved cells (FiCS); the other four lines are fresh | note |

The pseudobulk is written in Replogle's layout to
`<data_dir>/interim/orion2025_hct116/hct116_raw_bulk.h5ad`, with one profile
per guide pair (perturbations) and one per non-targeting guide pair
(controls), so every script reads HCT116 the same way as the other lines.

**What this means for later results.** HCT116's knockdowns are weaker than
the other lines'. With the same rule applied to every screen, the median
target level left is 10% to 17% in the four existing lines and 32.5% in
HCT116, and 19% of its knockdowns fail the rule, against 8% to 13%. (This
comparison was not one of the declared checks; it was run to explain 1.9.)
The gap to the paper's 24.6% is a difference of measure, not of data: the
paper takes the median over single cells, where a cell with no reads of the
target counts as a full knockdown, while this project divides a profile's
mean by the control mean. Restricting to the paper's "expressed genes"
(those making up 99% of control counts: 11,199 here, 11,181 in the paper)
leaves the median at 32.7%, so the gene set is not the cause.
A weaker knockdown gives a smaller response, so HCT116 will look less
predictable partly for a technical reason. Its agreement with the other
lines (1.11) is as low as the lowest existing pair, and only just passes. Both
are reported next to every HCT116 result, together with the fixed-cell
chemistry (1.12).

### Section 3 rerun on the recomputed compartments (7 December 2026)

`python scripts/compute_compartments.py`, then
`python scripts/check_compartments.py`. Tables are in
`results/context_audit/compartments_recomputed*.csv`.

**Deviation from Amendment 1.** The amendment said each `.hic` header's
chromosome lengths would be checked against GENCODE v44's. The GENCODE GTF
does not record chromosome lengths, so they were checked against the GRCh38
lengths in ENCODE's ENCFF347IRJ, a file already verified by MD5. All seven
headers report hg38 and match on chr1–22 and chrX.

| check | result | action |
|---|---|---|
| 3.4 orientation | every file used SCALE normalisation. The component kept was PC1 on 136 of 161 chromosomes, PC2 on 20, PC3 on 5. chr19 was dropped in RPE1, HepG2 and HCT116 (|Spearman| 0.28 to 0.29, just under 0.3); nothing else | as designed |
| 3.5 same line | Jurkat, two experiments: **0.945**. K562, one experiment through two pipeline versions: **0.606** | Jurkat pass; K562 below 0.8: note |
| 3.6 between lines | all ten pairs between 0.43 (K562–RPE1) and 0.77 (HepG2–Jurkat) | **pass; the stop is lifted** |
| 3.7 coverage | 93.8% to 99.7% of 6,640 expressed genes. The three lines without chr19 are lowest, as it is gene-dense | pass |

**The K562 disagreement (3.5).** The declared tie-break is the file from more
replicates, but both K562 files are built from the same four biological and
eleven technical replicates, so it does not decide. Both were processed here
by the same method, so the difference is in ENCODE's matrices, not in the
eigenvector step. Chromosome by chromosome (a diagnosis, not a declared
check), they agree at 0.73 to 0.95 on 16 of 23 chromosomes. The low ones are
chr9 (0.23), chr13 (0.27), chr19 (0.34), chr21 (0.34), chr3 and chr17 (0.42)
and chr14 (0.50). On chr9, chr13, chr14, chr15, chr21 and chr22 the older
file has fewer usable bins. K562 carries the 9;22 translocation with an
amplified BCR-ABL region, and chr13, 14, 15, 21 and 22 are acrocentric, so
these are the places where read filtering differs most between pipeline
versions. Jurkat, whose karyotype is far simpler, agrees at 0.945 across two
independent experiments.

ENCFF616PUW (pipeline 1.15.0, more usable bins) stays K562's matrix, as
listed in Amendment 1. Decided now, before any model is run: every result
that uses chromatin is repeated with K562's values taken from ENCFF080DPJ
instead. A conclusion that changes between the two is reported as fragile.

### HCT116 cells marked by the cleaning rules (8 December 2026)

Rules 3–5 of `docs/qc-rules.md`, under its Amendment 1 (mark, never
delete). `python scripts/qc_hct116_cells.py` writes one row per cell with a
pass/fail column per rule; `python scripts/report_hct116_qc.py` counts them
(`results/context_audit/hct116_qc.log` and `hct116_qc_*.csv`).

**Doublet test (rule 5): doublets matter, so the UMI ceiling is primary.**
On 135 guide pairs with at least 25 cells in each stratum, the target's
remaining fraction is 0.49 (median) in high-UMI cells against 0.30 in the
others: a median difference of +0.085 (rule: above 0.05), Wilcoxon
p = 0.002 (rule: below 0.01). High-UMI cells keep more of the target, as
expected if some are a perturbed cell paired with an unperturbed one whose
guides were missed. Only 135 pairs could be tested, because high-UMI cells
are few.

| rule | cells marked | share |
|---|---|---|
| 3, UMI floor (adjusted, 3,000) | 981 | 0.03% |
| 4, mitochondrial 16% | 7,220 | 0.21% |
| 5, UMI ceiling (3 MADs above batch median) | 110,013 | 3.2% |
| **primary (3, 4 and 5)** | **117,900** | **3.5%** |
| S1, OSCA | 166,758 | 4.9% |
| S2, sc-best-practices | 137,620 | 4.0% |
| S4, seven flagged batches | 160,825 | 4.7% |

The release had little low-quality material: the floor and the
mitochondrial ceiling mark a quarter of a percent between them. Nearly all
of what the primary rules set aside is the ceiling. Per batch, 1.9% to 5.9%
is set aside; per guide pair, a median of 3.3% (non-targeting pairs 3.2%).

**What is set aside is not random.** 281 guide pairs lose more than 5 MADs
above the median share. The ceiling drives it (a median 9.2% of their cells
are above it, against 3.1% for all pairs). Read without a rule written in
advance: 27.8% of these pairs target a gene essential in HCT116 (DepMap
Chronos below −0.5), against 8.6% of all pairs. The top of the list is
ribosomal, replication and cell-cycle genes (RPL27A, RPL23A, CCT7, CNOT1,
RFC2, CDC6, CCNA2). Over all pairs there is no trend (Spearman −0.01), so
this is a minority of knockdowns. Two readings are open: their cells may
truly be larger (for example, arrested before division), or doublets may be
more visible against sick cells. Which it is will be tested as Amendment 1
requires, by comparing the set-aside cells' response with the kept cells'.
Until then these cells are kept, marked, and 57 guide pairs that drop below
25 cells because of the ceiling are listed in `hct116_qc_perturbations.csv`.
