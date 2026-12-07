# Match source filters, then equalise depth

The right QC for this five-line comparison does two jobs. It copies what the source authors did to the four lines the project cannot reprocess. It then adds only the extra protection that HCT116's unusual design needs.

Replogle (K562, RPE1) and Nadig (HepG2, Jurkat) applied the same light, hand-tuned recipe:
- Cell Ranger 4.0.0 cell calling.
- Poisson–Gaussian guide calls, keeping cells with a single guide or two guides against the same gene.
- A minimum UMI count (1,750–3,000).
- A maximum mitochondrial fraction (11–20%), chosen by eye.

They applied nothing else: no transcriptome-based doublet scoring, no ambient correction, no per-cell knockdown filter. X-Atlas/Orion released HCT116 with only cell calling and its two-guide filter, so the project has to add a UMI floor and a mito ceiling itself. At Replogle-like levels these remove under 0.5% of cells.

The bigger issues lie elsewhere:
- **Doublets and ambient RNA.** HCT116 was superloaded (about 90,700 aligned barcodes per GEM group, against Nadig's target of about 15,000). Doublets whose partner has no detected guide pass the guide filter. Together with ambient RNA, they are a plausible cause of HCT116's weak knockdowns: 32.5% of the target left, against 10–17% in the other lines.
- **Depth.** The current delta takes log1p of raw-UMI means, and that shrinks effects more in shallower data. A true 50% knockdown measured at 0.5 UMI/cell reads as only 26% of its true log fold change. Depth must be equalised before lines are compared.

General guides (sc-best-practices, OSCA) prefer adaptive per-batch MAD thresholds and per-capture doublet detection. Here they belong in sensitivity analyses: applied to HCT116 alone, they would make it the odd one out. Fixation cannot be separated from five other technical differences that come with HCT116.

**How to read this report.** A statement without a tag has a citation and reports what that source says. **[Inference]** marks reasoning by the research team or this report. **[Unverified]** marks content recalled from memory or taken from search snippets and not checked against the source text. **[Local check]** marks computations on the project's own copies of the released files.

## Authorities agree on three covariates but not on 3 or 5 MADs

Every major guide filters cells on the same three numbers: total UMIs, genes detected and mitochondrial fraction. Every major guide also prefers thresholds set from the data over fixed cut-offs. They part ways on how strict to be.

**OSCA/scuttle** flags cells **more than 3 MADs** from the median, only in the "bad" direction: low on log library size and log genes detected, high on raw mito %. It recommends removing flagged cells by default. It states its key assumption: QC metrics must be "independent of the biological state of each cell" ([Amezquita et al. 2020, Nat Methods; OSCA.basic QC chapter](https://bioconductor.org/books/3.22/OSCA.basic/quality-control.html)).

**sc-best-practices** is deliberately permissive. It uses **5 MADs, two-sided**, on log1p counts, log1p genes and the share of counts in the top 20 genes. It flags mito only when a cell exceeds **both 3 MADs and a fixed 8%**. It warns that this mito rule "is not universal" across tissues, and that you should plot every threshold before applying it ([Heumos et al. 2023, Nat Rev Genet, doi:10.1038/s41576-023-00586-w; QC chapter](https://www.sc-best-practices.org/preprocessing-visualization/quality-control/)). The MAD approach traces to pipeComp ([Germain, Sonrel & Robinson 2020, Genome Biol, doi:10.1186/s13059-020-02136-7](https://doi.org/10.1186/s13059-020-02136-7)).

Two further positions are **[Unverified]** because the pages could not be re-read:
- Luecken & Theis say to judge the covariates jointly, to stay permissive, and to set thresholds per sample when the samples' distributions differ ([Luecken & Theis 2019, Mol Syst Biol, doi:10.15252/msb.20188746](https://doi.org/10.15252/msb.20188746)).
- OSCA's "QC redux" chapter computes MAD thresholds per batch. Its `subset=` argument lets a uniformly bad batch be judged against the good batches rather than against itself ([OSCA.advanced](https://bioconductor.org/books/release/OSCA.advanced/quality-control-redux.html)).

**EMBL-EBI's Single Cell Expression Atlas** sits at the loose end. Its droplet pipeline uses a fixed count floor above 750, a **35% mito ceiling**, and Scrublet doublet pre-filtering ([scxa-workflows README](https://github.com/ebi-gene-expression-group/scxa-workflows)). **[Inference]** These are atlas-wide safety floors, not tuned values.

On mito, miQC argues that fixed cut-offs depend on "the type of scRNA-seq technology used, or the protocol specific decisions" and proposes a mixture model of mito % against genes detected ([Hippen et al. 2021, PLoS Comput Biol, PMC8415599](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8415599/)).

The guides agree more firmly on two points:
- **Doublet detection runs per capture.** "Doublet detection methods should not be run on aggregated scRNA-seq data representing multiple batches" ([sc-best-practices](https://www.sc-best-practices.org/preprocessing-visualization/quality-control/)). scDblFinder, the recommended tool, takes a `samples=` argument and should run upstream of stringent QC. Its default rate is about 0.8% per 1,000 cells for standard 10x data, or 0.4% for the high-throughput kit ([scDblFinder vignette](https://bioconductor.org/packages/release/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html)).
- **Ambient correction is optional and also per sample.** SoupX and CellBender need the raw matrix with empty droplets; DecontX can run on cells alone. Background noise makes up 3–35% of UMIs per cell. Removing it helps marker detection but can distort fine structure ([Janssen et al. 2023, Genome Biol, doi:10.1186/s13059-023-02978-x](https://doi.org/10.1186/s13059-023-02978-x)).

**[Inference]** For a CRISPRi screen, OSCA's independence assumption fails for some perturbations. Knockdown of ribosomal, OXPHOS or transcription genes shifts UMI totals or mito % for biological reasons. Any adaptive filter should therefore be audited for per-perturbation removal rates.

## Four lines were filtered by eye; HCT116 was not filtered at all

The project inherits four lines already processed in one tradition and one line processed in another. The table sets out what each source did, as stated in its methods, followed by local file checks.

| | K562, RPE1 (Replogle 2022) | HepG2, Jurkat (Nadig 2025) | HCT116 (Orion 2025) |
|---|---|---|---|
| Pipeline / reference | Cell Ranger 4.0.0, GRCh38 2020-A | Cell Ranger 4.0.0, GRCh38 2020-A | Cell Ranger 8.0.1, GRCh38 2024-A |
| Guide calling | Poisson–Gaussian mixture per guide, fit 100× | Same ("as previously described") | Two-component GMM per sgRNA on data pooled across all GEM groups; floor of 3 UMIs |
| Cells kept | Single guide **or** two guides against the same gene | Same | Only the expected two-guide pair; ~1.29M single-sgRNA cells excluded |
| UMI floor | ≥3,000 **gemgroup-adjusted** UMIs (2,000 in the genome-wide screen) | >3,000 (HepG2), >1,750 (Jurkat) | **None** in the release |
| Mito ceiling | <20% K562-essential, <11% RPE1 | <18% HepG2, <14% Jurkat | **None** in the release |
| Doublets | Guide multiplets only | Guide multiplets only; FACS singlets (HepG2) | Guide filter only; viability and dCas9/sgRNA FACS sort |
| Released form used here | `raw_bulk`: per-guide-pair profiles | Single-cell h5ad (scPerturb, unfiltered by scPerturb) | Single-cell raw counts, 109 GEM groups |

Sources: [Replogle et al. 2022, Cell, doi:10.1016/j.cell.2022.05.013 (STAR Methods via PMC9380471)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9380471/); [Nadig et al. 2025, Nat Genet, doi:10.1038/s41588-025-02169-3 (PMC13063516)](https://pmc.ncbi.nlm.nih.gov/articles/PMC13063516/); [Huang et al. 2025, bioRxiv, doi:10.1101/2025.06.11.659105](https://doi.org/10.1101/2025.06.11.659105).

**Replogle** set the thresholds "by plotting adjusted UMI content vs. mitochondrial RNA content and manually setting thresholds that removed the low-quality cells". The UMI floor applies to counts rescaled per gemgroup so that **core-control** cells have equal mean UMI across gemgroups ([Replogle 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9380471/)). The methods describe no UMI cap, gene-count filter or doublet score. Cells "bearing sgRNAs targeting different genes" were excluded as products of recombination or doublet encapsulation. Core controls are the non-targeting sgRNAs that remain after Anderson–Darling tests between control guides, keeping those with fewer than 30 average DE genes in the essential screens. The figshare release describes `raw_bulk` only as "raw, pseudo-bulk expression data" for genes above 0.01 UMI/cell ([figshare, doi:10.25452/figshare.plus.20029387.v1](https://doi.org/10.25452/figshare.plus.20029387.v1)).

**[Local check]** The K562 and RPE1 `raw_bulk` rows hold non-integer values. Their row sums have medians of about 14,159 and 13,325, which identifies each row as the per-cell mean of raw UMIs. About 9% of guide-assigned cells failed the UMI and mito filters (`num_cells_filtered/num_cells_unfiltered` = 0.912 and 0.908). **[Inference]** Row sums exceed `UMI_count_unfiltered` by about 5% even though genes below 0.01 UMI/cell were dropped. That points to the means being taken over cells that passed QC, but neither source documents it.

**Nadig** used the same recipe and reports the cost: it removed 7,408 Jurkat and 15,952 HepG2 cells, leaving 262,956 and 145,473 ([Nadig 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC13063516/)). The paper does not say whether its UMI floor used gemgroup-adjusted counts. scPerturb loaded the GEO files, renamed columns, added QC metrics and **filtered nothing**. Its own ≥1,000-UMI filter applies only to its E-distance analysis ([Peidli et al. 2024, Nat Methods, PMC12220817](https://pmc.ncbi.nlm.nih.gov/articles/PMC12220817/); [processing notebook](https://github.com/sanderlab/scPerturb/blob/master/dataset_processing/notebooks/NadigOConner2024.ipynb)). **[Local check]** The scPerturb files match Nadig's retained counts exactly. Their minimum `UMI_count` is 3,001 (HepG2) and 1,751 (Jurkat), and their maximum `percent_mito` sits just under 18% and 14%. Perturbations with only 1–2 cells remain in the files.

**Orion** mentions "initial quality filtering of cells based on total counts, mitochondrial gene UMI percentage, gene counts, and guide detection" only for one analysis, and gives **no thresholds anywhere** ([Huang 2025](https://doi.org/10.1101/2025.06.11.659105); [Hugging Face card](https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion)). **[Local check]** The release contains 3,409,169 cells, exactly Table 1's two-guide count, spread over 109 GEM groups with a median of 32,333 cells each. UMIs run from 527 to 228,109 (median 17,292). Mito % has a median of 3.56%, a 99th percentile of 11.45%, and a maximum of 75.9%. Table 1 reports a median of 19,416 UMIs; the cause of that gap is unexplained.

**[Local check]** The table below shows what candidate filters would remove from HCT116 when applied per GEM group.

| Rule | Threshold (median across GEM groups) | Cells removed |
|---|---|---|
| UMI < 3,000 (Replogle/HepG2 level) | 3,000 | 0.02% |
| UMI, 5 MAD low on log1p (sc-best-practices) | ~2,780 | 0.04% |
| UMI, 3 MAD low on log (OSCA) | ~5,830 | 0.63% |
| Mito ≥ 18% / ≥ 14% / ≥ 11% | fixed | 0.11% / 0.42% / 1.17% |
| Mito, 5 MAD and > 8% (sc-best-practices) | ~9.8% | 1.40% |
| Mito, 3 MAD high (OSCA) | ~7.3% | 4.36% |
| UMI, 3 MAD high on log | ~52,600 (≈3× median) | 0.35% |
| UMI > 2× GEM-group median | per group | 4.21% |

**[Inference]** Every rule that mirrors the source datasets removes less than half a percent of cells. Only OSCA-style mito filtering bites, at about 4%. That would make HCT116 noticeably stricter than its siblings, and could selectively deplete perturbations that raise mito transcription. The project's batch audit already flagged several GEM groups: batch 96 at about twice the median UMI (34,725), batches 18 and 66 with high mito, and batches 7, 8, 54 and 89 whose control profiles are outliers (project file `docs/data-quality.md`, checks 1.6 and 1.10).

## Superloading makes doublets and ambient RNA HCT116's real QC problem

The guide-calling rules differ more than the cell filters do. Orion fits one GMM per sgRNA across all GEM groups with a floor of 3 UMIs, and keeps only cells carrying the expected pair. Replogle and Nadig keep single-guide cells too ([Huang 2025](https://doi.org/10.1101/2025.06.11.659105); [Replogle 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9380471/)). Ambient guide RNA is a recognised failure mode for threshold calling ([CLEANSER, Cell Genomics 2025, PMC11872138](https://pmc.ncbi.nlm.nih.gov/articles/PMC11872138)).

**[Inference]** The HCT116 release contains no single-guide cells, so the project cannot match the other lines on this point. The direction of the mismatch is informative. Single-guide cells should carry weaker knockdown, so excluding them ought to make HCT116's knockdowns *stronger*. They are weaker instead. The guide rule therefore cannot explain HCT116's 32.5% residual target level, and other causes have to be found.

Doublets are the leading candidate. Orion loaded up to about 100,000 cells per channel. Table 1 implies **9.89M aligned barcodes over 109 GEM groups, about 90,700 per group**. Nadig aimed for about 15,000 per GEM group before filtering ([Nadig 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC13063516/)). 10x markets GEM-X as having a "2x lower multiplet rate" than Next GEM ([10x](https://10xgenomics.com/products/chromium-compare)). The exact GEM-X 5′ v3 multiplet table (CG000733) was not retrieved. **[Unverified]** It is about 0.4% per 1,000 cells.

**[Inference]** The two-guide filter removes doublets in which both partners carry different detected guides. It keeps doublets in which one partner's guide went undetected. With per-cell guide detection probability p, roughly 2p(1−p)/[p² + 2p(1−p)] of guide-detected doublets look like singlets: about 18% at p = 0.9 and 33% at p = 0.8. Each surviving doublet blends an unperturbed or differently perturbed transcriptome into the guide pair's profile. That raises the residual target level and dilutes the response, which is exactly HCT116's symptom.

Under the current raw-UMI mean, a doublet also gets about twice the weight of a singlet. **[Local check]** 4.2% of HCT116 cells exceed twice their GEM group's median UMI. **[Inference]** That is only modestly above what a log-normal singlet distribution would give, and the tail cannot be separated from G2/M cells, which carry about twice the RNA. scDblFinder and Scrublet also do poorly in a monoculture, where all partners look alike. So treat their scores as a ranking, not ground truth. Cells with two distinct guide pairs can serve as `knownDoublets=` to calibrate scDblFinder per GEM group ([scDblFinder vignette](https://bioconductor.org/packages/release/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html)).

**[Inference]** Ambient RNA acts the same way. When controls come from the same GEM groups, the ambient profile is a shared additive term. It mostly attenuates fold changes toward zero rather than creating false positives. Its one sharp effect is on the knockdown target itself: ambient transcripts from other cells set a floor on measured knockdown. SoupX and CellBender cannot run because Orion released only called cells, with no empty droplets. DecontX could run, but neither source lab corrected for ambient RNA. The practical step is a diagnostic rather than a correction. The project's raw files were deleted after streaming, so any per-cell analysis requires re-streaming the 46.6 GB release.

## Keep cells, filter perturbations, and test against an empirical null

**Knockdown filtering.** The source papers filter perturbations, not cells, and only for specific analyses. Replogle's "strong perturbation" set required at least 25 cells that passed QC and "an on-target knockdown, if measured, of at least 30%" or an undetected target. Its mitochondrial-stress analysis demanded 60%. Its Mann–Whitney DE dropped perturbations with fewer than 10 cells ([Replogle 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9380471/)). Orion's strong set used the same 25 cells and 30% knockdown ([Huang 2025](https://doi.org/10.1101/2025.06.11.659105)). Nadig describes no knockdown filter for its TRADE analyses ([Nadig 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC13063516/)). A 2026 reanalysis of Replogle used 50% as its own choice ([arXiv 2603.25838](https://arxiv.org/pdf/2603.25838)), matching the project's existing rule that a profile must leave less than 50% of its target. That rule drops 19% of HCT116 profiles, against 8–13% in the other lines (`docs/data-quality.md`).

**Per-cell escapee removal.** Mixscape (Papalexi et al. 2021, Nat Genet, doi:10.1038/s41588-021-00778-2) was built for knockout. It fits a two-class perturbed/non-perturbed mixture on a local perturbation signature. pertpy cautions that it makes strong assumptions ([pertpy tutorial](https://pertpy.readthedocs.io/en/stable/tutorials/notebooks/mixscape.html)), and CRISPRi knockdown is graded rather than binary ([ContrastiveVI+, arXiv 2411.08072](https://arxiv.org/pdf/2411.08072)). A single-author preprint argues that escapers dilute responses more for essential targets and in later screens. It recommends comparing responses "on knocked-down cells or corrected for the escape fraction" ([Huang 2026, arXiv:2610.35508, not peer reviewed](https://arxiv.org/abs/2610.35508)). Against that, Nadig found that between-gene differences in impact are not mainly driven by knockdown efficiency ([TRADE preprint, PMC11244993](https://pmc.ncbi.nlm.nih.gov/articles/PMC11244993/)). **[Inference]** Selecting cells because they look perturbed inflates effects circularly. No source lab removed escapers, so removal belongs in sensitivity analyses only, with the target gene excluded from any selection signature.

**Effect tests.** Replogle used a permutation energy test against 5,000 subsampled control cells in a 20-PC space. Its `energy_test_p_value` column ships with the K562 and RPE1 files ([Replogle 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9380471/)). TRADE fits per-GEM-group summed pseudobulks with DESeq2, treating batch as a fixed effect. Its "transcriptome-wide impact" is more reproducible across screens than DEG counts (R² 59.7% vs 28.4%), and non-targeting controls show minimal impact ([PMC11244993](https://pmc.ncbi.nlm.nih.gov/articles/PMC11244993/)). E-distances are comparable only within one embedding ([Peidli 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC12220817/)).

**Controls.** Replogle prunes aberrant non-targeting guides into a core set; 97 of 109 K562 non-targeting rows and 113 of 130 RPE1 rows are flagged core (**[Local check]**). Nadig and Orion define no core set. Systema shows that perturbed and control cells differ systematically through selection and confounders, for example cell cycle and stress. Re-referencing deltas to the mean perturbation centroid removes much of the apparent signal ([Viñas Torné et al. 2025, Nat Biotechnol, doi:10.1038/s41587-025-02777-8](https://doi.org/10.1038/s41587-025-02777-8)).

**Cell cycle.** No source sets a standard correction for Perturb-seq pseudobulk. **[Inference]** Regressing cell cycle out would erase the phenotype of cell-cycle regulators. Report phase composition per guide pair instead.

## The log1p-of-means delta shrinks effects in shallow lines

For statistical DE the field standard is summed raw counts per replicate or batch unit, analysed with DESeq2/edgeR size factors in a negative-binomial GLM. Pseudobulk beats single-cell methods because it respects variation between replicates ([Squair et al. 2021, Nat Commun, doi:10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2); [Crowell et al. 2020, Nat Commun, doi:10.1038/s41467-020-19894-4](https://doi.org/10.1038/s41467-020-19894-4)). Whether mean or sum aggregation is better remains open. Murphy & Skene found the mean performed better, but attribute this to a normalisation step missing from their simulation ([Murphy & Skene 2022, Nat Commun, doi:10.1038/s41467-022-35519-4](https://doi.org/10.1038/s41467-022-35519-4); [sc-best-practices DE](https://www.sc-best-practices.org/conditions/differential-gene-expression/)). Nadig applied exactly this sum-plus-DESeq2 approach to all four existing lines ([PMC11244993](https://pmc.ncbi.nlm.nih.gov/articles/PMC11244993/)).

The pseudocount is the problem for cross-depth comparison. The shifted log only stabilises variance on a common count scale, and its pseudocount implies an overdispersion ([Ahlmann-Eltze & Huber 2023, Nat Methods, doi:10.1038/s41592-023-01814-1](https://doi.org/10.1038/s41592-023-01814-1)). **[Unverified]** Lun shows that log transforms of normalised counts create spurious differences when coverage differs, and proposes a larger pseudocount or downsampling ([Lun 2018, bioRxiv, doi:10.1101/404962](https://doi.org/10.1101/404962)).

**[Inference]** For a true fold change r at control mean m, the current delta equals ln((r·m + 1)/(m + 1)). This shrinks toward zero as m falls:
- A 50% knockdown at m = 0.5 reads −0.18, which is 26% of the true −0.69.
- The same knockdown at m = 0.8, in data about 1.6× deeper, reads −0.25, which is 36%.

The "control mean > 0.5 UMI/cell" filter is depth-dependent too, so deeper lines keep more genes, and different ones.

Library-size normalisation removes genuine changes in total RNA. Replogle normalised on purpose and reported total RNA content as a separate phenotype, z-scored against control cells in the same gemgroup. Loss of transcription machinery lowered total RNA, while loss of S-phase and mitosis regulators raised it ([Replogle 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9380471/)). **[Inference]** The raw-mean delta keeps those changes, along with the GEM-group depth imbalance and doublet weighting. A shared all-genes offset can therefore drive correlations between perturbations and between lines.

**[Inference]** The binding constraint is that K562 and RPE1 exist here only as pooled per-guide-pair means. They have no GEM-group split, so the DESeq2/TRADE route and GEM-group-matched controls are possible only for HepG2, Jurkat and HCT116. Scaling each line's means by a common factor, chosen so that control total UMIs match, is the expectation-equivalent of binomial thinning. It equalises the pseudocount's bias across lines without discarding data. Noise still differs between lines.

## Fixation is one of six confounds that travel with HCT116

Evidence on fixed versus fresh cells is thin. Mito thresholds depend on the preservation protocol ([miQC, PMC8415599](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8415599/)). **[Unverified, search snippets]** Live and fixed HCT116 and HepG2 correlate at R² > 0.7 ([BMC Genomics 2021, s12864-021-07744-6](https://link.springer.com/10.1186/s12864-021-07744-6)). Methanol fixation raised ambient background in one droplet comparison ([Sci Rep 2019, s41598-019-46932-z](https://www.nature.com/articles/s41598-019-46932-z.pdf)). FiCS uses DSP fixation ([Twist summary](https://twistbioscience.com/resources/publication/x-atlasorion-genome-wide-perturb-seq-datasets-scalable-fix-cryopreserve)). No source gives fixed-cell-specific thresholds for 10x 3′ or 5′ chemistry.

**[Inference]** HCT116's 3.56% median mito looks like a healthy fresh-cell value. Its viability pre-sort removed much of the dying population, so mito filtering matters less here. Fixation arrives together with five other changes:
- 5′ GEM-X chemistry, against 3′ in the other lines
- Cell Ranger 8.0.1 against 4.0.0 (**[Unverified]**: newer Cell Ranger counts intronic reads by default)
- GRCh38 2024-A against 2020-A
- superloading
- pooled-GMM guide calling

None of these can be separated within the data. The project's cross-line agreement check for HCT116 passed only narrowly (0.113 against a floor of 0.104; `docs/data-quality.md`).

## A numbered QC recipe for the five-line comparison

1. **Harmonise gene identity.** *What:* match genes by Ensembl ID and use the intersection of genes present in all five releases. *Why:* the files use different references (2020-A vs 2024-A) and different gene universes; Replogle and Nadig ship only genes above 0.01 UMI/cell. *Source:* [figshare](https://doi.org/10.25452/figshare.plus.20029387.v1), [Huang 2025](https://doi.org/10.1101/2025.06.11.659105). *Disagreement:* none.

2. **Keep Orion's two-guide cells and accept the mismatch.** *What:* use `pass_guide_filter` cells as released, and document that single-guide cells are absent. *Why:* the release offers no alternative, and the all-aligned cells are "to be released later". *Source:* Huang 2025. *Disagreement:* Replogle and Nadig keep single-guide cells.

3. **Apply a Replogle-style UMI floor to HCT116.** *What:* compute per-GEM-group factors that equalise mean UMI in non-targeting cells, then require at least 3,000 adjusted UMIs. *Why:* this is equivalent to the K562, RPE1 and HepG2 rule, and it removes only about 0.02% of cells. *Source:* [Replogle 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9380471/). *Disagreement:* OSCA's 3-MAD floor (about 5,830, removing 0.63%) is stricter. Run it as a sensitivity analysis.

4. **Set a fixed mito ceiling from the UMI-versus-mito plot.** *What:* inspect the plot and pick a ceiling. 14% (Jurkat's value, removing 0.42%) is a defensible default. *Why:* this mirrors how all four other lines were filtered. *Source:* Replogle 2022; Nadig 2025. *Disagreement:* per-GEM-group MAD rules cut at about 7.3% (OSCA, removing 4.4%) or about 9.8% with an 8% floor (sc-best-practices, removing 1.4%). Use them as sensitivity analyses, and report per-perturbation removal rates for every rule.

5. **Audit GEM groups.** *What:* rerun all results without batch 96 (twice the median depth), batches 18 and 66 (high mito) and batches 7, 8, 54 and 89 (control-profile outliers). *Why:* a uniformly bad batch passes its own MAD test. *Source:* OSCA redux **[Unverified]**; project check 1.6.

6. **Test for doublets with a diagnostic before filtering on them.** *What:* within each guide pair, compare the residual target level in cells above twice the GEM-group median UMI with the rest. If high-UMI cells hold more target, make an upper 3-MAD log-UMI ceiling (about 3× the median, removing 0.35%) primary. Otherwise keep it as a sensitivity analysis, alongside scDblFinder per GEM group seeded with multi-guide `knownDoublets`. *Why:* superloading leaves partner-undetected doublets in the data. *Source:* [scDblFinder](https://bioconductor.org/packages/release/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html); [sc-best-practices](https://www.sc-best-practices.org/preprocessing-visualization/quality-control/). *Disagreement:* general guides say to always run doublet detection per capture. The source labs used guide multiplets only.

7. **Do not correct ambient RNA; estimate it.** *What:* report each line's residual-target floor, for example the residual of strongly knocked-down, highly expressed targets. *Why:* empty droplets are unavailable, the other lines are uncorrected, and with same-channel controls the main effect is attenuation. *Source:* [Janssen 2023](https://doi.org/10.1186/s13059-023-02978-x). *Disagreement:* CellBender is the most precise method but cannot run here.

8. **Rebuild the HCT116 pseudobulk after filtering.** *What:* compute the per-guide-pair mean of raw UMIs over cells that passed QC, pooled across GEM groups. Store each pair's mean total UMI relative to controls as a separate total-RNA phenotype. *Why:* this matches the `raw_bulk` layout and keeps Replogle's total-RNA readout. It requires re-streaming the 46.6 GB release. *Source:* Replogle 2022.

9. **Equalise depth before taking deltas.** *What:* rescale each line's means so that its control total equals one common value, for example K562-essential's. Then compute log(mean + 1) differences with the same pseudocount everywhere, and apply the 0.5-UMI filter on that common scale, requiring a gene to pass in all five lines. *Why:* the log1p of raw means attenuates effects in proportion to depth. *Source:* [Ahlmann-Eltze & Huber 2023](https://doi.org/10.1038/s41592-023-01814-1); Lun 2018 **[Unverified]**; the scaling itself is **[Inference]**. *Disagreement:* the field standard for DE is summed counts with NB-GLM LFCs. Run that as a sensitivity analysis for HepG2, Jurkat and HCT116 ([Nadig/TRADE](https://pmc.ncbi.nlm.nih.gov/articles/PMC11244993/)).

10. **Prune controls the same way in every line.** *What:* treat non-targeting guide pairs as replicate units. Use `core_control` for K562 and RPE1. Elsewhere, drop non-targeting pairs that are outliers against the other non-targeting pairs under Replogle's Anderson–Darling procedure. Use pooled controls as primary and GEM-group-matched controls as a sensitivity analysis. *Source:* Replogle 2022; [Systema](https://doi.org/10.1038/s41587-025-02777-8).

11. **Filter perturbations, not cells.** *What:* require at least 25 cells and apply the existing rule (less than 50% of the target left) on the harmonised scale. Report attrition per line, and report 30% as an alternative cut. *Source:* Replogle 2022 and Huang 2025 use 30%; arXiv 2603.25838 uses 50%. *Disagreement:* Mixscape-style escapee removal ([Huang 2026 preprint](https://arxiv.org/abs/2610.35508)) is a sensitivity analysis only.

12. **Calibrate against an empirical null and systematic variation.** *What:* run non-targeting-versus-non-targeting pseudo-perturbations through the identical pipeline. Recompute cross-line correlations after median-centring each delta, and again after subtracting each line's mean perturbation vector. Report cell-cycle composition, and do not regress it out. *Source:* [Systema](https://doi.org/10.1038/s41587-025-02777-8); [Csendes et al. 2025, BMC Genomics, doi:10.1186/s12864-025-11600-2](https://doi.org/10.1186/s12864-025-11600-2).

**Risks.**
- It is undocumented whether `raw_bulk` averages QC-passed or all cells, and whether Nadig's UMI floor used adjusted counts.
- Fixed mito ceilings set by eye are not reproducible across analysts.
- Equalising depth fixes bias but not noise, so the shallow lines remain noisier.
- Any HCT116-only fix, such as a doublet ceiling, makes the lines less equivalent even as it improves HCT116.
- The UMI tail mixes doublets with G2/M cells, so an upper ceiling can bias proliferation knockdowns.
- No step can separate fixation from chemistry, pipeline version and superloading.

**Unverified items, to confirm before relying on them:**
- Luecken & Theis' recommendations
- OSCA's per-batch `subset=` guidance
- the GEM-X 5′ v3 multiplet rate
- Lun 2018's exact recommendation
- DSP fixation, the fixed-versus-live HCT116 correlation and the methanol-ambient finding
- Cell Ranger 8's intronic counting
- the source of the gap between Orion's Table 1 median (19,416 UMI) and the released median (17,292)

## Conclusion

The literature's tension between permissive and strict filtering barely matters here. Every source-faithful filter changes HCT116 by under half a percent. What matters is that HCT116 departs from the other lines in loading density, guide rule and depth, and that the current delta turns depth differences into apparent biology. The most useful QC work is therefore diagnostic rather than subtractive. Three checks would separate technical causes from cell-line biology in HCT116's weak knockdowns and its low agreement with the other lines: a doublet test on residual target levels, an ambient floor, and depth-equalised deltas.

A second implication concerns the four inherited lines. Because K562 and RPE1 exist only as pooled guide-pair means, the project's ceiling on rigour is set by its least flexible input. Each improvement available for HCT116, HepG2 and Jurkat (GEM-group-matched controls, NB-GLM fold changes, cell-cycle composition) should be reported as a sensitivity analysis. It should not become a primary method that only three of five lines can follow.
