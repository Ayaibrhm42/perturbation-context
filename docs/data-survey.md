# Data survey: more cell lines, and cell-level context (5 December 2026)

What exists for extending the project beyond K562, RPE1, HepG2 and Jurkat,
checked against each source's API or landing page. Nothing larger than about
1 MB was downloaded. "UNVERIFIED" marks what could not be checked.

## Why cell-level context

Every knob tried so far describes the knocked-down gene (its essentiality, its
expression, the source response). Gene-level priors such as GO, protein
sequence or structure are the same in every line, so they cannot explain why
lines respond differently. The line-specific part needs information measured
**per gene, per line**: chromatin state, copy number, mutations, expression,
protein levels.

## More CRISPRi Perturb-seq lines

| dataset | line(s) | perturbations | form | size | licence |
|---|---|---|---|---|---|
| X-Atlas/Orion (Huang et al. 2025, bioRxiv 10.1101/2025.06.11.659105) | HCT116, HEK293T | 18,903 genes (genome-wide) | raw counts, single cell | HF parquet 46.6 GB (HCT116), 79.7 GB (HEK293T) | CC BY-NC-SA 4.0 |
| Pan et al. 2026 (bioRxiv 10.64898/2026.05.16.725005) | H1 hESC | 2,975 after HKU QC | raw 10x h5 per lane | GEO GSE295214, 8.3 GB | GEO public |
| Virtual Cell Challenge 2025 | H1 hESC | 300 (81 in Replogle's essential set) | raw counts | 34 GB in three parts | not stated (UNVERIFIED) |
| Nourreddine et al. 2026 (Nat Biotechnol 10.1038/s41587-026-03199-w) | KOLF2.1J iPSC | 11,739 | h5ad; raw counts UNVERIFIED | 46.7 GB (strong only) | CC BY 4.0 |
| Feng et al. 2026 (Cell Genomics) | iPSC, 34 lines, 26 donors | 1,886 fitness genes | raw UMI CSV | 1.45 GB | licence field missing |
| Zhu et al. 2026 (Cell 10.1016/j.cell.2026.08.002) | primary CD4+ T cells | 12,748 | raw 10x h5 | 172 GB | GEO public |
| Liu et al. 2026 reprocessed set (HKU, figshare 34002315) | 12 screens: the four lines, HCT116, HEK293T, H1 ×2, iPSC ×3 | per screen | log1p-CP10k plus library size; effect files | 0.2–19.5 GB per effect file | CC BY-NC-SA 4.0 |

Not usable now: Virtual Cell Challenge 2026 (perturbed data withheld) and
X-Atlas/Pisces (announced, not released). HEK293T's median knockdown in
Orion is 51.5%, against 75.4% in HCT116.

Overlap: Arc's PIE (bioRxiv 10.64898/2026.10.02.756297) already runs
leave-one-line-out on these four lines with DepMap gene effect as an input,
plus a cross-dataset test adding X-Atlas and H1. To be cited and compared
against, not avoided.

## Cell-level context, per line

Y = available, N = not, p = partial. ENCODE counts are released GRCh38 files.

| layer (source) | K562 | RPE1 | HepG2 | Jurkat | HCT116 | H1 | HEK293T | HeLa |
|---|---|---|---|---|---|---|---|---|
| expression (DepMap 24Q4; HPA) | Y | Y (clone ss77) | Y | Y | Y | N (ENCODE RNA only) | p | Y |
| copy number, damaging mutations (DepMap) | Y | Y (clone) | Y | Y | Y | N | N | Y |
| Hi-C compartments (ENCODE) | Y | Y | Y | Y | Y | N | N | Y |
| promoter chromatin: DNase/ATAC, H3K4me3 (ENCODE) | Y | **N** | Y | Y | Y | Y | p | Y |
| H3K27ac, H3K27me3, CTCF (ENCODE) | Y | N | Y | p | Y | Y | p | Y |
| protein levels (CCLE, Nusinow 2020) | Y | N | Y | Y | Y | N | N | N |
| mRNA half-life (Saluki compilation) | Y | Y | Y | N | N | Y | Y | Y |
| growth rate (DepMap, CRISPR-inferred) | Y | Y | Y | Y | Y | N | N | N |

- DepMap has no parental RPE1, only six single-cell clones; ss48 and ss77
  are the near-diploid ones.
- Many ENCODE files carry audit warnings, a few errors. Each file's audit
  status must be checked before use.
- Published doubling times disagree two- to three-fold for the same line,
  so DepMap's inferred growth rate is preferred.
- No systematic public per-line data on cell volume, stiffness or
  metabolism was found.

## What this allows

- **HCT116 is the best fifth line**: genome-wide CRISPRi with strong
  knockdown, raw counts, and every context layer above.
- **Four layers cover all five lines** (the current four plus HCT116):
  expression, copy number, mutations and Hi-C compartments.
- Promoter chromatin covers all except RPE1, so it can be tested on the
  other four.
- H1 adds a non-cancer line, but has no DepMap data, so it fits a
  chromatin-only test.
