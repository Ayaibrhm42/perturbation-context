# Prediction: does K562's own CRISPRi growth screen match its Perturb-seq?

Written 4 December 2026, **before the growth-screen data has been downloaded
or seen**. The commit that adds this file fixes the question, the analysis
and the reading rules. Anything changed afterwards is reported as a change.

## Where this comes from

In the four-line run, a line's own DepMap essentiality, minus the average
over all DepMap lines, matches how strongly its Perturb-seq cells respond
only for RPE1 (Spearman −0.26). For K562 there is no match (−0.01, 95%
interval −0.05 to +0.04) (`docs/four-line-results.md`, "DepMap profiles").

That leaves two explanations for K562:

- **A. The source.** DepMap's K562 is a different stock, screened with Cas9
  cutting. Essentiality measured in the Perturb-seq cells themselves, by the
  same CRISPRi method, would match.
- **B. The line.** In K562, a gene being more or less essential than average
  does not show up as a bigger or smaller transcriptional response, whoever
  measures it.

Replogle et al. 2022 ran a CRISPRi growth screen in the same dCas9-KRAB K562
line as their Perturb-seq (checked in the full text, PMC9380471). That growth
phenotype (gamma) tells A from B. This cannot be done for RPE1: Replogle's
RPE1 growth screen used a different engineered RPE1 line.

## Data

The K562 gene-level growth phenotype (gamma) from Replogle et al. 2022's
supplementary tables. The tables are fetched through the Europe PMC
supplementary-files API for PMC9380471 and checked against the MD5 sums that
PMC publishes. Only the table holding K562 gamma is kept.

- If the table gives gamma per guide only, a gene's value is the mean over
  its guides.
- Genes are matched to Perturb-seq targets by HGNC symbol, with the same
  rule as the programs analysis (approved symbol first, then an unambiguous
  previous symbol).
- Gamma is used as published. Negative means a gene's loss slows growth,
  the same direction as Chronos.

Before the main test, one reading check, not a test: the raw Spearman
between gamma and K562 response size should be clearly negative. Replogle
report −0.51 for their own response measure. If it is near zero or
positive, the table has been misread. That is fixed before going on, and
the fix is reported.

## The analysis

- **Response size:** exactly as in `scripts/check_depmap_profiles.py`.
  Mean squared delta over expressed genes, own target excluded, minus the
  noise expected for the cell count. Main version, one row per target.
- **All-line average:** DepMap 24Q4 Chronos, mean over all lines. This is
  unchanged from the earlier check.

A single growth screen has no all-line average of its own, and gamma and
Chronos are on different scales. So the line-specific part is taken out with
a **partial Spearman** instead of a difference. Rank the three variables,
regress the response-size ranks and the essentiality ranks each on the
all-line ranks, and correlate the two sets of residuals.

| statistic | essentiality | genes |
|---|---|---|
| **P_growth** (primary) | Replogle K562 gamma | K562 targets with gamma and DepMap |
| P_depmap | DepMap K562 Chronos | the same genes |
| P_rpe1 (positive control) | DepMap RPE1 (5 RPE1-ss clones) | RPE1 targets in DepMap |

Uncertainty: 2,000 bootstrap resamples of perturbations, seed 0, giving 95%
percentile intervals. P_growth and P_depmap are computed on the same
resamples, so their difference is paired.

## Reading rules

0. **Positive control.** P_rpe1's interval must lie below zero. If it does
   not, the partial-correlation method is not picking up the effect already
   seen with residuals, and the test is reported as uninformative.
1. **A is supported** if P_growth's interval lies below zero *and* the
   paired difference P_growth − P_depmap lies below zero. K562's own
   CRISPRi screen matches its Perturb-seq where DepMap's K562 does not.
2. **B is supported** if P_growth's interval includes zero or lies above it.
   Even same-stock, same-method essentiality adds nothing beyond the
   all-line average in K562.
3. **Partial** if P_growth's interval lies below zero but the difference
   from P_depmap includes zero.

P_growth is also put next to P_rpe1 for size. That comparison is
descriptive, with no rule.

## What this can and cannot show

- If A holds, it cannot say whether the stock or the method (CRISPRi vs
  Cas9) is what matters. Both differ between DepMap and the Perturb-seq.
- Replogle chose the K562 Perturb-seq targets partly from earlier CRISPRi
  growth screens, so gamma's range among them is narrow. That works against
  finding a match, not for it.
- The K562 responses themselves have been analysed many times in this
  project. What is new here is the predictor, gamma, which has never been
  looked at. So this is a pre-registered test of a new predictor on
  familiar responses, not a test on fresh data.
- A small effect can still clear zero: with about 1,800 genes, intervals are
  about ±0.05 wide.

Reproduce with `python scripts/check_same_stock.py` once it exists. The
result goes in `docs/four-line-results.md` and `docs/report.md`.

## Amendment 1: data source (4 December 2026, before any growth data was seen)

Replogle et al. 2022 do not publish their growth phenotypes as a file. Both
of the paper's supplementary tables were downloaded and checked against
PMC's MD5s. Table S1 (supplementary file 11) is the guide library and
Table S2 (file 12) is Perturb-seq summary statistics. Neither holds gamma.
Neither does the figshare record (Perturb-seq AnnData files only). The
paper's data site (gwps.wi.mit.edu) is an interactive app with no file to
download.

**Change:** gamma now comes from Horlbeck et al. 2016 (eLife 5:e19760,
doi:10.7554/eLife.19760, CC BY 4.0), supplementary file 8: gene-level
growth phenotypes from the genome-wide hCRISPRi-v2 screen in K562.

- **Same as before:** the same lab, the same method (CRISPRi), and the same
  engineered line. Horlbeck's methods say their K562 dCas9-KRAB cells "were
  obtained from" Gilbert et al. 2014. Replogle's K562 Perturb-seq used that
  line too (checked in PMC9380471).
- **Different:** a different time, a few years earlier, so there was
  passaging in between. It is the same line, but not the very same flask of
  cells.
- **Agreement:** Replogle compared their own dual-guide K562 gammas with
  Horlbeck's and found r = 0.85 over 9,386 genes (Figure S1B legend).
- **What it can still tell apart:** this source still differs from DepMap's
  K562 in both stock lineage and method. So the reading rules, analysis and
  statistics are unchanged. Wherever the file above says "Replogle K562
  gamma", read "Horlbeck 2016 K562 CRISPRi gamma".

Gene-level gamma is taken as published (Horlbeck's per-gene phenotype,
which averages the strongest guides). If the table gives several values per
gene, for different transcription start sites, the value for the start site
with the strongest knockdown phenotype is used. If that cannot be
identified, the mean over start sites is used. The column chosen is recorded
in `scripts/check_same_stock.py` before any correlation is run.

## Follow-up (exploratory; rule written before running)

The main test supported A (result in `docs/four-line-results.md`). One
alternative it does not rule out: Horlbeck's library and Replogle's share
guide designs. A gene knocked down well could show both a stronger growth
phenotype and a bigger transcriptional response, whatever K562's biology.

**Check:** repeat P_growth, now controlling for both the all-line average
and knockdown strength. Knockdown strength is the fraction of the target's
own mRNA left in the Perturb-seq profile, expm1(perturbed) / expm1(control
mean) at the target gene, so it comes from the same data. It is computed
only where the target is expressed above the expression cut. Same
bootstrap.

**Reading rule:**

- *Knockdown does not explain it* if the interval stays below zero and the
  value keeps at least half its size (−0.265 or stronger).
- *Knockdown explains it* if the interval includes zero.
- *Partly* if neither of the above holds.

## Second follow-up (exploratory; rule written before running): is it K562-specific?

If Horlbeck's K562 gamma predicts response size just as well in the *other*
lines, the match is not about K562's own biology. It would instead mean that
a CRISPRi growth screen measures general essentiality better than DepMap's
average does.

**Check:** the same partial Spearman, of each other line's response size
with *K562* gamma, controlling for the all-line average. This is run on
RPE1, HepG2 and Jurkat, each on its own screen, with the same bootstrap.

**Reading rule, per line**, against P_growth = −0.531:

- *K562-specific* if the value is weaker than −0.133 (under a quarter of
  P_growth).
- *Largely general* if the value is −0.265 or stronger (at least half).
- *Mixed* otherwise.
