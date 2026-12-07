# JumbleCNV: Algorithmic Methods

> **Version**: JumbleCNV 0.99.0
> **Author**: Markus Mayrhofer
> **Preprint**: Mayrhofer, M. et al. "Sensitive detection of copy number alterations in samples with low circulating tumor DNA fraction." *MedRxiv* (2024). [doi:10.1101/2024.05.04.24306860](https://www.medrxiv.org/content/10.1101/2024.05.04.24306860v1)

This document describes the algorithmic methods implemented in the JumbleCNV R package for copy number analysis of short-read sequencing data. It covers the normalization pipeline, copy-number features and somatic variant integration.

---

## Table of Contents

1. [Overview](#1-overview)
2. [Read Counting and Bin Construction](#2-read-counting-and-bin-construction)
3. [Reference Panel Construction](#3-reference-panel-construction)
4. [Normalization Pipeline](#4-normalization-pipeline)
5. [Segmentation](#5-segmentation)
6. [Copy-Number Features](#6-copy-number-features)
7. [Somatic Variant Integration](#7-somatic-variant-integration)
8. [Quality Control Metrics](#8-quality-control-metrics)

---

## 1. Overview

Jumble is a copy number analysis method designed for both targeted sequencing (gene panels) and whole-genome sequencing (WGS) data. The core pipeline consists of:

1. **Counting** — Binned read counting from BAM files with fragment length stratification
2. **Reference construction** — Building a reference panel from normal samples
3. **Normalization** — one robust L1+TV fit of the reference median, a GC spline and the reference components
4. **Segmentation** — Circular Binary Segmentation (CBS), the package's own implementation of the published method
5. **Copy-number features** — measures of copy-number variability, scored by JumbleHRD across assumed tumor DNA fractions
6. **Variant integration** — somatic annotation and gene and hotspot lists

The method is implemented in R (with a small C core for segmentation) and uses Bioconductor infrastructure (GenomicRanges, Rsamtools, GenomicAlignments, VariantAnnotation). Apart from R's own base packages, no package under a GPL license is imported: counting (`count_fragment_midpoints()`), robust regression (`R/robust_lm.R`) and segmentation (`R/cbs.R`, `src/cbs.c`) are the package's own, each written from the published method or rule.

---

## 2. Read Counting and Bin Construction

### 2.1 Bin Definition

For **targeted sequencing**, bins are constructed from the input BED file:

1. Target regions are extended by 50 bp on each side; if any extended region is shorter than 200 bp, every region is extended by a further 50 bp on each side. The regions are then merged (reduced) to eliminate overlaps. A BED start is taken as a 1-based position, so a region begins one base before its BED interval. A target bin that would extend past a chromosome end stops the counting.
2. Merged regions are snapped to 200 bp bin boundaries (center-aligned) and split into fixed 200 bp bins.
3. **Background (antitarget) bins** are constructed by inverting the target regions: target regions are extended by 1 kb on each side, and the genomic gaps between them are split into 1 Mb bins (minimum 300 kb).

For **WGS**, each chromosome is tiled into fixed-size bins (default 10 kb) from its first base; the last bin ends at least one and less than two bin lengths before the chromosome end. A chromosome shorter than two bins cannot be tiled and stops the counting.

### 2.2 Fragment Length Stratification

Jumble counts reads in three fragment length categories per bin:

| Count | Fragment Length | Purpose |
|-------|----------------|---------|
| `count` | ≤1,000 bp | Primary signal (default) |
| `count_short` | ≤150 bp | Short-fragment count; normalized into `log2_short` only with `short_fragment_track = TRUE` (research option, off by default) |
| `count_medium` | ≤300 bp | Medium-fragment count; the primary signal with `exclude_long_fragments = TRUE` |

All counting uses **midpoint** mode (the fragment midpoint determines the bin), from the first-in-pair record with MAPQ ≥ 20 and an absolute template length of at most 1,000 bp for `count`. A pair is counted when its reads are mapped to the same chromosome and face each other, whatever the aligner's proper-pair flag; secondary and supplementary records are not counted, duplicate and QC-fail pairs are (`count_source = "fragment_midpoint_inward"`). Counts of kind `fragment_midpoint`, which is the kind of every counts file that names none and is written on request, hold the pairs the aligner flagged as proper instead; their flag mask 2816 drops a record only when all of its bits are set together (QC-fail, secondary and supplementary at once), which does not occur in practice. A reference is built from counts of one kind, and a query is counted as its reference's kind (`R/count_fragments.R`, `inst/schema/counts_schema.md`).

With `exclude_long_fragments = TRUE` the primary signal is `count_medium` (≤300 bp) in place of `count`, for the query and the reference samples alike. It is for count files made from consensus-read BAM files, where pairs longer than 300 bp can lose the aligner's proper-pair flag in stretches of the genome and are then not counted. The choice is made once in `build_reference()` and stored in the reference; `run_jumble()` follows the reference unless the argument is given. A run stops when the query or a reference sample holds no `count_medium`.

The short-fragment track (`short_fragment_track = TRUE`) normalizes `count_short` through the same steps as the primary
signal into `log2_short`. It is a research option, off by default: when off, no short-fragment value is normalized or
used, and `<sample>.jumble.csv` carries none of the short-fragment columns (`count_short`, `refmedian_short`,
`rawLR_short`, `log2_short`).

### 2.3 Tiled Region Detection

Bins are classified as "tiled" if the midpoints of both adjacent bins, in genomic order, lie less than 250 bp from the bin's own midpoint. This identifies densely targeted regions (e.g., exon-by-exon tiling). Tiled target bins are left out of the window medians of the X chromosome panel correction (4.6). When more than 500 bins are tiled, a tiled bin that overlaps no annotated exon has the `type` `tiled` in the outputs.

---

## 3. Reference Panel Construction

### 3.1 Reference Composition

A reference panel is built from normal samples, expected to carry no copy-number alterations. The reference object stores:

- **Raw counts** for all reference samples (all three fragment length categories)
- **Target template** with bin coordinates and GC content
- **Gene annotations** from Ensembl (protein-coding genes and exons)
- **Cytoband coordinates** for genomic region labeling

### 3.2 GC Content Calculation

Per-bin GC content is computed from the reference genome sequence (BSgenome) using the `letterFrequency` function from Biostrings. This is stored in the reference and used for GC bias correction during normalization.

### 3.3 Leave-Me-Out

A reference sample whose counts equal the query's in every bin, for each count the run normalizes (the primary count, 2.2, and the short-fragment count when that track is on), is left out before the reference median and components are computed (4.4); the reference sample count and the specimen type, assay and batch distributions in the run manifest (4.3a) are those of the remaining samples.

---

## 4. Normalization Pipeline

The normalization pipeline transforms raw read counts into corrected log2 ratios suitable for segmentation and copy number calling. The reference median, the GC relation and the reference components are removed from a sample in one joint robust fit (4.5); nothing reference-derived is subtracted before that fit and no GC step follows it. The stages:

### 4.1 Log Ratio Calculation

Raw counts are converted to log2 values with a floor of 1 (to avoid log(0)):

```
rawLR = log2(max(count, 1))
```

This is computed for the primary count, and separately for the short-fragment count when the short-fragment track (2.2) is on.

### 4.2 Backbone-Weighted Median Correction

Each sample's log2 values are centered by subtracting the **weighted median** of the backbone bins, a single constant per sample and bin type. The backbone weighting scheme prevents densely targeted genes from dominating the centering:

| Condition | Weight |
|-----------|--------|
| Non-autosomal bin (X, Y) | 0.0 |
| Bin with no gene annotation | 1.0 |
| Bin in gene with ≤ 25 bins | 1.0 |
| Bin in gene with > 25 bins | 25 / n_bins |

This ensures that a gene covered by 200 bins contributes the same total weight as a gene covered by 25 bins, preventing large genes from biasing the median.

The same weights are used in three places. The centering above uses them as the weights of the median. The joint fit (4.5) uses them as case weights and is trained on the bins with a weight above 0; its correction is then applied to every bin, X and Y included. Of the quality measures, GC bias (8.2) is computed on the bins with a weight above 0, each counted equally, and dropout (8.4) is the weighted share of bins. X and Y bins weigh 0 because their level depends on the sample's sex; the steps specific to them are in 4.3 and 4.6.

### 4.3 Sex Chromosome Correction (reference samples)

Sex chromosome correction is applied independently for X and Y:

1. **Sex detection**: Inferred from the median log2 of X chromosome bins (male if 2^median < 0.75) and Y chromosome bins (male if 2^median > 0.25), independently.
2. **X correction**: For males, X bins between the two pseudoautosomal regions of the genome build (after the end of PAR1 and before the start of PAR2: 2.70 to 154.93 Mb on hg19, 2.78 to 155.70 Mb on hg38) are shifted up by +1 log2 unit (compensating for hemizygosity).
3. **Y correction**: For males, Y bins ending before the heterochromatic band Yq12 (28.8 Mb on hg19, 26.6 Mb on hg38) are shifted up by +1 log2 unit. For females, Y bins are set to NA.

The boundaries are the Genome Reference Consortium's pseudoautosomal coordinates and the UCSC cytoband start of Yq12 (`sex_chromosome_bounds()`).

### 4.3a What a Reference Records About Itself

A reference is counts: the count files of its samples, the target template and GC, and the annotation.
`build_reference()` takes an optional per-sample metadata table (`sample`, and any
of `specimen_type`, `assay`, `batch`; `--metadata` on the command line), carried as `sample_metadata` with `NA`
where nothing was given. The annotation it was built with is recorded (`biomart` with
the Ensembl host and release read at build time, or the annotation file's name, md5 and its own version), as are
the build time and the package version. A composition statement (`composition`: number of samples, genome, design,
target set, count source, the distribution over specimen type, assay and batch, the annotation, build time) is
written into every run manifest, so a result states what it was normalized against. No per-bin quantity computed
from the counts and no SNP data enters a reference.

### 4.4 Reference Median and Components

From the reference samples (rebuilt at run time from their stored counts) Jumble computes, per bin, the median log2 across the reference (`refmedian`) and, on the reference samples centered on that median, a Principal Component Analysis of the log2 matrix (bins × samples) whose scores per bin are the reference components. They are computed **separately** for:

- Target bins (on-target regions)
- Background bins (off-target regions)
- Primary counts, and short-fragment counts when the short-fragment track (2.2) is on (2 or 4 decompositions)

The query sample is not adjusted by the reference median: the median is one column of the joint fit (4.5).

Only the bins that pass two limits on the reference samples' primary counts (2.2) enter the reference median, the components and the fit; the limits are applied to target and background bins separately (`filter_bins_by_coverage()`), and every other bin gets no normalized value (`log2` is `NA`). First, the bin's median count across the reference samples must be above a tenth of, and below 20 times, the median of these bin medians over the bins of its type; when that median is 0, no bin of the type is used. Second, an autosomal bin is kept when the standard deviation of its counts across the reference samples is at most three times the median of that standard deviation over all bins of its type that pass the first limit; an X or Y bin is kept when, with each sample's counts divided by that sample's median count over the bins of its type on that chromosome that pass the first limit (or by 1 when that median is below 1), the standard deviation of these ratios across the reference samples is at most three times the median of that standard deviation over those bins.

### 4.5 Joint Robust Fit of Reference Median, GC and Components

For a query sample with log2 ratio vector **y** (centered on its backbone median, 4.2), the basis is

```
X = [ 1, m, G, P ]
  1 = constant;  m = reference median of each bin (4.4);
  G = natural cubic spline of the bin's GC content, 4 degrees of freedom, columns standardized;
  P = reference components (4.4), those worth fitting (below)
```

and the coefficients **c** of all columns are found together by minimizing

```
minimize  Σ wᵢ|yᵢ - (Xc)ᵢ|  +  λ · Σ min(wᵢ, wᵢ₊₁)|Δ(y - Xc)ᵢ|      (λ = 1)
    c
```

over target and background bins separately; the normalized log2 is y − Xc. The L1 term keeps copy-number changes from being fitted away (they are outliers to the model); the total-variation term (Δ the first difference along the genome) favors corrections that leave the profile smooth. GC is therefore estimated jointly with the reference median and components.

The weights wᵢ are the backbone weights of 4.2: a gene of more than 25 bins weighs as 25 bins in all, and chrX and chrY bins weigh 0 (corrected by the fit, not fitted). Robustness to outliers holds only while a copy-number change is a minority of the bins that inform a part of the model; a densely tiled gene that is lost can be most of the bins at its end of the GC range, and without the cap the GC term would follow it and lift the loss (on a synthetic profile, `tests/testthat/test-gc-order.R`, a −0.6 loss over 400 low-GC bins reads above −0.5 with unit weights and within 0.03 of −0.6 with the backbone weights).

**Which components are fitted.** The reference gives one component per reference sample, ordered by the variance it
explains, and on a large reference most of them are noise: the components past the leading ones each carry very
little of the variance, decaying smoothly as a random-matrix bulk does. Fitted are the
leading components that each carry at least 0.05 % of the components' variance, at most 25 of them
(`select_reference_components()`), in both solvers. On a reference of 25 samples or fewer the ceiling drops no
component. The ceiling is what decides the background decomposition, whose spectrum is nearly flat because its
bins are fewer and noisier, so a variance floor alone would keep every component there. Two reasons for the limit:
the solver's cost
grows with the square of the basis width over up to 200 iterations,
and each further component is another direction in which a real copy-number change can be absorbed by the fit.

**Solver.** Iteratively reweighted least squares, starting from the weighted least-squares solution with the weights of the objective (wᵢ on the residuals, λ·min(wᵢ, wᵢ₊₁) on their first differences), then with these weights divided by max(|r|, 10⁻⁴), until the objective stops decreasing (relative change below 10⁻⁹, at most 200 iterations); deterministic (`fit_l1_tv()`). The `"rlm"` option fits the same basis by Huber regression on the backbone bins with the backbone weights as case weights (`R/robust_lm.R`).

**Evaluation** (synthetic fixtures, `tests/testthat/test-gc-order.R`). A strong non-linear GC curve and 2^(m/2), m the bin's reference median (4.4), multiplied into a tumor's counts change its profile by less than 0.05 at the 99th percentile of bins, and a planted single-copy loss over 400 bins reads within 0.15 of −1 while the median of the other bins stays within 0.05 of 0.

### 4.6 X Chromosome Panel Correction

For targeted sequencing panels, an additional X chromosome correction compensates for systematic differences between on-target and off-target (background) bins on chrX. On chrX, the median log2 of the background bins and the median log2 of the untiled target bins are taken per 1 Mb window. Each series of window medians is smoothed by a running median (k = 11). The median over windows of the difference, background minus target, is added to every X target bin, tiled ones included. Whole-genome data is not corrected.

### 4.7 Value Clamping

Final log2 values are clamped to [-5, +7] for the primary signal and [-4, +7] for the short-fragment signal (when on) to prevent extreme outliers from distorting visualization and downstream analysis.

---

## 5. Segmentation

### 5.1 Circular Binary Segmentation

Jumble segments the normalized log2 ratios per chromosome by circular binary segmentation (Olshen et al. 2004) with the hybrid p-value and the sequential stopping rule of Venkatraman & Olshen (2007), implemented in the package from the published method (`R/cbs.R`, `src/cbs.c`):

1. **Outlier smoothing**: a bin farther than 4 standard deviations from every other bin within 10 bins on each side is moved to the local median ± 2 standard deviations; the standard deviation is the trimmed estimate from successive differences (central 95 %, corrected for truncation). Identical to DNAcopy's `smooth.CNA` on simulated data.
2. **Test statistic**: for a segment of m bins and every arc i < j the two-sample t statistic between the arc and the rest; the maximum over all arcs is the statistic. Significance by permutation (10,000) for segments under 200 bins; for longer segments the hybrid bound P(T1 > b) + P(T2 > b), with T1 the maximum over arcs of at most 25 bins (permutation) and T2 the maximum over the remaining arcs (tail approximation of the maximum of a Gaussian field after Siegmund 1988 and Yao 1989; its constant calibrated by simulation, see `tests/testthat/test-cbs.R`). Permutations stop early when the null is settled either way (sequential boundary at η = 0.05). A permutation p-value counts exceedances among 10,000 permutations, so at α = 10⁻⁵ (WGS) a split is accepted only when no permutation reaches the observed statistic (for longer segments, in the permutation part of the hybrid bound, with the tail term below α); for a segment under 200 bins that happens under the null with probability about 10⁻⁴. Permutations draw from the segmentation's own generator (xoshiro256\*\*, seeded through splitmix64), keyed by the chromosome, the segment's offset and its length, so the segmentation does not depend on R's random-number state or on the order in which segments and chromosomes are processed.
3. **Recursion**: a significant arc splits the segment into two or three pieces, each tested again until none splits. Minimum changed segment: 2 bins; a piece of 1 bin left before or after a significant arc joins the arc, and when both end pieces are that short no cut is made and the arc, without the two end bins, is segmented on its own; the end bins stay with the segments beside them.
4. **Parameters**: α = 0.01 for targeted sequencing, α = 10⁻⁵ for WGS.
5. **Gaps**: two consecutive bin centers 5 Mb or more apart are never in one segment; the series is cut there before anything is tested and each piece is smoothed (step 1) and segmented on its own (centromeres and uncovered stretches alike). The same rule applies to the heterozygous sites of the allelic pass (5.3).

Agreement with DNAcopy (both run on the same smoothed input; `tests/testthat/test-cbs.R`): on the test's ten simulated profiles every breakpoint of either is matched by the other within one bin.

### 5.2 Segment Processing

After CBS and the merge of the allelic breakpoints (5.3), segment means are recalculated as the **median** of constituent bin log2 values (more robust than the CBS trimmed mean for small segments). Each segment keeps, while the run lasts, what made its start (`chromosome`, `gap`, `log2`, `allelic` or `both`) and the interval its breakpoint lies in (between two bins, or between two heterozygous sites); it records its allelic summaries (`n_het`, `major_allele_ratio`, `allelic_imbalance`). Segments are annotated with:

- Cytoband labels
- The genes they overlap (rolled up to "N genes" when > 10)
- The listed genes whose exons they overlap, when a gene list is given (`relevance`; 7.2)

### 5.3 Breakpoints from Allelic Imbalance

A copy-neutral loss of heterozygosity leaves the depth ratio unchanged and shows only in the allele ratios of the heterozygous germline sites, as an imbalance that the admixed normal DNA keeps short of complete. The allelic pass finds breakpoints from that imbalance alone, so such a region gets a segment of its own (`R/allelic.R`). Three ingredients:

1. **Mirroring.** Which allele is the major one is unknown and switches from site to site, so each heterozygous site is taken as its larger read share, `major = max(r, 1 − r)`.
2. **One overdispersion for the sample.** The ratios scatter more than binomial read sampling (capture and mapping bias, germline copy-number variants): on capture panels typically several times the binomial variance. The factor φ is the squared `mad` about zero of each site's deviation from its segment's level, in units of the binomial standard deviation at its depth, pooled over the log2 segments (5.1) on the autosomes with at least 20 heterozygous sites and a median major share of at most 0.95: the level is that median major share (deviation of the major share) when it exceeds ½ by more than twice its own scatter, otherwise ½ (deviation of the ratio itself, unfolded). With fewer than 50 deviations so pooled, the deviations are those of every autosomal heterozygous site about ½, and with fewer than 50 such sites φ is 1. φ is at least 1. Measured within segments, an aneuploid genome does not inflate φ, which a genome-wide estimate about ½ does as soon as over half the sites are imbalanced. Reference bias is absorbed into φ; the site null is ½ in both input modes.
3. **What balanced looks like at a depth.** Mirroring alone lifts a balanced site to `½ + 0.798 · sqrt(φ / (4 depth))` on average (0.798 is the mean of |Z| for a standard normal Z). The series segmented is `imbalance = major − that lift`: zero on average at balance whatever the depth, positive under imbalance, and every term checkable by hand from the SNP table.

**Sites.** Heterozygous sites (`site_class == "het"`, 8.5) on the autosomes, and on X for a female sample (sex from the heterozygous density on X against the autosomes, needed before segmentation); never Y. Off-target sites are not used.

**Segmentation.** The same CBS as the log ratios (5.1: outlier smoothing, the α of the log ratios, the gap rule), over the sites themselves in genomic order, with one addition: no piece of a split (the arc, and what lies before and after it) may span less than 5 Mb from its first site to its last (`min_span` of `cbs_changepoints()`, enforced inside the statistic and inside the permutations alike, which shuffle the values over the fixed positions, so the reference distribution is formed over the same admissible splits). Nothing is dropped afterwards for having few sites: a 5 Mb stretch with three sites can still split if the sites carry it. Normal haplotype structure produces short runs of apparent imbalance everywhere; the span rule is what keeps them out.

**Merge.** An allelic breakpoint lies between two consecutive heterozygous sites. If a segment boundary lies in that interval it is the same event, resolved to the bin by the depth channel: a breakpoint of the log ratios before a boundary of the gap rule, and of several the one nearest the middle of the interval. Otherwise the segment boundary goes after the last bin whose center lies at or before the middle of the interval; if a boundary is already there it is the same event, else the interval itself is kept on the segment, never rounded to a bin or a window. A breakpoint of the log ratios so confirmed becomes `both`; any other boundary keeps its source. One allelic breakpoint adds or confirms at most one segment boundary. The result is a refinement of the log2 segmentation: every log2 segment is a union of final segments.

**Per segment.** Each segment carries the number of heterozygous sites, the median major read share and the median imbalance (`<sample>.cns`).

**Limits.** In tumor-only input a heterozygous site under loss of heterozygosity at a tumor fraction near one is lost (8.5).

---

## 6. Copy-Number Features

Jumble summarizes the segmented log ratio into continuous, length-weighted measures of within-arm copy-number
variability (6.5), and scores them with JumbleHRD (6.6) across a sweep of assumed tumor DNA fractions. A model
supplied by the user can be applied to the same measures (6.3).
Jumble is designed to work with both gene panel and WGS data.

### 6.1 Multi-Scale Binning

The measures are computed on a coarser resolution than the primary analysis:

1. **1 Mb binning**: Each target and background bin is assigned to the megabase position nearest its midpoint, and the median log2 is taken per position. Each 1 Mb value is then replaced by the median of the 1 Mb values of its segment.

2. **5 Mb binning**: A genome-wide 5 Mb bin template is constructed from chromosome arm definitions (centromeric bins excluded). The 1 Mb values are mapped to 5 Mb bins via genomic overlap, taking the median per bin; a bin includes both its end points, so a 1 Mb value on the shared boundary of two bins enters both.

This multi-scale approach makes the measures reflect arm-level and sub-arm-level events rather than bin-level noise, on sparse panel data and dense WGS data alike.

### 6.2 Tumor Fraction Sweep

The score is computed across a sweep of 100 assumed tumor DNA fractions (0.01 to 1.00 in steps of 0.01), because
the variability areas scale with the fraction and the model takes it as an input (6.6).
When a fraction is supplied with `run_jumble(tumour_fraction = )`, the nearest row of the sweep is flagged
(`at_supplied_fraction`). The measures themselves (6.5) do not depend on the fraction and are computed once.

### 6.3 Model Containers and the Model Interface

A model supplied to Jumble is a `jumble_model` container (`R/model_container.R`): the model is data
(coefficients, or trees as plain tables) and the package predicts from it in base R, so no fitting package is needed at
run time. A container names its slot (`hrd`; `tumour_fraction` is reserved), the version of the
slot's feature set it was built for, its feature names, its output kind, a provenance note (cohort-level only) and a
digest over its defining fields. `jumble_model_slots()` lists what the package provides; a model whose slot,
feature-set version or features do not match is refused, as is one whose digest does not verify. Classes: `linear`,
`logistic`, and `forest` (numeric splits, left on less-than-or-equal; regression predicts the mean over trees,
classification the vote fraction of the positive class, exactly as `randomForest`'s `predict()` and
`predict(type = "prob")`). `export_random_forest()` converts a fitted `randomForest` at export time through
`getTree()`; `export_linear_model()` a coefficient vector. `write_jumble_model()` and `read_jumble_model()` store a
container as RDS.

The `hrd` slot's feature set (version 5) is the variability features of 6.5 as JumbleHRD uses them: `z_var_gain`,
`z_var_loss`, `z_var_focal_gain`, `z_var_focal_loss` (each the log area per unit tumor DNA fraction), and the
cancer type as the indicator columns `type_Ovary`, `type_Pancreas`, `type_Prostate` against Breast. The package
provides JumbleHRD for that slot (6.6); a model may use any subset of the features. The slot's features are the only
inputs a supplied model receives. A model built for feature-set version 2, 3 or 4 is refused.
`hrd_model_file` accepts a further container for that slot, a plain R function of the feature data frame, or, for
compatibility, a fitted object evaluated through `predict()` (`type = "prob"` first with the positive class by
column-name priority HRD > Pos > 1, then a regression fallback; the last needs the fitting package installed). Such a
model is applied to the same features over the same sweep and written as `<sample>.custom_hrd.csv`; its score is
reported as the model gives it, with no scaling, and is `NA`, without calling the model, when the areas are missing
(6.5).

### 6.4 Tumor DNA Fraction

`run_jumble(tumour_fraction = )` accepts an externally supplied fraction, which
is recorded in the manifest and flagged on the score sweep.

### 6.5 Within-Arm Variability

On the 5 Mb bins of 6.1, four continuous, length-weighted measures of copy-number change within chromosome arms
(`compute_cn_variability()`, `<sample>.cn_variability.csv`). For bin i on arm a with value x_i and length w_i (Mb),
d_i = x_i − median_a(x) is the deviation from the arm's own level and f_i = x_i − t_i the deviation from t_i, the
running median of five over the chromosome's bins that have a value (25 Mb when the five are adjacent; the median of
those bins on a chromosome with fewer than five):

| Feature | Definition | Measures |
|---------|-----------|----------|
| `var_gain` | Σ w_i · max(0, d_i) | within-arm gain |
| `var_loss` | Σ w_i · max(0, −d_i) | within-arm loss |
| `var_focal_gain` | Σ w_i · max(0, min(d_i, f_i)) | gain above both the arm level and the trend |
| `var_focal_loss` | Σ w_i · max(0, min(−d_i, −f_i)) | loss below both |

A whole-arm change is absorbed by the arm's level, and the
binning (segment values on 1 Mb, medians on 5 Mb) keeps densely targeted regions from weighing more than their genomic
length. The areas scale with the tumor DNA fraction, so a model on them takes the fraction as an input. The measures
are computed on every run, with or without a SNP VCF. Chromosomes 1 to 22 and X. An
arm with fewer than three bins is not measured: its bins enter no sum (the arm medians and the trend are still
computed on the full chromosome), and `n_bins` counts the bins measured. A one-bin arm has no within-arm deviation,
and a two-bin arm's deviation is half the difference of two values, not variability. On the 5 Mb bins these are the
acrocentric short arms (13p, 14p, 15p, 21p, 22p) and 18p, the same six arms on hg19 and hg38, so the rule does not
depend on the build. The bins are built from target and background bins alike.
`n_bins` counts the bins measured and `n_arms` the arms, against `arms_measurable`, the arms the
build gives at least three bins (40 on either build). The JumbleHRD sweep plot states the two, so an assay whose
bins leave arms empty shows it there. When no arm is measured (an input reduced to one bin, for example, or with no
log ratio), the four areas are `NA` and Jumble warns; a flat profile has areas of zero.

### 6.6 JumbleHRD

JumbleHRD is the bundled copy-number estimate of homologous-recombination deficiency (`R/hrd_model.R`,
`<sample>.jumble_hrd.csv`). It is a logistic model
of the within-arm variability of 6.5.

**Inputs.** For each of the four areas, the log area per unit tumor DNA fraction, `log1p(var_*) - log(fraction)`;
and the cancer type as indicator columns against Breast. The model's input is this fixed set of summary measures
computed from the profile, four scalars and a type.
There is no separate fraction term: the fraction enters the logit as minus the sum of the four area coefficients
times `log(fraction)`. Halving the four areas and the fraction together adds `log((2 + var_*) / (1 + var_*))`, with
`var_*` the area before halving, to each area's feature: log 2 at an area of zero, and less than `1 / (1 + var_*)` at
every area. The logit changes by the sum of these four terms, each multiplied by its area's coefficient.

**Output.** A probability between 0 and 1, reported over the sweep of assumed tumor DNA fractions (0.01 to 1.00)
and over the four cancer types; it is read at the sample's fraction and type. With the areas missing (6.5) it is
`NA` at every fraction.
**What the score is.** An estimate of an independent classification of homologous-recombination status, trained
against the CHORD strata of the development cohort.

**Development.** Fitted on whole genomes of the Hartwig Medical Database (DAR-523; one sample
per donor; breast, ovary, pancreas, prostate), excluding microsatellite-unstable samples, for which the independent
classification returns no determination. The training data include samples with a biallelic CDK12 driver and
tandem-duplicator samples. The bundled model was fitted on all eligible samples.
Data statement: All underlying data used to fit the JumbleHRD model that falls under access control is available from Hartwig Medical Database (https://doi.org/10.83228/hmdb-hg38) approved by the independent data access board of Hartwig Medical Foundation and shared under DAR-523. The clinical and genomic data stored in the Hartwig Medical Database are collected with consent for research and data linkage with the Netherlands Cancer Registry (NCR). The coefficients are in `R/hrd_model.R`; they are the model, and they are versioned with the package.

**Two floors on the tumor DNA fraction.** Below **0.05** no score is given at all (`NA`): the areas carry too
little signal to support one. Between 0.05 and **0.10** a score is
given but `calibrated` is `FALSE`:
the score still orders samples at those fractions but is on a lower scale than above 0.10. The correction depends on the assay: how the
measured areas scale with the fraction differs between platforms.

**Limits.** The four types above are the types it was fitted for; a sample of another type has no column. The model
was fitted on whole genomes, so a panel assay's noise and target density are not in its training.

The model is published as a file, `inst/extdata/jumble_hrd_model.json`, which `read_jumble_model_json()` refuses when
its container or feature-set version is not one this package provides, or its digest does not match its content.

---

## 7. Somatic Variant Integration

### 7.1 Somatic VCF Processing

Somatic variants are extracted from VCF files with support for multiple caller formats. The tumor's column is the one Mutect2's `##tumor_sample` header line names, else a column named `TUMOR`, else the only column, else the one matching the input's name; records with more than one alternative allele are not used.

- **Allele frequency**: from the first of the FORMAT fields VAF, AF, AD and the pair RO and AO that the VCF has; from read counts (AD, or RO and AO) it is alternative / (reference + alternative) reads. A record without an allele frequency is not used; a VCF with none of these fields is ignored with a warning
- **VEP annotation**: Parsed from CSQ INFO field when available, with fallback to INFO/GENE, INFO/EFFECT, INFO/CLINVAR
- **Population frequency filtering**: when VEP's `MAX_AF` is present, every variant with a value above 0 is removed as
  likely germline; a variant without a value is kept
- **Hotspot flags**: the variants a hotspot list names (7.2); none without one

### 7.2 Gene and Hotspot Lists

The user may give a gene list and a hotspot list to `run_jumble()` (formats in `?run_jumble`, Details).

- **Gene list**: `symbol`, optionally `ensembl_gene_id`, `previous_symbols` and `label`. A symbol is placed on the reference's gene annotation through its Ensembl gene id, else its symbol, else a previous symbol. A segment lists the listed genes whose exons it overlaps in `relevance`, as `SYMBOL` or `SYMBOL|label`; the label is the list's. The plot colors and names the listed genes and labels their somatic variants.
- **Hotspot list**: a protein row (`symbol`, `protein_start`, optionally `protein_end`, `consequence` `missense` or `inframe`, optionally an Ensembl `transcript`) names a variant in the gene whose protein positions lie in the range and whose consequence is of that class, on that transcript when the row gives one; a genomic row (`chromosome`, `start`, optionally `end`, `ref`, `alt`) names the variant with that allele when ref and alt are given, otherwise any variant overlapping the window. A named variant has the effect `hotspot`.

## 8. Quality Control Metrics

Jumble writes one quality row per sample (`<sample>.qc.csv`, `docs/QC_METRICS.md`): measurements of the sample's own
counts, its corrected log ratios and the fit that produced them, each in linear fraction units where it is a
measurement. The inputs and their provenance are in the manifest.

### 8.1 Noise, and the Noise the Depth Allows

```
noise          = 2^median(|Δlog2|) - 1                      over adjacent target bins in genomic order
noise_expected = 2^median(0.6745 · sqrt(1/c₁ + 1/c₂) / ln 2) - 1   over the same pairs, c the observed counts
noise_residual = sqrt(max(0, noise² - noise_expected²))
```

`noise` is the linearized median absolute pairwise difference (MAPD). `noise_expected` is the MAPD the sample would
show if its counts were Poisson at their observed depths and nothing else varied (the median absolute difference of
two independent log2 counts, by the delta method). The two add in variance, so `noise_residual` is what the library
and the assay added beyond read sampling, in the same units: near 0 for a clean library at any depth, and the figure
that separates a shallow sample from a noisy one.

### 8.2 GC Bias, Raw and Residual

A robust locally weighted smooth (`lowess`, span 0.5) of a log ratio against GC on the backbone bins, evaluated
between the assay's own 5th and 95th GC percentiles; the spread of the curve, as a fraction (`2^spread - 1`).

- `gc_bias_raw`: of the raw log ratio to the reference median (`rawLR - refmedian`): the library's bias.
- `gc_bias_residual`: of the corrected `log2`: the bias that remains after the joint fit (4.5).

In log-ratio units the figure does not depend on bin length or depth, and over the assay's own GC range it is
comparable between a capture panel and a whole genome and is not emptied by a panel whose bins all lie between 0.4
and 0.5 GC. A spread rather than a slope captures the usual U shape.

### 8.3 Waviness

For each region (the target bins of one `gene` value) with at least ten bins, the standard deviation of the running
median (k = 5) of the corrected log2 across the region; the bin-count-weighted median over regions, as a fraction
(`2^sd - 1`). Most of the bin-to-bin scatter is smoothed away and what remains is the wander at the scale of a gene,
tens of kilobases, which is what disturbs a gene-level call. Where fewer than five such regions exist (a reference
without gene annotation, for example) the regions are consecutive windows of 15 target bins in genomic order.
The median over regions is robust to the few that hold a real focal breakpoint. A running median of five passes
about half of the bin noise, so a shallow sample reads a waviness of roughly half its `noise` even when its profile
is flat. Megabase-scale waviness shows in the profile plot, not in this number.

### 8.4 Dropout

`dropout_fraction` is the backbone-weighted share of autosomal target bins whose count is below half of what the
reference expects for that bin (raw log ratio to the reference median below -1). The reference already knows which
bins are always shallow, so a bin counts only when this sample lost coverage where the assay normally has it. Real
homozygous deletions are a negligible share of bins.

### 8.4a Fitted Components

`fitted_components` is the number of reference components the joint fit of the target bins used (4.5): of the
components selected there (the leading components carrying at least 0.05 % of the components' variance each, at
most 25), those left once every basis column that is numerically a combination of the columns before it (constant,
reference median, GC, then the components in order) is dropped on the bins the fit is made on. It is 0 when no fit
is made.

### 8.4b Sex From SNPs

With a SNP VCF the table carries `sex_from_snps`, the inference the allelic pass (5.3) makes before segmentation from
the heterozygous density on the non-pseudoautosomal X against the autosomes (male below a ratio of 0.01, female
above 0.05, else `NA`). Jumble infers no sex from the test sample's coverage and takes no supplied sex: the sex
detection of 4.3 serves the reference samples only, where X and Y are brought to their levels before the pool
median is formed, and a tumor's own X or Y loss is what the profile shows.

### 8.5 SNP Evidence

Jumble reads the SNP evidence and emits it as measurements, and uses the heterozygous sites itself in the allelic pass of the segmentation (5.3). The SNP VCF is read in one of two modes:
with a matched normal (`normal_sample`, a second column of the same VCF) site classes come from the normal's genotype
(Conpair's site definition, Bergmann et al. 2016; `snp_input` `normal_genotyped`) or, where the normal has no genotype, from its allele ratio (heterozygous from 0.2 to 0.8, homozygous alternate from 0.9, at 15 or more reads of the normal), at sites with 3 or more tumor reads; without one they are inferred from the tumor's allele ratios
(`classify_snp_sites()`: `het`, `hom_alt`, `other`). The tumor-only rule is symmetric and data-driven, and a site is heterozygous only with 3 or more reads of each allele: the sites of 20 reads or more within 0.02 of 0 or 1 form the homozygous clusters; when they are at least 5 % of the sites that deep the VCF is `unfiltered` and a site is homozygous only within a band of three spreads of 0 or 1 (the spread is the `mad` about zero of the distance to the nearer of 0 and 1 over the sites that deep within 0.10 of either; the band is between 0.02 and 0.10, and 0.02 when there are fewer than 50 such sites), every site between the bands being heterozygous; otherwise the VCF was filtered to heterozygous sites upstream (`het_filtered`) and every site is heterozygous. The kind of input is inferred, recorded in the manifest, and holds for a VCF whose history is unknown. Two confusions are inherent to tumor-only input and resolved only by a matched normal: a heterozygous site under loss of heterozygosity at a tumor fraction near one shows too few reads of the lost allele or falls into the homozygous band, and a homozygous site in a contaminated sample is pulled towards the heterozygous class. The tumor's column is named with `vcf_sample`, or found as
described in `run_jumble()`; the column used is recorded in the manifest. Per-site population allele frequencies are
carried when the VCF has them (`POPAF` as a negative log10, or `MAX_AF`/`gnomAD_AF` in VEP's `CSQ`). The outputs are
the SNP table (`site_class`, `population_af`, and with a matched normal its reads and genotype) and, per segment, the
heterozygous sites, their major allele ratio and imbalance (`<sample>.cns`); the manifest records the input kind and
mode.

---

## References

- Bergmann, E.A. et al. "Conpair: concordance and contamination estimator for matched tumor-normal pairs." *Bioinformatics* 32(20):3196-3198 (2016). PMID 27354699.
- Mayrhofer, M. et al. "Sensitive detection of copy number alterations in samples with low circulating tumor DNA fraction." *MedRxiv* (2024). [doi:10.1101/2024.05.04.24306860](https://www.medrxiv.org/content/10.1101/2024.05.04.24306860v1)
- Olshen, A.B. et al. "Circular binary segmentation for the analysis of array-based DNA copy number data." *Biostatistics* 5(4):557-572 (2004).
- Venkatraman, E.S. & Olshen, A.B. "A faster circular binary segmentation algorithm for the analysis of array CGH data." *Bioinformatics* 23(6):657-663 (2007).
