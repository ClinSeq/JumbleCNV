# JumbleCNV output schema

`output_schema_version` 9 (JumbleCNV 0.99.0). Every file `run_jumble()` writes for a sample, with its columns. A consumer may rely
on the columns listed here; a column may be added (optional, appended) without a version bump; removing or renaming
one, or changing a file's meaning, bumps the version. The version is recorded in the
run manifest. `tests/testthat/test-output-schema.R` pins the column sets. Jumble outputs measurements and model
scores; no output states a clinical or report-facing decision.

Files are named `<sample>.<suffix>`, `<sample>` being the `prefix` given to `run_jumble()`, else the input base name
without `.counts.RDS`, `.counts.tsv` or `.counts.tsv.gz` and then without `.bam`.
Positions are 1-based and inclusive; chromosome names are Ensembl style (`1`..`22`, `X`, `Y`) unless noted.

## `<sample>.manifest.tsv`

Two columns `item`, `value`; one row per item. Base names only, never paths.

| item | value |
|---|---|
| `jumble_version` | package version |
| `output_schema_version` | this document's version |
| `counts_schema_version` | from the counts (`legacy` when absent; see `counts_schema.md`) |
| `count_source` | kind of count (`fragment_midpoint_inward` or `fragment_midpoint`) |
| `sample` | sample name |
| `genome` | genome build from the reference (or counts) |
| `input_file`, `input_md5` | counts or BAM input; md5 when the file exists |
| `reference_file`, `reference_md5` | reference file and its md5 |
| `reference_bin_definition_md5` | `bin_definition_digest()` of the reference's bins |
| `reference_samples` | number of reference samples the run used (a sample with the query's counts is left out, `docs/METHODS.md` 3.3) |
| `reference_built`, `reference_annotation` | when the reference was built (ISO 8601) and the annotation it was built with (`biomart` with the Ensembl host and release, or the annotation file's base name and its own version); `NA` for a reference built before 0.7 |
| `reference_specimen_types`, `reference_assays`, `reference_batches` | how the reference samples the run used distribute over the metadata the builder was given (`value:n;value:n`); `NA` where no sample carries the field |
| `design` | `targeted` or `wgs` |
| `snp_vcf`, `somatic_vcf` | base names or `NA` |
| `gene_list`, `hotspot_list` | the base name of the list given to `run_jumble()`, `table` for a data frame, else `NA` |
| `gene_list_md5`, `hotspot_list_md5` | md5 of the list file, or of the data frame written out as a tab-separated file; `NA` without a list |
| `hrd_model_file` | base name or `NA` |
| `hrd_model_digest` | digest of the model container when the file held a `jumble_model` (see `?read_jumble_model`), else `NA` |
| `jumble_hrd_digest` | digest of the bundled JumbleHRD model that produced `<sample>.jumble_hrd.csv` |
| `tumour_fraction_supplied` | the externally supplied tumor DNA fraction passed to `run_jumble()`, else `NA` |
| `normal_sample`, `snp_mode` | the matched normal's VCF column when given; `tumour_only` or `tumour_normal`, `NA` without SNPs |
| `snp_input` | what the SNP VCF held: `normal_genotyped` (a matched normal), `unfiltered` (homozygous sites present) or `het_filtered` (filtered to heterozygous sites upstream, inferred from the tumor's ratios); `NA` without SNPs |
| `snp_vcf_sample` | the SNP VCF column read as the tumor (`NA` without a SNP VCF) |
| `annotation_mode`, `correction`, `segmentation_alpha`, `exclude_long_fragments`, `short_fragment_track` | parameters as run (`exclude_long_fragments` as applied, whether given or taken from the reference; `short_fragment_track` a research option, `FALSE` by default) |
| `r_version`, `run_time` | R version string; run time in ISO 8601 with offset |

## `<sample>.jumble.csv`: bins

One row per bin of the reference's bin definition (target and background bins), CSV.

| column | meaning |
|---|---|
| `bin` | bin index in the reference template (1-based) |
| `seqnames`, `start`, `end` | the bin's range; `seqnames` named as in the first count file the reference was built from (`1` or `chr1`) |
| `is_target` | `TRUE` for a target (on-panel) bin, `FALSE` for a background bin |
| `type` | `target`, `exonic` (target bin overlapping an annotated exon), `tiled` (tiled region) or `background` |
| `chromosome` | chromosome |
| `mid` | bin midpoint |
| `gene` | gene symbol(s) overlapping the bin (annotation; empty without) |
| `bed_name` | name column of the target BED (empty without) |
| `gc` | GC fraction of the bin |
| `count` | fragment-midpoint count (|TLEN| ≤ 1000, or ≤ 300 when long fragments are excluded) |
| `band` | cytoband (annotation; empty without) |
| `backbone_weight` | weight of the bin in the backbone-median centering, in the joint reference fit and in the quality measures: 25 / n for a gene of n > 25 bins, 0 on X and Y, else 1 (`docs/METHODS.md` 4.2, 4.5, 8.2, 8.4) |
| `log2` | normalized log2 ratio; `NA` for bins excluded by the reference |
| `segment` | segment number (see `.cns`); `NA` for a bin in no segment |
| `smooth_log2` | running median of `log2` (k = 7) within the chromosome |

With `short_fragment_track = TRUE` (a research option) the short fragments (|TLEN| ≤ 150) get their own columns:
`count_short` after `count`, `refmedian_short` (the reference median log ratio of the bin's short fragments) and
`rawLR_short` (their log2 count centered on the sample's backbone median) after `backbone_weight`, and `log2_short`
(their normalized log2 ratio) after `log2`.

## `<sample>.cns`: segments

Tab-separated, one row per segment. A segment ends where the log ratios change (circular binary
segmentation), where the allelic imbalance of the heterozygous sites changes (the allelic pass, `docs/METHODS.md`
5.3; no piece under 5 Mb), or where two consecutive bin centers are 5 Mb or more apart.

| column | meaning |
|---|---|
| `chromosome` | chromosome |
| `start`, `end` | genomic start of the first and end of the last bin of the segment |
| `band` | cytoband range (annotation; `-` without) |
| `gene` | genes in the segment, or `n genes` above ten (annotation; `-` without) |
| `log2` | segment value: median of the bins' `log2`, rounded to 3 decimals |
| `depth` | `2^log2`, rounded to 3 decimals |
| `probes` | number of bins in the segment |
| `relevance` | listed genes whose exons the segment overlaps, `SYMBOL` or `SYMBOL|label` from the gene list (empty without a gene list) |
| `n_het` | heterozygous sites in the segment |
| `major_allele_ratio` | median of the larger read share over the segment's heterozygous sites |
| `allelic_imbalance` | median of that share less what mirroring alone lifts a balanced site to at its depth, given the sample's `allele_overdispersion`; about 0 at balance, positive under imbalance (`docs/METHODS.md` 5.3) |

`.cns` and `.seg` are not written when the run has no segments.

## `<sample>.cnr`: bins in CNVkit layout

Tab-separated, one row per bin with non-missing `log2`: `chromosome`, `start`, `end`, `gene` (`-` when none),
`bed_name`, `depth` (the bin's `count`), `log2`, `weight` (always 1), `gc`, `type`.

## `<sample>.seg`: segments in SEG layout

Tab-separated: `ID` (sample), `chrom` (numeric; X = 23, Y = 24), `loc.start`, `loc.end`, `num.mark` (bins in the
segment), `seg.mean` (unrounded segment median). The segmentation is the package's own
(`R/cbs.R`).

## `<sample>.genes.csv`: gene table (only with gene annotation in the reference)

CSV, one row per annotated gene overlapping target bins; two annotated genes with the same name are two rows, each with
its own `chromosome`, `start` and `end`. Columns: `gene`, `chromosome`, `start`, `end`, `band`, `n_bins`,
`depth` (median count), `segments` (distinct segments the gene's bins belong to; 0 when none does), `segmented_median`,
`segmented_min`, `segmented_max` (`2^` value of each bin's own segment, over the gene's exonic bins that belong to a
segment, else over all its bins that do; `NA` when none does).

## `<sample>.jumble_snps.csv`: germline SNPs (with a SNP VCF)

CSV, one row per single-base SNP of the VCF sample (records with one alternate allele) that lies in a target bin. The VCF
column read is `snp_vcf_sample` in the manifest.

| column | meaning |
|---|---|
| `id` | variant id from the VCF (`.` when none) |
| `chromosome`, `start` | position |
| `ref_allele`, `alt_allele` | alleles |
| `type` | the substitution, `REF>ALT` (e.g. `A>G`) |
| `RD`, `AD`, `DP` | reference, alternate and total read depth |
| `allele_ratio` | `AD / DP` |
| `population_af` | population allele frequency from the VCF when present, else `NA` |
| `bin` | bin index the SNP falls in (`bin` of `<sample>.jumble.csv`) |
| `site_class` | `het`, `hom_alt`, `other` (`docs/METHODS.md` 8.5: the tumor-only classes are symmetric and a site is homozygous only within the homozygous band of 0 or 1) |
| `normal_RD`, `normal_AD`, `normal_GT` | with a matched normal: its reference and alternate read depth and genotype, from which `site_class` comes |

## `<sample>.qc.csv`: quality metrics

CSV, one row; the 12 columns are documented in `docs/QC_METRICS.md` and defined in `docs/METHODS.md` 8. Identity:
`sample`. Measurements, in linear fraction units: `median_target_count`, `noise`,
`noise_expected` (the Poisson floor at the sample's depths), `noise_residual` (the noise beyond it), `gc_bias_raw`
and `gc_bias_residual` (the spread of a GC curve before and after correction), `waviness` (slow wander within
genes), `dropout_fraction` (backbone-weighted share of autosomal target bins far below the reference's expectation),
`fitted_components` (reference components the joint fit used). From the SNPs: `allele_overdispersion` (how many
times more than binomial read sampling the heterozygous allele ratios scatter; 1 or more; `docs/METHODS.md` 5.3) and
`sex_from_snps` (from the heterozygous density on X); both NA without a SNP VCF.

## `<sample>.cn_variability.csv`: within-arm copy-number variability

CSV, one row, on every run: `var_gain`, `var_loss`, `var_focal_gain`, `var_focal_loss` (length-weighted areas, Mb
times log2 ratio, on the 5 Mb bins of the copy-number features, empty (`NA`) when `n_arms` is 0; definitions in `docs/METHODS.md` 6.5), `n_bins` (5 Mb
bins measured, on arms of at least three), `n_arms` (arms measured), `arms_measurable` (arms of chromosomes 1 to 22
and X that the build gives at least three bins, whatever the assay).

## `<sample>.jumble_hrd.csv`: the JumbleHRD score

CSV, one row per assumed tumor DNA fraction `fraction` (0.01 to 1.00), on every run: one column per cancer type the
model was fitted for (`Breast`, `Ovary`, `Pancreas`, `Prostate`), each a probability between 0 and 1, or `NA` below a
tumor DNA fraction of 0.05, where the areas cannot support a score, and at every fraction when the areas are `NA`
(no arm measured); `calibrated` (`FALSE` below a fraction of 0.10,
where the score still orders samples but is on a lower scale — see
`docs/METHODS.md` 6.6); and `at_supplied_fraction` (`TRUE` on the row nearest an externally supplied
`tumour_fraction`, else `FALSE`). The model
and its limits are in `docs/METHODS.md` 6.6.

## `<sample>.custom_hrd.csv`: a supplied model's score (with `hrd_model_file`)

CSV: one row per assumed tumor DNA fraction, one column per cancer type, and `at_supplied_fraction`, as in
`<sample>.jumble_hrd.csv` but without `calibrated` and without the floor at 0.05. The model supplied through `run_jumble(hrd_model_file = )` is applied to the same
features as JumbleHRD; a model that uses none of `type_Ovary`, `type_Pancreas` and `type_Prostate` gives the same value in every type column. The score is
reported as the model gives it, with no scaling; `NA` when the areas are `NA`.

## Plots

`<sample>.png` (genome overview) and `<sample>.jumble_hrd.png` (the JumbleHRD score curves, with the allele-ratio
scatter beside them when a SNP VCF was given). The allele-ratio scatters carry the curves the common copy states
trace as the tumor DNA fraction runs from 0 to 1, with a tick every 0.1, for reading a fraction off by eye; the
sweep marks a supplied fraction. Not part of the schema.

## `<input>.counts.RDS` (with a BAM input)

The counts made from the BAM, named after the BAM's base name, in the layout of `counts_schema.md`; a later run or a
reference can read them instead of the BAM.
