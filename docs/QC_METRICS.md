# Quality Control Metrics

JumbleCNV writes one quality row per sample, `<sample_name>.qc.csv` (CSV, header row, one data row). Every
measurement is a property of the sample's own counts, its corrected log ratios or the fit that produced them, in
linear fraction units where it is a measurement. Definitions:
`docs/METHODS.md` section 8.

## Columns (21)

| # | Column | What it is |
|---|--------|------------|
| 1 | `sample` | Sample name |
| 2 | `bam_file` | Input BAM or counts file (basename) |
| 3 | `reference_file` | Reference file (basename) |
| 4 | `snp_vcf` | SNP VCF if provided (basename), else NA |
| 5 | `somatic_vcf` | Somatic VCF if provided (basename), else NA |
| 6 | `median_target_count` | Median fragment count over target bins |
| 7 | `noise` | Linearised median absolute pairwise difference of adjacent target bins, `2^median(abs(Δlog2)) - 1` |
| 8 | `noise_expected` | The same if the counts were Poisson at their observed depths and nothing else varied |
| 9 | `noise_residual` | Noise beyond read sampling, `sqrt(noise² - noise_expected²)`, same units; 0 at the floor |
| 10 | `gc_bias_raw` | Spread of a robust smooth of the raw log ratio to the reference against GC, over the assay's 5th to 95th GC percentiles, as a fraction: the library's bias |
| 11 | `gc_bias_residual` | The same on the corrected log2 |
| 12 | `waviness` | Bin-count-weighted median over genes (at least ten bins; windows of 15 bins where genes are few) of the standard deviation of the running median (k = 5) of the corrected log2, as a fraction |
| 13 | `dropout_fraction` | Backbone-weighted share of target bins whose count is below half of the reference's expectation for that bin |
| 14 | `fitted_components` | Reference components the joint fit of the target bins used; 0 when no fit is made (`docs/METHODS.md` 8.4a) |
| 15 | `tumour_fraction` | Externally supplied tumour DNA fraction, else NA |
| 16 | `tumour_fraction_source` | `external` when supplied, else NA |
| 17 | `snp_mode` | `tumour_only` or `tumour_normal`: how SNP sites were classified |
| 18 | `snp_input` | What the SNP VCF held: `normal_genotyped`, `unfiltered` or `het_filtered` (inferred; `docs/METHODS.md` 8.5) |
| 19 | `allele_overdispersion` | How many times more than binomial read sampling the heterozygous allele ratios scatter (1 or more; `docs/METHODS.md` 5.3) |
| 20 | `allelic_breakpoints` | A diagnostic of the segmentation: the number of segments whose start the allelic channel added or confirmed (`bp_source` `allelic` or `both`; `docs/METHODS.md` 5.3) |
| 21 | `sex_from_snps` | `male` or `female` from the heterozygous density on the non-pseudoautosomal X against the autosomes (`docs/METHODS.md` 8.4b); NA without a SNP VCF or when undecidable |

Columns 4, 5 and 15 to 21 are NA (written as empty fields) when the corresponding input was not provided. Columns
7 to 13 are NA when the table lacks what they need (too few bins, no GC, no reference median).

## Reading the table

- `noise` against `noise_expected`: a sample at the floor is as good as its depth allows; `noise_residual` is the
  part the library or the assay added, comparable between samples of different depth.
- `gc_bias_raw` against `gc_bias_residual`: what the library brought and what is left after the correction.
- `waviness` rises with real sub-gene copy number as well as with assay wander; the profile plot tells them apart.
- `dropout_fraction` is the share of the design where this sample's coverage dropped out relative to the reference.
- `sex_from_snps` against the sample's record can reveal a possible swap.

The reference cohort of an assay is the yardstick for these values.

## Example

The package's synthetic fixture `test_sample_1` with its SNP VCF (chromosomes 1 and 2 only, so no sex is inferred;
the reference has five samples, so all five components are fitted):

```csv
"sample","bam_file","reference_file","snp_vcf","somatic_vcf","median_target_count","noise","noise_expected","noise_residual","gc_bias_raw","gc_bias_residual","waviness","dropout_fraction","fitted_components","tumour_fraction","tumour_fraction_source","snp_mode","snp_input","allele_overdispersion","allelic_breakpoints","sex_from_snps"
"test_sample_1","test_sample_1.counts.RDS","reference.RDS","test_sample_1.vcf.gz",,72.5,0.2,0.1187,0.161,0.1994,0.0838,0.1571,0.049,5,,,"tumour_only","unfiltered",3.33,0,
```

## In R

```r
qc <- read.csv("sample.qc.csv")
qc$noise_residual            # what the library added beyond read sampling
qc$gc_bias_residual          # GC bias left after correction, as a fraction

# over a cohort
qc_files <- list.files(pattern = "\\.qc\\.csv$")
qc_all <- do.call(rbind, lapply(qc_files, read.csv))
summary(qc_all[, c("noise_residual", "gc_bias_residual", "waviness", "dropout_fraction")])
```
