# JumbleCNV

**Copy Number Analysis of Short Read Sequencing Data**

JumbleCNV is an R package for copy number analysis, offering functions for counting reads, building reference panels, and segmenting normalized log2 copy number ratios. It supports both Targeted Sequencing (gene panels) and Whole Genome Sequencing (WGS).

*   **[NEWS](NEWS.md)**: Changelog.
*   **[Methods](docs/METHODS.md)**: Detailed algorithmic methods documentation.

> **Citation**: Mayrhofer, M. et al. "Sensitive detection of copy number alterations in samples with low circulating tumor DNA fraction." *MedRxiv* (2024). [doi:10.1101/2024.05.04.24306860](https://www.medrxiv.org/content/10.1101/2024.05.04.24306860v1)


## Features

*   **Copy Number Segmentation**: Normalized and segmented log2 copy number ratios, and copy number plots.
*   **SNP evidence**: site classes and population frequencies per SNP, and the allelic imbalance per segment.
*   **JumbleHRD**: A bundled copy-number estimate of homologous-recombination deficiency, reported as a score over
    assumed tumor DNA fractions and cancer types (`docs/METHODS.md` 6.6;
    the model as a file, `inst/extdata/jumble_hrd_model.json`).
*   **Pipeline Ready**: Includes command-line wrapper scripts for easy integration into Nextflow/Snakemake pipelines.


## Installation

```r
# Install from GitHub
devtools::install_github("ClinSeq/JumbleCNV")

# Or install from a local clone
devtools::install("/path/to/JumbleCNV")
```

## Usage Workflow

The standard Jumble workflow consists of three steps: generating binned counts, building a reference panel from normal samples, and running the analysis on tumor data.

### 1. Generate Count Files
Generate binned read counts from your BAM files. `generate_counts()` returns a counts object; `saveRDS()` writes it as a `.counts.RDS` file.

**Targeted Sequencing (Gene Panel):**
```r
library(JumbleCNV)
counts <- generate_counts(
  bam_file = "sample.bam",
  target_bed = "targets.bed"
)
saveRDS(counts, "sample.counts.RDS")
```

**Whole Genome Sequencing (WGS):**
```r
counts <- generate_counts(
  bam_file = "sample.bam",
  wgs_bin_size = 10000
)
saveRDS(counts, "sample.counts.RDS")
```

### 2. Build Reference Panel
Create a reference panel from the count files of normal samples, expected to carry no copy-number alterations.

```r
count_files <- list.files("normal_counts/", pattern = ".counts.RDS$", full.names = TRUE)

reference <- build_reference(
  count_files = count_files,
  annotation_source = "biomart", # Fetches gene data from Ensembl
  genome = "hg19",                # Supports hg19, hg38
  sample_metadata = "normals.csv" # Optional: sample, specimen_type, assay, batch; stated in every run manifest
)

saveRDS(reference, "my_reference.RDS")
```

### 3. Run Jumble Analysis
Normalize and segment your tumor sample against the reference panel.

```r
results <- run_jumble(
  bam_file = "tumor_sample.bam", # Can also be a pre-computed .counts.RDS
  reference_file = "my_reference.RDS",
  snp_vcf = "germline_snps.vcf.gz", # Optional: allele ratios and the allelic pass of the segmentation
  gene_list = "genes.tsv",          # Optional: genes to label (format in ?run_jumble)
  hotspot_list = "hotspots.tsv",    # Optional: somatic variants to flag (format in ?run_jumble)
  output_dir = "jumble_results"
)

# Access segments and QC metrics
print(head(results$segments))
print(head(results$targets))
```

### Command Line Interface
JumbleCNV also includes wrapper scripts for pipeline integration:
*   `jumble-count.R`: Generate counts from BAM.
*   `jumble-reference.R`: Build a reference panel.
*   `jumble-run.R`: Run the full analysis.

Find script locations with: `system.file("scripts", package = "JumbleCNV")`

## Output Files

`run_jumble()` generates the following files in `output_dir`:

| File | Format | Description |
|------|--------|-------------|
| `<sample>.manifest.tsv` | TSV | Package and schema versions, inputs (base names and md5), parameters of the run |
| `<sample>.jumble.csv` | CSV | Bin-level targets with log2 ratios and counts |
| `<sample>.cns` | TSV | Segments in CNVkit layout; positions 1-based and inclusive |
| `<sample>.cnr` | TSV | Bins in CNVkit layout; positions 1-based and inclusive |
| `<sample>.seg` | TSV | Segments in SEG layout (IGV, GISTIC) |
| `<sample>.genes.csv` | CSV | Per-gene table (requires gene annotation in the reference) |
| `<sample>.qc.csv` | CSV | QC metrics (12 columns, see [QC_METRICS.md](docs/QC_METRICS.md)) |
| `<sample>.cn_variability.csv` | CSV | Within-arm copy-number variability (four length-weighted areas) |
| `<sample>.jumble_hrd.csv` | CSV | JumbleHRD score over assumed tumor DNA fractions and cancer types |
| `<sample>.jumble_hrd.png` | PNG | JumbleHRD score curves by cancer type |
| `<sample>.jumble_snps.csv` | CSV | SNP allele ratios (requires SNP VCF) |
| `<sample>.png` | PNG | Copy number plot |

`<sample>` is the input file's base name without `.counts.RDS`, `.counts.tsv` or `.counts.tsv.gz` and then without `.bam`, or `prefix` when given. Columns and versioning:
[`inst/schema/output_schema.md`](inst/schema/output_schema.md).

## Quick Verification (bundled synthetic data)
To verify your installation using the small dataset included in the package:

```r
testdata_dir <- system.file("testdata", package = "JumbleCNV")
ref_file <- file.path(testdata_dir, "gene_panel/reference.RDS")
sample_file <- file.path(testdata_dir, "gene_panel/samples/test_sample_1.counts.RDS")

results <- run_jumble(sample_file, ref_file, output_dir = "test_run")
```

## License

JumbleCNV is released under the Apache License 2.0 (from version 0.7.0; earlier releases were GPL-3). Bundled
third-party resources keep their own terms; see `inst/COPYRIGHTS`.

### JumbleHRD training data

The bundled JumbleHRD model carries fitted coefficients only; no sample-level data is shipped. All underlying data used to fit the JumbleHRD model that falls under access control is available from Hartwig Medical Database (https://doi.org/10.83228/hmdb-hg38) approved by the independent data access board of Hartwig Medical Foundation and shared under DAR-523. The clinical and genomic data stored in the Hartwig Medical Database are collected with consent for research and data linkage with the Netherlands Cancer Registry (NCR).

We acknowledge, Hartwig Medical Foundation, Dutch hospitals, the Center of Personalized Cancer Treatment, the Netherlands Cancer Institute (Antoni van Leeuwenhoek hospital) and Netherlands Comprehensive Cancer Organisation (IKNL) for data collection and sharing.

### Development

AI coding assistants (Assisted-by: Claude, Anthropic; Gemini, Google; GPT, OpenAI) were used in the development of this
package, under the direction and review of the maintainers, who are responsible for its content.
