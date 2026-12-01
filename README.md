# JumbleCNV

**Copy Number Analysis of Short Read Sequencing Data**

JumbleCNV is an R package for copy number analysis, offering functions for counting reads, building reference panels, and calling copy number alterations (CNA). It supports both Targeted Sequencing (gene panels) and Whole Genome Sequencing (WGS).

*   **[NEWS](NEWS.md)**: Changelog.
*   **[Methods](docs/METHODS.md)**: Detailed algorithmic methods documentation.

> **Citation**: Mayrhofer, M. et al. "Sensitive detection of copy number alterations in samples with low circulating tumor DNA fraction." *MedRxiv* (2024). [doi:10.1101/2024.05.04.24306860](https://www.medrxiv.org/content/10.1101/2024.05.04.24306860v1)


## Features

*   **Copy Number Calling**: Segmented copy number plotting and calling.
*   **SNP evidence**: site classes and population frequencies per SNP, and the allelic imbalance per segment.
*   **JumbleHRD**: A bundled copy-number estimate of homologous-recombination deficiency, reported as a score over
    assumed tumour DNA fractions and cancer types (`docs/METHODS.md` 6.6;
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
Generate binned read counts from your BAM files. This produces `.counts.RDS` files.

**Targeted Sequencing (Gene Panel):**
```r
library(JumbleCNV)
generate_counts(
  bam_file = "sample.bam",
  target_bed = "targets.bed"
)
```

**Whole Genome Sequencing (WGS):**
```r
generate_counts(
  bam_file = "sample.bam",
  wgs_bin_size = 10000
)
```

### 2. Build Reference Panel
Create a reference panel using a set of "normal" (CNV-negative) count files.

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
  snp_vcf = "germline_snps.vcf.gz", # Optional: allele ratios and copy-number features
  gene_list = "genes.tsv",          # Optional: genes to label (format in ?run_jumble)
  hotspot_list = "hotspots.tsv",    # Optional: somatic variants to flag (format in ?run_jumble)
  output_dir = "jumble_results"
)

# Access segments and QC metrics
print(head(results$segments))
print(head(results$targets))
```

### 4. Generate Frankenplot Report (Optional)
Create an interactive HTML genome report from Jumble output files. Copy-number
feature curves are displayed when a Jumble feature table is supplied with `hrdtable`.
The main tumor overview is also written as a static PNG.

```r
hrd_table <- data.table::fread("jumble_results/tumor_sample.jumble_hrd.csv")

frankenplot(
  tumor_jumble_csv = "jumble_results/tumor_sample.jumble.csv",
  tumor_cns = "jumble_results/tumor_sample.cns",
  output_file = "tumor_sample_frankenplot.html",
  tumor_snp_vcf = "germline_snps.vcf.gz",       # Optional: SNP allele ratios
  somatic_vcf = "somatic_mutations.vcf.gz",      # Optional: somatic overlay
  germline_vcf = "germline_mutations.vcf.gz",    # Optional: germline overlay
  hrdtable = hrd_table,                         # Optional: the JumbleHRD score table
  gene_list = "genes.tsv",                      # Optional: genes to label; germline track
  hotspot_list = "hotspots.tsv",                # Optional: somatic variants to flag
  output_png = "tumor_sample_frankenplot.png"    # Optional: static tumor plot
)
```

The gene list sets which genes are labelled and shown in the Frankenplot germline track; the hotspot list sets which variants are flagged.

### Command Line Interface
JumbleCNV also includes wrapper scripts for pipeline integration:
*   `jumble-count.R`: Generate counts from BAM.
*   `jumble-reference.R`: Build a reference panel.
*   `jumble-run.R`: Run the full analysis.
*   `jumble-frankenplot.R`: Generate a Frankenplot HTML report from Jumble output files.

Find script locations with: `system.file("scripts", package = "JumbleCNV")`

Example Frankenplot wrapper call:

```sh
Rscript $(Rscript -e 'cat(system.file("scripts", "jumble-frankenplot.R", package = "JumbleCNV"))') \
  --jumble-csv jumble_results/tumor_sample.jumble.csv \
  --cns jumble_results/tumor_sample.cns \
  --output tumor_sample_frankenplot.html \
  --output-png tumor_sample_frankenplot.png \
  --tumor-snp-vcf germline_snps.vcf.gz \
  --somatic-vcf somatic_mutations.vcf.gz \
  --hrdtable jumble_results/tumor_sample.jumble_hrd.csv
```

## Output Files

`run_jumble()` generates the following files in `output_dir`:

| File | Format | Description |
|------|--------|-------------|
| `<sample>.manifest.tsv` | TSV | Package and schema versions, inputs (base names and md5), parameters of the run |
| `<sample>.jumble.csv` | CSV | Bin-level targets with log2 ratios and counts |
| `<sample>.cns` | TSV | CNVkit-compatible segment file |
| `<sample>.cnr` | TSV | CNVkit-compatible bin-level file |
| `<sample>_dnacopy.seg` | TSV | Segments in SEG layout (IGV, GISTIC) |
| `<sample>.genes.csv` | CSV | Per-gene table (requires gene annotation in the reference) |
| `<sample>.qc.csv` | CSV | QC metrics (21 columns, see [QC_METRICS.md](docs/QC_METRICS.md)) |
| `<sample>.cn_variability.csv` | CSV | Within-arm copy-number variability (four length-weighted areas) |
| `<sample>.jumble_hrd.csv` | CSV | JumbleHRD score over assumed tumour DNA fractions and cancer types |
| `<sample>.jumble_hrd.png` | PNG | JumbleHRD score curves by cancer type |
| `<sample>.jumble_snps.csv` | CSV | SNP allele ratios (requires SNP VCF) |
| `<sample>.png` | PNG | Copy number plot |

`<sample>` is the input file's base name, or `prefix` when given. Columns and versioning:
[`inst/schema/output_schema.md`](inst/schema/output_schema.md).

## Quick Verification (bundled synthetic data)
To verify your installation using the small dataset included in the package:

```r
testdata_dir <- system.file("testdata", package = "JumbleCNV")
ref_file <- file.path(testdata_dir, "gene_panel/reference.RDS")
sample_file <- file.path(testdata_dir, "gene_panel/samples/test_sample_1.counts.RDS")

results <- run_jumble(sample_file, ref_file, output_dir = "test_run")
```

## Licence

JumbleCNV is released under the Apache License 2.0 (from version 0.7.0; earlier releases were GPL-3). Bundled
third-party resources keep their own terms; see `inst/COPYRIGHTS`.

### JumbleHRD training data

The bundled JumbleHRD model carries fitted coefficients only; no sample-level data is shipped. All underlying data used to fit the JumbleHRD model that falls under access control is available from Hartwig Medical Database (https://doi.org/10.83228/hmdb-hg38) approved by the independent data access board of Hartwig Medical Foundation and shared under DAR-523. The clinical and genomic data stored in the Hartwig Medical Database are collected with consent for research and data linkage with the Netherlands Cancer Registry (NCR).

We acknowledge, Hartwig Medical Foundation, Dutch hospitals, the Center of Personalized Cancer Treatment, the Netherlands Cancer Institute (Antoni van Leeuwenhoek hospital) and Netherlands Comprehensive Cancer Organisation (IKNL) for data collection and sharing.

### Development

AI coding assistants were used in the development of this package, under the direction and review of the maintainers,
who are responsible for its content.
