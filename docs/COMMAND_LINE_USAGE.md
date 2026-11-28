# Command-Line Usage

The JumbleCNV package provides command-line wrapper scripts for use in pipelines.

## Installation

After installing the package, the scripts are available in the package installation:

```r
# Find script location
system.file("scripts", package = "JumbleCNV")
```

Or add to your PATH:

```bash
# Add to ~/.bashrc or ~/.zshrc
export PATH="$PATH:$(Rscript -e 'cat(system.file("scripts", package="JumbleCNV"))')"
```

## Scripts

### 1. jumble-count.R

Generate read count files from BAM files.

**Single BAM:**
```bash
Rscript jumble-count.R -t targets.bed -b sample.bam
```

**All BAMs in the current directory (parallel):**
```bash
Rscript jumble-count.R -t targets.bed -c 4
```

**WGS mode:**
```bash
Rscript jumble-count.R -b sample.bam -w 10000
```

**Options:**
- `-t, --target FILE`: Target BED file (for targeted sequencing)
- `-b, --bam FILE`: Input BAM file (sorted and indexed)
- `-c, --cores N`: Number of cores for parallel processing [default: 1]
- `-w, --wgs-bin-size N`: Bin size for WGS mode [default: 10000]
- `-o, --output DIR`: Output directory [default: current directory]
- `--count-source KIND`: Kind of count, `fragment_midpoint_inward` (pairs whose reads face each other) or `fragment_midpoint` (pairs the aligner flagged as proper); must be the kind of the reference the counts are run against [default: fragment_midpoint_inward]

**Output:** `<input_bam>.counts.RDS`

---

### 2. jumble-reference.R

Build a reference panel from count files.

**Usage:**
```bash
Rscript jumble-reference.R -i reference_counts/ -a biomart -o reference.RDS -c 4
```

**Options:**
- `-i, --input DIR`: Directory containing .counts.RDS files (required)
- `-a, --annotation SOURCE`: Annotation source: 'biomart' or path to folder [default: biomart]
- `-g, --genome GENOME`: Genome version: 'hg19' or 'hg38' [default: hg19]
- `-o, --output FILE`: Output file path [default: auto-generated]
- `-c, --cores N`: Number of cores [default: 1]
- `-m, --metadata FILE`: Optional CSV with a `sample` column (count-file base names) and any of `specimen_type`, `assay`, `batch`; carried in the reference and stated in every run manifest
- `--exclude-long-fragments`: Mark the reference to use fragments ≤300 bp as the depth signal; runs against it follow

**Output:** `<target_bed>.reference.RDS`

**Notes:**
- Requires 4+ reference samples (10-100 recommended)
- Use "normal-like" samples without CNV alterations
- All samples must use the same BED file

---

### 3. jumble-run.R

Run Jumble copy number analysis.

**Basic usage:**
```bash
Rscript jumble-run.R -r reference.RDS -b sample.bam -o output/
```

**With SNP VCF:**
```bash
Rscript jumble-run.R -r reference.RDS -b sample.counts.RDS -v sample.vcf.gz
```

**With SNP VCF and Somatic VCF:**
```bash
Rscript jumble-run.R -r reference.RDS -b sample.bam -v germline.vcf.gz -s somatic.vcf.gz -o output/
```

**Options:**
- `-r, --reference FILE`: Reference file (required)
- `-b, --bam FILE`: Input BAM or .counts.RDS file (required)
- `-v, --vcf FILE`: Germline SNP VCF file for allele ratios and copy-number features (optional)
- `-s, --somatic FILE`: Somatic VCF file for mutation overlay on plots (optional)
- `-o, --output DIR`: Output directory [default: current directory]
- `-m, --model FILE`: Model for the `hrd` slot, applied to the copy-number features (optional; applied beside the bundled JumbleHRD model)
- `-a, --alpha N`: Accepted but not applied: segmentation uses α = 0.01 for panels and 10⁻⁵ for WGS (`docs/METHODS.md` 5.1)
- `-c, --correction METHOD`: `optim` (joint L1 + total-variation fit, default) or `rlm` (Huber regression)
- `--vcf-sample NAME`: Exact name of the tumour's column in the SNP VCF (optional)
- `--exclude-long-fragments`: Use fragments ≤300 bp as the depth signal; without it the reference's own setting applies
- `--short-fragment-track`: Also normalise the ≤150 bp fragment count into `log2_short` (research option, off by default)
- `-p, --prefix STR`: Prefix for the output file names [default: the input file's base name]
- `--gene-list FILE`: Gene list whose genes are labelled (optional; format in `?run_jumble`)
- `--hotspot-list FILE`: Hotspot list whose somatic variants are flagged (optional; format in `?run_jumble`)
- `-V, --version`: Print the JumbleCNV version and exit

**Output files:**
- `<sample>.jumble.csv` - Normalized bin-level copy number data
- `<sample>.cns`, `<sample>.cnr`, `<sample>_dnacopy.seg` - Segments and bins in CNVkit and SEG layouts
- `<sample>.qc.csv` - QC metrics (21 columns, always generated)
- `<sample>.manifest.tsv` - Versions, inputs and parameters of the run
- `<sample>.cn_variability.csv` - Within-arm copy-number variability
- `<sample>.jumble_hrd.csv` - JumbleHRD score by assumed tumour DNA fraction and cancer type
- `<sample>.jumble_hrd.png` - JumbleHRD score curves by cancer type
- `<sample>.custom_hrd.csv` - a supplied model's score, same shape (with `--model`)
- `<sample>.jumble_snps.csv` - SNP allele ratios (if SNP VCF provided)
- `<sample>.genes.csv` - Per-gene table (if the reference carries gene annotation)
- `<sample>.png` - Copy number plot

`<sample>` is the input file's base name, or `--prefix` when given; columns in `inst/schema/output_schema.md`.

---

### 4. jumble-frankenplot.R

Generate a Frankenplot HTML report from Jumble copy-number outputs. The wrapper
also writes the main tumor overview figure as a static PNG.

**Basic usage:**
```bash
Rscript jumble-frankenplot.R -j sample.jumble.csv -c sample.cns -o sample.frankenplot.html
```

**With explicit static PNG path:**
```bash
Rscript jumble-frankenplot.R -j sample.jumble.csv -c sample.cns -o sample.frankenplot.html --output-png sample.frankenplot.png
```

**Options:**
- `-j, --jumble-csv FILE`: Tumor .jumble.csv file (required)
- `-c, --cns FILE`: Tumor .cns segment file (required)
- `-o, --output FILE`: Output HTML report file (required)
- `--output-png FILE`: Static tumor overview PNG [default: output HTML path with .png extension]
- `--normal-jumble-csv FILE`: Normal .jumble.csv file (optional)
- `--normal-cns FILE`: Normal .cns segment file (optional)
- `--tumor-snp-vcf FILE`: Tumor SNP VCF for allele-ratio plotting (optional)
- `--normal-snp-vcf FILE`: Normal SNP VCF for allele-ratio plotting (optional)
- `-s, --somatic-vcf FILE`: Somatic mutation VCF for variant overlay (optional)
- `--germline-vcf FILE`: Germline mutation VCF for variant overlay (optional)
- `--tumor-sample-name NAME`, `--normal-sample-name NAME`: Sample-name hints for choosing the VCF columns (optional)
- `-g, --genome GENOME`: `hg19` or `hg38` [default: detected]
- `--hrdtable FILE`: JumbleHRD score table `<sample>.jumble_hrd.csv` (optional)
- `--qc-file FILE`: QC metrics CSV file (optional; auto-detected when omitted)
- `--dpyd-json FILE`, `--dpyd-csv FILE`: DPYD genotyping result and evidence for the report's DPYD tab (optional)
- `--gene-list FILE`: Gene list whose genes are labelled and whose rare germline variants are shown (optional; without it the germline track is empty)
- `--hotspot-list FILE`: Hotspot list whose somatic variants are flagged (optional)

**Output files:**
- `<sample>.frankenplot.html` - Interactive Frankenplot report
- `<sample>.frankenplot.png` - Static main tumor overview plot

---

## Complete Workflow Example

### Targeted Sequencing

```bash
# 1. Generate counts for all samples
Rscript jumble-count.R -t targets.bed -c 8

# 2. Build reference from normal samples
mkdir reference_counts
mv normal*.counts.RDS reference_counts/
Rscript jumble-reference.R -i reference_counts/ -o panel.reference.RDS -c 4

# 3. Run analysis on tumor samples
for sample in tumor*.counts.RDS; do
    vcf="${sample%.counts.RDS}.vcf.gz"
    Rscript jumble-run.R -r panel.reference.RDS -b "$sample" -v "$vcf" -o results/
done
```

### Whole Genome Sequencing

```bash
# 1. Generate counts (WGS mode)
Rscript jumble-count.R -w 10000 -c 8

# 2. Build reference
mkdir wgs_reference_counts
mv normal*.counts.RDS wgs_reference_counts/
Rscript jumble-reference.R -i wgs_reference_counts/ -o wgs.reference.RDS -c 4

# 3. Run analysis
Rscript jumble-run.R -r wgs.reference.RDS -b tumor.counts.RDS -o results/
```

---

## Comparison: Scripts vs R Package

| Feature | Command-Line Scripts | R Package Functions |
|---------|---------------------|---------------------|
| **Use Case** | Pipelines, production | Interactive analysis, development |
| **Installation** | Included in package | `library(JumbleCNV)` |
| **Syntax** | `Rscript jumble-run.R -r ref.RDS -b sample.bam` | `run_jumble(bam_file, reference_file)` |
| **Options** | Command-line flags | Function arguments |
| **Parallelization** | `-c` flag | `cores` argument |
| **Output** | Files to disk | R objects + files |
| **Integration** | Shell scripts, workflows | R scripts, notebooks |

---

## Pipeline Integration

### Nextflow Example

```groovy
process jumble_count {
    input:
    path bam
    path bed
    
    output:
    path "${bam}.counts.RDS"
    
    script:
    """
    Rscript jumble-count.R -t ${bed} -b ${bam}
    """
}

process jumble_run {
    input:
    path counts
    path reference
    path vcf
    
    output:
    path "*.jumble.csv"
    path "*.cns"
    path "*.qc.csv"
    path "*.png"
    
    script:
    """
    Rscript jumble-run.R -r ${reference} -b ${counts} -v ${vcf}
    """
}
```

### Snakemake Example

```python
rule jumble_count:
    input:
        bam = "{sample}.bam",
        bed = "targets.bed"
    output:
        "{sample}.bam.counts.RDS"
    shell:
        "Rscript jumble-count.R -t {input.bed} -b {input.bam}"

rule jumble_run:
    input:
        counts = "{sample}.bam.counts.RDS",
        reference = "reference.RDS",
        vcf = "{sample}.vcf.gz"
    output:
        "{sample}.jumble.csv",
        "{sample}.cns",
        "{sample}.png"
    shell:
        "Rscript jumble-run.R -r {input.reference} -b {input.counts} -v {input.vcf} -p {wildcards.sample}"
```

---

## Notes

- All scripts require the JumbleCNV package to be installed
- BAM files must be sorted and indexed (.bai)
- VCF files should be bgzipped and indexed (.tbi) for best performance
- Use `--help` flag for detailed options: `Rscript jumble-run.R --help`
