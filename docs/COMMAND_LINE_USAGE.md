# Command-Line Usage

The JumbleCNV package provides command-line wrapper scripts for use in pipelines.

## Installation

After installing the package, the scripts are available in the package installation:

```r
# Find script location
system.file("scripts", package = "JumbleCNV")
```

Run a script by its path in that directory (`Rscript <dir>/jumble-run.R ...`), or add the directory to your `PATH` and run the scripts by name, as the examples below do:

```bash
# Add to ~/.bashrc or ~/.zshrc
export PATH="$PATH:$(Rscript -e 'cat(system.file("scripts", package="JumbleCNV"))')"
```

## Scripts

### 1. jumble-count.R

Generate read count files from BAM files.

**Single BAM:**
```bash
jumble-count.R -t targets.bed -b sample.bam
```

**All BAMs in the current directory (parallel):**
```bash
jumble-count.R -t targets.bed -c 4
```

**WGS mode:**
```bash
jumble-count.R -b sample.bam -w 10000
```

**Options:**
- `-t, --target FILE`: Target BED file (for targeted sequencing)
- `-b, --bam FILE`: Input BAM file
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
jumble-reference.R -i reference_counts/ -a biomart -o reference.RDS
```

**Options:**
- `-i, --input DIR`: Directory containing .counts.RDS files (required)
- `-a, --annotation SOURCE`: Annotation source: 'biomart' or path to an annotation RDS file [default: biomart]
- `-g, --genome GENOME`: Genome version: 'hg19' or 'hg38' [default: the build the count files name]
- `-o, --output FILE`: Output file path [default: auto-generated]
- `-c, --cores N`: Accepted but not used
- `-m, --metadata FILE`: Optional CSV with a `sample` column (count-file base names) and any of `specimen_type`, `assay`, `batch`; carried in the reference and stated in every run manifest
- `--exclude-long-fragments`: Mark the reference to use fragments ≤300 bp as the depth signal; runs against it follow

**Output:** `<target_bed>.reference.RDS`, or `wgs.reference.RDS` for count files made without a target BED

**Notes:**
- Warns when the input directory holds fewer than 4 count files (10-100 recommended)
- Use "normal-like" samples without CNV alterations
- All samples must use the same BED file

---

### 3. jumble-run.R

Run Jumble copy number analysis.

**Basic usage:**
```bash
jumble-run.R -r reference.RDS -b sample.bam -o output/
```

**With SNP VCF:**
```bash
jumble-run.R -r reference.RDS -b sample.counts.RDS -v sample.vcf.gz
```

**With SNP VCF and Somatic VCF:**
```bash
jumble-run.R -r reference.RDS -b sample.bam -v germline.vcf.gz -s somatic.vcf.gz -o output/
```

**Options:**
- `-r, --reference FILE`: Reference file (required)
- `-b, --bam FILE`: Input BAM, .counts.RDS, .counts.tsv or .counts.tsv.gz file (required)
- `-v, --vcf FILE`: Germline SNP VCF file for allele ratios and the allelic pass of the segmentation (optional)
- `-s, --somatic FILE`: Somatic VCF file for mutation overlay on plots (optional)
- `-o, --output DIR`: Output directory [default: current directory]
- `-m, --model FILE`: Model for the `hrd` slot, applied to the copy-number features (optional; applied beside the bundled JumbleHRD model)
- `-a, --alpha N`: Accepted but not applied, with a warning: segmentation uses α = 0.01 for panels and 10⁻⁵ for WGS (`docs/METHODS.md` 5.1)
- `-c, --correction METHOD`: `optim` (joint L1 + total-variation fit, default) or `rlm` (Huber regression)
- `--vcf-sample NAME`: Exact name of the tumor's column in the SNP VCF (optional)
- `--exclude-long-fragments`: Use fragments ≤300 bp as the depth signal; without it the reference's own setting applies
- `--short-fragment-track`: Also normalize the ≤150 bp fragment count into `log2_short` (research option, off by default)
- `-p, --prefix STR`: Prefix for the output file names [default: the input file's base name without `.counts.RDS`, `.counts.tsv` or `.counts.tsv.gz` and then without `.bam`]
- `--gene-list FILE`: Gene list whose genes are labeled (optional; format in `?run_jumble`)
- `--hotspot-list FILE`: Hotspot list whose somatic variants are flagged (optional; format in `?run_jumble`)
- `-V, --version`: Print the JumbleCNV version and exit

**Output files:**
- `<sample>.jumble.csv` - Normalized bin-level copy number data
- `<sample>.cns`, `<sample>.cnr`, `<sample>.seg` - Segments and bins in CNVkit and SEG layouts; positions 1-based and inclusive
- `<sample>.qc.csv` - QC metrics (12 columns, always generated)
- `<sample>.manifest.tsv` - Versions, inputs and parameters of the run
- `<sample>.cn_variability.csv` - Within-arm copy-number variability
- `<sample>.jumble_hrd.csv` - JumbleHRD score by assumed tumor DNA fraction and cancer type
- `<sample>.jumble_hrd.png` - JumbleHRD score curves by cancer type
- `<sample>.custom_hrd.csv` - a supplied model's score, with the columns of `<sample>.jumble_hrd.csv` except `calibrated` (with `--model`)
- `<sample>.jumble_snps.csv` - SNP allele ratios (if SNP VCF provided)
- `<sample>.genes.csv` - Per-gene table (if the reference carries gene annotation)
- `<sample>.png` - Copy number plot

`<sample>` is the input file's base name without `.counts.RDS`, `.counts.tsv` or `.counts.tsv.gz` and then without `.bam`, or `--prefix` when given; columns in `inst/schema/output_schema.md`.

---

## Complete Workflow Example

### Targeted Sequencing

```bash
# 1. Generate counts for all samples
jumble-count.R -t targets.bed -c 8

# 2. Build reference from normal samples
mkdir reference_counts
mv normal*.counts.RDS reference_counts/
jumble-reference.R -i reference_counts/ -o panel.reference.RDS

# 3. Run analysis on tumor samples
for sample in tumor*.counts.RDS; do
    vcf="${sample%.bam.counts.RDS}.vcf.gz"
    jumble-run.R -r panel.reference.RDS -b "$sample" -v "$vcf" -o results/
done
```

### Whole Genome Sequencing

```bash
# 1. Generate counts (WGS mode)
jumble-count.R -w 10000 -c 8

# 2. Build reference
mkdir wgs_reference_counts
mv normal*.counts.RDS wgs_reference_counts/
jumble-reference.R -i wgs_reference_counts/ -o wgs.reference.RDS

# 3. Run analysis
jumble-run.R -r wgs.reference.RDS -b tumor.bam.counts.RDS -o results/
```

---

## Comparison: Scripts vs R Package

| Feature | Command-Line Scripts | R Package Functions |
|---------|---------------------|---------------------|
| **Use Case** | Pipelines, production | Interactive analysis, development |
| **Installation** | Included in package | `library(JumbleCNV)` |
| **Syntax** | `jumble-run.R -r ref.RDS -b sample.bam` | `run_jumble(bam_file, reference_file)` |
| **Options** | Command-line flags | Function arguments |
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
    jumble-count.R -t ${bed} -b ${bam}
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
    jumble-run.R -r ${reference} -b ${counts} -v ${vcf}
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
        "jumble-count.R -t {input.bed} -b {input.bam}"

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
        "jumble-run.R -r {input.reference} -b {input.counts} -v {input.vcf} -p {wildcards.sample}"
```

---

## Notes

- All scripts require the JumbleCNV package to be installed
- VCF files should be bgzipped and indexed (.tbi) for best performance
- Use `--help` flag for detailed options: `jumble-run.R --help`
