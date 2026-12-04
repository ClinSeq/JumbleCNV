# Scripts

## Command-line wrappers

`jumble-count.R`, `jumble-reference.R` and `jumble-run.R` run the package's main functions from the shell; each prints its options with `--help`.

## How the bundled data were made

Scripts in `data-raw/` are in the source repository (https://github.com/ClinSeq/JumbleCNV) and are left out of the built package; run them from the package root. Terms of third-party resources: `inst/COPYRIGHTS`.

| File | Made by | Source |
|---|---|---|
| `inst/extdata/test_sample.bam`, `.bai`; `inst/testdata/gene_panel/` | `data-raw/make_synthetic_fixtures.R` | Simulated from the hg19 reference sequence and Ensembl GRCh37 exon coordinates; see `inst/testdata/README.md` |
| `inst/extdata/gene_annotation_hg19_chr1_chr2.rds` | `data-raw/make_vignette_annotation.R` | Ensembl GRCh37 genes and exons on chromosomes 1 and 2, through biomaRt |
| `inst/testdata/engine_synthetic/` | `data-raw/make_engine_synthetic_fixtures.R` | Simulated panel design, normals and tumours on the hg19 reference sequence; see `inst/testdata/engine_synthetic/README.md` |
| `inst/extdata/jumble_hrd_model.json` | `data-raw/make_hrd_model_json.R` | The JumbleHRD model built in code (`jumble_hrd_model()`) |
| `inst/extdata/cytoband_hg19.rds`, `cytoband_hg38.rds` | `data-raw/make_cytobands.R` | UCSC Genome Browser cytoBand tables for hg19 and hg38 |
| `tests/testthat/baseline/` | `data-raw/make_test_baselines.R` | Outputs of the package on the synthetic fixtures |
