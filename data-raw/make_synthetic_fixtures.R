# Synthetic package fixtures for JumbleCNV.
#
# Everything under inst/extdata/test_sample.bam* and inst/testdata/gene_panel/ is generated here from a seed. No
# sequencing sample contributed anything: reads are sampled from the hg19 reference sequence over a synthetic panel of
# exons from eight cancer genes on chromosomes 1 and 2, with copy-number events planted at stated tumour fractions.
# Network is used twice (Ensembl through biomaRt): once for exon coordinates, cached as the panel BED, and once inside
# build_reference() for the gene annotation. Run from the package root:
#
#   Rscript data-raw/make_synthetic_fixtures.R
#
# Outputs (all committed):
#   inst/testdata/gene_panel/synthetic_panel.bed              the panel (exons, up to 10 per gene)
#   inst/extdata/test_sample.bam, .bam.bai                     synthetic_sample_1's reads
#   inst/testdata/gene_panel/reference/ref_sample_[1-5].counts.RDS
#   inst/testdata/gene_panel/samples/test_sample_[12].counts.RDS
#   inst/testdata/gene_panel/samples/test_sample_1.vcf.gz, .tbi
#   inst/testdata/gene_panel/reference.RDS                     slim reference built from the five normals
#   inst/testdata/gene_panel/truth/planted_events.tsv          what was planted, per sample
#   inst/testdata/gene_panel/truth/samples.tsv                 tumour fraction, GC slope and seed per sample
#   inst/testdata/gene_panel/truth/test_sample_1_fragments.tsv.gz  every fragment in the BAM with its flag class
#   inst/testdata/README.md                                    provenance note

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(Biostrings)
  library(Rsamtools)
})
devtools::load_all(".", quiet = TRUE)

SEED <- 20261007L
set.seed(SEED)

GENOME_NAME <- "hg19"
CHROMLENGTH <- c("1" = 249250621, "2" = 243199373)
GENES <- c("SDHB", "ARID1A", "NRAS", "MCL1", "ALK", "MSH2", "MSH6", "IDH1")
MAX_EXONS_PER_GENE <- 10L
READ_LENGTH <- 100L
TARGET_DEPTH <- 80      # expected unflagged fragments per 200 bp target bin in a diploid sample
BACKGROUND_DEPTH <- 8   # expected unflagged fragments per 1 Mb background bin
NB_SIZE <- 60           # negative-binomial dispersion (larger is closer to Poisson)
FRAGMENT_MEAN <- 170; FRAGMENT_SD <- 45; FRAGMENT_MIN <- 100L; FRAGMENT_MAX <- 450L

hs <- BSgenome.Hsapiens.UCSC.hg19::Hsapiens
FIXED_DATE <- "synthetic fixture (see inst/testdata/README.md)"   # replaces run timestamps, so regenerated data files are byte-identical

# Ensembl is occasionally unavailable (HTTP 504); retry a few times before giving up.
with_retry <- function(expr, attempts = 4, wait = 20) {
  for (i in seq_len(attempts)) {
    out <- tryCatch(expr, error = function(e) e)
    if (!inherits(out, "error")) return(out)
    message(sprintf("  attempt %d failed: %s", i, conditionMessage(out)))
    if (i < attempts) Sys.sleep(wait)
  }
  stop(out)
}

testdata <- "inst/testdata/gene_panel"
extdata <- "inst/extdata"
dir.create(file.path(testdata, "reference"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(testdata, "samples"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(testdata, "truth"), recursive = TRUE, showWarnings = FALSE)
dir.create(extdata, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Panel: exon targets of the eight genes (cached as BED) --------------------------------------------------------
bed_file <- file.path(testdata, "synthetic_panel.bed")
if (!file.exists(bed_file)) {
  message("Fetching exon coordinates (Ensembl GRCh37) ...")
  mart <- with_retry(biomaRt::useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl", GRCh = 37))
  ex <- as.data.table(with_retry(biomaRt::getBM(
    attributes = c("external_gene_name", "chromosome_name", "exon_chrom_start", "exon_chrom_end"),
    filters = "hgnc_symbol", values = GENES, mart = mart)))
  setnames(ex, c("gene", "chromosome", "start", "end"))
  ex <- ex[chromosome %in% names(CHROMLENGTH)]
  targets <- rbindlist(lapply(split(ex, ex$gene), function(g) {
    gr <- reduce(GRanges(g$chromosome, IRanges(g$start, g$end)))
    if (length(gr) > MAX_EXONS_PER_GENE) gr <- gr[round(seq(1, length(gr), length.out = MAX_EXONS_PER_GENE))]
    data.table(chromosome = as.character(seqnames(gr)), start = start(gr) - 1L, end = end(gr), name = g$gene[1])
  }))
  setorder(targets, chromosome, start)
  fwrite(targets, bed_file, sep = "\t", col.names = FALSE)
  message(sprintf("Panel: %d targets from %d genes", nrow(targets), length(unique(targets$name))))
}
panel <- fread(bed_file, header = FALSE, col.names = c("chromosome", "start", "end", "name"))
panel[, chromosome := as.character(chromosome)]

# ---- 2. Bins exactly as the package defines them (so planted truth is per bin) -------------------------------------
raw_targets <- JumbleCNV:::load_target_bed(bed_file)
bins <- sort(c(JumbleCNV:::create_target_bins(raw_targets), JumbleCNV:::create_background_bins(raw_targets, CHROMLENGTH)))
bins_dt <- data.table(chromosome = as.character(seqnames(bins)), start = start(bins), end = end(bins))
bins_dt[, width := end - start + 1]
bins_dt[, is_target := width < 1e5]
bin_seq <- getSeq(hs, GRanges(paste0("chr", bins_dt$chromosome), IRanges(bins_dt$start, bins_dt$end)))
bins_dt[, gc := as.numeric(letterFrequency(bin_seq, "GC", as.prob = TRUE))]
message(sprintf("Bins: %d target, %d background", sum(bins_dt$is_target), sum(!bins_dt$is_target)))

# ---- 3. Samples and planted events ---------------------------------------------------------------------------------
# tumour_copies: total copies in tumour cells; major_fraction: share of those copies carried by one parental allele
# (0.5 = balanced; 1 = loss of heterozygosity; 0.9 = nine of ten copies from one allele).
gene_span <- panel[, .(start = min(start), end = max(end)), by = .(gene = name, chromosome)]
span <- function(g) gene_span[gene == g]
events <- rbindlist(list(
  data.table(sample = "test_sample_1", chromosome = span("SDHB")$chromosome, start = span("SDHB")$start - 2000,
             end = span("SDHB")$end + 2000, label = "SDHB homozygous deletion", tumour_copies = 0, major_fraction = 0.5),
  data.table(sample = "test_sample_1", chromosome = "2", start = 47500000, end = 48200000,
             label = "MSH2-MSH6 single-copy loss with LOH", tumour_copies = 1, major_fraction = 1),
  data.table(sample = "test_sample_1", chromosome = span("MCL1")$chromosome, start = span("MCL1")$start - 20000,
             end = span("MCL1")$end + 20000, label = "MCL1 amplification", tumour_copies = 10, major_fraction = 0.9),
  data.table(sample = "test_sample_2", chromosome = "2", start = 1, end = CHROMLENGTH[["2"]],
             label = "chromosome 2 gain", tumour_copies = 4, major_fraction = 0.75),
  data.table(sample = "test_sample_2", chromosome = span("NRAS")$chromosome, start = span("NRAS")$start - 2000,
             end = span("NRAS")$end + 2000, label = "NRAS homozygous deletion", tumour_copies = 0, major_fraction = 0.5)
))
samples <- data.table(
  sample = c(paste0("ref_sample_", 1:5), "test_sample_1", "test_sample_2"),
  role = c(rep("reference", 5), "test", "test"),
  tumour_fraction = c(0, 0, 0, 0, 0, 0.6, 0.3),
  gc_slope = c(-0.6, 0.4, 0.0, 0.9, -0.3, 0.2, -0.5),
  seed = SEED + seq_len(7)
)
events[samples, tumour_fraction := i.tumour_fraction, on = "sample"]
events[, expected_log2 := log2(((1 - tumour_fraction) * 2 + tumour_fraction * tumour_copies) / 2)]
events[, expected_major_baf := ((1 - tumour_fraction) * 1 + tumour_fraction * tumour_copies * major_fraction) /
                               ((1 - tumour_fraction) * 2 + tumour_fraction * tumour_copies)]

bin_state <- function(sample_name) {
  # per bin: tumour copies and major-allele fraction, diploid balanced where nothing is planted
  st <- data.table(tumour_copies = rep(2, nrow(bins_dt)), major_fraction = rep(0.5, nrow(bins_dt)))
  ev <- events[sample == sample_name]
  if (nrow(ev)) {
    ol <- findOverlaps(bins, GRanges(ev$chromosome, IRanges(ev$start, ev$end)))
    st$tumour_copies[queryHits(ol)] <- ev$tumour_copies[subjectHits(ol)]
    st$major_fraction[queryHits(ol)] <- ev$major_fraction[subjectHits(ol)]
  }
  st
}

# ---- 4. Read simulation -------------------------------------------------------------------------------------------
simulate_fragments <- function(sample_name) {
  s <- samples[sample == sample_name]
  set.seed(s$seed)
  st <- bin_state(sample_name)
  cn_factor <- ((1 - s$tumour_fraction) * 2 + s$tumour_fraction * st$tumour_copies) / 2
  gc_bias <- exp(s$gc_slope * (bins_dt$gc - 0.45) - 1.5 * (bins_dt$gc - 0.45)^2)
  mu <- ifelse(bins_dt$is_target, TARGET_DEPTH, BACKGROUND_DEPTH) * cn_factor * gc_bias
  n <- rnbinom(nrow(bins_dt), size = NB_SIZE, mu = mu)
  bin_idx <- rep(seq_len(nrow(bins_dt)), n)
  mid <- bins_dt$start[bin_idx] + floor(runif(length(bin_idx)) * bins_dt$width[bin_idx])
  len <- as.integer(pmin(pmax(round(rnorm(length(bin_idx), FRAGMENT_MEAN, FRAGMENT_SD)), FRAGMENT_MIN), FRAGMENT_MAX))
  fr <- data.table(chromosome = bins_dt$chromosome[bin_idx], bin = bin_idx, start = mid - len %/% 2L, length = len)
  fr[, end := start + length - 1L]
  fr <- fr[start >= 1L & end <= CHROMLENGTH[chromosome]]
  # flag classes: ok fragments, and flagged classes that show what the counter's flag mask does with them
  u <- runif(nrow(fr))
  fr[, flag_class := "ok"]
  fr[u < 0.015, flag_class := "qcfail"]
  extra_dup <- fr[flag_class == "ok"][runif(.N) < 0.035][, flag_class := "duplicate"]
  fr <- rbind(fr, extra_dup)
  fr[, first_forward := runif(.N) < 0.5]
  fr[, fragment_id := seq_len(.N)]
  setorder(fr, chromosome, start)
  fr
}

write_bam <- function(fr, sample_name, bam_path) {
  base_flag <- function(class) c(ok = 0L, qcfail = 512L, duplicate = 1024L)[class]
  # read 1 at the fragment start, read 2 ending at the fragment end; SAM stores both as forward reference sequence
  r2_start <- fr$end - READ_LENGTH + 1L
  f1 <- ifelse(fr$first_forward, 99L, 163L) + base_flag(fr$flag_class)   # paired, proper, mate reverse/this reverse
  f2 <- ifelse(fr$first_forward, 147L, 83L) + base_flag(fr$flag_class)
  qname <- sprintf("%s:%07d", sample_name, fr$fragment_id)
  recs <- rbind(
    data.table(qname, flag = f1, rname = fr$chromosome, pos = fr$start, mapq = 60L, cigar = paste0(READ_LENGTH, "M"),
               rnext = "=", pnext = r2_start, tlen = fr$length),
    data.table(qname, flag = f2, rname = fr$chromosome, pos = r2_start, mapq = 60L, cigar = paste0(READ_LENGTH, "M"),
               rnext = "=", pnext = fr$start, tlen = -fr$length)
  )
  # secondary and supplementary records: single reads, excluded by flag, at a shifted position
  ok <- fr[flag_class == "ok"]
  sec <- ok[runif(.N) < 0.01]
  sup <- ok[runif(.N) < 0.01]
  if (nrow(sec)) recs <- rbind(recs, data.table(qname = sprintf("%s:%07d", sample_name, sec$fragment_id), flag = 256L + 16L,
    rname = sec$chromosome, pos = pmax(1L, sec$start - 5000L), mapq = 0L, cigar = paste0(READ_LENGTH, "M"),
    rnext = "*", pnext = 0L, tlen = 0L))
  if (nrow(sup)) recs <- rbind(recs, data.table(qname = sprintf("%s:%07d", sample_name, sup$fragment_id), flag = 2048L,
    rname = sup$chromosome, pos = sup$start + 7000L, mapq = 60L, cigar = paste0(READ_LENGTH, "M"),
    rnext = "*", pnext = 0L, tlen = 0L))
  recs <- recs[pos + READ_LENGTH - 1L <= CHROMLENGTH[rname]]
  recs[, seq := as.character(getSeq(hs, GRanges(paste0("chr", rname), IRanges(pos, pos + READ_LENGTH - 1L))))]
  recs[, qual := strrep("I", READ_LENGTH)]
  setorder(recs, rname, pos)
  sam <- tempfile(fileext = ".sam")
  writeLines(c("@HD\tVN:1.6\tSO:unsorted",
               sprintf("@SQ\tSN:%s\tLN:%d", names(CHROMLENGTH), as.integer(CHROMLENGTH)),
               sprintf("@RG\tID:%s\tSM:%s\tPL:ILLUMINA\tLB:synthetic", sample_name, sample_name),
               "@PG\tID:make_synthetic_fixtures\tPN:JumbleCNV data-raw/make_synthetic_fixtures.R"), sam)
  fwrite(recs[, .(qname, flag, rname, pos, mapq, cigar, rnext, pnext, tlen, seq, qual)], sam, sep = "\t",
         col.names = FALSE, quote = FALSE, append = TRUE)
  asBam(sam, destination = sub("\\.bam$", "", bam_path), overwrite = TRUE, indexDestination = TRUE)
  unlink(sam)
  invisible(bam_path)
}

# ---- 5. SNP VCF for test_sample_1 ------------------------------------------------------------------------------------
write_snp_vcf <- function(fr, sample_name, vcf_gz) {
  set.seed(samples[sample == sample_name]$seed + 100L)
  st <- bin_state(sample_name)
  tf <- samples[sample == sample_name]$tumour_fraction
  tb <- which(bins_dt$is_target)
  # two sites per target bin; depth follows the bin's unflagged fragment count
  depth_by_bin <- fr[flag_class == "ok", .N, by = bin]
  idx <- rep(tb, each = 2)
  pos <- bins_dt$start[idx] + sample.int(190L, length(idx), replace = TRUE) + 4L
  ref <- as.character(getSeq(hs, GRanges(paste0("chr", bins_dt$chromosome[idx]), IRanges(pos, pos))))
  alt <- vapply(ref, function(b) sample(setdiff(c("A", "C", "G", "T"), b), 1), character(1))
  dp_mean <- depth_by_bin[match(idx, bin)]$N
  dp_mean[is.na(dp_mean)] <- 0
  dp <- rpois(length(idx), pmax(dp_mean * 1.1, 1))
  hom <- runif(length(idx)) < 0.35
  copies <- st$tumour_copies[idx]; major <- st$major_fraction[idx]
  major_baf <- ((1 - tf) + tf * copies * major) / ((1 - tf) * 2 + tf * copies)
  major_baf[!is.finite(major_baf)] <- 0.5
  alt_is_major <- runif(length(idx)) < 0.5
  p_alt <- ifelse(hom, 0.995, ifelse(alt_is_major, major_baf, 1 - major_baf))
  ad <- rbinom(length(idx), dp, p_alt)
  keep <- ref %in% c("A", "C", "G", "T") & dp > 0
  v <- data.table(chromosome = bins_dt$chromosome[idx], pos, ref, alt, dp, ad, gt = ifelse(hom, "1/1", "0/1"))[keep]
  v <- unique(v, by = c("chromosome", "pos"))
  setorder(v, chromosome, pos)
  vcf <- sub("\\.gz$", "", vcf_gz)
  writeLines(c("##fileformat=VCFv4.2",
               sprintf("##contig=<ID=%s,length=%d>", names(CHROMLENGTH), as.integer(CHROMLENGTH)),
               "##source=JumbleCNV data-raw/make_synthetic_fixtures.R (synthetic; no sample contributed)",
               '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
               '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles">',
               '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
               paste0("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t", sample_name)), vcf)
  fwrite(v[, .(chromosome, pos, ".", ref, alt, ".", "PASS", ".", "GT:AD:DP", sprintf("%s:%d,%d:%d", gt, dp - ad, ad, dp))],
         vcf, sep = "\t", col.names = FALSE, quote = FALSE, append = TRUE)
  bgzip(vcf, dest = vcf_gz, overwrite = TRUE)
  indexTabix(vcf_gz, format = "vcf")
  unlink(vcf)
  invisible(nrow(v))
}

# ---- 6. Generate ----------------------------------------------------------------------------------------------------
tmp <- tempfile("synthetic_bams_"); dir.create(tmp)
count_paths <- character()
for (nm in samples$sample) {
  message("Simulating ", nm, " ...")
  fr <- simulate_fragments(nm)
  bam <- file.path(tmp, paste0(nm, ".bam"))
  write_bam(fr, nm, bam)
  counts <- generate_counts(bam, target_bed = bed_file)
  counts$input_bam_file <- basename(bam)
  counts$target_bed_file <- basename(bed_file)
  counts$date_count <- FIXED_DATE
  sub_dir <- if (samples[sample == nm]$role == "reference") "reference" else "samples"
  count_paths[nm] <- file.path(testdata, sub_dir, paste0(nm, ".counts.RDS"))
  saveRDS(counts, count_paths[nm])
  if (nm == "test_sample_1") {
    file.copy(bam, file.path(extdata, "test_sample.bam"), overwrite = TRUE)
    file.copy(paste0(bam, ".bai"), file.path(extdata, "test_sample.bam.bai"), overwrite = TRUE)
    fwrite(fr[, .(chromosome, start, length, flag_class, first_forward)],
           file.path(testdata, "truth", "test_sample_1_fragments.tsv.gz"), sep = "\t", compress = "gzip")
    n_snps <- write_snp_vcf(fr, nm, file.path(testdata, "samples", "test_sample_1.vcf.gz"))
    message(sprintf("  %d SNP sites written", n_snps))
  }
}

message("Building reference from the five normals (Ensembl annotation through biomaRt) ...")
# The genome-wide gene annotation is cached (ignored by git; several MB) so a rerun needs Ensembl only once.
annotation_cache <- "data-raw/cache/gene_annotation_hg19.RDS"
if (!file.exists(annotation_cache)) {
  dir.create(dirname(annotation_cache), showWarnings = FALSE, recursive = TRUE)
  saveRDS(with_retry(JumbleCNV:::generate_gene_annotation(genome = GENOME_NAME)), annotation_cache)
}
ref <- build_reference(count_files = unname(count_paths[samples[role == "reference"]$sample]),
                       annotation_source = annotation_cache, genome = GENOME_NAME,
                       output_file = file.path(tmp, "unused.reference.RDS"))
ref$samples <- basename(ref$samples)
ref$date <- FIXED_DATE
for (f in c("allgenes", "allexons", "cancergenes_clinseq", "cytobands", "built", "composition")) ref[[f]] <- NULL
ref$reference_schema_version <- "slim"
ref$annotation_policy <- list(default_mode = "auto", embedded_annotation = FALSE,
                              created_by = "JumbleCNV data-raw/make_synthetic_fixtures.R")
saveRDS(ref, file.path(testdata, "reference.RDS"))

fwrite(events[, .(sample, label, chromosome, start, end, tumour_copies, major_fraction, tumour_fraction,
                  expected_log2 = round(expected_log2, 3), expected_major_baf = round(expected_major_baf, 3))],
       file.path(testdata, "truth", "planted_events.tsv"), sep = "\t")
fwrite(samples, file.path(testdata, "truth", "samples.tsv"), sep = "\t")

ensembl_release <- tryCatch({
  # the GRCh37 mart reports its own release
  marts <- biomaRt::listMarts(host = "https://grch37.ensembl.org")
  as.character(marts$version[marts$biomart == "ENSEMBL_MART_ENSEMBL"][1])
}, error = function(e) "unknown")

writeLines(c(
  "# Synthetic package fixtures",
  "",
  "Two fixture sets: `gene_panel/` (below) and `engine_synthetic/` (a simulated panel with planted tumors; see",
  "`engine_synthetic/README.md`).",
  "",
  "Every file under `inst/testdata/gene_panel/` and `inst/extdata/test_sample.bam*` is generated by",
  "`data-raw/make_synthetic_fixtures.R` from one seed. No sequencing sample contributed anything: reads are sampled",
  "from the hg19 reference sequence (BSgenome.Hsapiens.UCSC.hg19) over a synthetic panel of exons from eight cancer",
  "genes on chromosomes 1 and 2, with copy-number events planted at stated tumor fractions. The fixtures are not",
  "evidence of performance.",
  "",
  sprintf("- Seed: %d. Generated: %s. Ensembl release at generation (GRCh37 mart): %s.", SEED, format(Sys.Date()), ensembl_release),
  sprintf("- Panel: %d exon targets from %s; BAM header holds chromosomes 1 and 2 only (hg19 lengths).",
          nrow(panel), paste(GENES, collapse = ", ")),
  sprintf("- Depth: %d expected fragments per 200 bp target bin, %d per 1 Mb background bin, negative-binomial size %d;",
          TARGET_DEPTH, BACKGROUND_DEPTH, NB_SIZE),
  sprintf("  fragment length N(%d, %d) clipped to [%d, %d]; read length %d; MAPQ 60; a sample-specific GC slope.",
          FRAGMENT_MEAN, FRAGMENT_SD, FRAGMENT_MIN, FRAGMENT_MAX, READ_LENGTH),
  "- Flagged records: QC-fail pairs (1.5 %), duplicate pairs (3.5 % of ok fragments), secondary and supplementary",
  "  single reads (1 % each). `truth/test_sample_1_fragments.tsv.gz` lists every fragment of `test_sample.bam` with",
  "  its class. The counts files here are the midpoint counts of all facing pairs, duplicate and QC-fail pairs included",
  "  (`tests/testthat/test-planted-truth.R`).",
  "- Samples (`truth/samples.tsv`): five event-free normals (`ref_sample_1..5`), `test_sample_1` (tumor fraction 0.6;",
  "  SNP VCF), `test_sample_2` (tumor fraction 0.3; no VCF). Planted events with expected log2 ratio and major-allele",
  "  B-allele fraction: `truth/planted_events.tsv`.",
  "- SNP VCF: two sites per target bin, 35 % homozygous-alternate, allele depths binomial around the planted",
  "  B-allele fraction; reference allele from the genome, alternate allele random.",
  "- `reference.RDS`: `build_reference()` on the five normals, slimmed (embedded annotation removed, schema `slim`).",
  "- Because half of this small panel is altered in each test sample, the centering of absolute log2 values is shifted",
  "  (about +0.25 in test_sample_1, -0.15 in test_sample_2). Tests therefore assert log2 contrasts against the sample's",
  "  unaffected target bins, which match the planted expectations within about 0.15.",
  "",
  "Regenerate with `Rscript data-raw/make_synthetic_fixtures.R` from the package root (network needed for Ensembl)."
), "inst/testdata/README.md")

message("Done.")
