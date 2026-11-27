# Jumble fixtures derived from a separate synthetic panel set (a stated simulator fitted to aggregate summaries): a stratified subset of its
# samples in the shapes Jumble reads (counts files over the set's bin design, a reference built from synthetic
# normals, SNP VCFs with a matched-normal column and population frequencies, somatic VCFs), with homozygous sites
# and a planted contamination fraction added by resampling from the set's expected values. Synthetic on synthetic:
# nothing here comes from a sequenced sample. Run from the package root:
#   Rscript data-raw/make_engine_synthetic_fixtures.R <directory of the synthetic set>
# Writes inst/testdata/engine_synthetic/ (see its README.md for provenance and the generation rules).
suppressMessages({
  library(data.table); library(GenomicRanges); library(IRanges); library(Rsamtools)
  devtools::load_all(".", quiet = TRUE)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript data-raw/make_engine_synthetic_fixtures.R <synthetic set directory>")
set_dir <- args[1]
SEED <- 20261010L
CHROMS <- as.character(1:4)
N_NORMALS <- 6L
GENOME <- "hg19"
FIXED_DATE <- "2026-10-10"
out <- "inst/testdata/engine_synthetic"
for (d in c("reference", "samples", "truth")) dir.create(file.path(out, d), showWarnings = FALSE, recursive = TRUE)
set.seed(SEED)

manifest <- fread(file.path(set_dir, "manifest.tsv"))
state <- readRDS(file.path(set_dir, "sample_state.rds"))
rb_all <- readRDS(file.path(set_dir, "reference_bins.rds"))
cb <- readRDS(file.path(set_dir, "cnv_bins.rds"))
snps_all <- readRDS(file.path(set_dir, "snp_evidence.rds"))
sv <- readRDS(file.path(set_dir, "small_variants.rds"))
svt <- readRDS(file.path(set_dir, "small_variant_truth.rds"))

# ---- 1. Sample selection: eight tumours stratified by ploidy and purity ------------------------------
state[, f_mode := purity * ploidy / (purity * ploidy + 2 * (1 - purity))]
pick <- function(pl, target_purity) {
  cand <- state[ploidy == pl & quality_state == "typical" & !(synthetic_sample_id %in% chosen)]
  cand[which.min(abs(purity - target_purity))]$synthetic_sample_id
}
chosen <- character(0)
plan <- data.table(ploidy = c(2, 2, 2, 2, 2, 3, 3, 4), target_purity = c(0.08, 0.15, 0.3, 0.5, 0.8, 0.2, 0.6, 0.4),
                   alpha = c(0, 0.02, 0.05, 0.1, 0, 0.03, 0.08, 0.15))
for (i in seq_len(nrow(plan))) chosen <- c(chosen, pick(plan$ploidy[i], plan$target_purity[i]))
plan[, synthetic_sample_id := chosen]
tumours <- state[plan, on = "synthetic_sample_id"]
tumours[, sample := sprintf("engine_t%d", seq_len(.N))]

# ---- 2. Bins: the set's target bins on the chosen chromosomes, as a BED that Jumble's bin rules reproduce --------
rb <- rb_all[chromosome %in% CHROMS & is_target == TRUE][order(chromosome_order, start)]
bed_file <- file.path(out, "engine_panel.bed")
# width-100 intervals centred on the 200 bp bins: create_target_bins() extends by 50 bp each side and its tiling
# starts one base after the extended start, hence the 49 and 51
fwrite(rb[, .(chromosome, start = start + 49L, end = end - 51L)], bed_file, sep = "\t", col.names = FALSE)
raw_targets <- JumbleCNV:::load_target_bed(bed_file)
target_ranges <- JumbleCNV:::create_target_bins(raw_targets)
chromlength <- GenomeInfoDb::seqlengths(BSgenome.Hsapiens.UCSC.hg19::Hsapiens)[paste0("chr", CHROMS)]
names(chromlength) <- CHROMS
bg_ranges <- JumbleCNV:::create_background_bins(raw_targets, chromlength)
ranges <- sort(c(target_ranges, bg_ranges))
GenomeInfoDb::seqlevelsStyle(ranges) <- "Ensembl"
rdt <- data.table(chromosome = as.character(seqnames(ranges)), start = start(ranges), end = end(ranges), width = width(ranges))
rdt[, idx := .I]
key <- rdt[rb[, .(chromosome, start, end, bin_id)], on = c("chromosome", "start", "end"), nomatch = NULL]
stopifnot(nrow(key) == nrow(rb))  # every target bin of the set is one Jumble bin with the same coordinates
rdt[key, bin_id := i.bin_id, on = "idx"]
message(sprintf("Bins: %d target (all %d bins of the set matched), %d background", nrow(key), nrow(rb), nrow(rdt) - nrow(key)))

# ---- 3. Per-bin baseline from all 200 samples ------------------------------------------------------------------
# The set's `depth` column is a per-bin coverage draw that does not carry the sample's copy-number signal (its
# correlation with the set's own `observed_log2` is nil), so counts are built as Poisson draws
# around a per-bin baseline times 2^observed_log2, which is the set's bin evidence. The baseline is the median depth
# of each bin over all 200 samples, which carries the bin-level (GC and design) structure.
cb <- cb[bin_id %in% rb$bin_id]
baseline <- cb[, .(base = median(depth)), by = bin_id]
baseline <- baseline[rb[, .(bin_id, gc)], on = "bin_id"]
bg_density <- 0.01  # background counts per base pair relative to the target per-base density

make_counts <- function(target_counts_by_bin, sample_label, lib = 1) {
  cnt <- integer(nrow(rdt))
  tc <- target_counts_by_bin[rdt[!is.na(bin_id)], on = "bin_id"]
  cnt[rdt[!is.na(bin_id)]$idx] <- as.integer(tc$count)
  med <- median(tc$count)
  bg <- rdt[is.na(bin_id)]
  cnt[bg$idx] <- rpois(nrow(bg), lib * med * bg_density * bg$width / 200)
  list(input_bam_file = paste0(sample_label, ".synthetic.bam"), target_bed_file = basename(bed_file), date_count = FIXED_DATE,
       bed = raw_targets, ranges = ranges, chromlength = chromlength, genome = GENOME, flag = 2816L,
       count = cnt, count_short = as.integer(rbinom(length(cnt), cnt, 0.35)),
       count_medium = as.integer(rbinom(length(cnt), cnt, 0.7)),
       count_source = "fragment_midpoint", counts_schema_version = "1")
}

# ---- 4. Synthetic normals: baseline x library size x a GC slope x lognormal noise, Poisson ------------------------
normal_paths <- character(0)
gc_centre <- mean(baseline$gc)
for (j in seq_len(N_NORMALS)) {
  lib <- runif(1, 0.7, 1.3); gc_slope <- runif(1, -0.6, 0.6)
  mu <- baseline$base * lib * exp(gc_slope * (baseline$gc - gc_centre)) * exp(rnorm(nrow(baseline), 0, 0.05))
  tcb <- data.table(bin_id = baseline$bin_id, count = rpois(nrow(baseline), mu))
  nm <- sprintf("engine_n%d", j)
  normal_paths[nm] <- file.path(out, "reference", paste0(nm, ".counts.RDS"))
  saveRDS(make_counts(tcb, nm, lib), normal_paths[nm], compress = "xz")
}

# ---- 5. Reference from the normals; a stub annotation so that tests can rebuild it without Ensembl --------------
annotation_cache <- "data-raw/cache/gene_annotation_hg19.RDS"
annot <- readRDS(annotation_cache)
stub <- lapply(annot, function(x) if (is.data.frame(x)) x[0] else x)
saveRDS(stub, file.path(out, "annotation_stub.RDS"))
tmp <- tempfile("engine_ref_"); dir.create(tmp)
ref <- build_reference(count_files = unname(normal_paths), annotation_source = file.path(out, "annotation_stub.RDS"),
                       genome = GENOME, output_file = file.path(tmp, "unused.reference.RDS"))
ref$samples <- basename(ref$samples); ref$date <- FIXED_DATE
ref$reference_schema_version <- "slim"
ref$annotation_policy <- list(default_mode = "none", embedded_annotation = FALSE,
                              created_by = "JumbleCNV data-raw/make_engine_synthetic_fixtures.R")
saveRDS(ref, file.path(out, "reference.RDS"), compress = "xz")

# ---- 6. Tumours: counts from the set's bin depths; SNP and somatic VCFs with planted contamination -------------
bases <- c("A", "C", "G", "T")
write_vcf <- function(path, rows, sample_names, info_header = character(0)) {
  v <- sub("\\.gz$", "", path)
  writeLines(c("##fileformat=VCFv4.2",
               "##source=JumbleCNV data-raw/make_engine_synthetic_fixtures.R (synthetic on synthetic; no sample contributed)",
               info_header,
               '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
               '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles">',
               '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
               paste0("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t", paste(sample_names, collapse = "\t"))), v)
  fwrite(rows, v, sep = "\t", col.names = FALSE, quote = FALSE, append = TRUE)
  bgzip(v, dest = path, overwrite = TRUE); indexTabix(path, format = "vcf"); unlink(v)
}
gt_of <- function(ad, dp) ifelse(ad == 0, "0/0", ifelse(ad == dp, "1/1", "0/1"))
truth <- list(); site_counts <- list()
for (i in seq_len(nrow(tumours))) {
  id <- tumours$synthetic_sample_id[i]; nm <- tumours$sample[i]; alpha <- tumours$alpha[i]
  # counts: Poisson around the baseline times the set's observed log ratio (see section 3)
  tcb <- cb[synthetic_sample_id == id][baseline, on = "bin_id", nomatch = NULL]
  tcb <- tcb[, .(bin_id, count = rpois(.N, base * 2^observed_log2))]
  saveRDS(make_counts(tcb, nm), file.path(out, "samples", paste0(nm, ".counts.RDS")), compress = "xz")
  # heterozygous sites from the set, resampled around their expected alternate fraction with the contaminant mixed in
  het <- snps_all[synthetic_sample_id == id & chromosome %in% CHROMS & usable == TRUE,
                  .(chromosome, position, p_exp = expected_alt_fraction, depth)]
  het[, q := runif(.N, 0.1, 0.9)][, g_c := rbinom(.N, 2, q)]
  het[, AD := rbinom(.N, depth, (1 - alpha) * p_exp + alpha * g_c / 2)]
  het[, class := "het"]
  # homozygous-alternate sites placed in random target bins: unaffected by purity, shifted by the contaminant
  n_hom <- round(0.5 * nrow(het))
  bins_here <- rb[sample(.N, n_hom, replace = TRUE)]
  hom <- data.table(chromosome = bins_here$chromosome, position = bins_here$start + sample(0:199, n_hom, replace = TRUE),
                    depth = rpois(n_hom, median(het$depth)) + 20L)
  hom[, q := runif(.N, 0.3, 0.95)][, g_c := rbinom(.N, 2, q)]
  hom[, p_exp := 1]
  hom[, AD := rbinom(.N, depth, ((1 - alpha) + alpha * g_c / 2) * 0.998 + 0.001)]
  hom[, class := "hom_alt"]
  sites <- rbind(het, hom)[order(chromosome, position)]
  sites <- sites[!duplicated(paste(chromosome, position))]
  sites[, ref := sample(bases, .N, replace = TRUE)]
  sites[, alt := vapply(ref, function(r) sample(setdiff(bases, r), 1), character(1))]
  # the matched normal: the sample's own genotype at depth around 120, uncontaminated
  sites[, n_dp := rpois(.N, 120) + 20L]
  sites[, n_ad := rbinom(.N, n_dp, ifelse(class == "hom_alt", 1, 0.5) * 0.998 + 0.001)]
  rows <- sites[, .(chromosome, position, ".", ref, alt, ".", "PASS", sprintf("POPAF=%.4f", -log10(pmax(q, 1e-4))), "GT:AD:DP",
                    sprintf("%s:%d,%d:%d", gt_of(AD, depth), depth - AD, AD, depth),
                    sprintf("%s:%d,%d:%d", gt_of(n_ad, n_dp), n_dp - n_ad, n_ad, n_dp))]
  write_vcf(file.path(out, "samples", paste0(nm, ".vcf.gz")), rows, c(nm, paste0(nm, "_N")),
            '##INFO=<ID=POPAF,Number=A,Type=Float,Description="negative log 10 population allele frequency of the alternate allele (synthetic)">')
  # somatic variants: the set's passing calls absent from the normal, resampled around the expected tumour VAF
  som <- sv[synthetic_sample_id == id & chromosome %in% CHROMS & filter_state == "PASS" & normal_alt_reads == 0 & tumour_depth >= 10,
            .(synthetic_sample_id, variant_id, chromosome, position, ref, alt, tumour_depth)]
  som <- svt[som, on = c("synthetic_sample_id", "variant_id"), nomatch = NULL][, .(chromosome, position, ref, alt, tumour_depth, expected_tumour_vaf)]
  som[, AD := rbinom(.N, tumour_depth, pmin(1, (1 - alpha) * expected_tumour_vaf))]
  som <- som[AD >= 1][order(chromosome, position)]
  srows <- som[, .(chromosome, position, ".", ref, alt, ".", "PASS", ".", "GT:AD:DP", sprintf("0/1:%d,%d:%d", tumour_depth - AD, AD, tumour_depth))]
  write_vcf(file.path(out, "samples", paste0(nm, ".somatic.vcf.gz")), srows, nm)
  truth[[i]] <- data.table(sample = nm, synthetic_sample_id = id, purity = tumours$purity[i], ploidy = tumours$ploidy[i],
                           f_mode = round(tumours$f_mode[i], 4), alpha = alpha, quality_state = tumours$quality_state[i],
                           allelic_archetype = tumours$allelic_archetype[i], n_het_sites = nrow(het), n_homalt_sites = nrow(hom),
                           n_somatic = nrow(som))
}
truth <- rbindlist(truth)
fwrite(truth, file.path(out, "truth", "samples.tsv"), sep = "\t")
fwrite(data.table(sample = names(normal_paths), role = "reference"), file.path(out, "truth", "normals.tsv"), sep = "\t")

# ---- 7. Provenance -----------------------------------------------------------------------------------------------
m <- manifest[artifact == "sample_state.rds"]
writeLines(c(
  "# Fixtures derived from a separate synthetic panel set",
  "",
  "Every file here is generated by `data-raw/make_engine_synthetic_fixtures.R` from the synthetic set described",
  "below and one seed. The set is itself synthetic (a stated simulator fitted to aggregate summaries; no record derived",
  "from a real sample), and this derivation adds only resampled and simulated values. Nothing comes from a sequenced",
  "sample. The fixtures are not evidence of performance.",
  "",
  sprintf("- Source set: simulator `%s`, parameter fit `%s`, seed `%s`; read in place, not distributed.",
          m$simulator_version, regmatches(m$parameter_set, regexpr("[0-9]{4}-[0-9]{2}-[0-9]{2}-v[0-9]+", m$parameter_set)), m$seed),
  sprintf("- Derivation seed: %d. Generated: %s. Chromosomes %s only (size).", SEED, FIXED_DATE, paste(range(as.integer(CHROMS)), collapse = " to ")),
  "- Bins: the set's target bins on those chromosomes, written as a BED of width-100 intervals (offset by one base for",
  "  Jumble's tiling) so that Jumble's bin rules (50 bp extension each side, 200 bp tiles) reproduce them exactly;",
  "  Jumble adds its 1 Mb background bins.",
  sprintf("- Normals (`reference/engine_n1..%d`): per-bin baseline = median depth of the bin over all 200 set samples;", N_NORMALS),
  "  times a library size (0.7 to 1.3), a GC slope (-0.6 to 0.6 per unit GC) and lognormal noise (sd 0.05); Poisson.",
  "  Background bins: Poisson at 1 % of the target per-base density. Short and medium counts are binomial thinnings",
  "  (0.35, 0.7) of the count.",
  "- `reference.RDS`: `build_reference()` on the normals with `annotation_stub.RDS` (the gene annotation's structure with",
  "  no rows), slimmed; `annotation_mode = \"none\"` in runs.",
  "- Tumours (`samples/engine_t1..8`, `truth/samples.tsv`): counts are Poisson draws around the baseline times",
  "  2^observed_log2 of the set's bin evidence (the set's `depth` column carries no copy-number signal, so it is not",
  "  used); the set's purity and ploidy are kept as truth, with its tumour DNA fraction `f_mode`;",
  "  a planted contamination fraction alpha per sample.",
  "- SNP VCFs (two columns: tumour, `<sample>_N` matched normal; INFO `POPAF` as Mutect2 writes it): the set's",
  "  heterozygous sites with allele depths resampled binomially around their expected alternate fraction mixed with a",
  "  Hardy-Weinberg contaminant genotype at frequency q ~ U(0.1, 0.9); homozygous-alternate sites added at half the",
  "  heterozygous count in random target bins, q ~ U(0.3, 0.95), 0.1 % error; the normal column holds the sample's own",
  "  genotype at depth around 120, uncontaminated. Alleles are random bases.",
  "- Somatic VCFs: the set's passing calls absent from the normal, allele depths resampled around the expected tumour",
  "  VAF diluted by (1 - alpha).",
  "",
  "Regenerate with `Rscript data-raw/make_engine_synthetic_fixtures.R <set directory>` from the package root."
), file.path(out, "README.md"))
message("Done: ", out)
print(truth)
