# Synthetic panel fixtures for whole-run tests: a simulated target design on hg19 chromosomes 1 to 4, six normals, a
# reference built from them, and eight tumours with planted copy-number segments, purity, ploidy and a contaminating
# DNA fraction, each with a SNP VCF (tumour and matched-normal columns) and a somatic VCF. Every value is drawn from
# the parameters below and one seed; the only input is the hg19 reference sequence (GC content and reference bases).
# No sequencing sample contributed anything. Run from the package root:
#   Rscript data-raw/make_engine_synthetic_fixtures.R
# Writes inst/testdata/engine_synthetic/ (see its README.md for the generation rules).
suppressMessages({
  library(data.table); library(GenomicRanges); library(IRanges); library(Rsamtools)
  library(BSgenome.Hsapiens.UCSC.hg19)
  devtools::load_all(".", quiet = TRUE)
})
SEED <- 20261204L
CHROMS <- as.character(1:4)
N_GENES <- 470L            # simulated genes; each a run of exons, an exon a run of adjacent 200 bp bins
N_NORMALS <- 6L
N_HET <- 1400L; N_HOM <- 700L
GENOME <- "hg19"
FIXED_DATE <- "2026-12-04"
BIN <- 200L
out <- "inst/testdata/engine_synthetic"
unlink(out, recursive = TRUE)
for (d in c("reference", "samples", "truth")) dir.create(file.path(out, d), showWarnings = FALSE, recursive = TRUE)
set.seed(SEED)
hs <- BSgenome.Hsapiens.UCSC.hg19::Hsapiens
chromlength <- GenomeInfoDb::seqlengths(hs)[paste0("chr", CHROMS)]
names(chromlength) <- CHROMS

# ---- 1. Target design: genes placed uniformly, exons of 1 to 4 adjacent bins separated by 2 to 30 kb ------------
genes <- data.table(gene = sprintf("G%03d", seq_len(N_GENES)),
                    chromosome = sample(CHROMS, N_GENES, replace = TRUE, prob = chromlength / sum(chromlength)))
genes[, n_exons := 1L + rpois(.N, 8)]
plan <- genes[, {
  widths <- 1L + pmin(3L, rpois(n_exons, 0.5))
  gaps <- c(0L, as.integer(round(runif(n_exons - 1L, 2000, 30000))))
  span <- sum(widths) * BIN + sum(gaps)
  s0 <- as.integer(runif(1, 1e6, chromlength[[chromosome]] - span - 1e6))
  starts <- s0 + cumsum(gaps) + c(0L, cumsum(widths[-n_exons]) * BIN)
  .(exon = seq_len(n_exons), exon_start = starts, n_bins = widths)
}, by = .(gene, chromosome)]
bins <- plan[, .(start = exon_start + (seq_len(n_bins) - 1L) * BIN), by = .(gene, chromosome, exon)]
bins[, end := start + BIN - 1L]
seqs <- Biostrings::getSeq(hs, GRanges(paste0("chr", bins$chromosome), IRanges(bins$start, bins$end)))
freq <- Biostrings::letterFrequency(seqs, c("G", "C", "N"))
bins[, `:=`(gc = (freq[, "G"] + freq[, "C"]) / BIN, has_n = freq[, "N"] > 0)]
bins <- bins[!gene %in% bins[has_n == TRUE]$gene][, has_n := NULL]          # genes touching an assembly gap are dropped
bins <- bins[order(match(chromosome, CHROMS), start)]
bins <- bins[!duplicated(paste(chromosome, start))]
# genes lying within 1 kb of another gene are dropped, so that no two bins of different genes merge off the grid
ov <- findOverlaps(GRanges(bins$chromosome, IRanges(bins$start - 1000L, bins$end + 1000L)), drop.self = TRUE, drop.redundant = TRUE)
other <- bins$gene[queryHits(ov)] != bins$gene[subjectHits(ov)]
bins <- bins[!gene %in% unique(c(bins$gene[queryHits(ov)][other], bins$gene[subjectHits(ov)][other]))]
bins[, bin_id := .I]

# The BED: one width-100 interval centred on each 200 bp bin. create_target_bins() extends each interval by 50 bp on
# each side, merges adjacent ones and tiles from one base after the extended start, which reproduces the bins exactly.
bed_file <- file.path(out, "engine_panel.bed")
fwrite(bins[, .(chromosome, start = start + 49L, end = end - 51L)], bed_file, sep = "\t", col.names = FALSE)
raw_targets <- JumbleCNV:::load_target_bed(bed_file)
target_ranges <- JumbleCNV:::create_target_bins(raw_targets)
bg_ranges <- JumbleCNV:::create_background_bins(raw_targets, chromlength)
ranges <- sort(c(target_ranges, bg_ranges))
GenomeInfoDb::seqlevelsStyle(ranges) <- "Ensembl"
rdt <- data.table(chromosome = as.character(seqnames(ranges)), start = start(ranges), end = end(ranges), width = width(ranges))
rdt[, idx := .I]
key <- rdt[bins[, .(chromosome, start, end, bin_id)], on = c("chromosome", "start", "end"), nomatch = NULL]
stopifnot(nrow(key) == nrow(bins), sum(rdt$width == BIN) == nrow(bins))   # every planned bin is one Jumble bin
rdt[key, bin_id := i.bin_id, on = "idx"]
message(sprintf("Bins: %d target in %d genes, %d background", nrow(bins), uniqueN(bins$gene), nrow(rdt) - nrow(bins)))

# ---- 2. Per-bin capture: a GC curve times a lognormal bin efficiency, shared by every sample ----------------------
GC_CENTRE <- 0.47
bins[, base := 300 * exp(-6 * (gc - GC_CENTRE)^2) * exp(rnorm(.N, 0, 0.3))]
BG_DENSITY <- 0.01  # background fragments per base pair relative to the median target density

# counts of one sample: target bins Poisson around mu; background bins Poisson at BG_DENSITY of the sample's median
# target count per 200 bp, times the copy-number ratio of each background bin (bg_ratio); the medium (<= 300 bp) and
# short (<= 150 bp) counts are nested binomial thinnings
bg_rows <- rdt[is.na(bin_id)]
make_counts <- function(mu, sample_label, bg_ratio = 1) {
  cnt <- integer(nrow(rdt))
  tgt <- rdt[!is.na(bin_id)]
  cnt[tgt$idx] <- rpois(nrow(tgt), mu[tgt$bin_id])
  cnt[bg_rows$idx] <- rpois(nrow(bg_rows), median(cnt[tgt$idx]) * BG_DENSITY * bg_rows$width / BIN * bg_ratio)
  medium <- rbinom(length(cnt), cnt, 0.7)
  short <- rbinom(length(cnt), medium, 0.5)
  list(input_bam_file = paste0(sample_label, ".synthetic.bam"), target_bed_file = basename(bed_file), date_count = FIXED_DATE,
       bed = raw_targets, ranges = ranges, chromlength = chromlength, genome = GENOME, flag = 2816L,
       count = as.integer(cnt), count_short = as.integer(short), count_medium = as.integer(medium),
       count_source = "fragment_midpoint", counts_schema_version = "1")
}
# a sample's own library size, linear GC slope and per-bin lognormal noise
sample_effect <- function() {
  lib <- runif(1, 0.7, 1.3); slope <- runif(1, -0.6, 0.6)
  list(lib = lib, slope = slope, mult = lib * exp(slope * (bins$gc - GC_CENTRE)) * exp(rnorm(nrow(bins), 0, 0.05)))
}

# ---- 3. Normals and the reference -------------------------------------------------------------------------------
normal_paths <- character(0); normals <- list()
for (j in seq_len(N_NORMALS)) {
  nm <- sprintf("engine_n%d", j); se <- sample_effect()
  normal_paths[nm] <- file.path(out, "reference", paste0(nm, ".counts.RDS"))
  saveRDS(make_counts(bins$base * se$mult, nm), normal_paths[nm], compress = "xz")
  normals[[j]] <- data.table(sample = nm, role = "reference", library_size = round(se$lib, 4), gc_slope = round(se$slope, 4))
}
# a stub annotation (the bundled annotation's tables with no rows), so that tests rebuild the reference without Ensembl
annot <- readRDS("inst/extdata/gene_annotation_hg19_chr1_chr2.rds")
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

# ---- 4. Tumours -------------------------------------------------------------------------------------------------
tumours <- data.table(sample = sprintf("engine_t%d", 1:8), ploidy = c(2, 2, 2, 2, 2, 3, 3, 4),
                      purity = c(0.08, 0.15, 0.3, 0.5, 0.8, 0.2, 0.6, 0.4),
                      alpha = c(0, 0.02, 0.05, 0.1, 0, 0.03, 0.08, 0.15))
tumours[, f_mode := round(purity * ploidy / (purity * ploidy + 2 * (1 - purity)), 4)]

# planted segments: per chromosome 0 to 3 breakpoints (pieces of at least 15 Mb); per piece a total copy number c
# around the ploidy and a major copy number M (copy-neutral loss of heterozygosity included)
plant_segments <- function(P) {
  rbindlist(lapply(CHROMS, function(ch) {
    L <- chromlength[[ch]]
    repeat {
      k <- sample(0:3, 1); cuts <- sort(as.integer(runif(k, 1, L)))
      edges <- c(1L, cuts, L)
      if (all(diff(edges) >= 15e6)) break
    }
    n <- length(edges) - 1L
    cn <- pmax(1L, P + sample(c(-1L, 0L, 1L, 2L), n, replace = TRUE, prob = c(0.25, 0.45, 0.2, 0.1)))
    loh <- runif(n) < 0.15
    major <- ifelse(loh, cn, as.integer(ceiling(cn / 2)))
    data.table(chromosome = ch, start = edges[-(n + 1L)], end = c(edges[-c(1L, n + 1L)] - 1L, L),
               total_cn = cn, major_cn = major)
  }))
}
seg_of <- function(segs, chrom, pos) {
  hit <- findOverlaps(GRanges(chrom, IRanges(pos, pos)), GRanges(segs$chromosome, IRanges(segs$start, segs$end)), select = "first")
  segs[hit]
}
bases <- c("A", "C", "G", "T")
ref_base <- function(chrom, pos) as.character(Biostrings::getSeq(hs, GRanges(paste0("chr", chrom), IRanges(pos, pos))))
other_base <- function(r) vapply(r, function(b) sample(setdiff(bases, b), 1), character(1))
write_vcf <- function(path, rows, sample_names, info_header = character(0)) {
  v <- sub("\\.gz$", "", path)
  writeLines(c("##fileformat=VCFv4.2",
               "##source=JumbleCNV data-raw/make_engine_synthetic_fixtures.R (simulated; no sample contributed)",
               info_header,
               '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
               '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles">',
               '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
               paste0("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t", paste(sample_names, collapse = "\t"))), v)
  fwrite(rows, v, sep = "\t", col.names = FALSE, quote = FALSE, append = TRUE)
  bgzip(v, dest = path, overwrite = TRUE); indexTabix(path, format = "vcf"); unlink(v)
}
gt_of <- function(ad, dp) ifelse(ad == 0, "0/0", ifelse(ad == dp, "1/1", "0/1"))
random_positions <- function(n) {
  b <- bins[sample(.N, n, replace = TRUE)]
  data.table(chromosome = b$chromosome, position = b$start + sample(0:(BIN - 1L), n, replace = TRUE), bin_id = b$bin_id)
}

seg_truth <- list(); site_truth <- list(); som_truth <- list()
for (i in seq_len(nrow(tumours))) {
  nm <- tumours$sample[i]; P <- tumours$ploidy[i]; pur <- tumours$purity[i]; alpha <- tumours$alpha[i]
  segs <- plant_segments(P)
  seg_truth[[i]] <- cbind(sample = nm, segs)
  # copy-number ratio of a bin against a bin at the ploidy, the contaminating DNA counted as diploid
  dna <- function(cn) (1 - alpha) * (pur * cn + 2 * (1 - pur)) + 2 * alpha
  b_seg <- seg_of(segs, bins$chromosome, bins$start + 100L)
  rho <- dna(b_seg$total_cn) / dna(P)
  bg_seg <- seg_of(segs, bg_rows$chromosome, as.integer((bg_rows$start + bg_rows$end) / 2))
  se <- sample_effect()
  saveRDS(make_counts(bins$base * se$mult * rho, nm, bg_ratio = dna(bg_seg$total_cn) / dna(P)),
          file.path(out, "samples", paste0(nm, ".counts.RDS")), compress = "xz")

  # germline sites in target bins: heterozygous and homozygous-alternate, duplicates removed before anything is drawn
  sites <- rbind(cbind(random_positions(N_HET), class = "het"), cbind(random_positions(N_HOM), class = "hom_alt"))
  sites <- sites[!duplicated(paste(chromosome, position))][order(match(chromosome, CHROMS), position)]
  s_seg <- seg_of(segs, sites$chromosome, sites$position)
  sites[, `:=`(total_cn = s_seg$total_cn, major_cn = s_seg$major_cn)]
  sites[, depth := rpois(.N, 150 * dna(total_cn) / dna(P)) + 10L]
  # heterozygous: the alternate allele on the major or the minor copies with equal chance; the expected alternate
  # fraction mixes tumour and normal cells, then the contaminant's genotype g ~ Binomial(2, q) at fraction alpha
  sites[, alt_copies := ifelse(runif(.N) < 0.5, major_cn, total_cn - major_cn)]
  sites[, p_exp := ifelse(class == "het", ((1 - pur) + pur * alt_copies) / (2 * (1 - pur) + pur * total_cn), 1)]
  sites[, q := ifelse(class == "het", runif(.N, 0.1, 0.9), runif(.N, 0.3, 0.95))]
  sites[, g_c := rbinom(.N, 2, q)]
  sites[, AD := rbinom(.N, depth, ((1 - alpha) * p_exp + alpha * g_c / 2) * 0.998 + 0.001)]
  # the matched normal: the planted genotype, allele depths drawn separately at depth around 140, uncontaminated
  sites[, n_gt := ifelse(class == "het", "0/1", "1/1")]
  sites[, n_dp := rpois(.N, 120) + 20L]
  sites[, n_ad := rbinom(.N, n_dp, ifelse(class == "hom_alt", 1, 0.5) * 0.998 + 0.001)]
  sites[, ref := ref_base(chromosome, position)][, alt := other_base(ref)]
  rows <- sites[, .(chromosome, position, ".", ref, alt, ".", "PASS", sprintf("POPAF=%.4f", -log10(pmax(q, 1e-4))), "GT:AD:DP",
                    sprintf("%s:%d,%d:%d", gt_of(AD, depth), depth - AD, AD, depth),
                    sprintf("%s:%d,%d:%d", n_gt, n_dp - n_ad, n_ad, n_dp))]
  write_vcf(file.path(out, "samples", paste0(nm, ".vcf.gz")), rows, c(nm, paste0(nm, "_N")),
            '##INFO=<ID=POPAF,Number=A,Type=Float,Description="negative log 10 population allele frequency of the alternate allele (simulated)">')
  site_truth[[i]] <- sites[, .(sample = nm, chromosome, position, class, total_cn, major_cn, depth, AD)]

  # somatic single-nucleotide variants at positions free of germline sites; one mutated copy, or all major copies
  # when the variant precedes a gain of that allele; tumour depth around 200 scaled by the copy-number ratio
  som <- random_positions(20L + rpois(1, 40))
  som <- som[!duplicated(paste(chromosome, position)) & !paste(chromosome, position) %in% sites[, paste(chromosome, position)]]
  v_seg <- seg_of(segs, som$chromosome, som$position)
  som[, `:=`(total_cn = v_seg$total_cn, major_cn = v_seg$major_cn)]
  som[, mut_copies := ifelse(major_cn >= 2 & runif(.N) < 0.3, major_cn, 1L)]
  som[, expected_vaf := (1 - alpha) * pur * mut_copies / ((1 - alpha) * (2 * (1 - pur) + pur * total_cn) + 2 * alpha)]
  som[, depth := rpois(.N, 200 * dna(total_cn) / dna(P)) + 10L]
  som[, AD := rbinom(.N, depth, expected_vaf)]
  som <- som[AD >= 3][order(match(chromosome, CHROMS), position)]
  som[, ref := ref_base(chromosome, position)][, alt := other_base(ref)]
  srows <- som[, .(chromosome, position, ".", ref, alt, ".", "PASS", ".", "GT:AD:DP", sprintf("0/1:%d,%d:%d", depth - AD, AD, depth))]
  write_vcf(file.path(out, "samples", paste0(nm, ".somatic.vcf.gz")), srows, nm)
  som_truth[[i]] <- som[, .(sample = nm, chromosome, position, ref, alt, total_cn, mut_copies, expected_vaf = round(expected_vaf, 4), depth, AD)]
  tumours[i, `:=`(n_het_sites = sum(sites$class == "het"), n_homalt_sites = sum(sites$class == "hom_alt"), n_somatic = nrow(som),
                  library_size = round(se$lib, 4), gc_slope = round(se$slope, 4))]
}
fwrite(tumours, file.path(out, "truth", "samples.tsv"), sep = "\t")
fwrite(rbindlist(normals), file.path(out, "truth", "normals.tsv"), sep = "\t")
fwrite(rbindlist(seg_truth), file.path(out, "truth", "segments.tsv"), sep = "\t")
fwrite(rbindlist(site_truth), file.path(out, "truth", "sites.tsv.gz"), sep = "\t")
fwrite(rbindlist(som_truth), file.path(out, "truth", "somatic.tsv"), sep = "\t")

# ---- 5. Provenance ----------------------------------------------------------------------------------------------
writeLines(c(
  "# Synthetic panel fixtures",
  "",
  "Every file here is generated by `data-raw/make_engine_synthetic_fixtures.R` from the parameters in that script and one seed. The only input is the hg19 reference sequence (BSgenome.Hsapiens.UCSC.hg19), for GC content and reference bases. No sequencing sample contributed anything. The fixtures are not evidence of performance.",
  "",
  sprintf("- Seed %d; generated %s; chromosomes 1 to 4 of hg19.", SEED, FIXED_DATE),
  sprintf("- Design (`engine_panel.bed`): %d simulated genes placed uniformly, each 1 + Poisson(8) exons of 1 to 4 adjacent 200 bp bins, exons 2 to 30 kb apart; genes touching an assembly gap or lying within 1 kb of another gene are dropped. The BED holds one width-100 interval centred on each bin, which JumbleCNV's bin rules (50 bp extension on each side, 200 bp tiles) turn back into the bins; JumbleCNV adds its 1 Mb background bins.", uniqueN(bins$gene)),
  "- Capture: each target bin has an expected count of 300 x exp(-6 (GC - 0.47)^2) x a lognormal efficiency (sd 0.3), shared by all samples. Each sample multiplies it by a library size U(0.7, 1.3), exp(slope x (GC - 0.47)) with slope U(-0.6, 0.6), and lognormal noise (sd 0.05); counts are Poisson. Background bins: Poisson at 1 % of the sample's median target count per 200 bp, times the copy-number ratio in tumours. Medium (<= 300 bp) counts are Binomial(count, 0.7) and short (<= 150 bp) counts Binomial(medium, 0.5).",
  sprintf("- Normals (`reference/engine_n1..%d`, `truth/normals.tsv`) and `reference.RDS`: `build_reference()` on the normals with `annotation_stub.RDS` (the bundled annotation's tables with no rows), slimmed; runs use `annotation_mode = \"none\"`.", N_NORMALS),
  "- Tumours (`samples/engine_t1..8`, `truth/samples.tsv`, `truth/segments.tsv`): purity, ploidy and a contaminating DNA fraction alpha per sample; per chromosome 0 to 3 breakpoints (pieces of at least 15 Mb), each piece with a total copy number around the ploidy and a major copy number (copy-neutral loss of heterozygosity with probability 0.15). A bin's expected count is scaled by ((1 - alpha)(purity c + 2(1 - purity)) + 2 alpha) relative to the same at the ploidy. `f_mode` is the tumour DNA fraction purity x ploidy / (purity x ploidy + 2 (1 - purity)).",
  sprintf("- SNP VCFs (columns: tumour, `<sample>_N` matched normal; INFO `POPAF` as Mutect2 writes it; `truth/sites.tsv.gz`): %d heterozygous and %d homozygous-alternate positions in random target bins, duplicates removed before drawing. Tumour depth Poisson(150 x the copy-number ratio) + 10. At a heterozygous site the alternate allele is on the major or minor copies with equal chance, and its expected fraction mixes tumour and normal cells; at both kinds the contaminant's genotype g ~ Binomial(2, q), q ~ U(0.1, 0.9) at heterozygous and U(0.3, 0.95) at homozygous sites, enters as (1 - alpha) p + alpha g / 2, with a 0.1 %% read error. The normal column carries the planted genotype, with allele depths drawn at depth Poisson(120) + 20. Reference bases are hg19's; alternate bases are random.", N_HET, N_HOM),
  "- Somatic VCFs (`truth/somatic.tsv`): 20 + Poisson(40) single-nucleotide variants at target positions free of germline sites, on one copy or on all major copies (probability 0.3 where the major copy number is 2 or more), tumour depth Poisson(200 x the copy-number ratio) + 10, diluted by the contaminant; variants with fewer than three alternate reads are dropped.",
  "",
  "Regenerate with `Rscript data-raw/make_engine_synthetic_fixtures.R` from the package root."
), file.path(out, "README.md"))
message("Done: ", out)
print(tumours)
