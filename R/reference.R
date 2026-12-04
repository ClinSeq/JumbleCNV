#' Get Ensembl Mart Setup
#' @return A biomaRt Mart object.
#' @noRd
get_ensembl_mart <- function(genome, mirror = NULL) {
  if (requireNamespace("httr", quietly = TRUE)) {
    httr::set_config(httr::config(timeout = 3600))
  }
  if (genome == "hg19") {
    biomaRt::useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl", GRCh = 37, mirror = mirror)
  } else if (genome == "hg38") {
    biomaRt::useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl", mirror = mirror)
  } else {
    stop("Unsupported genome: ", genome)
  }
}

#' Fetch Ensembl Data (Genes or Exons)
#' @return A data.table containing Ensembl annotation records.
#' @noRd
fetch_ensembl_data <- function(mart, genome, attributes, type = "genes") {
  chromosomes <- c(as.character(1:22), "X", "Y")
  
  if (genome == "hg19") {
    tryCatch({
      df <- biomaRt::getBM(attributes = attributes, mart = mart)
      as.data.table(df)
    }, error = function(e) {
      warning("Bulk fetch failed for ", type, ": ", e$message)
      data.table::data.table()
    })
  } else {
    message("Iterating chromosomes for stability...")
    res_list <- list()
    for (chrom in chromosomes) {
      tryCatch({
        chr_data <- biomaRt::getBM(attributes = attributes, filters = "chromosome_name", values = chrom, mart = mart)
        if (nrow(chr_data) > 0) res_list[[chrom]] <- as.data.table(chr_data)
      }, error = function(e) warning("Failed to fetch ", type, " for chr ", chrom))
    }
    data.table::rbindlist(res_list, fill = TRUE)
  }
}

#' Generate Gene Annotation
#'
#' Fetches gene and exon information from Ensembl via biomaRt.
#'
#' @param genome Genome version ("hg19" or "hg38").
#' @return A list containing `allgenes`, `allexons` and `annotation_version`.
#' @importFrom biomaRt useEnsembl getBM
#' @importFrom data.table fread as.data.table setnames :=
#' @importFrom httr set_config config timeout
#' @noRd
generate_gene_annotation <- function(genome = "hg19", mirror = NULL) {
  mart <- tryCatch(get_ensembl_mart(genome, mirror), error = function(e) {
    stop("Ensembl could not be reached through biomaRt (", conditionMessage(e), "). ",
         "To build a reference without network access, give build_reference() an annotation file as annotation_source.",
         call. = FALSE)
  })
  chromosomes <- c(as.character(1:22), "X", "Y")
  
  # Fetch and format genes
  attr_genes <- c("ensembl_gene_id", "external_gene_name", "chromosome_name", "start_position", "end_position", "gene_biotype")
  message("Fetching gene data from Ensembl...")
  allgenes <- fetch_ensembl_data(mart, genome, attr_genes, "genes")
  if (nrow(allgenes) == 0) {
    stop("No genes were retrieved from Ensembl. ",
         "To build a reference without network access, give build_reference() an annotation file as annotation_source.",
         call. = FALSE)
  }
  allgenes <- allgenes[chromosome_name %in% chromosomes & gene_biotype == "protein_coding"]
  setnames(allgenes, old = attr_genes[1:5], new = c("Gene stable ID", "Gene name", "Chromosome/scaffold name", "Gene start (bp)", "Gene end (bp)"))
  
  # Fetch and format exons
  attr_exons <- c("ensembl_gene_id", "external_gene_name", "chromosome_name", "exon_chrom_start", "exon_chrom_end", "rank")
  message("Fetching exon data from Ensembl...")
  allexons <- fetch_ensembl_data(mart, genome, attr_exons, "exons")
  allexons <- allexons[chromosome_name %in% chromosomes & ensembl_gene_id %in% allgenes$`Gene stable ID`]
  setnames(allexons, old = attr_exons, new = c("Gene stable ID", "Gene name", "Chromosome/scaffold name", "Exon region start (bp)", "Exon region end (bp)", "Exon rank in transcript"))
  
  list(allgenes = allgenes, allexons = allexons, annotation_version = ensembl_release_label(mart))
}

#' The Ensembl host and release a mart reads from, as one string
#' @return A character string, or `NA` when the release cannot be read.
#' @noRd
ensembl_release_label <- function(mart) {
  host <- tryCatch(mart@host, error = function(e) NA_character_)
  release <- tryCatch({
    m <- biomaRt::listMarts(host = host)
    as.character(m$version[m$biomart == "ENSEMBL_MART_ENSEMBL"][1])
  }, error = function(e) NA_character_)
  if (is.na(host)) return(NA_character_)
  if (is.na(release)) host else paste(host, release)
}

#' Per-sample metadata of a reference
#'
#' The builder is given, optionally, a table (or a CSV path) with a `sample` column naming count files by their base
#' name without `.counts.RDS`, and any of `specimen_type`, `assay` and `batch`. The result has one row per count file
#' in the builder's order, `NA` where nothing was given. Rows naming a sample not among the count files are an error.
#' @return A data.table: `sample`, `specimen_type`, `assay`, `batch`.
#' @noRd
reference_sample_metadata <- function(sample_names, sample_metadata = NULL) {
  out <- data.table::data.table(sample = sample_names, specimen_type = NA_character_, assay = NA_character_,
                                batch = NA_character_)
  if (is.null(sample_metadata)) return(out)
  if (is.character(sample_metadata) && length(sample_metadata) == 1) sample_metadata <- data.table::fread(sample_metadata, colClasses = "character")
  md <- data.table::as.data.table(sample_metadata)
  if (!"sample" %in% names(md)) stop("sample_metadata needs a 'sample' column", call. = FALSE)
  md[, sample := sub("\\.counts\\.RDS$", "", as.character(sample), ignore.case = TRUE)]
  unknown <- setdiff(md$sample, sample_names)
  if (length(unknown) > 0) stop("sample_metadata names samples that are not among the count files: ",
                                paste(unknown, collapse = ", "), call. = FALSE)
  if (anyDuplicated(md$sample)) stop("sample_metadata names a sample twice", call. = FALSE)
  for (col in c("specimen_type", "assay", "batch")) {
    if (col %in% names(md)) {
      v <- as.character(md[[col]]); v[!nzchar(v) | is.na(v)] <- NA_character_
      out[match(md$sample, sample), (col) := v]
    }
  }
  out[]
}

#' A composition statement for a reference
#'
#' What the reference is made of, as a flat list: the number of samples, genome, design, target set, count source,
#' how the samples distribute over specimen type, assay and batch (`"value:n;value:n"`, `NA` where no sample carries
#' the field), the annotation it was built with, when and by which package version.
#' @return A named list of single values.
#' @noRd
reference_composition <- function(reference) {
  md <- reference$sample_metadata
  dist <- function(x) {
    if (is.null(x) || all(is.na(x))) return(NA_character_)
    tb <- table(x[!is.na(x)], useNA = "no")
    paste(paste0(names(tb), ":", as.integer(tb)), collapse = ";")
  }
  is_wgs <- is_wgs_reference(reference)
  list(
    n_samples = length(reference$samples),
    genome = if (!is.null(reference$genome)) reference$genome else NA_character_,
    design = if (is_wgs) "wgs" else "targeted",
    target_bed_file = if (!is.null(reference$target_bed_file)) basename(reference$target_bed_file) else NA_character_,
    count_source = if (!is.null(reference$count_source)) paste(unique(reference$count_source), collapse = ";") else NA_character_,
    specimen_types = dist(md$specimen_type),
    assays = dist(md$assay),
    batches = dist(md$batch),
    annotation = if (!is.null(reference$annotation)) reference$annotation$label else NA_character_,
    built = if (!is.null(reference$built)) reference$built else NA_character_,
    jumble_version = if (!is.null(reference$jumble_version)) reference$jumble_version else NA_character_
  )
}


#' Load Count Files
#' @return A list containing count objects, source BED labels, and detected genome builds.
#' @noRd
load_count_files <- function(count_files) {
  allcounts <- list()
  bed_files <- character(length(count_files))
  detected_genomes <- character(length(count_files))
  
  for (i in seq_along(count_files)) {
    counts <- read_counts(count_files[i], quiet = TRUE)
    if (is.null(counts$input_bam_file)) counts$input_bam_file <- count_files[i]
    bed_files[i] <- if (!is.null(counts$target_bed_file)) basename(counts$target_bed_file) else "wgs"
    detected_genomes[i] <- if (!is.null(counts$genome)) counts$genome else NA_character_
    allcounts[[i]] <- counts
  }
  kinds <- unique(vapply(allcounts, count_source_of, character(1)))
  if (length(kinds) > 1) stop("Count files hold different kinds of count (", paste(kinds, collapse = ", "),
                              "); a reference is built from one kind only.", call. = FALSE)
  list(allcounts = allcounts, bed_files = bed_files, detected_genomes = detected_genomes, count_source = kinds)
}

#' Create Target Template & Order Data
#' @return A list containing the target template and reordered count objects.
#' @noRd
create_target_template <- function(counts1, is_wgs, allcounts) {
  targets <- as.data.table(counts1$ranges)
  targets[, `:=`(sample = "", is_target = TRUE, type = "target", is_tiled = FALSE, 
                 chromosome = as.character(seqnames), mid = round((end + start) / 2), gene = "")]
  
  # Genomic order: 1 to 22, X, Y, on names without the chr prefix
  chrom_levels <- c(as.character(1:22), "X", "Y")
  targets[, clean_chr := gsub("chr", "", chromosome)]
  targets[, chr_factor := factor(clean_chr, levels = chrom_levels)]
  
  ordering <- order(targets$chr_factor, targets$start)
  targets <- targets[ordering]
  targets[, bin := seq_len(.N)]
  targets[, c("clean_chr", "chr_factor") := NULL]
  
  if (!is_wgs && !is.null(counts1$bed)) {
    # bins and BED rows compared on chromosome names without the chr prefix, whichever naming the BAM file had
    bin_gr <- GenomicRanges::GRanges(sub("^chr", "", targets$chromosome), IRanges::IRanges(targets$start, targets$end))
    bed <- data.table::as.data.table(counts1$bed)[, chromosome := sub("^chr", "", as.character(chromosome))]
    bed_gr <- GenomicRanges::makeGRangesFromDataFrame(bed, seqnames.field = "chromosome", start.field = "start", end.field = "end", keep.extra.columns = TRUE)
    ol <- GenomicRanges::findOverlaps(bin_gr, bed_gr)
    
    map_dt <- data.table::data.table(bin_idx = S4Vectors::queryHits(ol))
    targets[, bed_name := ""]
    
    if ("bed_name" %in% names(GenomicRanges::mcols(bed_gr))) {
      map_dt$bed_name <- bed_gr$bed_name[S4Vectors::subjectHits(ol)]
      map_dt <- map_dt[!is.na(bed_name) & bed_name != ""]
      if (nrow(map_dt) > 0) {
        agg <- map_dt[, .(bed_name_coll = paste(unique(bed_name), collapse = ",")), by = bin_idx]
        targets[agg$bin_idx, bed_name := agg$bed_name_coll]
      }
    }
  } else {
    targets[, bed_name := ""]
  }
  
  # Define Background
  if (is_wgs) {
    max_w <- max(targets$width)
    targets[width != max_w, is_target := FALSE]
  } else {
    targets[width > 100000, is_target := FALSE]
  }
  targets[is_target == FALSE, type := "background"]
  
  # Every count file is matched to the first by chromosome, start and end, then put in the template's order
  bin_key <- function(gr) paste(sub("^chr", "", as.character(GenomicRanges::seqnames(gr))), GenomicRanges::start(gr),
                                GenomicRanges::end(gr))
  key1 <- bin_key(counts1$ranges)
  for (i in seq_along(allcounts)) {
    m <- match(key1, bin_key(allcounts[[i]]$ranges))
    if (anyNA(m) || length(allcounts[[i]]$ranges) != length(key1)) {
      stop(sprintf("Count file %d of %d does not have the bins of the first count file; a reference is built from count files with one bin definition.",
                   i, length(allcounts)), call. = FALSE)
    }
    allcounts[[i]] <- subset_count_vectors(allcounts[[i]], m[ordering], ranges = TRUE)
  }
  
  list(targets = targets, allcounts = allcounts)
}

#' Stop when count files carry chromosome lengths of another build
#'
#' Compares the `chromlength` of every count file with the lengths of chromosomes 1 to 22, X and Y of the genome
#' build, where both name the chromosome.
#' @return `NULL`, invisibly.
#' @noRd
check_chromosome_lengths <- function(allcounts, genome) {
  known <- build_chromosome_lengths(genome)
  if (is.null(known)) return(invisible(NULL))
  for (i in seq_along(allcounts)) {
    cl <- allcounts[[i]]$chromlength
    if (is.null(cl) || is.null(names(cl))) next
    nm <- sub("^chr", "", names(cl))
    shared <- intersect(nm, names(known))
    if (length(shared) && any(as.numeric(cl[match(shared, nm)]) != known[shared])) {
      stop(sprintf("Count file %d of %d has chromosome lengths of another build than %s.", i, length(allcounts), genome),
           call. = FALSE)
    }
  }
  invisible(NULL)
}

#' Lengths of chromosomes 1 to 22, X and Y of a genome build, named without the chr prefix
#' @return A named numeric vector, or `NULL` when the build's BSgenome package is not installed.
#' @noRd
build_chromosome_lengths <- function(genome) {
  pkg <- switch(genome, hg19 = "BSgenome.Hsapiens.UCSC.hg19", hg38 = "BSgenome.Hsapiens.UCSC.hg38", NULL)
  if (is.null(pkg) || !requireNamespace(pkg, quietly = TRUE)) return(NULL)
  sl <- GenomeInfoDb::seqlengths(getExportedValue(pkg, "Hsapiens"))
  chroms <- paste0("chr", c(1:22, "X", "Y"))
  stats::setNames(as.numeric(sl[chroms]), sub("^chr", "", chroms))
}

#' Calculate GC Content
#' @return A data.table with GC-content values added for genomic bins.
#' @noRd
calculate_gc_content <- function(targets, ucsc_ranges, genome) {
  GenomeInfoDb::seqlevelsStyle(ucsc_ranges) <- "UCSC"
  
  if (genome == "hg19") {
    if (!requireNamespace("BSgenome.Hsapiens.UCSC.hg19", quietly = TRUE)) stop("Install BSgenome.Hsapiens.UCSC.hg19")
    bsgenome <- BSgenome.Hsapiens.UCSC.hg19::Hsapiens
  } else if (genome == "hg38") {
    if (!requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) stop("Install BSgenome.Hsapiens.UCSC.hg38")
    bsgenome <- BSgenome.Hsapiens.UCSC.hg38::Hsapiens
  } else {
    stop("Unsupported genome for GC: ", genome)
  }
  
  seqs <- Biostrings::getSeq(bsgenome, ucsc_ranges)
  gc_values <- Biostrings::letterFrequency(seqs, letters = "GC", as.prob = TRUE)[,1]
  targets[is_target %in% c(TRUE, FALSE), gc := gc_values]
  return(targets)
}

#' Load Cytobands
#' @return A data.table containing cytoband annotations.
#' @noRd
#' @importFrom stringr str_remove
#' @importFrom data.table as.data.table setnames :=
load_cytobands <- function(genome) {
  filename <- if (genome == "hg19") "cytoband_hg19.rds" else "cytoband_hg38.rds"
  path <- system.file("extdata", filename, package = "JumbleCNV")
  if (path == "") path <- file.path("inst/extdata", filename)
  if (!file.exists(path)) { 
    warning("Cytoband file not found: ", filename)
    return(data.table::data.table()) 
  }
  
  cb <- data.table::as.data.table(readRDS(path))
  # Standardize chromosome and band columns
  if ("chrom" %in% names(cb) && !"chromosome" %in% names(cb)) {
    data.table::setnames(cb, "chrom", "chromosome")
  }
  if ("name" %in% names(cb) && !"band" %in% names(cb)) {
    data.table::setnames(cb, "name", "band")
  }
  if (!is.null(cb$chromosome)) {
    cb[, chromosome := stringr::str_remove(as.character(chromosome), "^chr")]
  }
  return(cb)
}

#' Build Reference Panel
#'
#' Creates a reference object from a set of count files.
#'
#' @param count_files Vector of paths to count RDS files.
#' @param annotation_source Source of annotation. Use "biomart" to fetch annotation from Ensembl, or provide a path
#'   to an RDS file containing local annotation tables.
#' @param mirror Optional Ensembl mirror passed to biomaRt when \code{annotation_source = "biomart"}.
#' @param genome Genome build ("hg19" or "hg38"). If NULL, the build the count files name, which must be one. A
#'   build given here must agree with the one they name. The chromosome lengths the count files carry must be the
#'   build's.
#' @param output_file Path to save the output RDS file. If NULL, defaults to '<target BED name>.reference.RDS', or 'jumble.reference.RDS' without a target BED.
#' @param cores Number of cores for parallel processing.
#' @param sample_metadata Optional per-sample metadata: a data frame or the path to a CSV with a \code{sample} column
#'   (count-file base names without \code{.counts.RDS}) and any of \code{specimen_type}, \code{assay},
#'   \code{batch}. Carried in the reference and summarised in every run manifest; nothing is computed from it.
#' @param exclude_long_fragments If \code{TRUE}, the reference is marked to use the count of fragments of up to
#'   300 bp (\code{count_medium}) as the depth signal, and \code{\link{run_jumble}} follows it for the reference
#'   samples and the query. For count files made from consensus-read BAM files, where pairs longer than 300 bp can
#'   lose the aligner's proper-pair flag in stretches of the genome and are then not counted. Every count file must
#'   hold \code{count_medium}.
#' @return The reference object (invisibly if saved).
#' @importFrom data.table fread data.table rbindlist as.data.table := setkey
#' @importFrom GenomicRanges makeGRangesFromDataFrame seqnames width start end
#' @importFrom GenomeInfoDb seqlevelsStyle<-
#' @importFrom Biostrings getSeq letterFrequency
#' @importFrom stringr str_remove
#' @examples
#' testdata_dir <- system.file("testdata", package = "JumbleCNV")
#' count_files <- list.files(
#'   file.path(testdata_dir, "gene_panel", "reference"),
#'   pattern = "[.]counts[.]RDS$",
#'   full.names = TRUE
#' )
#' 
#' annotation <- list(
#'   allgenes = data.table::data.table(),
#'   allexons = data.table::data.table()
#' )
#' annotation_file <- tempfile(fileext = ".RDS")
#' saveRDS(annotation, annotation_file)
#' 
#' if (requireNamespace("BSgenome.Hsapiens.UCSC.hg19", quietly = TRUE)) {
#'   reference <- build_reference(
#'     count_files = count_files[1:2],
#'     annotation_source = annotation_file,
#'     genome = "hg19",
#'     output_file = tempfile(fileext = ".RDS")
#'   )
#'   names(reference)
#' }
#' @export
build_reference <- function(count_files, annotation_source = "biomart", genome = NULL, output_file = NULL, cores = 1, mirror = NULL,
                            sample_metadata = NULL, exclude_long_fragments = FALSE) {
  if (length(count_files) == 0) stop("No count files provided.")
  sample_names <- sub("\\.counts\\.RDS$", "", basename(count_files), ignore.case = TRUE)
  metadata <- reference_sample_metadata(sample_names, sample_metadata)
  
  # 1. Load Data
  message("Reading count files...")
  cf_data <- load_count_files(count_files)
  if (isTRUE(exclude_long_fragments)) require_medium_counts(cf_data$allcounts, "reference count files")
  
  # 2. Determine Genome
  unique_genomes <- unique(stats::na.omit(cf_data$detected_genomes))
  if (length(unique_genomes) > 1) {
    stop("The count files are on different genome builds (", paste(unique_genomes, collapse = ", "), ").", call. = FALSE)
  }
  if (is.null(genome)) {
    if (length(unique_genomes) == 0) stop("The count files do not name their genome build; give genome = \"hg19\" or \"hg38\".", call. = FALSE)
    genome <- unique_genomes
  } else if (length(unique_genomes) == 1 && !identical(genome, unique_genomes)) {
    stop("genome = \"", genome, "\" differs from the build the count files name (", unique_genomes, ").", call. = FALSE)
  }
  check_chromosome_lengths(cf_data$allcounts, genome)
  
  # 3. Load Annotation
  if (annotation_source == "biomart") {
    annot <- generate_gene_annotation(genome = genome, mirror = mirror)
    annotation <- list(source = "biomart", version = annot$annotation_version, md5 = NA_character_)
  } else if (file.exists(annotation_source) && grepl("\\.RDS$", annotation_source, ignore.case = TRUE)) {
    annot <- readRDS(annotation_source)
    annotation <- list(source = basename(annotation_source),
                       version = if (!is.null(annot$annotation_version)) as.character(annot$annotation_version) else NA_character_,
                       md5 = unname(tools::md5sum(annotation_source)))
  } else {
    stop("Invalid annotation source.")
  }
  annotation$label <- paste(stats::na.omit(c(annotation$source, annotation$version)), collapse = " ")

  is_wgs <- (cf_data$bed_files[1] == "wgs")
  
  # 4. Create Template
  template_data <- create_target_template(cf_data$allcounts[[1]], is_wgs, cf_data$allcounts)
  targets <- template_data$targets
  allcounts <- template_data$allcounts
  
  # 5. Calculate GC
  message("Calculating GC content...")
  targets <- calculate_gc_content(targets, allcounts[[1]]$ranges, genome)
  
  # 6. Build and Save Object
  reference <- list(
    target_bed_file = if (is_wgs) "wgs" else allcounts[[1]]$target_bed_file,
    chromlength = allcounts[[1]]$chromlength,
    ranges = allcounts[[1]]$ranges,
    flag = allcounts[[1]]$flag,
    count_source = cf_data$count_source,
    exclude_long_fragments = isTRUE(exclude_long_fragments),
    date = date(),
    samples = count_files,
    target_template = targets,
    allcounts = allcounts,
    allgenes = annot$allgenes,
    allexons = annot$allexons,
    cytobands = load_cytobands(genome),
    genome = genome,
    reference_schema_version = "0.7",
    jumble_version = as.character(utils::packageVersion("JumbleCNV")),
    built = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    sample_metadata = metadata,
    annotation = annotation
  )
  reference$composition <- reference_composition(reference)
  
  if (is.null(output_file)) {
    bed_name <- if (is.null(reference$target_bed_file)) "jumble.WGS" else reference$target_bed_file
    name <- stringr::str_remove(stringr::str_remove(bed_name, ".*/"), "\\.[^.]+$")
    output_file <- paste0(name, ".reference.RDS")
  }
  
  saveRDS(reference, output_file)
  message("Reference saved to ", output_file)
  invisible(reference)
}
