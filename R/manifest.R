#' Output schema version
#'
#' Version of the set of output files and their columns documented in `inst/schema/output_schema.md`. Bumped when a
#' column is removed or renamed or a file changes meaning; adding an optional column does not bump it.
#' @noRd
OUTPUT_SCHEMA_VERSION <- "8"

#' Build the Run Manifest
#'
#' Collects what identifies a run: package and schema versions, genome, the inputs by base name and digest, the
#' bin-definition digests of counts and reference, the kind of count and the parameters. File names are base names
#' only; no path is recorded.
#'
#' @return A two-column data.table (`item`, `value`).
#' @noRd
build_run_manifest <- function(sample_name, bam_file, reference_file, reference, counts, snp_vcf, somatic_vcf,
                               correction, exclude_long_fragments, hrd_model_file, annotation_mode,
                               hrd_model = NULL,
                               tumour_fraction = NULL, normal_sample = NULL, snp_mode = NA_character_,
                               short_fragment_track = FALSE, snp_vcf_sample = NA_character_,
                               snp_input = NA_character_, gene_list = NULL, hotspot_list = NULL) {
  model_digest_or_na <- function(m) if (inherits(m, "jumble_model")) m$digest else NA_character_
  file_digest <- function(path) {
    if (is.character(path) && length(path) == 1 && file.exists(path)) unname(tools::md5sum(path)) else NA_character_
  }
  base_or_na <- function(path) if (is.character(path) && length(path) == 1) basename(path) else NA_character_
  is_wgs <- !is.null(reference$target_bed_file) && grepl("wgs", reference$target_bed_file, ignore.case = TRUE)
  genome <- if (!is.null(reference$genome)) reference$genome else if (!is.null(counts$genome)) counts$genome else NA_character_
  # a reference built before 0.7 carries no composition; every item is then NA
  composition <- if (!is.null(reference$composition)) reference$composition else list()
  na_or <- function(x) if (is.null(x) || length(x) != 1 || is.na(x)) NA_character_ else as.character(x)
  entries <- c(
    jumble_version = as.character(utils::packageVersion("JumbleCNV")),
    output_schema_version = OUTPUT_SCHEMA_VERSION,
    counts_schema_version = if (!is.null(counts$counts_schema_version)) counts$counts_schema_version else "legacy",
    count_source = count_source_of(counts),
    sample = sample_name,
    genome = as.character(genome),
    input_file = base_or_na(bam_file),
    input_md5 = file_digest(bam_file),
    input_kind = if (is.character(bam_file) && grepl("\\.(RDS|tsv|tsv\\.gz)$", bam_file, ignore.case = TRUE)) "counts" else "bam",
    reference_file = base_or_na(reference_file),
    reference_md5 = file_digest(reference_file),
    reference_bin_definition_md5 = if (!is.null(reference$ranges)) bin_definition_digest(reference$ranges) else NA_character_,
    counts_bin_definition_md5 = if (!is.null(counts$ranges)) bin_definition_digest(counts$ranges) else NA_character_,
    reference_samples = if (!is.null(reference$samples)) as.character(length(reference$samples)) else NA_character_,
    reference_built = na_or(composition$built),
    reference_annotation = na_or(composition$annotation),
    reference_specimen_types = na_or(composition$specimen_types),
    reference_assays = na_or(composition$assays),
    reference_batches = na_or(composition$batches),
    design = if (is_wgs) "wgs" else "targeted",
    snp_vcf = base_or_na(snp_vcf),
    somatic_vcf = base_or_na(somatic_vcf),
    gene_list = list_name(gene_list),
    gene_list_md5 = list_digest(gene_list),
    hotspot_list = list_name(hotspot_list),
    hotspot_list_md5 = list_digest(hotspot_list),
    hrd_model_file = base_or_na(hrd_model_file),
    hrd_model_digest = model_digest_or_na(hrd_model),
    jumble_hrd_digest = jumble_hrd_model()$digest,
    tumour_fraction_supplied = if (is.null(tumour_fraction)) NA_character_ else as.character(tumour_fraction),
    normal_sample = if (is.character(normal_sample) && length(normal_sample) == 1) normal_sample else NA_character_,
    snp_vcf_sample = if (is.character(snp_vcf_sample) && length(snp_vcf_sample) == 1) snp_vcf_sample else NA_character_,
    snp_mode = if (is.na(snp_mode)) NA_character_ else as.character(snp_mode),
    snp_input = if (is.na(snp_input)) NA_character_ else as.character(snp_input),
    annotation_mode = annotation_mode,
    correction = correction,
    segmentation_alpha = as.character(if (is_wgs) 1e-5 else 0.01),
    exclude_long_fragments = as.character(isTRUE(exclude_long_fragments)),
    short_fragment_track = as.character(isTRUE(short_fragment_track)),
    r_version = R.version.string,
    run_time = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  )
  data.table::data.table(item = names(entries), value = unname(entries))
}

#' Write the Run Manifest
#' @noRd
write_run_manifest <- function(manifest, output_dir, sample_name) {
  path <- file.path(output_dir, paste0(sample_name, ".manifest.tsv"))
  data.table::fwrite(manifest, path, sep = "\t", quote = FALSE, na = "NA")
  invisible(path)
}
