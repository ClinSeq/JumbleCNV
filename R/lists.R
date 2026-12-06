# Gene lists and hotspot lists supplied by the user. JumbleCNV ships neither; without them nothing is labelled and no
# variant is flagged. The formats are documented in ?run_jumble (Details) and docs/METHODS.md.

#' Read a list given as a data frame or a file
#' @noRd
read_list_table <- function(x, what) {
  if (is.null(x)) return(NULL)
  if (is.data.frame(x)) return(data.table::as.data.table(x))
  if (!is.character(x) || length(x) != 1 || !file.exists(x)) {
    stop(what, " must be a data frame or the path to an existing tab- or comma-separated file.", call. = FALSE)
  }
  data.table::fread(x, colClasses = "character", na.strings = c("", "NA"))
}

#' Whole numbers from text or numbers, `NA` for anything else (no coercion warning)
#' @noRd
whole_number <- function(x) {
  x <- if (is.numeric(x)) format(x, scientific = FALSE, trim = TRUE) else trimws(as.character(x))
  ok <- !is.na(x) & grepl("^[0-9]+(\\.0+)?$", x)
  out <- rep(NA_real_, length(x))
  out[ok] <- as.numeric(x[ok])
  out
}

#' Split a field of previous symbols written with "|", ";" or ","
#' @noRd
split_symbols <- function(x) {
  x <- ifelse(is.na(x), "", as.character(x))
  lapply(strsplit(x, "[|;,]"), function(s) setdiff(trimws(s), ""))
}

#' Read and Check a Gene List
#'
#' Reads a gene list as \code{run_jumble(gene_list = )} takes it: one row per gene symbol, with an optional Ensembl
#' gene identifier, previous symbols and a label.
#'
#' @param gene_list `NULL`, a data frame, or the path to a tab- or comma-separated file with a `symbol` column and,
#'   optionally, `ensembl_gene_id`, `previous_symbols` (separated by `|`, `;` or `,`) and `label` (letters, digits and
#'   `_ . -`).
#' @return `NULL` for `NULL`, or a data.table with one row per symbol: `symbol`, `ensembl_gene_id`,
#'   `previous_symbols` (a list), `label` (several labels of one symbol joined by "/"). A list without symbols, or with
#'   a label holding other characters, is an error.
#' @examples
#' gl <- read_gene_list(data.frame(symbol = c("BRCA2", "PTEN"), previous_symbols = c("FANCD1", ""),
#'                                 label = c("HRR", NA)))
#' gl
#' @export
read_gene_list <- function(gene_list) {
  gl <- read_list_table(gene_list, "gene_list")
  if (is.null(gl)) return(NULL)
  if (!"symbol" %in% names(gl)) stop("The gene list has no 'symbol' column.", call. = FALSE)
  for (col in c("ensembl_gene_id", "previous_symbols", "label")) if (!col %in% names(gl)) gl[, (col) := NA_character_]
  gl <- gl[, .(symbol = trimws(as.character(symbol)), ensembl_gene_id = sub("\\.[0-9]+$", "", trimws(as.character(ensembl_gene_id))),
               previous_symbols = as.character(previous_symbols), label = trimws(as.character(label)))]
  gl <- gl[!is.na(symbol) & nzchar(symbol)]
  if (nrow(gl) == 0) stop("The gene list has no symbols.", call. = FALSE)
  bad <- unique(gl$label[!is.na(gl$label) & !grepl("^[A-Za-z0-9_.-]*$", gl$label)])
  if (length(bad)) {
    stop("A label may hold letters, digits and _ . - only: ", paste(utils::head(bad, 5), collapse = ", "), call. = FALSE)
  }
  gl[label == "", label := NA_character_]
  gl[ensembl_gene_id == "", ensembl_gene_id := NA_character_]
  gl[, .(ensembl_gene_id = stats::na.omit(ensembl_gene_id)[1],
         previous_symbols = list(unique(unlist(split_symbols(previous_symbols)))),
         label = if (all(is.na(label))) NA_character_ else paste(unique(stats::na.omit(label)), collapse = "/")),
     by = symbol]
}

#' Place a gene list on the reference's gene annotation
#'
#' A symbol is placed through its Ensembl gene id, else its current symbol, else a previous symbol, in that order.
#'
#' @param gl Output of `read_gene_list()`.
#' @param allgenes The reference's `allgenes` table.
#' @return `NULL`, or a data.table with `symbol`, `label`, `name` (the annotation's gene name), `gene_id`,
#'   `chromosome`, `start`, `end`.
#' @noRd
resolve_gene_list <- function(gl, allgenes) {
  if (is.null(gl)) return(NULL)
  if (is.null(allgenes) || nrow(allgenes) == 0) {
    warning("A gene list was given, but the reference holds no gene annotation; no gene is labelled.", call. = FALSE)
    return(NULL)
  }
  ann <- unique(data.table::as.data.table(allgenes)[, .(gene_id = `Gene stable ID`, name = `Gene name`,
                                                        chromosome = as.character(`Chromosome/scaffold name`),
                                                        start = `Gene start (bp)`, end = `Gene end (bp)`)])
  ann[, gene_id_bare := sub("\\.[0-9]+$", "", gene_id)]
  ann[, chromosome := sub("^chr", "", chromosome)]
  routes <- list(
    gl[!is.na(ensembl_gene_id), .(symbol, key = ensembl_gene_id, route = 1L)],
    gl[, .(symbol, key = symbol, route = 2L)],
    gl[, .(key = unlist(previous_symbols), route = 3L), by = symbol]
  )
  keys <- data.table::rbindlist(routes, use.names = TRUE)
  by_id <- merge(keys[route == 1L], ann, by.x = "key", by.y = "gene_id_bare")
  by_name <- merge(keys[route > 1L], ann, by.x = "key", by.y = "name")
  by_name[, name := key]
  placed <- data.table::rbindlist(list(by_id[, .(symbol, route, name, gene_id, chromosome, start, end)],
                                       by_name[, .(symbol, route, name, gene_id, chromosome, start, end)]))
  placed <- placed[, .SD[route == min(route)], by = symbol]
  placed <- unique(placed, by = c("symbol", "gene_id"))
  unplaced <- setdiff(gl$symbol, placed$symbol)
  if (length(unplaced)) {
    message("Gene list: ", length(unplaced), " of ", nrow(gl), " symbols are not in the gene annotation and are not used",
            if (length(unplaced) <= 20) paste0(": ", paste(unplaced, collapse = ", ")) else ".")
  }
  if (nrow(placed) == 0) return(NULL)
  merge(placed[, .(symbol, name, gene_id, chromosome, start, end)], gl[, .(symbol, label)], by = "symbol")
}

#' Names of a Gene List's Genes
#'
#' The names under which a gene list's genes may appear in a variant annotation or a bin table: the symbols, the
#' previous symbols and the values of a `name` column where the table has one.
#'
#' @param gl A gene list as \code{\link{read_gene_list}} returns it, or `NULL`.
#' @return A character vector of distinct names; empty for `NULL`.
#' @examples
#' gene_list_names(read_gene_list(data.frame(symbol = "BRCA2", previous_symbols = "FANCD1")))
#' @export
gene_list_names <- function(gl) {
  if (is.null(gl)) return(character(0))
  unique(c(gl$symbol, if ("previous_symbols" %in% names(gl)) unlist(gl$previous_symbols), if ("name" %in% names(gl)) gl$name))
}

#' Read and Check a Hotspot List
#'
#' Reads a hotspot list as \code{run_jumble(hotspot_list = )} takes it. Two kinds of row, in one table or two files
#' read together: protein rows (`symbol`, `protein_start`, optionally `protein_end`, `consequence` = `missense` or
#' `inframe`, optionally `transcript`) and genomic rows (`chromosome`, `start`, optionally `end`, `ref`, `alt`).
#'
#' @param hotspot_list `NULL`, a data frame, or the path to a tab- or comma-separated file.
#' @return `NULL` for `NULL`, or a list with `protein` and `genomic` data.tables (either may have no rows).
#' @examples
#' hl <- read_hotspot_list(data.frame(symbol = c("KRAS", NA), protein_start = c(12, NA),
#'                                    consequence = c("missense", NA), chromosome = c(NA, "7"),
#'                                    start = c(NA, 140453136), ref = c(NA, "A"), alt = c(NA, "T")))
#' hl
#' @export
read_hotspot_list <- function(hotspot_list) {
  hl <- read_list_table(hotspot_list, "hotspot_list")
  if (is.null(hl)) return(NULL)
  cols <- c("symbol", "transcript", "protein_start", "protein_end", "consequence", "chromosome", "start", "end", "ref", "alt")
  for (col in setdiff(cols, names(hl))) hl[, (col) := NA_character_]
  hl <- hl[, lapply(.SD, function(v) {
    v <- if (is.numeric(v)) ifelse(is.na(v), NA_character_, format(v, scientific = FALSE, trim = TRUE)) else trimws(as.character(v))
    v[!is.na(v) & v == ""] <- NA_character_
    v
  }), .SDcols = cols]
  is_protein <- !is.na(hl$symbol) & !is.na(hl$protein_start)
  is_genomic <- !is.na(hl$chromosome) & !is.na(hl$start)
  if (any(is_protein & is_genomic)) stop("A hotspot row is either a protein row or a genomic row, not both.", call. = FALSE)
  if (!any(is_protein | is_genomic)) {
    stop("The hotspot list has no usable rows: give symbol and protein_start, or chromosome and start.", call. = FALSE)
  }
  n_other <- sum(!(is_protein | is_genomic))
  if (n_other) message("Hotspot list: ", n_other, " rows are neither protein nor genomic rows and are not used.")

  prot <- hl[is_protein, .(symbol, transcript = sub("\\.[0-9]+$", "", transcript),
                           protein_start = as.integer(whole_number(protein_start)),
                           protein_end = as.integer(whole_number(ifelse(is.na(protein_end), protein_start, protein_end))),
                           consequence = tolower(consequence))]
  if (nrow(prot)) {
    if (anyNA(prot$protein_start) || anyNA(prot$protein_end) || any(prot$protein_end < prot$protein_start)) {
      stop("Hotspot list: protein_start and protein_end must be whole numbers with protein_end >= protein_start.", call. = FALSE)
    }
    if (!all(prot$consequence %in% c("missense", "inframe"))) {
      stop("Hotspot list: consequence must be 'missense' or 'inframe' on every protein row.", call. = FALSE)
    }
  }
  gen <- hl[is_genomic, .(chromosome = sub("^chr", "", chromosome), start = whole_number(start),
                          end = whole_number(ifelse(is.na(end), start, end)), ref = toupper(ref), alt = toupper(alt))]
  if (nrow(gen)) {
    if (anyNA(gen$start) || anyNA(gen$end) || any(gen$end < gen$start)) {
      stop("Hotspot list: start and end must be whole numbers with end >= start.", call. = FALSE)
    }
    if (any(xor(is.na(gen$ref), is.na(gen$alt)))) stop("Hotspot list: give both ref and alt, or neither.", call. = FALSE)
  }
  list(protein = prot, genomic = gen)
}

#' Protein positions of an annotated variant, from VEP's Protein_position ("600/766", "746-750/1210", "245")
#' @noRd
protein_span <- function(x) {
  m <- regmatches(x, regexec("^([0-9]+)(?:-([0-9]+))?(?:/.*)?$", ifelse(is.na(x), "", x)))
  start <- vapply(m, function(v) if (length(v) == 3) as.integer(v[2]) else NA_integer_, integer(1))
  end <- vapply(m, function(v) if (length(v) == 3 && nzchar(v[3])) as.integer(v[3]) else if (length(v) == 3) as.integer(v[2]) else NA_integer_,
                integer(1))
  list(start = start, end = end)
}

#' Which Variants a Hotspot List Names
#'
#' A protein row names a variant in its gene (VEP `SYMBOL`) whose protein positions lie inside the row's range and
#' whose consequence is of the row's class (`missense_variant`; `inframe_insertion` or `inframe_deletion`); when the
#' row gives a transcript, the variant's annotated transcript (`Feature`) must be it. A genomic row names
#' a variant with that exact allele when the row gives ref and alt, otherwise a variant that overlaps its window.
#'
#' @param dt Variants with `chromosome`, `start`, `REF`, `ALT`, `SYMBOL`, `Consequence`, `Protein_position` and
#'   optionally `Feature`.
#' @param hl A hotspot list as \code{\link{read_hotspot_list}} returns it, or `NULL` (nothing is named).
#' @return A logical vector, one value per variant.
#' @examples
#' hl <- read_hotspot_list(data.frame(symbol = c("KRAS", NA), protein_start = c(12, NA),
#'                                    consequence = c("missense", NA), chromosome = c(NA, "7"),
#'                                    start = c(NA, 140453136), ref = c(NA, "A"), alt = c(NA, "T")))
#' v <- data.frame(chromosome = c("12", "7", "17"), start = c(25398284, 140453136, 7577120),
#'                 REF = c("C", "A", "C"), ALT = "T", SYMBOL = c("KRAS", "BRAF", "TP53"),
#'                 Consequence = "missense_variant", Protein_position = c("12", "600", "273"))
#' match_hotspots(v, hl)
#' @export
match_hotspots <- function(dt, hl) {
  n <- nrow(dt)
  hit <- rep(FALSE, n)
  if (is.null(hl) || n == 0) return(hit)
  col <- function(name) if (name %in% names(dt)) as.character(dt[[name]]) else rep(NA_character_, n)
  if (nrow(hl$protein)) {
    span <- protein_span(col("Protein_position"))
    cons <- col("Consequence")
    cls <- ifelse(grepl("missense_variant", cons), "missense",
                  ifelse(grepl("inframe_(insertion|deletion)", cons), "inframe", NA_character_))
    v <- data.table::data.table(i = seq_len(n), symbol = col("SYMBOL"), feature = sub("\\.[0-9]+$", "", col("Feature")),
                                vs = span$start, ve = span$end, cls = cls)
    v <- v[!is.na(symbol) & nzchar(symbol) & !is.na(vs) & !is.na(cls)]
    if (nrow(v)) {
      cand <- merge(v, hl$protein, by = "symbol", allow.cartesian = TRUE)
      cand <- cand[cls == consequence & vs >= protein_start & ve <= protein_end &
                     (is.na(transcript) | (!is.na(feature) & feature == transcript))]
      hit[unique(cand$i)] <- TRUE
    }
  }
  if (nrow(hl$genomic)) {
    ref <- toupper(col("REF")); alt <- toupper(col("ALT"))
    v <- data.table::data.table(i = seq_len(n), chromosome = sub("^chr", "", col("chromosome")),
                                vs = if ("start" %in% names(dt)) whole_number(dt$start) else rep(NA_real_, n), ref = ref, alt = alt)
    v[, ve := vs + pmax(nchar(ifelse(is.na(ref), "N", ref)), 1L) - 1]
    v <- v[!is.na(vs)]
    if (nrow(v)) {
      cand <- merge(v, hl$genomic, by = "chromosome", allow.cartesian = TRUE, suffixes = c("", ".h"))
      exact <- cand[!is.na(ref.h) & vs == start & ref == ref.h & alt == alt.h]
      window <- cand[is.na(ref.h) & vs <= end & ve >= start]
      hit[unique(c(exact$i, window$i))] <- TRUE
    }
  }
  hit
}

#' The digest of a list for the run manifest: the file's md5, or that of the table written out
#' @noRd
list_digest <- function(x) {
  if (is.null(x)) return(NA_character_)
  if (is.character(x) && length(x) == 1 && file.exists(x)) return(unname(tools::md5sum(x)))
  f <- tempfile(fileext = ".tsv")
  on.exit(unlink(f))
  data.table::fwrite(data.table::as.data.table(x), f, sep = "\t", eol = "\n")
  unname(tools::md5sum(f))
}

#' The name of a list for the run manifest: the file's base name, or "table" for a data frame
#' @noRd
list_name <- function(x) {
  if (is.null(x)) NA_character_ else if (is.character(x) && length(x) == 1) basename(x) else "table"
}
