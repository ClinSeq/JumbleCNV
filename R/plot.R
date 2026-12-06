#' Annotate Targets for Plotting
#'
#' Adds 'label' and 'selected_genes' columns to targets: `selected_genes` names the listed gene a bin lies in (the
#' list's symbol), `NA` elsewhere and everywhere without a gene list.
#'
#' @param targets data.table.
#' @param gene_table A gene list placed on the annotation (`resolve_gene_list()`), or `NULL`.
#' @return Modifies targets in-place.
#' @noRd
annotate_targets <- function(targets, gene_table = NULL) {
  if (!"label" %in% names(targets)) {
    if ("type" %in% names(targets)) {
      targets[, label := type]
      targets[label == "tiled", label := "dense"]
      targets[label == "target", label := "sparse"]
    } else {
      targets[, label := "sparse"] # Fallback
    }
  }

  if (!"selected_genes" %in% names(targets)) {
    targets[, selected_genes := as.character(NA)]
    if (!is.null(gene_table) && nrow(gene_table) > 0 && "gene" %in% names(targets)) {
      ix <- which(targets$type != "background" & !is.na(targets$gene) & nzchar(targets$gene))
      parts <- strsplit(targets$gene[ix], ",", fixed = TRUE)
      bin_genes <- data.table::data.table(row = rep(ix, lengths(parts)), name = unlist(parts))
      hit <- merge(bin_genes, unique(gene_table[, .(name, symbol)]), by = "name")
      if (nrow(hit) > 0) {
        hit <- hit[, .(symbol = symbol[.N]), by = row]
        targets[hit$row, selected_genes := hit$symbol]
      }
    }
    found_genes <- sort(unique(targets$selected_genes[!is.na(targets$selected_genes)]))
    targets[, selected_genes := factor(selected_genes, levels = found_genes)]
  }
}

#' Setup Plot Theme and Colors
#'
#' @return List with theme settings and color values
#' @noRd
setup_plot_theme <- function() {
  ggplot2::theme_set(ggplot2::theme_bw())
  
  list(
    colorvalues = c(
      "background" = "#1010D0", "dense" = "#F8566D",
      "exonic" = "#00BFA4", "sparse" = "#000000", "bin" = "#000000"
    ),
    size = 1,
    size_selected = 1.1,
    pointcolor = "#000000",
    alpha = 0.3
  )
}

#' Prepare Y-Axis Parameters
#'
#' Calculate y-axis limits and breaks for log2 plots
#'
#' @param targets data.table with smooth_log2 column
#' @return List with ylims, ybreaks, yminorbreaks
#' @noRd
prepare_yaxis_params <- function(targets) {
  ylims <- c(
    min(0.4, min(2^targets[chromosome != "Y"]$smooth_log2, na.rm = TRUE)),
    max(3, max(2^targets$smooth_log2, na.rm = TRUE))
  )
  
  ybreaks <- c(.5, .75, 1, 1.5, 2, 3, 4, 6, 8)
  ybreaks <- ybreaks[ybreaks >= ylims[1] & ybreaks <= ylims[2]]
  yminorbreaks <- c(1.25, 1.75)
  
  list(ylims = ylims, ybreaks = ybreaks, yminorbreaks = yminorbreaks)
}

#' Prepare Depth (X-axis) Parameters
#'
#' Setup log-scale depth axis parameters
#'
#' @return List with limits, limits_labels, limits_breaks
#' @noRd
prepare_depth_axis <- function() {
  list(
    limits = c(1e1, 1e5),
    limits_labels = c("10", "30", "100", "300", "1k", "3k", "10k", "30k", "100k"),
    limits_breaks = c(1e1, 3e1, 1e2, 3e2, 1e3, 3e3, 1e4, 3e4, 1e5)
  )
}

#' Prepare Chromosome Data
#'
#' Create chromosome position mappings for plotting
#'
#' @param targets data.table with chromosome and end columns
#' @param reference Optional reference object with chromlength
#' @return List with chroms and chroms_order data.tables
#' @noRd
prepare_chromosome_data <- function(targets, reference = NULL) {
  chrom_levels <- c(as.character(1:22), "X", "Y")
  
  # Get chromosome lengths
  if (!is.null(reference) && !is.null(reference$chromlength)) {
    chroms <- data.table::data.table(
      chromosome = names(reference$chromlength),
      length = as.numeric(reference$chromlength)
    )
  } else {
    chroms <- targets[, .(length = max(end)), by = chromosome]
  }
  
  chroms[, chromosome := clean_chrom_names(as.character(chromosome))]
  chroms <- chroms[match(chrom_levels, chromosome)]
  chroms <- chroms[!is.na(chromosome)]
  
  # Calculate cumulative positions
  chroms[, start := as.double(0)]
  chroms[, stop := as.double(length)]
  chroms[, mid := as.double(round(length / 2))]
  
  if (nrow(chroms) >= 2) {
    for (i in 2:nrow(chroms)) {
      chroms[i, start := chroms$stop[i - 1]]
      chroms[i, stop := chroms$stop[i - 1] + length]
      chroms[i, mid := chroms$stop[i - 1] + round(length / 2)]
    }
  }
  
  # Chromosome positions by order
  chroms_order <- data.table::data.table(
    chromosome = unique(targets$chromosome),
    start = 0,
    end = 0,
    mid = 0
  )
  for (chr in chroms_order$chromosome) {
    chroms_order$start[chr == chroms_order$chromosome] <- targets[chromosome == chr, min(bin)]
    chroms_order$end[chr == chroms_order$chromosome] <- targets[chromosome == chr, max(bin)]
    chroms_order$mid[chr == chroms_order$chromosome] <- targets[chromosome == chr, mean(bin)]
  }
  
  chroms_order <- chroms_order[chromosome %in% chrom_levels]
  
  list(chroms = chroms, chroms_order = chroms_order)
}

#' Add Genomic Positions to Targets and Segments
#'
#' Calculate genomic coordinates across chromosomes
#'
#' @param targets data.table
#' @param segments data.table
#' @param chroms data.table with chromosome lengths
#' @return List with modified targets and segments
#' @noRd
add_genomic_positions <- function(targets, segments, chroms) {
  # Add genomic positions to targets
  targets[, gpos := as.numeric(start)]
  for (chr in unique(targets$chromosome)[-1]) {
    chr_idx <- which(chroms$chromosome == chr)
    if (length(chr_idx) > 0) {
      offset <- sum(chroms[seq_len(chr_idx - 1)]$length)
      targets[chromosome == chr, gpos := gpos + offset]
    }
  }
  
  # Add genomic positions to segments
  segments[, gstart := as.double(start_pos)]
  segments[, gstop := as.double(end_pos)]
  for (chr in unique(segments$chromosome)[-1]) {
    chr_idx <- which(chroms$chromosome == chr)
    if (length(chr_idx) > 0) {
      offset <- sum(chroms[seq_len(chr_idx - 1)]$length)
      segments[chromosome == chr, gstart := gstart + offset]
      segments[chromosome == chr, gstop := gstop + offset]
    }
  }
  
  list(targets = targets, segments = segments)
}

#' Prepare Cancer Gene Summary for Labeling
#'
#' Create one point per gene for plot annotations
#'
#' @param targets data.table with selected_genes
#' @return data.table with summarized cancer genes
#' @noRd
prepare_cancergenes_summary <- function(targets) {
  cancergenes_summary <- targets[!is.na(selected_genes), .(
    bin = median(bin, na.rm = TRUE),
    gpos = median(gpos, na.rm = TRUE),
    count = median(count, na.rm = TRUE),
    log2 = median(smooth_log2, na.rm = TRUE)
  ), by = selected_genes]
  
  if (nrow(cancergenes_summary) > 0) {
    # Calculate median depth
    m_depth <- median(targets[type != "background" & chromosome %in% 1:22]$count, na.rm = TRUE)
    if (is.na(m_depth)) m_depth <- 100
    
    cancergenes_summary[, nudge := 0.1]
    
    # Apply nudge logic
    if (nrow(cancergenes_summary) >= 2) {
      cancergenes_summary[seq(2, .N, 2), nudge := -1]
    }
    cancergenes_summary[count < m_depth * 0.8, nudge := 1]
    cancergenes_summary[count > m_depth * 1.2, nudge := -1]
  }
  
  cancergenes_summary
}

#' Prepare SNP Data for Plotting
#'
#' Maps the heterozygous sites (`site_class == "het"`; without classes, sites with a ratio between 0.01 and 0.99 and
#' 3 or more reads of each allele) to the bins, after dropping sites shallower than a fifth or deeper than ten times
#' the sites' median depth. Per bin, `allele_ratio` and `DP` are those of its deepest site and `maf` is the median
#' major share (`max(r, 1 - r)`) of its sites, then a running median over 9 bins.
#'
#' @param snp_table data.table with SNP data
#' @param targets data.table to map SNPs to
#' @return Modified targets with allele_ratio, DP, and maf columns
#' @noRd
prepare_snp_data <- function(snp_table, targets) {
  targets[, allele_ratio := as.double(NA)]
  targets[, DP := as.double(NA)]
  targets[, maf := as.double(NA)]

  if (is.null(snp_table) || nrow(snp_table) == 0) {
    return(targets)
  }

  snp_table[, allele_ratio_use := allele_ratio]
  if (!is.null(snp_table$allele_ratio_corrected2)) {
    snp_table[, allele_ratio_use := allele_ratio_corrected2]
  }

  snp_table <- if ("site_class" %in% names(snp_table)) {
    snp_table[site_class == "het"]
  } else {
    snp_table[allele_ratio_use < .99 & allele_ratio_use > .01 & RD > 2 & AD > 2]
  }
  snp_table <- snp_table[!is.na(bin) & !is.na(allele_ratio_use) & !is.na(DP)]
  if (nrow(snp_table) == 0) {
    return(targets)
  }
  median_dp <- median(snp_table$DP)
  snp_table <- snp_table[DP > median_dp / 5 & DP < median_dp * 10]

  per_bin <- snp_table[order(bin, -DP), .(allele_ratio = allele_ratio_use[1], DP = as.double(DP[1]),
                                          maf = stats::median(pmax(allele_ratio_use, 1 - allele_ratio_use))), by = bin]
  idx <- match(targets$bin, per_bin$bin)
  hit <- !is.na(idx)
  targets[hit, `:=`(allele_ratio = per_bin$allele_ratio[idx[hit]], DP = per_bin$DP[idx[hit]],
                    maf = per_bin$maf[idx[hit]])]
  targets[!is.na(maf), maf := stats::runmed(maf, 9)]

  targets
}

#' Prepare Somatic Data for Plotting
#'
#' Map somatic variants to targets and create labels
#'
#' @param somatic_table data.table with somatic variants
#' @param targets data.table to map to
#' @param gene_symbols Names of the listed genes (`gene_list_names()`); without them no variant is labelled
#' @return List with somatic_plot and somatic_labels data.tables
#' @noRd
prepare_somatic_data <- function(somatic_table, targets, gene_symbols = character(0)) {
  if (is.null(somatic_table) || nrow(somatic_table) == 0) {
    return(list(somatic_plot = NULL, somatic_labels = NULL))
  }
  
  somatic_plot <- data.table::copy(somatic_table)
  somatic_plot <- somatic_plot[!is.na(bin)]
  
  if (nrow(somatic_plot) == 0) {
    return(list(somatic_plot = NULL, somatic_labels = NULL))
  }
  # the site's read depth, for the depth panel; missing where the VCF reports none
  if (!"DP" %in% names(somatic_plot)) somatic_plot[, DP := NA_real_]
  
  # Map to targets
  cols_needed <- c("bin", "gpos", "smooth_log2", "log2", "count")
  cols_exist <- cols_needed %in% names(targets)
  
  if (!all(cols_exist)) {
    warning("Targets missing columns for somatic mapping: ", 
            paste(cols_needed[!cols_exist], collapse = ", "))
    return(list(somatic_plot = NULL, somatic_labels = NULL))
  }
  
  t_lookup <- targets[, cols_needed, with = FALSE]
  data.table::setkey(t_lookup, bin)
  data.table::setkey(somatic_plot, bin)
  somatic_plot <- t_lookup[somatic_plot]
  
  # Classify variant type for shape mapping
  if (all(c("REF", "ALT") %in% names(somatic_plot))) {
    somatic_plot[, var_type := data.table::fifelse(
      nchar(REF) > nchar(ALT), "Deletion",
      data.table::fifelse(nchar(REF) < nchar(ALT), "Insertion", "SNV")
    )]
    somatic_plot[, var_type := factor(var_type, levels = c("SNV", "Insertion", "Deletion"))]
  } else {
    somatic_plot[, var_type := factor("SNV", levels = c("SNV", "Insertion", "Deletion"))]
  }
  
  # Labels for the somatic variants of listed genes
  somatic_labels <- NULL
  if (nrow(somatic_plot) > 0 && length(gene_symbols) > 0) {
    req_cols <- c("SYMBOL", "CANONICAL", "effect", "Consequence", 
                  "Protein_position", "Amino_acids")
    
    if (all(req_cols %in% names(somatic_plot))) {
      somatic_labels <- somatic_plot[
        SYMBOL %in% gene_symbols & CANONICAL == "YES" & 
          effect %in% c("hotspot", "high-impact")
      ]
      
      if (nrow(somatic_labels) > 0) {
        somatic_labels[, ppos := stringr::str_extract(Protein_position, "[0-9]*")]
        somatic_labels[, aa := stringr::str_extract(Amino_acids, "[A-Z]$")]
        somatic_labels[is.na(aa), aa := ""]
        somatic_labels[Consequence == "stop_gained", aa := "*"]
        somatic_labels[grepl("frameshift", Consequence), aa := "fs"]
        somatic_labels[grepl("inframe", Consequence), aa := "if"]
        somatic_labels[grepl("splice", Consequence), aa := "sp"]
        
        somatic_labels[, label := paste0(SYMBOL, ":", ppos, aa)]
        somatic_labels[, nudge := 0.1]
        somatic_labels[AF > 0.8, nudge := -0.1]
      } else {
        somatic_labels <- NULL
      }
    }
  }
  
  list(somatic_plot = somatic_plot, somatic_labels = somatic_labels)
}

#' Create GC vs Raw Depth Plot
#'
#' @param targets data.table
#' @param theme_params List from setup_plot_theme()
#' @param axis_params List from prepare_depth_axis()
#' @return ggplot object
#' @noRd
plot_gc_rawdepth <- function(targets, theme_params, axis_params) {
  ggplot(targets[count > 0]) +
    xlab("Target GC content") +
    ylab("Fragments") +
    xlim(c(.16, .84)) +
    geom_point(
      mapping = aes(x = gc, y = count),
      col = theme_params$pointcolor, shape = 21, size = 1, 
      alpha = theme_params$alpha / 2
    ) +
    facet_wrap(facets = vars(label), nrow = 1) +
    theme(
      panel.spacing = unit(0, "lines"), 
      strip.background = element_blank(),
      strip.text.x = element_blank()
    ) +
    geom_text(
      data = unique(targets[, .(label)])[label == "target", label := "sparse"],
      mapping = aes(label = label, x = 0.16, y = Inf), 
      hjust = 0, vjust = 1.5
    ) +
    scale_y_log10(
      limits = axis_params$limits, 
      breaks = axis_params$limits_breaks,
      minor_breaks = axis_params$limits_breaks,
      labels = axis_params$limits_labels
    )
}

#' Create Order vs Raw Depth Plot
#'
#' @param targets data.table
#' @param cancergenes_summary data.table
#' @param chroms_order data.table
#' @param theme_params List from setup_plot_theme()
#' @param axis_params List from prepare_depth_axis()
#' @return ggplot object
#' @noRd
plot_order_rawdepth <- function(targets, cancergenes_summary, chroms_order, 
                                theme_params, axis_params) {
  ggplot(targets) +
    xlab("Order of genomic position") +
    ylab("Fragments") +
    geom_vline(
      data = cancergenes_summary,
      mapping = aes(xintercept = bin, color = selected_genes),
      alpha = 0.5, linewidth = 0.5, show.legend = FALSE
    ) +
    geom_point(
      data = targets[!is.na(label) & is.na(selected_genes) & count > 0],
      mapping = aes(x = bin, y = count),
      fill = "#606060", col = "#202020", shape = 21, 
      size = theme_params$size, alpha = theme_params$alpha
    ) +
    geom_point(
      data = targets[!is.na(label) & !is.na(selected_genes) & count > 0],
      mapping = aes(x = bin, y = count, fill = selected_genes),
      col = "black", shape = 21, size = theme_params$size_selected, alpha = 0.8
    ) +
    geom_text(
      data = cancergenes_summary,
      mapping = aes(x = bin, y = Inf, label = selected_genes, color = selected_genes),
      angle = 45, hjust = 0, size = 2.5, vjust = 0, show.legend = FALSE
    ) +
    scale_fill_hue(l = 70) +
    scale_color_hue(l = 70) +
    scale_y_log10(
      limits = axis_params$limits,
      breaks = axis_params$limits_breaks,
      minor_breaks = axis_params$limits_breaks,
      labels = axis_params$limits_labels
    ) +
    scale_x_continuous(
      breaks = chroms_order$mid, minor_breaks = chroms_order$start[-1],
      expand = c(.01, .01), labels = chroms_order$chromosome
    ) +
    coord_cartesian(clip = "off") +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.y = element_line(),
      panel.grid.minor.x = element_line(color = "black"),
      axis.line = element_line(),
      axis.ticks = element_line(),
      plot.margin = unit(c(2, 0.5, 0.5, 0.5), "lines")
    )
}

#' Create Position vs Raw Depth Plot
#'
#' @param targets data.table
#' @param cancergenes_summary data.table
#' @param chroms data.table
#' @param theme_params List from setup_plot_theme()
#' @param axis_params List from prepare_depth_axis()
#' @return ggplot object
#' @noRd
plot_pos_rawdepth <- function(targets, cancergenes_summary, chroms, 
                              theme_params, axis_params) {
  ggplot(targets) +
    xlab("Genomic position") +
    ylab("Fragments") +
    geom_vline(
      data = cancergenes_summary,
      mapping = aes(xintercept = gpos, color = selected_genes),
      alpha = 0.5, linewidth = 0.5, show.legend = FALSE
    ) +
    geom_point(
      data = targets[!is.na(label) & is.na(selected_genes) & count > 0],
      mapping = aes(x = gpos, y = count),
      fill = "#606060", col = "#202020", shape = 21,
      size = theme_params$size, alpha = theme_params$alpha
    ) +
    geom_point(
      data = targets[!is.na(label) & !is.na(selected_genes) & count > 0],
      mapping = aes(x = gpos, y = count, fill = selected_genes),
      col = "black", shape = 21, size = theme_params$size_selected, alpha = 0.8
    ) +
    geom_text(
      data = cancergenes_summary,
      mapping = aes(x = gpos, y = Inf, label = selected_genes, color = selected_genes),
      angle = 45, hjust = 0, size = 2.5, vjust = 0, show.legend = FALSE
    ) +
    scale_fill_hue(l = 70) +
    scale_color_hue(l = 70) +
    scale_y_log10(
      limits = axis_params$limits,
      breaks = axis_params$limits_breaks,
      minor_breaks = axis_params$limits_breaks,
      labels = axis_params$limits_labels
    ) +
    scale_x_continuous(
      breaks = chroms$mid, minor_breaks = chroms$start[-1],
      expand = c(.01, .01), labels = chroms$chromosome
    ) +
    coord_cartesian(clip = "off") +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.y = element_line(),
      panel.grid.minor.x = element_line(color = "black"),
      axis.line = element_line(),
      axis.ticks = element_line(),
      plot.margin = unit(c(2, 0.5, 0.5, 0.5), "lines")
    )
}

#' Create GC vs Log2 Plot
#'
#' @param targets data.table
#' @param yaxis_params List from prepare_yaxis_params()
#' @param theme_params List from setup_plot_theme()
#' @return ggplot object
#' @noRd
plot_gc_log2 <- function(targets, yaxis_params, theme_params) {
  ggplot(targets) +
    xlab("Target GC content") +
    ylab("Corrected depth") +
    xlim(c(.16, .84)) +
    geom_point(
      mapping = aes(x = gc, y = 2^log2),
      col = theme_params$pointcolor, shape = 21, size = 1, 
      alpha = theme_params$alpha / 2
    ) +
    facet_wrap(facets = vars(label), nrow = 1) +
    theme(
      panel.spacing = unit(0, "lines"),
      strip.background = element_blank(),
      strip.text.x = element_blank()
    ) +
    scale_y_log10(
      limits = yaxis_params$ylims, 
      breaks = yaxis_params$ybreaks, 
      minor_breaks = yaxis_params$yminorbreaks
    )
}

#' Create Order vs Log2 Plot
#'
#' @param targets data.table
#' @param segments data.table
#' @param cancergenes_summary data.table
#' @param chroms_order data.table
#' @param yaxis_params List from prepare_yaxis_params()
#' @param theme_params List from setup_plot_theme()
#' @return ggplot object
#' @noRd
plot_order_log2 <- function(targets, segments, cancergenes_summary, chroms_order,
                            yaxis_params, theme_params) {
  ggplot(targets) +
    xlab("Order of genomic position") +
    ylab("Corrected depth") +
    geom_vline(
      data = cancergenes_summary,
      mapping = aes(xintercept = bin, color = selected_genes),
      alpha = 0.5, linewidth = 0.5, show.legend = FALSE
    ) +
    geom_point(
      data = targets[!is.na(label) & is.na(selected_genes)],
      mapping = aes(x = bin, y = 2^log2),
      fill = "#606060", col = "#202020", shape = 21, 
      size = theme_params$size, alpha = theme_params$alpha
    ) +
    geom_point(
      data = targets[!is.na(label) & !is.na(selected_genes)],
      mapping = aes(x = bin, y = 2^log2, fill = selected_genes),
      col = "black", shape = 21, size = theme_params$size_selected, alpha = 0.8
    ) +
    geom_segment(
      data = segments, col = "green", linewidth = 1,
      mapping = aes(x = start, xend = end, y = 2^mean, yend = 2^mean)
    ) +
    geom_text(
      data = cancergenes_summary,
      mapping = aes(x = bin, y = Inf, label = selected_genes, color = selected_genes),
      angle = 45, hjust = 0, size = 2.5, vjust = 0, show.legend = FALSE
    ) +
    scale_fill_hue(l = 70) +
    scale_color_hue(l = 70) +
    scale_y_log10(
      limits = yaxis_params$ylims, 
      breaks = yaxis_params$ybreaks, 
      minor_breaks = yaxis_params$yminorbreaks
    ) +
    scale_x_continuous(
      breaks = chroms_order$mid, minor_breaks = chroms_order$start[-1],
      expand = c(.01, .01), labels = chroms_order$chromosome
    ) +
    coord_cartesian(clip = "off") +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.y = element_line(),
      panel.grid.minor.x = element_line(color = "black"),
      axis.line = element_line(),
      axis.ticks = element_line(),
      plot.margin = unit(c(2, 0.5, 0.5, 0.5), "lines")
    )
}

#' Create Position vs Log2 Plot
#'
#' @param targets data.table
#' @param segments data.table
#' @param cancergenes_summary data.table
#' @param chroms data.table
#' @param yaxis_params List from prepare_yaxis_params()
#' @param theme_params List from setup_plot_theme()
#' @return ggplot object
#' @noRd
plot_pos_log2 <- function(targets, segments, cancergenes_summary, chroms,
                          yaxis_params, theme_params) {
  ggplot(targets) +
    xlab("Genomic position") +
    ylab("Corrected depth") +
    geom_vline(
      data = cancergenes_summary,
      mapping = aes(xintercept = gpos, color = selected_genes),
      alpha = 0.5, linewidth = 0.5, show.legend = FALSE
    ) +
    geom_point(
      data = targets[!is.na(label) & is.na(selected_genes)],
      mapping = aes(x = gpos, y = 2^log2),
      fill = "#606060", col = "#202020", shape = 21,
      size = theme_params$size, alpha = theme_params$alpha
    ) +
    geom_point(
      data = targets[!is.na(selected_genes)],
      mapping = aes(x = gpos, y = 2^log2, fill = selected_genes),
      shape = 21, size = theme_params$size_selected, alpha = 0.8, col = "black"
    ) +
    geom_segment(
      data = segments, col = "green", linewidth = 1,
      mapping = aes(x = gstart, xend = gstop, y = 2^mean, yend = 2^mean)
    ) +
    geom_text(
      data = cancergenes_summary,
      mapping = aes(x = gpos, y = Inf, label = selected_genes, color = selected_genes),
      angle = 45, hjust = 0, size = 2.5, vjust = 0, show.legend = FALSE
    ) +
    scale_fill_hue(l = 70, na.value = "grey50") +
    scale_color_hue(l = 70) +
    scale_y_log10(
      limits = yaxis_params$ylims, 
      breaks = yaxis_params$ybreaks, 
      minor_breaks = yaxis_params$yminorbreaks
    ) +
    scale_x_continuous(
      breaks = chroms$mid, minor_breaks = chroms$start[-1],
      expand = c(.01, .01), labels = chroms$chromosome
    ) +
    coord_cartesian(clip = "off") +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.y = element_line(),
      panel.grid.minor.x = element_line(color = "black"),
      axis.line = element_line(),
      axis.ticks = element_line(),
      plot.margin = unit(c(2, 0.5, 0.5, 0.5), "lines")
    )
}

#' Create SNP-related Plots
#'
#' Creates depth vs allele ratio, grid, nogrid, order, and position plots
#'
#' @param targets data.table with SNP data
#' @param cancergenes_summary data.table
#' @param chroms data.table
#' @param chroms_order data.table
#' @param somatic_plot data.table or NULL
#' @param somatic_labels data.table or NULL
#' @param yaxis_params List from prepare_yaxis_params()
#' @param theme_params List from setup_plot_theme()
#' @return List of ggplot objects
#' @noRd
create_snp_plots <- function(targets, cancergenes_summary, chroms, chroms_order,
                             somatic_plot, somatic_labels, yaxis_params, theme_params) {
  p <- list()
  
  # Depth axis: the read depth at each site, from the SNP VCF (reference plus alternate reads), else from the somatic
  # VCF. A somatic variant without a depth is left off this panel and shown on the others.
  somatic_depth <- if (!is.null(somatic_plot)) somatic_plot[is.finite(DP) & DP > 0] else NULL
  somatic_depth_labels <- if (!is.null(somatic_labels)) somatic_labels[is.finite(DP) & DP > 0] else NULL
  valid_dp <- targets[!is.na(DP)]$DP
  if (length(valid_dp) == 0 && !is.null(somatic_depth)) valid_dp <- somatic_depth$DP
  m <- if (length(valid_dp) > 0) quantile(valid_dp, c(.01, .50, .99), na.rm = TRUE) else c(1, 10, 100)
  
  if (m[1] > m[2] / 3) m[1] <- m[2] / 3
  if (m[3] < m[2] * 3) m[3] <- m[2] * 3
  if (!is.null(somatic_depth) && nrow(somatic_depth) > 0) {   # every somatic site with a depth inside the axis
    m[1] <- min(m[1], somatic_depth$DP)
    m[3] <- max(m[3], somatic_depth$DP)
  }
  m[1] <- max(1, m[1])
  
  if (!is.finite(m[1]) || !is.finite(m[3]) || m[1] <= 0 || m[3] <= 0) {
    m <- c(1, 10, 100)
  }
  
  # Depth vs Allele Ratio
  p$depth_alleleratio <- ggplot(targets[type != "background"]) +
    xlab("Depth") +
    ylab("Allele ratio") +
    geom_point(
      data = targets[type != "background" & !is.na(DP) & !is.na(allele_ratio) & is.na(selected_genes)],
      mapping = aes(x = DP, y = allele_ratio),
      fill = "#606060", col = "#202020",
      shape = 21, size = 1, alpha = theme_params$alpha / 2
    ) +
    geom_point(
      data = targets[type != "background" & !is.na(DP) & !is.na(allele_ratio) & !is.na(selected_genes)],
      mapping = aes(x = DP, y = allele_ratio, fill = selected_genes),
      col = "black", shape = 21, size = theme_params$size_selected, alpha = 0.8
    ) +
    (if (!is.null(somatic_depth) && nrow(somatic_depth) > 0) {
      geom_point(
        data = somatic_depth,
        mapping = aes(x = DP, y = AF, shape = var_type),
        col = "red", fill = "red", size = theme_params$size_selected, alpha = 0.8
      )
    }) +
    scale_shape_manual(
      values = c("SNV" = 16, "Insertion" = 24, "Deletion" = 25),
      drop = FALSE, guide = "none"
    ) +
    (if (!is.null(somatic_depth_labels) && nrow(somatic_depth_labels) > 0) {
      ggplot2::geom_label(
        data = somatic_depth_labels,
        mapping = aes(x = DP, y = AF, label = label),
        fill = "white", col = "darkred",
        nudge_y = somatic_depth_labels$nudge,
        size = 2.5, show.legend = FALSE,
        label.padding = unit(0.1, "lines")
      )
    }) +
    theme(
      panel.spacing = unit(0, "lines"), 
      strip.background = element_blank(),
      strip.text.x = element_blank()
    ) +
    scale_fill_hue(l = 70) +
    scale_x_log10(limits = c(m[1], m[3])) +
    scale_y_continuous(limits = c(-.05, 1.05), breaks = c(0, .25, .5, .75, 1))
  
  # Grid plot
  p$grid <- ggplot(targets) +
    xlim(c(.2, 1.8)) +
    scale_y_continuous(
      limits = c(.5, 1),
      breaks = seq(0.5, .9, by = 0.1),
      labels = c("0.5", "0.6", "0.7", "0.8", "0.9")
    ) +
    xlab("Corrected depth (smooth)") +
    ylab("Major Allele Ratio") +
    geom_point(
      data = targets[!is.na(smooth_log2) & !is.na(maf), .(smooth_log2, maf)],
      aes(x = 2^smooth_log2, y = maf), col = "lightgrey", alpha = .2
    ) +
    geom_text(
      data = unique(targets[, .(chromosome)]),
      mapping = aes(x = .25, y = .95, label = chromosome)
    ) +
    geom_point(
      data = targets[label != "background" & !is.na(smooth_log2) & !is.na(maf) & is.na(selected_genes)],
      aes(x = 2^smooth_log2, y = maf),
      fill = "#606060", col = "#202020", shape = 21, 
      size = theme_params$size, alpha = theme_params$alpha
    ) +
    geom_point(
      data = targets[label != "background" & !is.na(smooth_log2) & !is.na(maf) & !is.na(selected_genes)],
      aes(x = 2^smooth_log2, y = maf, fill = selected_genes),
      shape = 21, size = theme_params$size_selected, alpha = 0.8, col = "black"
    ) +
    facet_wrap(facets = vars(factor(chromosome,
      levels = unique(chromosome),
      ordered = TRUE
    )), ncol = 8) +
    scale_fill_hue(l = 70) +
    theme(
      panel.spacing = unit(0, "lines"),
      strip.background = element_blank(), 
      strip.text.x = element_blank()
    )
  
  # No-grid plot
  p$nogrid <- ggplot(targets) +
    xlim(c(0.2, 1.8)) +
    xlab("Corrected depth (smooth)") +
    ylab("Major allele ratio (smooth)") +
    scale_fill_hue(l = 70) +
    scale_y_continuous(
      limits = c(.5, 1),
      sec.axis = ggplot2::sec_axis(
        ~ 2 * (. - 0.5),
        name = "Homozygous DNA fraction",
        breaks = seq(0, 1, by = 0.1)
      )
    ) +
    geom_point(
      data = targets[!is.na(smooth_log2) & !is.na(maf), .(smooth_log2, maf)],
      aes(x = 2^smooth_log2, y = maf), col = "lightgrey", alpha = .2
    ) +
    geom_point(
      data = targets[label != "background" & !is.na(smooth_log2) & !is.na(maf) & is.na(selected_genes)],
      aes(x = 2^smooth_log2, y = maf),
      fill = "#606060", col = "#202020", shape = 21, 
      size = theme_params$size, alpha = theme_params$alpha
    ) +
    geom_point(
      data = targets[label != "background" & !is.na(smooth_log2) & !is.na(maf) & !is.na(selected_genes)],
      aes(x = 2^smooth_log2, y = maf, fill = selected_genes),
      shape = 21, size = theme_params$size_selected, alpha = 0.8, col = "black"
    )
  p$nogrid <- add_copy_state_loci(p$nogrid)
  
  # Order vs Allele Ratio
  p$order_alleleratio <- ggplot(targets) +
    xlab("Order of genomic position") +
    ylab("Allele ratio") +
    geom_vline(
      data = cancergenes_summary,
      mapping = aes(xintercept = bin, color = selected_genes),
      alpha = 0.5, linewidth = 0.5, show.legend = FALSE
    ) +
    geom_point(
      data = targets[!is.na(label) & is.na(selected_genes)],
      mapping = aes(x = bin, y = allele_ratio),
      fill = "#606060", col = "#202020", shape = 21, 
      size = theme_params$size, alpha = theme_params$alpha
    ) +
    geom_point(
      data = targets[!is.na(label) & !is.na(selected_genes)],
      mapping = aes(x = bin, y = allele_ratio, fill = selected_genes),
      col = "black", shape = 21, size = theme_params$size_selected, alpha = 0.8
    ) +
    (if (!is.null(somatic_plot) && nrow(somatic_plot) > 0) {
      geom_point(
        data = somatic_plot,
        mapping = aes(x = bin, y = AF, shape = var_type),
        col = "red", fill = "red", size = theme_params$size_selected, alpha = 0.8
      )
    }) +
    scale_shape_manual(
      values = c("SNV" = 16, "Insertion" = 24, "Deletion" = 25),
      drop = FALSE, guide = "none"
    ) +
    (if (!is.null(somatic_labels) && nrow(somatic_labels) > 0) {
      ggplot2::geom_label(
        data = somatic_labels,
        mapping = aes(x = bin, y = AF, label = label),
        fill = "white", col = "darkred",
        nudge_y = somatic_labels$nudge,
        size = 2.5, show.legend = FALSE,
        label.padding = unit(0.1, "lines")
      )
    }) +
    geom_text(
      data = cancergenes_summary,
      mapping = aes(x = bin, y = Inf, label = selected_genes, color = selected_genes),
      angle = 45, hjust = 0, size = 2.5, vjust = 0, show.legend = FALSE
    ) +
    scale_fill_hue(l = 70) +
    scale_color_hue(l = 70) +
    scale_x_continuous(
      breaks = chroms_order$mid, minor_breaks = chroms_order$start[-1],
      expand = c(.01, .01), labels = chroms_order$chromosome
    ) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, .25, .5, .75, 1)) +
    coord_cartesian(clip = "off") +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.y = element_line(),
      panel.grid.minor.x = element_line(color = "black"),
      axis.line = element_line(),
      axis.ticks = element_line(),
      plot.margin = unit(c(2, 0.5, 0.5, 0.5), "lines")
    )
  
  # Position vs Allele Ratio
  p$pos_alleleratio <- ggplot(targets) +
    xlab("Genomic position") +
    ylab("Allele ratio") +
    geom_vline(
      data = cancergenes_summary,
      mapping = aes(xintercept = gpos, color = selected_genes),
      alpha = 0.5, linewidth = 0.5, show.legend = FALSE
    ) +
    geom_point(
      data = targets[!is.na(label) & is.na(selected_genes)],
      mapping = aes(x = gpos, y = allele_ratio),
      fill = "#606060", col = "#202020", shape = 21, 
      size = theme_params$size, alpha = theme_params$alpha
    ) +
    geom_point(
      data = targets[!is.na(label) & !is.na(selected_genes)],
      mapping = aes(x = gpos, y = allele_ratio, fill = selected_genes),
      col = "black", shape = 21, size = theme_params$size_selected, alpha = 0.8
    ) +
    (if (!is.null(somatic_plot) && nrow(somatic_plot) > 0) {
      geom_point(
        data = somatic_plot,
        mapping = aes(x = gpos, y = AF, shape = var_type),
        col = "red", fill = "red", size = 1.2, alpha = 0.8
      )
    }) +
    scale_shape_manual(
      values = c("SNV" = 16, "Insertion" = 24, "Deletion" = 25),
      drop = FALSE, guide = "none"
    ) +
    (if (!is.null(somatic_labels) && nrow(somatic_labels) > 0) {
      ggplot2::geom_label(
        data = somatic_labels,
        mapping = aes(x = gpos, y = AF, label = label),
        fill = "white", col = "darkred",
        nudge_y = somatic_labels$nudge,
        size = 2.5, show.legend = FALSE,
        label.padding = unit(0.1, "lines")
      )
    }) +
    geom_text(
      data = cancergenes_summary,
      mapping = aes(x = gpos, y = Inf, label = selected_genes, color = selected_genes),
      angle = 45, hjust = 0, size = 2.5, vjust = 0, show.legend = FALSE
    ) +
    scale_fill_hue(l = 70) +
    scale_color_hue(l = 70) +
    scale_x_continuous(
      breaks = chroms$mid, minor_breaks = chroms$start[-1],
      expand = c(.01, .01), labels = chroms$chromosome
    ) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, .25, .5, .75, 1)) +
    coord_cartesian(clip = "off") +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.y = element_line(),
      panel.grid.minor.x = element_line(color = "black"),
      axis.line = element_line(),
      axis.ticks = element_line(),
      plot.margin = unit(c(2, 0.5, 0.5, 0.5), "lines")
    )
  
  p
}

#' Check a JumbleHRD Score Table
#'
#' A table as \code{\link{compute_jumble_hrd}} returns it or \code{<sample>.jumble_hrd.csv} holds it: at least one
#' row, a numeric \code{fraction} column, and a column for one or more of \code{\link{jumble_hrd_cancer_types}},
#' numeric or empty.
#' @param tab A data frame.
#' @return The table as a data.table; an error otherwise.
#' @examples
#' v <- data.table::data.table(var_gain = 120, var_loss = 90, var_focal_gain = 20, var_focal_loss = 15)
#' check_hrd_score_table(compute_jumble_hrd(v, fractions = c(0.3, 0.6)))
#' @export
check_hrd_score_table <- function(tab) {
  tab <- data.table::as.data.table(tab)
  types <- intersect(jumble_hrd_cancer_types(), names(tab))
  usable <- function(x) is.numeric(x) || all(is.na(x))
  if (nrow(tab) > 0 && "fraction" %in% names(tab) && is.numeric(tab$fraction) && length(types) > 0 &&
      all(vapply(tab[, types, with = FALSE], usable, logical(1)))) {
    return(tab)
  }
  if (any(c("predicted_gis", "custom_HRD") %in% names(tab))) {
    stop("The table is a JumbleCNV 0.6 feature table (<sample>.jumble_gis.csv), which is not read; ",
         "give the JumbleHRD score table (<sample>.jumble_hrd.csv).", call. = FALSE)
  }
  stop("The table is not a JumbleHRD score table (<sample>.jumble_hrd.csv): it needs at least one row, a numeric ",
       "fraction column and columns for one or more of ", paste(jumble_hrd_cancer_types(), collapse = ", "), ".",
       call. = FALSE)
}

#' Plot the JumbleHRD Score
#'
#' The score against the assumed tumour DNA fraction, one line per cancer type the model was fitted for (ovary
#' is drawn heavier).
#'
#' @param hrd_table Table from \code{\link{compute_jumble_hrd}}.
#' @param title Plot title.
#' @param subtitle Optional subtitle (the arms measured, on the sweep).
#' @return A ggplot object.
#' @examples
#' areas <- data.frame(var_gain = 120, var_loss = 90, var_focal_gain = 20, var_focal_loss = 15)
#' plot_jumble_hrd(compute_jumble_hrd(areas, fractions = seq(0.1, 0.9, 0.1)))
#' @export
plot_jumble_hrd <- function(hrd_table, title = NULL, subtitle = NULL) {
  hrd_table <- check_hrd_score_table(hrd_table)
  types <- intersect(jumble_hrd_cancer_types(), names(hrd_table))
  long <- data.table::melt(data.table::as.data.table(hrd_table)[, c("fraction", types), with = FALSE],
                           id.vars = "fraction", measure.vars = types,
                           variable.name = "cancer_type", value.name = "score", variable.factor = FALSE)
  long[, score := as.numeric(score)]           # an all-NA column read back from CSV is logical
  # the fraction the user supplied, if any, marked on the same axis the allele-ratio panel's loci are read against
  supplied <- if ("at_supplied_fraction" %in% names(hrd_table)) hrd_table$fraction[hrd_table$at_supplied_fraction %in% TRUE] else numeric(0)
  p <- ggplot2::ggplot(long, aes(x = fraction, y = score, colour = cancer_type,
                                 linewidth = cancer_type == "Ovary")) +
    ggplot2::geom_line() +
    ggplot2::scale_linewidth_manual(values = c(`FALSE` = 0.7, `TRUE` = 1.4), guide = "none") +
    scale_x_continuous(name = "Assumed tumour DNA fraction", breaks = seq(0, 1, .05),
                       minor_breaks = seq(0, 1, .01), labels = as.character(seq(0, 1, .05))) +
    ggplot2::scale_y_continuous(name = "JumbleHRD score", limits = c(0, 1)) +
    ggplot2::labs(title = title, subtitle = subtitle, colour = NULL) +
    theme(legend.position = "bottom")
  if (length(supplied) == 1) p <- p + ggplot2::geom_vline(xintercept = supplied, linetype = 2, colour = "grey40")
  p
}

#' Add Legend Formatting to Plots
#'
#' @param plot_list List of ggplot objects
#' @return Modified list with consistent legend formatting
#' @noRd
format_plot_legends <- function(plot_list) {
  for (i in seq_along(plot_list)) {
    plot_list[[i]] <- plot_list[[i]] + 
      guides(fill = guide_legend(override.aes = list(shape = 21, size = 3))) + 
      labs(fill = NULL)
  }
  plot_list
}

#' Arrange and Save Final Plot
#'
#' @param plot_list List of ggplot objects
#' @param use_snp Logical: whether SNP plots are included
#' @param title Character: plot title
#' @param output_file Character path or NULL
#' @return ggplot object (invisibly if saved)
#' @noRd
arrange_and_save_plots <- function(plot_list, use_snp, title, output_file) {
  if (use_snp) {
    layout <- "AABBBBBB
               CCDDDDDD
               EEFFFFFF
               GGHHHHHH"
    fig <- plot_list$gc_rawdepth + plot_list$order_rawdepth +
      plot_list$gc_log2 + plot_list$order_log2 +
      plot_list$depth_alleleratio + plot_list$order_alleleratio +
      plot_list$nogrid + plot_list$grid +
      patchwork::plot_layout(design = layout, guides = "collect") &
      theme(legend.position = "none")
  } else {
    layout <- "ABBB
               CDDD
               EEEE"
    fig <- plot_list$gc_rawdepth + plot_list$order_rawdepth +
      plot_list$gc_log2 + plot_list$order_log2 +
      plot_list$pos_log2 +
      patchwork::plot_layout(design = layout, guides = "collect") &
      theme(legend.position = "none")
  }
  
  # Add title and footer
  pa <- patchwork::plot_annotation(
    title = title,
    caption = paste0("Jumble ", get_jumble_version(), " on ", format(Sys.time(), "%a %b %e %Y, %H:%M")),
    theme = ggplot2::theme(
      plot.caption = ggplot2::element_text(hjust = 1, size = 8, color = "grey50")
    )
  )
  fig <- fig + pa
  
  # Save if specified
  if (!is.null(output_file)) {
    grDevices::png(file = output_file, width = 1600, height = 1300, res = 100)
    suppressWarnings(print(fig))
    grDevices::dev.off()
  }
  
  invisible(fig)
}

#' Plot Jumble Results
#'
#' Generates plots for Jumble analysis results.
#'
#' @param targets Normalized targets data.table (\code{label} and \code{selected_genes} are added when absent).
#' @param segments Segments data.table.
#' @param reference Reference object (for chromlength).
#' @param snp_table Optional SNP table.
#' @param output_file Path to save the plot (PNG).
#' @param title Plot title.
#' @param hrd_table Optional JumbleHRD score table (\code{\link{compute_jumble_hrd}}).
#' @param somatic_table Optional table of somatic mutations.
#' @param gene_table Optional gene list placed on the annotation (`resolve_gene_list()`).
#' @return The ggplot object (invisibly).
#' @noRd
plot_results <- function(targets, segments, reference = NULL, snp_table = NULL,
                         output_file = NULL, title = "", hrd_table = NULL,
                         somatic_table = NULL, gene_table = NULL) {
  # 1. Setup
  annotate_targets(targets, gene_table)
  theme_params <- setup_plot_theme()
  axis_params <- prepare_depth_axis()
  yaxis_params <- prepare_yaxis_params(targets)
  
  # 2. Filter and prepare data
  chrom_levels <- c(as.character(1:22), "X", "Y")
  targets <- targets[chromosome %in% chrom_levels]
  
  # 3. Prepare chromosome data
  chr_data <- prepare_chromosome_data(targets, reference)
  chroms <- chr_data$chroms
  chroms_order <- chr_data$chroms_order
  
  # 4. Add genomic positions
  pos_data <- add_genomic_positions(targets, segments, chroms)
  targets <- pos_data$targets
  segments <- pos_data$segments
  
  # 5. Prepare cancer gene summaries
  cancergenes_summary <- prepare_cancergenes_summary(targets)
  
  # 6. Prepare somatic data
  somatic_data <- prepare_somatic_data(somatic_table, targets, gene_list_names(gene_table))
  somatic_plot <- somatic_data$somatic_plot
  somatic_labels <- somatic_data$somatic_labels
  
  # 7. Initialize plot list
  p <- list()
  
  # 8. Create basic plots
  p$gc_rawdepth <- plot_gc_rawdepth(targets, theme_params, axis_params)
  p$order_rawdepth <- plot_order_rawdepth(targets, cancergenes_summary, chroms_order,
                                           theme_params, axis_params)
  p$pos_rawdepth <- plot_pos_rawdepth(targets, cancergenes_summary, chroms,
                                       theme_params, axis_params)
  p$gc_log2 <- plot_gc_log2(targets, yaxis_params, theme_params)
  p$order_log2 <- plot_order_log2(targets, segments, cancergenes_summary, chroms_order,
                                   yaxis_params, theme_params)
  p$pos_log2 <- plot_pos_log2(targets, segments, cancergenes_summary, chroms,
                               yaxis_params, theme_params)
  
  # 9. Create variant panels if SNPs or somatic mutations are available.
  use_variant_panels <- !is.null(snp_table) || (!is.null(somatic_plot) && nrow(somatic_plot) > 0)
  if (use_variant_panels) {
    targets <- prepare_snp_data(snp_table, targets)
    snp_plots <- create_snp_plots(targets, cancergenes_summary, chroms, chroms_order,
                                   somatic_plot, somatic_labels, yaxis_params, theme_params)
    p <- c(p, snp_plots)
    if (!is.null(hrd_table)) p$feature_plot <- plot_jumble_hrd(hrd_table)
  }
  
  # 10. Format legends
  p <- format_plot_legends(p)
  
  # 11. Arrange and save
  arrange_and_save_plots(p, use_variant_panels, title, output_file)
}

#' Plot the JumbleHRD Score Sweep
#'
#' Two panels, or the second alone when the sample has no allele data:
#' 1. Smoothed corrected depth against the major allele ratio (left)
#' 2. The score against the assumed tumour DNA fraction (right)
#'
#' @param hrd_table JumbleHRD score table (\code{\link{compute_jumble_hrd}}).
#' @param targets Processed targets (with smooth_log2, label and selected_genes).
#' @param output_file Path to save the plot (PNG).
#' @param title Plot title.
#' @param variability The sample's `cn_variability` row, for the arms-measured note; optional.
#' @param snp_table The SNP table; its allele ratios are mapped to the bins and smoothed as on the genome plot.
#' @return The plot, invisibly (saved to \code{output_file} when given).
#' @import ggplot2 patchwork
#' @noRd
plot_hrd_sweep <- function(hrd_table, targets, output_file, title = "JumbleHRD", variability = NULL,
                           snp_table = NULL) {
  # the arms the areas were measured on, against what the build allows: a sparse panel shows it here
  arms_note <- if (!is.null(variability) && all(c("n_arms", "arms_measurable") %in% names(variability))) {
    sprintf("%d of %d chromosome arms measured", variability$n_arms, variability$arms_measurable)
  } else NULL
  if (is.null(hrd_table) || nrow(hrd_table) == 0) {
    warning("No JumbleHRD table provided for plotting.")
    return(NULL)
  }
  # The allele-ratio panel needs allele data; without a SNP VCF the score curves are shown on their own.
  targets <- prepare_snp_data(if (is.null(snp_table)) NULL else data.table::copy(snp_table), data.table::copy(targets))
  has_maf <- any(!is.na(targets$maf))


  # 1. Prepare Data ----------------------------------------------------------
  # --- Left panel: p (smoothed depth against the major allele ratio) ---
  # Needs: targets with smooth_log2, maf, label, selected_genes

  # Basic plot setup
  size <- ifelse(nrow(targets) > 50000, 0.4, 0.8) # Adjust point size based on data density
  alpha <- 0.6

  p1 <- ggplot(targets) +
    xlim(c(0.2, 1.8)) +
    xlab("Corrected depth (smooth)") +
    ylab("Major allele ratio (smooth)") +
    scale_fill_hue(l = 70) +
    scale_y_continuous(
      limits = c(.5, 1),
      sec.axis = ggplot2::sec_axis(
        ~ 2 * (. - 0.5),
        name = "Homozygous DNA fraction",
        breaks = seq(0, 1, by = 0.1)
      )
    ) +
    geom_point(
      data = targets[, .(smooth_log2, maf)],
      aes(x = 2^smooth_log2, y = maf), col = "lightgrey", alpha = .2
    ) +
    # Background
    geom_point(
      data = targets[label != "background" & is.na(selected_genes)],
      aes(x = 2^smooth_log2, y = maf),
      fill = "#606060", col = "#202020", shape = 21, size = size, alpha = alpha
    ) +
    # Selected
    geom_point(
      data = targets[label != "background" & !is.na(selected_genes)],
      aes(x = 2^smooth_log2, y = maf, fill = selected_genes),
      shape = 21, size = size + 0.5, alpha = 0.8, col = "black"
    ) +
    theme_bw() +
    theme(
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank(),
      legend.position = "none"
    )

  p1 <- add_copy_state_loci(p1)

  # 3. Right Panel (JumbleHRD score) -----------------------------------------
  p2 <- plot_jumble_hrd(hrd_table, subtitle = arms_note) +
    theme_bw() +
    theme(
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_line(color = "grey95"),
      legend.position = "bottom",
      legend.title = element_blank()
    )

  # 4. Combine & Save --------------------------------------------------------
  final_plot <- (if (has_maf) p1 + p2 else p2) +
    plot_annotation(
      title = title,
      caption = paste0("Jumble ", utils::packageVersion("JumbleCNV"), " on ", format(Sys.time(), "%a %b %e %Y, %H:%M")),
      theme = theme(plot.title = ggplot2::element_text(size = 16, hjust = 0.5),
                    plot.caption = ggplot2::element_text(hjust = 1, size = 8, color = "grey50"))
    )

  # Save if requested, otherwise return the plot for report embedding.
  if (!is.null(output_file)) {
    suppressWarnings(ggsave(output_file, plot = final_plot, width = if (has_maf) 16 else 8, height = 8, dpi = 300))
  }

  invisible(final_plot)
}

#' Loci of the Common Copy States on the Depth Against Allele-Ratio Panel
#'
#' Jumble centres a sample on the backbone-weighted median of its bins (4.2), so depth 1 is the sample's modal copy
#' number psi, not two copies. For a tumour DNA fraction f and a normal of two copies (one of each allele), a
#' segment of tumour copy state (a major, b minor) then has depth ratio
#' `(f (a + b) + 2 (1 - f)) / (f psi + 2 (1 - f))` and major allele ratio
#' `(f a + (1 - f)) / (f (a + b) + 2 (1 - f))`. Each state traces a curve on the panel as f runs from 0 to 1, one
#' set of curves per modal copy number, and the fraction can be read off where a sample's clusters fall: at psi = 2
#' a copy-neutral loss of heterozygosity (2, 0) sits at depth 1 and allele ratio `(1 + f) / 2`, the panel's
#' secondary axis. Jumble draws the curves and the fraction ticks; it estimates no fraction and no ploidy.
#'
#' @param modal_copies The modal copy numbers to draw a set for; default 2, 3 and 4.
#' @return A data.table with `modal_copies`, `state`, `fraction`, `depth`, `maf`.
#' @noRd
copy_state_loci <- function(modal_copies = c(2, 3, 4)) {
  states <- data.table::data.table(major_copies = c(1, 2, 2, 3, 3, 4, 4), minor_copies = c(0, 0, 1, 0, 1, 0, 1))
  states[, state := paste0(major_copies, "+", minor_copies)]
  # per modal copy number, the states from one copy below the mode to two above, and the one-copy deletion
  sets <- data.table::rbindlist(lapply(modal_copies, function(psi) {
    total <- states$major_copies + states$minor_copies
    data.table::copy(states)[(total >= psi - 1 & total <= psi + 2) | state == "1+0"][, modal_copies := psi]
  }))
  f <- seq(0, 1, by = 0.01)
  out <- sets[, .(fraction = f,
                  depth = (f * (major_copies + minor_copies) + 2 * (1 - f)) / (f * modal_copies + 2 * (1 - f)),
                  maf = (f * major_copies + (1 - f)) / (f * (major_copies + minor_copies) + 2 * (1 - f))),
              by = .(modal_copies, state)]
  out[]
}

#' Add the Copy-State Loci to a Depth Against Allele-Ratio Plot
#' @param p A ggplot with depth on x and major allele ratio on y.
#' @return The plot with one set of curves per modal copy number (2 purple, 3 teal, 4 orange), a tick every 0.1 of
#'   fraction, the state labelled at 0.5, and a caption saying so.
#' @noRd
add_copy_state_loci <- function(p) {
  loci <- copy_state_loci()
  set_colours <- c("2" = "#7a4b9c", "3" = "#1f8a70", "4" = "#d9731a")
  loci[, colour := set_colours[as.character(modal_copies)]]
  loci[, curve_id := paste(modal_copies, state)]
  ticks <- loci[abs(fraction * 10 - round(fraction * 10)) < 1e-9 & fraction > 0 & fraction < 1]
  labels <- loci[abs(fraction - 0.5) < 1e-9]
  p +
    ggplot2::geom_path(data = loci, ggplot2::aes(x = depth, y = maf, group = curve_id, colour = colour),
                       linewidth = 0.4, alpha = 0.7, inherit.aes = FALSE) +
    ggplot2::geom_point(data = ticks, ggplot2::aes(x = depth, y = maf, colour = colour), size = 0.9,
                        inherit.aes = FALSE) +
    ggplot2::geom_text(data = labels, ggplot2::aes(x = depth, y = maf, label = state, colour = colour),
                       size = 2.4, hjust = -0.2, vjust = -0.3, inherit.aes = FALSE) +
    ggplot2::scale_colour_identity() +
    ggplot2::labs(caption = paste0("Copy states (major+minor), a tick every 0.1 of tumour DNA fraction, labelled at 0.5;\n",
                                   "depth 1 is the modal copy number: 2 (purple), 3 (teal), 4 (orange).")) +
    ggplot2::theme(plot.caption = ggplot2::element_text(size = 7, hjust = 0, colour = "grey30"))
}
