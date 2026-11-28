# The bundled gene_panel count file or reference relabelled as the earlier kind of count ("fragment_midpoint", flag
# 2816). On the fixture BAM both kinds select the same records, so only the label differs.
as_flagged_kind <- function(x) {
  relabel <- function(counts) { counts$count_source <- "fragment_midpoint"; counts$flag <- 2816; counts }
  if (!is.null(x$allcounts)) x$allcounts <- lapply(x$allcounts, relabel)
  relabel(x)
}
