#' @importFrom SummarizedExperiment assay
#' @importFrom Seurat CreateSeuratObject NormalizeData
#' @importClassesFrom Matrix dgCMatrix
#' @importFrom methods as
NULL

#' @title Plot Gene-Set Scores Along Pseudotime
#' @description
#'  This function visualizes UCell scores of selected gene sets across
#' pseudotime derived from a \code{monocle3::cell_data_set} object.
#'
#' @param cds A \code{monocle3::cell_data_set} with pseudotime available
#'   (i.e., \code{monocle3::pseudotime(cds)} returns a numeric vector).
#' @param score_seu A \code{Seurat} object returned by your scoring step
#'   (e.g., \code{UCell::AddModuleScore_UCell()}), where per-cell scores are
#'   stored in \code{score_seu@meta.data} as columns ending with \code{"_UCell"}.
#'   Row names of \code{score_seu@meta.data} must match cell barcodes in \code{cds}.
#' @param sets Optional \code{character} vector of gene-set names to plot.
#'   Provide the **base** names (without the \code{"_UCell"} suffix). If \code{NULL}
#'   (default), all \code{"*_UCell"} columns found in \code{score_seu@meta.data} are used.
#' @param facet_ncol Integer; number of columns for \code{facet_wrap}. Default \code{2}.
#' @param point_alpha Numeric in \code{[0,1]} controlling point transparency. Default \code{0.3}.
#' @param loess_span Numeric span passed to \code{geom_smooth(method = "loess")}. Default \code{0.6}.
#'
#' @returns A \code{ggplot} object showing gene-set score trends along pseudotime.
#'   For convenience, the long-format data used to build the plot is attached as
#'   \code{attr(plot, "data")} (columns: \code{cell_id}, \code{pseudotime},
#'   \code{GeneSet}, \code{Score}).
#' @export
#'
#' @examples \dontrun{
#' library(monocle3)
#' library(Seurat)
#' library(UCell)
#'
#' # Assume `cds` has been processed and ordered:
#' # cds <- order_cells(cds)
#'
#' # Read GMT and score (example; your own scoring function may differ):
#' gmt <- read_gmt("PTMs.gmt")
#' score_seu <- ucell_score_from_gmt_on_cds(cds, gmt)
#'
#' # 1) Plot all available gene sets (columns ending with "_UCell"):
#' p_all <- plot_gmt_trends(cds, score_seu, facet_ncol = 3)
#' print(p_all)
#'
#' # 2) Only plot selected sets:
#' p_sel <- plot_gmt_trends(cds, score_seu, sets = c("SUMOylation", "ATG8ylation"))
#' print(p_sel)
#'
#' # 3) Extract the underlying data for downstream stats:
#' trend_df <- attr(p_all, "data")
#' head(trend_df)
#' }
#'
plot_gmt_trends <- function(cds, score_seu, sets = NULL,
                            facet_ncol = 2, point_alpha = 0.3, loess_span = 0.6) {
  if (is.null(monocle3::pseudotime(cds))) stop("cds has no pseudotime.")
  df_cds <- as.data.frame(SummarizedExperiment::colData(cds))
  df_cds$cell_id <- rownames(df_cds)
  df_cds$pseudotime <- monocle3::pseudotime(cds)

  meta <- score_seu@meta.data
  meta$cell_id <- rownames(meta)

  score_cols <- grep("_UCell$", colnames(meta), value = TRUE)
  if (!is.null(sets)) {
    # normalize user inputs to *_UCell columns
    suffixed <- paste0(sets, "_UCell")
    score_cols <- intersect(score_cols, suffixed)
  }
  if (length(score_cols) == 0) stop("No *_UCell columns found for plotting.")

  df <- dplyr::left_join(df_cds[, c("cell_id", "pseudotime")],
                         meta[, c("cell_id", score_cols)], by = "cell_id")
  # long format
  long <- tidyr::pivot_longer(df, cols = tidyselect::all_of(score_cols),
                              names_to = "GeneSet", values_to = "Score")
  long$GeneSet <- sub("_UCell$", "", long$GeneSet)

  p <- ggplot2::ggplot(long, ggplot2::aes(x = pseudotime, y = Score)) +
    ggplot2::geom_point(alpha = point_alpha, size = 0.8) +
    ggplot2::geom_smooth(method = "loess", se = FALSE, span = loess_span) +
    ggplot2::facet_wrap(~ GeneSet, scales = "free_y", ncol = facet_ncol) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::labs(x = "Pseudotime", y = "UCell score", title = "Gene-set trends along pseudotime")
  attr(p, "data") <- long
  p
}
