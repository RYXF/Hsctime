#' Score GMT Gene Sets on a Monocle3 CDS (UCell) — with Console Progress Messages
#'
#' @description
#' This function calculates UCell scores for a set of gene sets (provided
#' as a list or read from a GMT file) on a \code{monocle3::cell_data_set}
#' object. It maps the gene sets to the expression matrix, filters by
#' minimum gene overlap, and uses \code{UCell::AddModuleScore_UCell} for scoring.
#'
#'
#' @param cds monocle3::cell_data_set
#' @param gmt_list named list of gene vectors (from read_gmt)
#' @param min_genes integer, min mapped genes per set to keep (default 3)
#' @param ncores integer, CPU cores to use inside UCell (default 1)
#' @param progress logical, print progress messages and show mapping progress bar (default TRUE)
#' @return Seurat object with *_UCell columns in meta.data
#' @export
ucell_score_from_gmt_on_cds <- function(cds, gmt_list, min_genes = 3,
                                        ncores = 1, progress = TRUE) {
  if (!inherits(cds, "cell_data_set")) stop("cds must be a monocle3::cell_data_set.")

  # 1) counts
  expr <- SummarizedExperiment::assay(cds, "counts")
  if (is.null(expr)) stop("No 'counts' assay found in cds.")
  if (!inherits(expr, "dgCMatrix")) expr <- as(expr, "dgCMatrix")

  # 2) Seurat 构建与归一化
  seu <- Seurat::CreateSeuratObject(expr)
  seu <- Seurat::NormalizeData(seu, verbose = FALSE)

  universe <- rownames(seu)
  l_univ   <- tolower(universe)

  # 3) 基因集映射（真实进度条）
  mapped_sets <- vector("list", length(gmt_list))
  names(mapped_sets) <- names(gmt_list)

  if (isTRUE(progress)) {
    message(sprintf("[1/2] Mapping gene sets to expression universe (min_genes=%d) ...", min_genes))
    pb <- utils::txtProgressBar(min = 0, max = length(gmt_list), style = 3)
  } else {
    pb <- NULL
  }

  kept <- 0L
  idx  <- 0L
  for (nm in names(gmt_list)) {
    idx <- idx + 1L
    genes <- unique(trimws(gmt_list[[nm]]))
    hits  <- universe[match(tolower(genes), l_univ, nomatch = 0)]
    hits  <- unique(hits[hits != ""])
    if (length(hits) >= min_genes) {
      mapped_sets[[nm]] <- hits
      kept <- kept + 1L
    } else {
      mapped_sets[[nm]] <- NULL
    }
    if (!is.null(pb)) utils::setTxtProgressBar(pb, idx)
  }
  if (!is.null(pb)) close(pb)

  mapped_sets <- mapped_sets[!vapply(mapped_sets, is.null, logical(1))]
  if (length(mapped_sets) == 0) {
    stop("No valid gene sets after mapping. Check gene symbols/species.")
  }
  if (isTRUE(progress)) {
    message(sprintf("  -> kept %d/%d gene sets after mapping.", kept, length(gmt_list)))
  }

  # 4) 并行参数（不改变算法：仍然一次性调用 UCell）
  BPPARAM <- NULL
  if (ncores > 1) {
    if (.Platform$OS.type == "windows") {
      # Windows: SnowParam 通常不显示进度条
      BPPARAM <- BiocParallel::SnowParam(workers = ncores, type = "SOCK", progressbar = FALSE)
    } else {
      # Unix/macOS: MulticoreParam 可显示进度条
      BPPARAM <- BiocParallel::MulticoreParam(workers = ncores, progressbar = TRUE)
    }
  }

  # 5) 打分阶段（阶段提示；不拆分基因集，算法不变）
  if (isTRUE(progress)) {
    if (.Platform$OS.type == "windows") {
      message(sprintf("[2/2] Scoring %d gene sets with UCell (ncores=%d).", length(mapped_sets), ncores))
      message("      Note: On Windows, BiocParallel progress bars usually do NOT show during a single blocking call.")
      message("      Please wait... A completion message will appear when finished.")
    } else {
      message(sprintf("[2/2] Scoring %d gene sets with UCell (ncores=%d).", length(mapped_sets), ncores))
      if (!is.null(BPPARAM)) message("      BiocParallel progress bar should be visible in this console.")
    }
  }

  if (is.null(BPPARAM)) {
    seu <- UCell::AddModuleScore_UCell(seu, features = mapped_sets, ncores = 1)
  } else {
    seu <- UCell::AddModuleScore_UCell(seu, features = mapped_sets, ncores = ncores, BPPARAM = BPPARAM)
  }

  if (isTRUE(progress)) message("UCell scoring completed (100%).")
  seu
}
