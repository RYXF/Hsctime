#' @importFrom methods as
#' @importClassesFrom Matrix dgCMatrix
#' @importFrom utils globalVariables
NULL

#' @title Read and Clean GMT Gene Set File
#' @description
#' This function reads a Gene Matrix Transposed (GMT) file and converts it
#' into a named list of gene sets, where each list element contains a
#' character vector of gene symbols.
#'
#' @param gmt_path Character string. File path to the GMT file.
#'
#' @returns A named list where each element is a character vector of gene symbols.
#' @export
#'
#' @examples
#' # Minimal example (no heavy deps):
#' tmp <- tempfile(fileext = ".gmt")
#' writeLines("PathA\tdesc\tG1\tG2\nPathB\tdesc\tG2\tG3\tG4", tmp, useBytes = TRUE)
#' lst <- read_gmt(tmp)
#' unlink(tmp)
#' str(lst)
read_gmt <- function(gmt_path) {
  lines <- readLines(gmt_path, warn = FALSE)
  sets <- strsplit(lines, "\t")
  out <- lapply(sets, function(x) {
    if (length(x) <= 2) character(0) else unique(trimws(x[-c(1, 2)]))
  })
  names(out) <- vapply(sets, function(x) x[[1]], character(1))
  out
}
