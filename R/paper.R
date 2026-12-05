# Read finalized tables directly, retaining their unrounded numerical values.
paper_results <- function(item = NULL) {
  directory <- system.file("paper", package = "PathwiseRL", mustWork = TRUE)
  index <- utils::read.csv(file.path(directory, "index.csv"),
                           stringsAsFactors = FALSE)
  if (is.null(item)) return(index)
  if (!is.character(item) || length(item) != 1L || is.na(item)) {
    stop("Supply one item or label from paper_results().", call. = FALSE)
  }
  selected <- index[index$item == item | index$label == item, , drop = FALSE]
  if (nrow(selected) != 1L) {
    stop("Unknown item. Use paper_results() to see the index.", call. = FALSE)
  }
  path <- file.path(directory, selected$file)
  if (endsWith(path, ".pdf")) return(path)
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}
