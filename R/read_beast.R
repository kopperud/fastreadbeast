#' Read BEAST/NEXUS trees with node annotations
#'
#' A fast, single-pass parser (written in Rust) for NEXUS or plain Newick files in
#' which nodes carry BEAST-style `[&key=value,...]` annotations.
#'
#' @param file Path to a NEXUS or Newick file.
#' @param text A string with NEXUS or Newick contents.
#' @param max_trees Read at most this many trees (`0` = all).
#' @param treedata If `TRUE` (default), return `treeio::treedata` objects like
#'   `treeio::read.beast()` does (requires the treeio and tibble packages). If
#'   `FALSE`, return plain `ape::phylo` objects with the annotations stored in an extra
#'   element `annotations`.
#' @return For one tree, a `treedata` object (or `phylo`). For several trees, a
#'   `treedataList` (or `multiPhylo`). The `@data` slot has one column per annotation key
#'   and a character `node` column, with one row per annotated node. Ranges such as
#'   `{lo,hi}` become list columns.
#' @export
read_beast <- function(file, max_trees = 0L, treedata = TRUE) {
  stopifnot(is.character(file), length(file) == 1L)
  finish_trees(fb_parse_file(path.expand(file), as.integer(max_trees)),
               treedata = treedata, file = file)
}

#' @rdname read_beast
#' @export
read_beast_string <- function(text, max_trees = 0L, treedata = TRUE) {
  stopifnot(is.character(text), length(text) == 1L)
  finish_trees(fb_parse_string(text, as.integer(max_trees)),
               treedata = treedata, file = "")
}

# annotation data frame, treeio style: only annotated nodes, character `node` column last
annotation_tibble <- function(tr) {
  ann <- tr$annotations
  keys <- setdiff(names(ann), "node")
  has_value <- Reduce(`|`, lapply(keys, function(k) {
    x <- ann[[k]]
    if (is.list(x)) lengths(x) > 0L else !is.na(x)
  }), accumulate = FALSE, init = rep(FALSE, nrow(ann)))
  # same row order as treeio: the order in which annotations appear in the Newick string
  rows <- which(has_value)
  rows <- rows[order(tr$ann.pos[rows])]
  out <- ann[rows, keys, drop = FALSE]
  out$node <- as.character(ann$node[rows])
  tibble::as_tibble(out)
}

finish_trees <- function(trees, treedata, file) {
  if (treedata && !(requireNamespace("treeio", quietly = TRUE) &&
                    requireNamespace("tibble", quietly = TRUE))) {
    stop("Packages 'treeio' and 'tibble' are needed for treedata = TRUE; ",
         "use treedata = FALSE to get plain phylo objects.", call. = FALSE)
  }
  trees <- lapply(trees, function(tr) {
    ann <- tr$annotations
    n <- length(tr$tip.label) + tr$Nnode
    df <- data.frame(node = seq_len(n))
    for (k in names(ann)) df[[k]] <- ann[[k]]
    tr$annotations <- df
    if (all(tr$node.label == "")) tr$node.label <- NULL
    attr(tr, "order") <- "cladewise"
    tr
  })
  if (treedata) {
    trees <- lapply(trees, as_treedata_fb, file = file)
    if (length(trees) == 1L) return(trees[[1L]])
    class(trees) <- "treedataList"
    return(trees)
  }
  if (length(trees) == 1L) return(trees[[1L]])
  class(trees) <- "multiPhylo"
  trees
}

#' Convert a tree from `read_beast(treedata = FALSE)` to a `treeio::treedata` object
#' @param tree A `phylo` with an `annotations` element.
#' @param file Optional file path to record in the object.
#' @export
as_treedata_fb <- function(tree, file = "") {
  stopifnot(requireNamespace("treeio", quietly = TRUE),
            requireNamespace("tibble", quietly = TRUE))
  data <- annotation_tibble(tree)
  treetext <- if (is.null(tree$treetext)) character() else tree$treetext
  tree[c("annotations", "name", "ann.pos", "treetext")] <- NULL
  treeio::treedata(file = file, treetext = treetext, phylo = tree, data = data)
}
