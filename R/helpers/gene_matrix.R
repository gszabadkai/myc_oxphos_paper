# Gene rows of an expression matrix, through a symbol resolver.
.symbol_resolver <- function(rn, map = NULL) {
  force(rn); force(map)
  function(g) {
    g <- unique(g)
    h <- if (is.null(map)) g else {
      m <- map[g]
      unname(ifelse(is.na(m), g, m))
    }
    intersect(h, rn)
  }
}

.gene_rows <- function(genes, L, resolve) {
  genes <- unique(genes)
  h <- vapply(genes, function(g) {
    r <- resolve(g)
    if (length(r) != 1L) NA_character_ else r
  }, character(1))
  ok <- !is.na(h)
  M <- L[h[ok], , drop = FALSE]
  rownames(M) <- genes[ok]
  list(mat = M, missing = genes[!ok])
}
