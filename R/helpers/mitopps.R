# Pathway scores and the mitoPPS query.
.mitopps_query <- function(Sq, Su) {
  N <- ncol(Su); P <- nrow(Su)
  Bi  <- 1 / Su
  A   <- (Sq %*% t(Bi)) / N
  out <- Sq * ((1 / A) %*% Bi) / P
  dimnames(out) <- list(rownames(Sq), colnames(Sq))
  out
}

.path_scores <- function(sets, L, min_genes = 3L) {
  keep <- sets[vapply(sets, length, integer(1)) >= min_genes]
  out  <- t(vapply(keep, function(g) colMeans(L[g, , drop = FALSE]),
                   numeric(ncol(L))))
  rownames(out) <- names(keep); colnames(out) <- colnames(L)
  out
}
