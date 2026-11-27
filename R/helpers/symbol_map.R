# The MitoCarta3.0 symbol map: each gene absent from the scored matrix to its one MitoCarta synonym there.
mitocarta_background <- suppressWarnings(readxl::read_xls(PATH_MITOCARTA, sheet = 3))

MC_SYMBOLS     <- unique(mitocarta_background$Symbol)

.syn_map <- local({
  syn <- strsplit(ifelse(is.na(mitocarta_background$Synonyms), "",
                         mitocarta_background$Synonyms), "|", fixed = TRUE)
  tibble::tibble(symbol = rep(mitocarta_background$Symbol, lengths(syn)),
                 alias  = unlist(syn)) %>%
    dplyr::filter(!is.na(alias), alias != "", alias != symbol) %>%
    dplyr::distinct()
})

.build_symbol_map <- function(genes) {
  genes   <- sort(unique(genes[!is.na(genes) & genes != ""]))
  present <- genes %in% MATRIX_SYMBOLS
  out     <- stats::setNames(genes, genes)

  for (i in which(!present)) {
    g    <- genes[[i]]
    cand <- .syn_map$alias[.syn_map$symbol == g]
    cand <- cand[cand %in% MATRIX_SYMBOLS]
    cand <- cand[!(cand %in% MC_SYMBOLS & cand != g)]
    cand <- setdiff(cand, genes)
    if (length(cand) == 1L) {
      out[[g]]   <- cand
    }
  }
  list(map = out)
}

.symbol_remap_for <- function(matrix_symbols, genes_vocab) {
  MATRIX_SYMBOLS <- matrix_symbols
  environment(.build_symbol_map) <- environment()
  sym <- .build_symbol_map(genes_vocab)
  function(g) unique(unname(sym$map[g]))
}
