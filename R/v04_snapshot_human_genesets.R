# Writes g1_overlap_audit.rds: the Felsher and CollecTRI MYC estimators, raw and MitoCarta-stripped, and the MitoCarta strip set.
source(here::here("R", "helpers", "v00_setup_packages.R"))

mitocarta_inventory <- suppressWarnings(
  readxl::read_xls(PATH_MITOCARTA, sheet = 2)
)
mitocarta_background <- suppressWarnings(
  readxl::read_xls(PATH_MITOCARTA, sheet = 3)
)

felsher_raw_table <- utils::read.csv(PATH_FELSHER, stringsAsFactors = FALSE)

collectri <- utils::read.delim(gzfile(PATH_COLLECTRI), stringsAsFactors = FALSE)

.build_alias_map <- function(background) {
  syn <- strsplit(
    ifelse(is.na(background$Synonyms), "", background$Synonyms),
    "|", fixed = TRUE
  )
  tibble::tibble(
    alias  = unlist(syn),
    symbol = rep(background$Symbol, lengths(syn))
  ) %>%
    dplyr::filter(!is.na(alias), alias != "") %>%
    dplyr::distinct()
}

alias_map        <- .build_alias_map(mitocarta_background)
current_symbols  <- unique(mitocarta_background$Symbol)

.harmonise <- function(symbols, set_name) {
  symbols <- unique(symbols[!is.na(symbols) & symbols != ""])

  unmatched <- setdiff(symbols, current_symbols)

  hits <- alias_map %>% dplyr::filter(alias %in% unmatched)

  per_alias <- hits %>%
    dplyr::group_by(alias) %>%
    dplyr::summarise(n_symbol = dplyr::n_distinct(symbol), .groups = "drop")

  unambiguous <- per_alias$alias[per_alias$n_symbol == 1L]

  resolution <- hits %>%
    dplyr::filter(alias %in% unambiguous) %>%
    dplyr::distinct(alias, symbol)

  out <- stats::setNames(symbols, symbols)
  if (nrow(resolution) > 0) {
    out[resolution$alias] <- resolution$symbol
  }
  final <- unique(unname(out))

  list(genes = final)
}

ref_sets <- list(
  MITOCARTA_ALL             = unique(mitocarta_inventory$Symbol)
)

felsher_genes <- felsher_raw_table$Symbol

myc_edges <- collectri %>% dplyr::filter(source_genesymbol == "MYC")

est_raw <- list(
  FELSHER           = felsher_genes,
  COLLECTRI_MYC_ALL = unique(myc_edges$target_genesymbol)
)

harm_est <- purrr::imap(est_raw, ~ .harmonise(.x, .y))
harm_ref <- purrr::imap(ref_sets, ~ .harmonise(.x, .y))

est_sets <- purrr::map(harm_est, "genes")
ref_sets <- purrr::map(harm_ref, "genes")

strip_set <- ref_sets$MITOCARTA_ALL

est_stripped <- purrr::map(est_sets, ~ setdiff(.x, strip_set))

g1 <- list(
  estimators_raw       = est_sets,
  estimators_stripped  = est_stripped,
  reference_sets       = ref_sets
)

saveRDS(g1, file.path(DIR_RESULTS, "g1_overlap_audit.rds"))
