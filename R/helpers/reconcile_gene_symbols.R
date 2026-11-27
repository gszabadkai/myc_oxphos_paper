# Maps mouse gene symbols to current MGI symbols and Ensembl IDs.
.recon_env <- new.env(parent = emptyenv())

.recon_build <- function() {
  if (!is.null(.recon_env$cur2ens)) return(invisible())
  ot <- readRDS(here::here("data", "ortholog_table.rds"))
  .recon_env$ens2cur <- stats::setNames(ot$external_gene_name, ot$ensembl_gene_id)
  c2e <- ot[!is.na(ot$external_gene_name) & !is.na(ot$ensembl_gene_id), ]
  .recon_env$cur2ens <- stats::setNames(c2e$ensembl_gene_id, c2e$external_gene_name)
  s2 <- as.data.frame(readxl::read_excel(
    here::here("data", "external", "Mouse.MitoCarta3.0.xls"), sheet = 2))
  s2 <- s2[!is.na(s2$Symbol) & !is.na(s2$EnsemblGeneID) & s2$EnsemblGeneID != "", ]
  .recon_env$mc <- do.call(rbind, lapply(seq_len(nrow(s2)), function(i)
    data.frame(sym = s2$Symbol[i],
               ens = trimws(strsplit(s2$EnsemblGeneID[i], "[|]")[[1]]),
               stringsAsFactors = FALSE)))
  .recon_env$alias_keys <- AnnotationDbi::keys(org.Mm.eg.db::org.Mm.eg.db, "ALIAS")
  invisible()
}

.alias_ids <- function(keys, column) {
  keys <- unique(keys)
  ok   <- intersect(keys, .recon_env$alias_keys)
  out  <- stats::setNames(rep(NA_character_, length(keys)), keys)
  if (length(ok)) {
    m <- suppressMessages(AnnotationDbi::mapIds(
      org.Mm.eg.db::org.Mm.eg.db, keys = ok, column = column,
      keytype = "ALIAS", multiVals = "first"))
    out[names(m)] <- unname(m)
  }
  out
}

recon_to_ensembl <- function(symbols, universe_ensembl) {
  .recon_build()
  symbols <- unique(symbols[!is.na(symbols)])
  out <- character(0)
  hit1 <- symbols[symbols %in% names(.recon_env$cur2ens)]
  out  <- c(out, unname(.recon_env$cur2ens[hit1]))
  todo <- setdiff(symbols, hit1)
  if (length(todo)) {
    m2   <- .recon_env$mc[.recon_env$mc$sym %in% todo, ]
    out  <- c(out, m2$ens)
    todo <- setdiff(todo, m2$sym)
  }
  if (length(todo)) {
    al  <- .alias_ids(todo, "ENSEMBL")
    out <- c(out, unname(al[!is.na(al)]))
  }
  intersect(unique(out), universe_ensembl)
}

recon_current_map <- function(symbols) {
  .recon_build()
  symbols <- unique(symbols[!is.na(symbols)])
  out <- stats::setNames(rep(NA_character_, length(symbols)), symbols)
  cur_syms <- unique(unname(.recon_env$ens2cur))
  is_cur <- symbols %in% cur_syms
  out[is_cur] <- symbols[is_cur]
  todo <- symbols[is.na(out)]
  if (length(todo)) {
    m <- .recon_env$mc[.recon_env$mc$sym %in% todo, ]
    if (nrow(m)) {
      m$cur <- unname(.recon_env$ens2cur[m$ens])
      m <- m[!is.na(m$cur), ]
      m <- m[!duplicated(m$sym), ]
      out[m$sym] <- m$cur
    }
    todo <- symbols[is.na(out)]
  }
  if (length(todo)) {
    al <- .alias_ids(todo, "SYMBOL")
    out[names(al)] <- unname(al)
  }
  out
}
