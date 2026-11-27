# Writes source_data/supp_table4_coverage.csv: per cohort and scored set, the genes scored and those found through the symbol map.
source(here::here("R", "helpers", "v00_setup_packages.R"))
source(here::here("R", "helpers", "symbol_map.R"))

NA_GENE_MAX_FRAC <- 0.05

gs  <- readRDS(file.path(DIR_RESULTS, "tcga_brca_mito_scores.rds"))
g1  <- readRDS(file.path(DIR_RESULTS, "g1_overlap_audit.rds"))
e41 <- readRDS(file.path(DIR_RESULTS, "e41_metabric_ladder.rds"))

SETS <- list(`OXPHOS subunits`                 = gs$arm_sets[["OXPHOS subunits"]],
             `reference MYC (Felsher M-a)`     = g1$estimators_stripped$FELSHER,
             `proliferation (PROLIF_DISJOINT)` = gs$covariate_sets$PROLIF_DISJOINT)
VOCAB <- list(unlist(SETS[1:2], use.names = FALSE), unlist(SETS[1:2], use.names = FALSE), SETS[[3]])

.list <- function(x) paste(x, collapse = "; ")

.coverage <- function(cohort, M, scored_in) {
  rng  <- matrixStats::rowRanges(M, na.rm = TRUE)
  live <- rownames(M)[rng[, 1] != rng[, 2]]
  do.call(rbind, lapply(seq_along(SETS), function(i) {
    g  <- SETS[[i]]
    f  <- .symbol_remap_for(rownames(M), VOCAB[[i]])
    to <- vapply(g, f, character(1))
    scored   <- g[to %in% live]
    resolved <- scored[to[scored] != scored]
    flat     <- sort(g[to %in% rownames(M) & !(to %in% live)])
    data.frame(cohort = cohort, set = names(SETS)[i], genes_in_set = length(g),
               genes_scored = length(scored), genes_resolved_by_map = length(resolved),
               resolved_by_map = .list(sprintf("%s->%s", resolved, to[resolved])),
               not_scored = .list(sort(setdiff(g, scored))), scored_in = scored_in[i],
               note = if (length(flat)) paste0("constant in this matrix, so not scored by GSVA: ", .list(flat)) else "")
  }))
}

E <- readRDS(file.path(DIR_RESULTS, "tcga_brca_vst.rds"))$mat
OUT <- list(.coverage("TCGA-BRCA", E, c("R/v07", "R/x02", "R/v07")))
E <- readRDS(file.path(DIR_RESULTS, "scanb_vst.rds"))$mat
OUT <- c(OUT, list(.coverage("SCAN-B (GSE202203)", E, rep("R/x02", 3))))
rm(E)

neo <- readRDS(file.path(DIR_RESULTS, "neoadjuvant_cohorts.rds"))
NEO <- c(GSE194040 = "I-SPY2 (GSE194040)", GSE164458 = "BrighTNess (GSE164458)",
         GSE25066 = "Hatzis (GSE25066)")
for (cn in names(NEO)) {
  M <- neo$cohorts[[cn]]$expr
  M <- M[!(rowSums(is.na(M)) > NA_GENE_MAX_FRAC * ncol(M)), , drop = FALSE]
  OUT <- c(OUT, list(.coverage(NEO[[cn]], M, c("R/v13", "R/v13", "R/x39"))))
}

rec <- as.data.frame(e41$recovery)
rec <- rec[match(c("OXPHOS subunits", "FELSHER__MITOSTRIP", "PROLIF_DISJOINT"), rec$set), ]
OUT <- c(OUT, list(data.frame(
  cohort = "METABRIC", set = names(SETS), genes_in_set = rec$n_set, genes_scored = rec$total,
  genes_resolved_by_map = rec$via_map, resolved_by_map = NA_character_, not_scored = NA_character_,
  scored_in = "R/x41",
  note = paste0("counts from x41's gene recovery (e41_metabric_ladder.rds); the gene lists need the METABRIC matrix",
                ifelse(rec$via_alias > 0, paste0("; ", rec$via_alias, " scored through a declared alias, not the map: ",
                                                 rec$alias_used), "")))))

utils::write.csv(do.call(rbind, OUT), here::here("source_data", "supp_table4_coverage.csv"), row.names = FALSE)
