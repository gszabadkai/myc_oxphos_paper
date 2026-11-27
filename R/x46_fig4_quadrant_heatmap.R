# Writes e46_fig4_quadrant_panels.rds: the heatmap cells and strip ED Fig. 6d draws.
source(here::here("R", "helpers", "x00_setup_packages.R"))

PATH_E34 <- file.path(DIR_RESULTS, "e34_quadrant_configuration.rds")
PATH_E46 <- file.path(DIR_RESULTS, "e46_fig4_quadrant_panels.rds")

QLEV <- c(Q1 = "Q1 MYC-low OXPHOS-low",  Q2 = "Q2 MYC-low OXPHOS-high",
          Q3 = "Q3 MYC-high OXPHOS-low", Q4 = "Q4 MYC-high OXPHOS-high")

X_COL <- list(TCGA     = c(Q1 = 1.00, Q3 = 2.00, Q2 = 3.25, Q4 = 4.25),
              `SCAN-B` = c(Q1 = 5.85, Q3 = 6.85, Q2 = 8.10, Q4 = 9.10))

PRO  <- c("BAD", "BIK", "BBC3", "BID", "BCL2L11", "BMF", "PMAIP1")
ANTI <- c("BCL2L1", "MCL1", "BCL2", "BCL2L2", "BCL2A1")
Y_GENE <- c(stats::setNames(seq(12.6, 6.6, by = -1), PRO),
            stats::setNames(5:1, ANTI))

SIGNATURE_SIGN <- c(BBC3 = 1, BID = 1, BIK = 1, BAD = 1, BCL2L1 = 1, MCL1 = -1)

DX_MODEL  <- c(m1 = -0.17, m3 = 0.17)

e34 <- readRDS(PATH_E34)

G <- e34$groups %>%
  dplyr::filter(subtype == "all", model %in% c("m1", "m3")) %>%
  dplyr::mutate(q = names(QLEV)[match(quadrant, QLEV)])

.xpos <- function(cohort, q) mapply(function(c, k) X_COL[[c]][[k]], cohort, q)

CELLS <- G %>%
  dplyr::filter(model == "m1", grepl("^g_", readout_col)) %>%
  dplyr::mutate(gene = sub("^g_", "", readout_col),
                block = ifelse(gene %in% PRO, "pro-apoptotic", "anti-apoptotic"),
                signature_sign = unname(SIGNATURE_SIGN[gene]),
                x = unname(.xpos(cohort, q)), y = unname(Y_GENE[gene])) %>%
  dplyr::select(instrument, cohort, q, quadrant, gene, block, signature_sign,
                n_cell, est, se, lo, hi, x, y) %>%
  dplyr::arrange(instrument, cohort, -y, x)

STRIP <- G %>%
  dplyr::filter(readout_col == "config_comp") %>%
  dplyr::mutate(x = unname(.xpos(cohort, q)) + unname(DX_MODEL[model])) %>%
  dplyr::select(instrument, cohort, model, q, quadrant, n_cell, est, se, lo,
                hi, x) %>%
  dplyr::arrange(instrument, cohort, x)

saveRDS(list(
  heatmap_cells  = CELLS,
  strip          = STRIP), PATH_E46)
