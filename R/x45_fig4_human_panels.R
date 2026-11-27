# Writes e45_fig4_human_panels.rds: the values Fig. 4h and 4i draw.
source(here::here("R", "helpers", "x00_setup_packages.R"))

PATH_E40 <- file.path(DIR_RESULTS, "e40_ladder.rds")
PATH_E43 <- file.path(DIR_RESULTS, "e43_proliferation_coefficient.rds")
PATH_E44 <- file.path(DIR_RESULTS, "e44_contrast_test.rds")
PATH_E45 <- file.path(DIR_RESULTS, "e45_fig4_human_panels.rds")

PCR_ORDER <- c("GSE194040", "GSE164458", "GSE25066")
PCR_N     <- c(GSE194040 = 988L, GSE164458 = 482L, GSE25066 = 465L)

MB_ORDER <- c("METABRIC / ER-pos (IHC)", "METABRIC / ER-pos (ER.Expr)",
              "METABRIC / pooled", "METABRIC / ER-neg (IHC)")
MB_ROLE  <- c("primary", "declared sensitivity", "declared comparator",
              "other stratum")
MB_LABEL <- c("ER-positive", "ER-positive", "All patients", "ER-negative")
MB_ERDEF <- c("IHC, ", "expression, ", "", "IHC, ")

Y_ROWS  <- c(4.6, 3.6, 2.6, 1.2)
OFF_PCR <- c("OXPHOS, m0" = 0.25, "OXPHOS, m1" = 0, "Proliferation, m1" = -0.25)
OFF_MB  <- c("OXPHOS, m1" = 0.14, "Proliferation, m1" = -0.14)

KEY_LEVELS <- c("OXPHOS, m0", "OXPHOS, m1", "Proliferation, m1")

.fmt_n   <- function(x) format(x, big.mark = ",", trim = TRUE)
.fmt_ci  <- function(e, lo, hi) sprintf("%.2f (%.2f, %.2f)", e, lo, hi)

.summary_for <- function(I2) ifelse(!is.na(I2) & I2 >= 50, "random effects",
                                    "fixed effect")

e40 <- readRDS(PATH_E40)
e43 <- readRDS(PATH_E43)
e44 <- readRDS(PATH_E44)

OXP <- e40$pcr %>%
  dplyr::filter(cohort %in% PCR_ORDER, rung %in% c("m0", "m1"))

PRF <- e43$prolif_focused %>% dplyr::filter(set %in% PCR_ORDER)

x40 <- OXP %>% dplyr::filter(rung == "m1") %>%
  dplyr::arrange(match(cohort, PCR_ORDER))

PCR_COH <- dplyr::bind_rows(
  OXP %>% dplyr::transmute(
    row_key = cohort,
    key = ifelse(rung == "m0", "OXPHOS, m0", "OXPHOS, m1"),
    term = "OX", rung, log_est = estimate, log_lo = ci_lo, log_hi = ci_hi,
    n, events, summary = NA_character_, I2 = NA_real_,
    source = paste0("e40_ladder.rds$pcr [set primary, rung ", rung, "]")),
  PRF %>% dplyr::transmute(
    row_key = set, key = "Proliferation, m1", term = "PROLIF", rung = "m1",
    log_est = estimate_PROLIF, log_lo = ci_lo_PROLIF, log_hi = ci_hi_PROLIF,
    n, events, summary = NA_character_, I2 = NA_real_,
    source = "e43_proliferation_coefficient.rds$prolif_focused"))

.pooled <- function(m, key, term, rung, source) {
  rule <- .summary_for(m$I2)
  re <- rule == "random effects"
  tibble::tibble(
    row_key = "Pooled", key = key, term = term, rung = rung,
    log_est = if (re) m$re_estimate else m$fe_estimate,
    log_lo  = if (re) m$re_ci_lo    else m$fe_ci_lo,
    log_hi  = if (re) m$re_ci_hi    else m$fe_ci_hi,
    n = NA_integer_, events = NA_integer_, summary = rule, I2 = m$I2,
    source = paste0(source, " [", if (re) "re_" else "fe_", "*]"))
}

m40 <- e40$meta
m43 <- e43$meta

PCR_POOL <- dplyr::bind_rows(
  .pooled(m40 %>% dplyr::filter(rung == "m0"), "OXPHOS, m0", "OX", "m0",
          "e40_ladder.rds$meta [rung m0]"),
  .pooled(m40 %>% dplyr::filter(rung == "m1"), "OXPHOS, m1", "OX", "m1",
          "e40_ladder.rds$meta [rung m1]"),
  .pooled(m43 %>% dplyr::filter(term == "PROLIF"), "Proliferation, m1",
          "PROLIF", "m1", "e43_proliferation_coefficient.rds$meta [PROLIF]"))

PLOT_PCR <- dplyr::bind_rows(PCR_COH, PCR_POOL) %>%
  dplyr::mutate(
    panel = "pCR", scale = "odds ratio",
    ratio = exp(log_est), ratio_lo = exp(log_lo), ratio_hi = exp(log_hi),
    y_row = unname(stats::setNames(Y_ROWS, c(PCR_ORDER, "Pooled"))[row_key]),
    y_mark = y_row + unname(OFF_PCR[key]),
    key = factor(key, levels = KEY_LEVELS)) %>%
  dplyr::arrange(y_row, dplyr::desc(y_mark))

MBF <- e43$prolif_focused %>% dplyr::filter(set %in% MB_ORDER) %>%
  dplyr::arrange(match(set, MB_ORDER))

PLOT_MB <- dplyr::bind_rows(
  MBF %>% dplyr::transmute(row_key = set, key = "OXPHOS, m1", term = "OX",
    rung = "m1", log_est = estimate_OX, log_lo = ci_lo_OX, log_hi = ci_hi_OX,
    n, events),
  MBF %>% dplyr::transmute(row_key = set, key = "Proliferation, m1",
    term = "PROLIF", rung = "m1", log_est = estimate_PROLIF,
    log_lo = ci_lo_PROLIF, log_hi = ci_hi_PROLIF, n, events)) %>%
  dplyr::mutate(
    panel = "METABRIC", scale = "hazard ratio",
    summary = NA_character_, I2 = NA_real_,
    source = "e43_proliferation_coefficient.rds$prolif_focused",
    ratio = exp(log_est), ratio_lo = exp(log_lo), ratio_hi = exp(log_hi),
    y_row = unname(stats::setNames(Y_ROWS, MB_ORDER)[row_key]),
    y_mark = y_row + unname(OFF_MB[key]),
    key = factor(key, levels = KEY_LEVELS)) %>%
  dplyr::arrange(y_row, dplyr::desc(y_mark))

m44  <- e44$meta
rule <- .summary_for(m44$I2)
re44 <- rule == "random effects"

CONTRAST_COL <- dplyr::bind_rows(
  e44$pcr %>% dplyr::filter(set %in% PCR_ORDER) %>%
    dplyr::transmute(panel = "pCR", row_key = set, delta, ci_lo, ci_hi,
                     scale, summary = NA_character_, I2 = NA_real_,
                     source = "e44_contrast_test.rds$pcr"),
  tibble::tibble(panel = "pCR", row_key = "Pooled",
                 delta = if (re44) m44$re_estimate else m44$fe_estimate,
                 ci_lo = if (re44) m44$re_ci_lo else m44$fe_ci_lo,
                 ci_hi = if (re44) m44$re_ci_hi else m44$fe_ci_hi,
                 scale = "log odds ratio", summary = rule, I2 = m44$I2,
                 source = paste0("e44_contrast_test.rds$meta [",
                                 if (re44) "re_" else "fe_", "*]")),
  e44$metabric %>% dplyr::filter(set %in% MB_ORDER) %>%
    dplyr::transmute(panel = "METABRIC", row_key = set, delta, ci_lo, ci_hi,
                     scale, summary = NA_character_, I2 = NA_real_,
                     source = "e44_contrast_test.rds$metabric")) %>%
  dplyr::mutate(
    ratio = exp(delta), ratio_lo = exp(ci_lo), ratio_hi = exp(ci_hi),
    reads_as = ifelse(scale == "log odds ratio", "ratio of odds ratios",
                      "ratio of hazard ratios"),
    label = .fmt_ci(ratio, ratio_lo, ratio_hi),
    y_row = ifelse(panel == "pCR",
                   unname(stats::setNames(Y_ROWS, c(PCR_ORDER, "Pooled"))[row_key]),
                   unname(stats::setNames(Y_ROWS, MB_ORDER)[row_key])))

ROWS_PCR <- tibble::tibble(
  row_key = c(PCR_ORDER, "Pooled"), y = Y_ROWS,
  label = c(PCR_ORDER, "Pooled"),
  sub = c(sprintf("%s / %s", .fmt_n(PCR_N[PCR_ORDER]),
                  .fmt_n(x40$events[match(PCR_ORDER, x40$cohort)])), NA),
  face = c("plain", "plain", "plain", "bold"))

ROWS_MB <- tibble::tibble(
  row_key = MB_ORDER, y = Y_ROWS, label = MB_LABEL,
  sub = paste0(MB_ERDEF, .fmt_n(MBF$n), " / ", .fmt_n(MBF$events)),
  face = ifelse(MB_ROLE == "primary", "bold", "plain"))

PLOT_FRAME <- dplyr::bind_rows(PLOT_PCR, PLOT_MB) %>%
  dplyr::mutate(key = as.character(key)) %>%
  dplyr::select(panel, row_key, key, term, rung, scale, log_est, log_lo,
                log_hi, ratio, ratio_lo, ratio_hi, n, events, summary, I2,
                y_row, y_mark, source)

saveRDS(list(
  plot_frame      = PLOT_FRAME,
  contrast_column = CONTRAST_COL,
  rows            = list(pcr = ROWS_PCR, metabric = ROWS_MB)), PATH_E45)
