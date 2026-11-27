# Draws Fig. 4g and writes its source data.
source(here::here("R", "helpers", "x00_setup_packages.R"))

PATH_G2         <- file.path(DIR_RESULTS, "g2_cnv_cooccurrence.rds")
OUT_FIGURES     <- DIR_FIGURES
FIG_STEM <- "E54_myc_coamplification_odds_ratios"

GENES <- tibble::tribble(
  ~gene,    ~rule, ~header,
  "BCL2L1", "ge1", 'italic("BCL2L1")~"gain"',
  "MCL1",   "eq2", 'italic("MCL1")~"amplification"')
SUBTYPES <- c("Basal", "Her2", "LumA", "LumB")

AXIS_MM  <- 26
X_LIM    <- c(0.125, 8)
X_BREAKS <- c(0.25, 1, 4)
X_MINOR  <- c(0.125, 0.5, 2, 8)
PITCH    <- 2.2
PT_EPS   <- 0.001
PT_TXT   <- 5
PT_TITLE <- 6
CAP_EM   <- 0.718
COL_MARK <- "#243642"
NULL_COL <- "grey45"; NULL_LW <- 0.3
CI_LW    <- 0.4
PT_SIZE  <- 1.0; PT_STROKE <- 0.3
CIRCLE_MM <- (0.75 * (PT_SIZE * ggplot2::.pt + PT_STROKE * ggplot2::.stroke / 2) +
                0.75 * PT_STROKE * ggplot2::.stroke / 2) * 25.4 / 72
M_EDGE   <- 1
INDENT   <- 1.5
G_LAB    <- 1.5
KEY_ABOVE <- 1.2
KEY_STEP <- 2.8
KEY_GAP  <- 0.8
KEY_TEXT <- c(aneuploidy = "adjusted for aneuploidy score",
              fga = "adjusted for fraction genome altered")
X_TITLE  <- "Odds ratio for co-occurrence\nwith MYC amplification"
TITLE_GAP <- 2.4
TITLE_LH <- TITLE_GAP / (1.2 * PT_TITLE * 25.4 / 72)
SOFT_HY  <- intToUtf8(173L)

g2 <- readRDS(PATH_G2)

CO <- as.data.frame(g2$cooccurrence)
ST <- as.data.frame(g2$stratified)
.one <- function(d, what) {
  d
}
ROWS <- dplyr::bind_rows(lapply(seq_len(nrow(GENES)), function(i) {
  g <- GENES$gene[i]; r <- GENES$rule[i]
  pooled <- function(tier, cov) {
    d <- .one(CO[CO$source == "A_ISAR" & CO$tier == tier & CO$partner == g &
                   CO$partner_rule == r & CO$exposure_rule == "eq2", ],
              paste(g, tier))
    tibble::tibble(gene = g, rule = r, row = "All tumours", covariate = cov,
                   n = d$n, n_both = d$n_both, or = d$adj_or, lo = d$adj_lo,
                   hi = d$adj_hi, p = d$adj_p, aneu_covariate = d$aneu_covariate,
                   tier = tier)
  }
  strata <- dplyr::bind_rows(lapply(SUBTYPES, function(z) {
    d <- .one(ST[ST$strat_var == "pam50" & ST$stratum == paste0("BRCA_", z) &
                   ST$partner == g & ST$partner_rule == r, ], paste(g, z))
    tibble::tibble(gene = g, rule = r, row = z, covariate = "aneuploidy",
                   n = d$n, n_both = d$n_both, or = d$adj_or, lo = d$adj_lo,
                   hi = d$adj_hi, p = d$adj_p, aneu_covariate = d$aneu_covariate,
                   tier = "pam50 stratum")
  }))
  dplyr::bind_rows(pooled("primary", "aneuploidy"),
                   pooled("sensitivity_fga", "fga"), strata)
}))

NM_FONT      <- "Helvetica"
NM_TXT       <- getOption("natmetab.txt", 6)
NM_TXT_TITLE <- getOption("natmetab.txt_title", 7)
NM_LINE      <- 0.25

pt <- function(x) x / ggplot2::.pt

lab_num <- function(x) {
  out <- format(x, big.mark = ",", scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
  out[is.na(x)] <- NA_character_
  out
}

theme_nm <- function(legend = "none", txt = NM_TXT, txt_title = NM_TXT_TITLE, line = NM_LINE) {
  ggplot2::theme_classic(base_size = txt_title, base_family = NM_FONT) +
    ggplot2::theme(
      text              = ggplot2::element_text(colour = "black"),
      axis.text         = ggplot2::element_text(size = txt, colour = "black"),
      axis.title        = ggplot2::element_text(size = txt_title, colour = "black"),
      axis.line         = ggplot2::element_line(linewidth = line, colour = "black"),
      axis.ticks        = ggplot2::element_line(linewidth = line, colour = "black"),
      axis.ticks.length = ggplot2::unit(1, "mm"),
      axis.minor.ticks.length = ggplot2::rel(0.5),
      legend.text       = ggplot2::element_text(size = txt),
      legend.title      = ggplot2::element_text(size = txt),
      legend.key.size   = ggplot2::unit(3, "mm"),
      legend.key.spacing.y = ggplot2::unit(0.4, "mm"),
      legend.margin     = ggplot2::margin(0, 0, 0, 0),
      legend.box.spacing = ggplot2::unit(2, "mm"),
      legend.position   = legend,
      strip.text        = ggplot2::element_text(size = txt_title),
      strip.background  = ggplot2::element_blank(),
      plot.title        = ggplot2::element_blank(),
      plot.subtitle     = ggplot2::element_blank(),
      plot.caption      = ggplot2::element_blank(),
      plot.margin       = ggplot2::margin(1, 2.5, 1, 1, "mm"))
}

.txt_mm <- function(labels, size_pt, parse = FALSE) {
  grDevices::pdf(NULL, family = NM_FONT)
  on.exit(grDevices::dev.off())
  t(vapply(labels, function(s) {
    lab <- if (parse) parse(text = s) else s
    g <- grid::textGrob(lab, gp = grid::gpar(fontsize = size_pt, fontfamily = NM_FONT))
    c(w = grid::convertWidth(grid::grobWidth(g), "mm", valueOnly = TRUE),
      h = grid::convertHeight(grid::grobHeight(g), "mm", valueOnly = TRUE),
      d = grid::convertHeight(grid::grobDescent(g), "mm", valueOnly = TRUE))
  }, numeric(3)))
}
CAP_MM <- function(size_pt) CAP_EM * size_pt * 25.4 / 72
M_ROW  <- .txt_mm(c("All tumours", SUBTYPES), PT_TXT)
M_HEAD <- .txt_mm(GENES$header, PT_TITLE, parse = TRUE)
M_KEY  <- .txt_mm(KEY_TEXT, PT_TXT)

SLOTS <- dplyr::bind_rows(lapply(seq_len(nrow(GENES)), function(i) {
  k0 <- (i - 1) * 7
  tibble::tibble(gene = GENES$gene[i],
                 row = c("header", "All tumours", "All tumours", SUBTYPES),
                 covariate = c(NA, "aneuploidy", "fga", rep("aneuploidy", 4)),
                 slot = k0 + 1:7)
})) %>% dplyr::mutate(y = -slot)
N_SLOT <- nrow(SLOTS)
PANEL_H <- N_SLOT * PITCH
Y_LIM <- c(-N_SLOT - 0.5, -0.5)
FR <- dplyr::inner_join(ROWS, SLOTS, by = c("gene", "row", "covariate")) %>%
  dplyr::mutate(filled = covariate == "aneuploidy")

X_HEAD <- M_EDGE
X_ITEM <- M_EDGE + INDENT
X_DATA <- X_ITEM + max(M_ROW[, "w"]) + G_LAB
MM_PER_DOUBLING <- AXIS_MM / log2(X_LIM[2] / X_LIM[1])
.x_at <- function(mm) X_LIM[1] * 2^((mm - X_DATA) / MM_PER_DOUBLING)

.mm_y <- function(mm) mm / PITCH
LABS <- dplyr::bind_rows(
  tibble::tibble(kind = "header", label = GENES$header, parse = TRUE, size_pt = PT_TITLE,
                 x_mm = X_HEAD,
                 y = SLOTS$y[SLOTS$row == "header"] - .mm_y(CAP_MM(PT_TITLE) / 2) -
                   .mm_y(unname(M_HEAD[, "d"]))),
  tibble::tibble(kind = "pooled", label = "All tumours", parse = FALSE, size_pt = PT_TXT,
                 x_mm = X_ITEM,
                 y = vapply(GENES$gene, function(g)
                   mean(SLOTS$y[SLOTS$gene == g & SLOTS$row == "All tumours"]), numeric(1)) -
                   .mm_y(CAP_MM(PT_TXT) / 2)),
  tibble::tibble(kind = "subtype", label = SLOTS$row[SLOTS$row %in% SUBTYPES], parse = FALSE,
                 size_pt = PT_TXT, x_mm = X_ITEM,
                 y = SLOTS$y[SLOTS$row %in% SUBTYPES] - .mm_y(CAP_MM(PT_TXT) / 2))) %>%
  dplyr::mutate(x = .x_at(x_mm), size_gg = pt(size_pt))

KEY <- tibble::tibble(covariate = c("aneuploidy", "fga"), text = unname(KEY_TEXT),
                      base_mm = KEY_ABOVE + c(1, 0) * KEY_STEP) %>%
  dplyr::mutate(y_text = Y_LIM[2] + .mm_y(base_mm),
                y_mark = Y_LIM[2] + .mm_y(base_mm + CAP_MM(PT_TXT) / 2),
                x_mark = .x_at(M_EDGE + CIRCLE_MM / 2),
                x_text = .x_at(M_EDGE + CIRCLE_MM + KEY_GAP),
                fill = ifelse(covariate == "aneuploidy", COL_MARK, "white"))
TOP_MM <- max(KEY$base_mm) + max(M_KEY[, "h"]) + M_EDGE

.x_title <- function(variant) gsub("-", SOFT_HY, X_TITLE, fixed = TRUE)
.panel <- function(variant) {
  ggplot2::ggplot(FR) +
    ggplot2::geom_vline(xintercept = 1, colour = NULL_COL, linewidth = NULL_LW) +
    ggplot2::geom_segment(ggplot2::aes(x = lo, xend = hi, y = y, yend = y),
                          colour = COL_MARK, linewidth = CI_LW) +
    ggplot2::geom_point(ggplot2::aes(x = or, y = y, fill = filled), shape = 21,
                        size = PT_SIZE, stroke = PT_STROKE, colour = COL_MARK) +
    ggplot2::geom_point(data = KEY, ggplot2::aes(x = x_mark, y = y_mark, fill = covariate == "aneuploidy"),
                        shape = 21, size = PT_SIZE, stroke = PT_STROKE, colour = COL_MARK,
                        inherit.aes = FALSE) +
    ggplot2::geom_text(data = KEY, ggplot2::aes(x = x_text, y = y_text, label = text),
                       hjust = 0, vjust = 0, size = pt(PT_TXT), family = NM_FONT,
                       colour = "black", inherit.aes = FALSE) +
    ggplot2::geom_text(data = LABS[!LABS$parse, ], ggplot2::aes(x = x, y = y, label = label,
                                                                 size = size_gg),
                       hjust = 0, vjust = 0, family = NM_FONT, colour = "black",
                       inherit.aes = FALSE) +
    ggplot2::geom_text(data = LABS[LABS$parse, ], ggplot2::aes(x = x, y = y, label = label,
                                                                size = size_gg),
                       hjust = 0, vjust = 0, family = NM_FONT, colour = "black", parse = TRUE,
                       inherit.aes = FALSE) +
    ggplot2::scale_fill_manual(values = c(`TRUE` = COL_MARK, `FALSE` = "white"), guide = "none") +
    ggplot2::scale_size_identity() +
    ggplot2::scale_x_continuous(transform = "log2", limits = X_LIM, breaks = X_BREAKS,
                                minor_breaks = X_MINOR, labels = lab_num(X_BREAKS),
                                guide = ggplot2::guide_axis(minor.ticks = TRUE),
                                expand = c(0, 0), oob = scales::oob_keep) +
    ggplot2::scale_y_continuous(limits = Y_LIM, breaks = NULL, expand = c(0, 0),
                                oob = scales::oob_keep) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = .x_title(variant), y = NULL) +
    theme_nm(legend = "none", txt = PT_TXT, txt_title = PT_TITLE) +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(),
                   axis.ticks.y = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_blank(),
                   axis.title.x = ggplot2::element_text(lineheight = TITLE_LH),
                   plot.margin = ggplot2::margin(TOP_MM, M_EDGE, M_EDGE, X_DATA, "mm"))
}
.wrap <- function(p) {
  patchwork::wrap_plots(p) +
    patchwork::plot_layout(widths = grid::unit(AXIS_MM, "mm"),
                           heights = grid::unit(PANEL_H, "mm")) +
    patchwork::plot_annotation(theme = ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0)))
}
PANEL <- list(pdf = .wrap(.panel("pdf")))

.natural <- function(pw) {
  grDevices::pdf(NULL, family = NM_FONT)
  on.exit(grDevices::dev.off())
  g <- patchwork::patchworkGrob(pw)
  c(width  = sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)),
    height = sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)))
}
NEED <- .natural(PANEL$pdf)
PAGE_PT <- as.integer(ceiling(NEED * 72 / 25.4 - 1e-9))
names(PAGE_PT) <- c("w", "h")
PAGE <- (PAGE_PT + PT_EPS) * 25.4 / 72
FILES <- c(
  pdf_outputs = file.path(OUT_FIGURES, paste0(FIG_STEM, ".pdf")))
.pdf_device <- function(filename, width, height, ...) {
  grDevices::pdf(filename, width = width, height = height, family = NM_FONT,
                 useDingbats = FALSE, compress = FALSE)
}
for (f in FILES[c("pdf_outputs")]) {
  ggplot2::ggsave(f, PANEL$pdf, width = PAGE[["w"]], height = PAGE[["h"]], units = "mm",
                  device = .pdf_device)
}
stopifnot(file.copy(FILES[["pdf_outputs"]], here::here("output", "panels", "fig4g.pdf"), overwrite = TRUE))

utils::write.csv(dplyr::select(FR, gene, rule, row, covariate, n, n_both, or, lo, hi, p, tier), here::here("source_data", "fig4g.csv"), row.names = FALSE)
