# Item 3a: each of the 29 panel PDFs the repository draws, found in its final composite
# (figures/final_2026-11-27) from the positions of the words the two share (pdftotext -bbox: the
# offset, and the scale where it is not 1, on which most shared words agree), then the composite's
# region and the panel rasterised at the same resolution and compared pixel by pixel; the same for
# the archived export of the panel (what the figures were made from before), where there is one.
#   PANELS=<panel folder> Rscript output/scratch_final/item3/locate.R
suppressPackageStartupMessages(library(magick))
FIG <- "/Users/gs/work/myc_consolidation/figures/final_2026-11-27"
A <- "/Users/gs/work/myc_consolidation/archive"
M <- file.path(A, "myc_mouse/outputs/natmetab"); X <- file.path(A, "myc_human_exploratory/outputs/figures")
PAN <- Sys.getenv("PANELS", "output/reference_final/panels")
S <- "output/scratch_final/item3"; OUT <- file.path(S, "images"); dir.create(OUT, showWarnings = FALSE)
DPI <- 300
P <- read.csv(text = "panel,file,fig,archived
1b (ii),fig1b_ii,NM_Fig1,M/Fig1/Fig1b_myc_transcript.pdf
1d,fig1d,NM_Fig1,M/Fig1/Fig1d_mito_content.pdf
1e,fig1e,NM_Fig1,M/Fig1/Fig1e_myc_reallocation.pdf
1f,fig1f,NM_Fig1,M/Fig1/Fig1f_window_reallocation.pdf
1g,fig1g,NM_Fig1,M/Fig1/Fig1g_bcl2_heatmap.pdf
1h,fig1h,NM_Fig1,M/Fig1/Fig1h_bcl2_fade.pdf
1i,fig1i,NM_Fig1,M/Fig1/Fig1i_coupling.pdf
ED1a,edfig1a,NM_Extended_Data_Fig1,M/EDFig1/EDFig1a_myc_network.pdf
ED1b,edfig1b,NM_Extended_Data_Fig1,M/EDFig1/EDFig1b_myc_effect_rescaled.pdf
ED1c,edfig1c,NM_Extended_Data_Fig1,M/EDFig1/EDFig1c_nes_by_programme.pdf
ED2b,edfig2b,NM_Extended_Data_Fig2,M/EDFig2/EDFig2b_geneset_library.pdf
ED2c,edfig2c,NM_Extended_Data_Fig2,M/EDFig2/EDFig2c_pathway_axis.pdf
ED2d,edfig2d,NM_Extended_Data_Fig2,M/EDFig2/EDFig2e_myc_reallocation_ages.pdf
ED2e,edfig2e,NM_Extended_Data_Fig2,M/EDFig2/EDFig2d_window_independent.pdf
ED2f,edfig2f,NM_Extended_Data_Fig2,M/EDFig2/EDFig2f_reallocation_ranked.pdf
ED2g,edfig2g,NM_Extended_Data_Fig2,M/EDFig2/EDFig2g_reallocation_window_ranked.pdf
ED3a,edfig3a,NM_Extended_Data_Fig3,M/EDFig3/EDFig3a_fade_downstream.pdf
ED3b,edfig3b,NM_Extended_Data_Fig3,M/EDFig3/EDFig3b_ratio_expected.pdf
ED3c,edfig3c,NM_Extended_Data_Fig3,M/EDFig3/EDFig3c_puma_regulators.pdf
ED5d,edfig5d,NM_Extended_Data_Fig5,M/EDFig5/EDFig5d_invasion_genes.pdf
4e,fig4e,NM_Fig4,X/E50_bcl2_family_heatmap_reference_score.pdf
4f,fig4f,NM_Fig4,X/E52_puma_bclxl_against_priority_26mm.pdf
4g,fig4g,NM_Fig4,X/E54_myc_coamplification_odds_ratios.pdf
4h,fig4h,NM_Fig4,X/E57_pcr_forest.pdf
4i,fig4i,NM_Fig4,X/E57_metabric_survival_forest.pdf
ED6a,edfig6a,NM_Extended_Data_Fig6,X/E53_score_correlations_half_width.pdf
ED6b,edfig6b,NM_Extended_Data_Fig6,X/E53_bcl2l1_against_bbc3_half_width.pdf
ED6c,edfig6c,NM_Extended_Data_Fig6,X/E55_raw_correlations_heatmap.pdf
ED6d,edfig6d,NM_Extended_Data_Fig6,X/E56_quadrant_configuration_fifteen_genes.pdf", stringsAsFactors = FALSE)
ONLY <- Sys.getenv("ONLY", ""); if (nzchar(ONLY)) P <- P[P$file %in% strsplit(ONLY, ",")[[1]], ]
P$archived <- sub("^M/", paste0(M, "/"), sub("^X/", paste0(X, "/"), P$archived))
words <- function(pdf) {
  tmp <- tempfile(tmpdir = S, fileext = ".html")
  system2("pdftotext", c("-bbox", shQuote(pdf), shQuote(tmp)))
  h <- readLines(tmp, warn = FALSE); unlink(tmp)
  pg <- as.numeric(regmatches(h[grep("<page ", h)[1]], gregexpr("[0-9]+[.][0-9]+", h[grep("<page ", h)[1]]))[[1]])
  w <- grep("<word ", h, value = TRUE)
  num <- function(k) as.numeric(sub(paste0(".*", k, "=\"([0-9.]+)\".*"), "\\1", w))
  list(page = pg, w = data.frame(text = sub(".*\">(.*)</word>.*", "\\1", w), x0 = num("xMin"), y0 = num("yMin"),
                                 x1 = num("xMax"), y1 = num("yMax"), stringsAsFactors = FALSE))
}
mode_of <- function(v) { t <- table(v); names(t)[which.max(t)] }
locate <- function(pw, cw) {
  m <- merge(pw, cw, by = "text", suffixes = c(".p", ".c"))
  if (!nrow(m)) return(NULL)
  q <- 0.25
  # scale 1: the offset most shared words agree on
  k <- paste(round((m$x0.c - m$x0.p) / q) * q, round((m$y0.c - m$y0.p) / q) * q)
  best <- mode_of(k); sup1 <- sum(k == best)
  res <- list(s = 1, dx = stats::median((m$x0.c - m$x0.p)[k == best]), dy = stats::median((m$y0.c - m$y0.p)[k == best]), support = sup1)
  # other scales: from pairs of words each found once in both
  u <- m[m$text %in% names(which(table(pw$text) == 1)) & m$text %in% names(which(table(cw$text) == 1)), ]
  if (nrow(u) >= 3) {
    ij <- utils::combn(nrow(u), 2); ok <- abs(u$x0.p[ij[2, ]] - u$x0.p[ij[1, ]]) > 10
    s <- round((u$x0.c[ij[2, ok]] - u$x0.c[ij[1, ok]]) / (u$x0.p[ij[2, ok]] - u$x0.p[ij[1, ok]]), 3)
    if (length(s)) {
      sm <- as.numeric(mode_of(s))
      k2 <- paste(round((m$x0.c - sm * m$x0.p) / q) * q, round((m$y0.c - sm * m$y0.p) / q) * q)
      b2 <- mode_of(k2); sup2 <- sum(k2 == b2)
      if (sup2 > sup1) res <- list(s = sm, dx = stats::median((m$x0.c - sm * m$x0.p)[k2 == b2]), dy = stats::median((m$y0.c - sm * m$y0.p)[k2 == b2]), support = sup2)
    }
  }
  res
}
rast <- function(pdf, dpi) image_convert(image_flatten(image_background(image_read(pdf, density = paste0(dpi, "x", dpi))[1], "white")), colorspace = "sRGB", type = "TrueColor")
px_cmp <- function(a, b) {
  ia <- image_info(a); b <- image_resize(b, paste0(ia$width, "x", ia$height, "!"))
  xa <- as.integer(image_data(a, "rgb")); xb <- as.integer(image_data(b, "rgb")); d <- apply(abs(xa - xb), c(1, 2), max)
  ink <- apply(pmin(xa, xb), c(1, 2), min) < 200       # pixels inked in either image
  c(frac_diff5 = mean(d > 13), frac_diff25 = mean(d > 64), ink_frac_diff25 = sum(d > 64 & ink) / max(1, sum(ink)))
}
comps <- list(); rows <- list()
for (i in seq_len(nrow(P))) {
  p <- P[i, ]; f <- file.path(PAN, paste0(p$file, ".pdf")); cf <- file.path(FIG, paste0(p$fig, ".pdf"))
  pw <- words(f); cw <- words(cf)
  L <- locate(pw$w, cw$w)
  if (is.null(comps[[p$fig]])) comps[[p$fig]] <- rast(cf, DPI)
  W <- pw$page[1] * L$s; H <- pw$page[2] * L$s
  geo <- sprintf("%dx%d+%d+%d", round(W * DPI / 72), round(H * DPI / 72), round(L$dx * DPI / 72), round(L$dy * DPI / 72))
  crop <- image_crop(comps[[p$fig]], geo)
  mine <- rast(f, DPI * L$s)
  arch <- if (file.exists(p$archived)) rast(p$archived, DPI * L$s) else NULL
  cm <- px_cmp(crop, mine); ca <- if (!is.null(arch)) px_cmp(crop, arch) else c(NA, NA, NA)
  sbs <- image_append(c(crop, image_blank(8, image_info(crop)$height, "red"), image_resize(mine, paste0(image_info(crop)$width, "x", image_info(crop)$height, "!"))))
  image_write(image_quantize(sbs, max = 256, dither = FALSE), file.path(OUT, paste0(p$file, "_composite_vs_repo.png")), format = "png")
  rows[[i]] <- data.frame(panel = p$panel, file = p$file, composite = p$fig, words_panel = nrow(pw$w), words_agreeing = L$support,
    scale = L$s, x_pt = L$dx, y_pt = L$dy, w_pt = round(W, 2), h_pt = round(H, 2),
    vs_repo_frac5 = signif(cm[1], 3), vs_repo_frac25 = signif(cm[2], 3), vs_repo_ink25 = signif(cm[3], 3),
    vs_archived_frac25 = signif(ca[2], 3), vs_archived_ink25 = signif(ca[3], 3), stringsAsFactors = FALSE)
  cat(sprintf("%-7s %-22s words %3d/%3d scale %.3f at (%.2f, %.2f) | repo ink-diff %.4f | archived ink-diff %s\n", p$panel, p$fig, L$support, nrow(pw$w), L$s, L$dx, L$dy,
              cm[3], if (is.na(ca[3])) "-" else sprintf("%.4f", ca[3])))
}
R <- do.call(rbind, rows); utils::write.csv(R, file.path(S, "locations.csv"), row.names = FALSE)
