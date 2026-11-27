# Plot style, scales and the panel writer shared by the figure scripts.
suppressPackageStartupMessages(library(ggplot2))

NM_FONT      <- "Helvetica"
NM_TXT_MIN   <- 5
NM_TXT       <- getOption("natmetab.txt", 6)
NM_TXT_TITLE <- getOption("natmetab.txt_title", 7)
NM_LINE      <- 0.25

pt <- function(x) x / ggplot2::.pt

lw_pt <- function(x) x * 96 / 72 / ggplot2::.pt

group_cols <- c("6W_neg" = "#0072B2", "12W_neg" = "#56B4E9",
                "6W_pos" = "#D55E00", "12W_pos" = "#E69F00")

group_fill <- c("6W_neg" = "#B8D8E9", "12W_neg" = "#D0EAF9",
                "6W_pos" = "#F3D2B8", "12W_pos" = "#F8E4B8")

group_labels <- c("6W_neg" = "WT\n6W",   "12W_neg" = "WT\n12W",
                  "6W_pos" = "MYC+\n6W", "12W_pos" = "MYC+\n12W")
group_keys   <- sub("\n", " ", group_labels)
geno_cols    <- c(neg = "#0072B2", pos = "#D55E00")
geno_labels  <- c(neg = "WT", pos = "MYC+")
box_line     <- "#595959"

contrast_cols   <- c(myc_6W = "#D55E00", myc_12W = "#E69F00")
contrast_labels <- c(myc_6W = "MYC+ vs WT, 6W", myc_12W = "MYC+ vs WT, 12W")

dev_labels <- c(neg = "12W vs 6W, WT", pos = "12W vs 6W, MYC+")

order_by_age  <- c("6W_neg", "6W_pos", "12W_neg", "12W_pos")
order_by_geno <- c("6W_neg", "12W_neg", "6W_pos", "12W_pos")

background_labels <- c(BclxL = "no transgene", Pgc1a_BclxL = "effector blocked",
                       NTPgc1a = "pathway intact", KOPgc1a = "checkpoint disrupted")

div_cols <- c(neg = "#4A3525", zero = "#FAFAFA", pos = "#2A8A6D")

mito_class_cols   <- getOption("natmetab.mito_class_cols",
                               c(mitocarta_proper = "#8E2C74", construction_MITO = "#CC79A7",
                                 non_mito = "#D9D9D9"))
mito_class_labels <- c(mitocarta_proper = "MitoCarta",
                       construction_MITO = "Curated (with mitochondria)",
                       non_mito = "Not mitochondrial")

mito_tier_labels <- c("Protein import, sorting and homeostasis" = "Protein import and homeostasis",
                      "Mitochondrial central dogma"             = "Central dogma",
                      "OXPHOS"                                  = "OXPHOS",
                      "Metabolism"                              = "Metabolism",
                      "Signaling"                               = "Signalling",
                      "Mitochondrial dynamics and surveillance" = "Dynamics and surveillance",
                      "Small molecule transport"                = "Small molecule transport")
mito_tier_cols <- stats::setNames(c("#D55E00", "#E69F00", "#009E73", "#B8B8B8", "#56B4E9",
                                    "#0072B2", "#CC79A7"), mito_tier_labels)
mito_tier_text <- stats::setNames(c("Protein import\nand homeostasis", "Central dogma", "OXPHOS",
                                    "Metabolism", "Signalling", "Dynamics and\nsurveillance",
                                    "Small molecule\ntransport"), mito_tier_labels)

ranked_tier_marks <- function(anchors, stars, pts, xr, yr, data_w, data_h, txt = NM_TXT_TITLE,
                              ring = 2, clear = 1, gap = 2.5, edge = 1, lineheight = 0.9) {
  ux <- diff(xr) / data_w; uy <- diff(yr) / data_h
  em <- txt * 25.4 / 72
  r_ring <- point_r_mm(ring, stroke = 0.4)
  nl  <- lengths(strsplit(anchors$label, "\n", fixed = TRUE))
  asc <- ((nl - 1) * lineheight + 0.718) * em
  dsc <- 0.21 * em
  w   <- text_mm(anchors$label, txt, "plain", lineheight)[, "w"]
  bot <- anchors$y > 0
  y_bot <- yr[1] + (edge + dsc) * uy
  y_top <- yr[2] - edge * uy
  lo_y  <- tapply(pts$y, pts$rank, min); hi_y <- tapply(pts$y, pts$rank, max)
  rk    <- as.numeric(names(lo_y))
  cx    <- numeric(nrow(anchors))
  for (b in c(TRUE, FALSE)) {
    k <- bot == b
    if (!any(k)) next
    blocked <- if (b) rk[lo_y < y_bot + (max(asc[k]) + clear) * uy]
               else   rk[hi_y > y_top - (max(asc[k]) + dsc + clear) * uy]
    a <- anchors$rank[k]
    lo <- max(c(xr[1] + edge * ux, blocked[blocked < min(a)] + 0.5 + clear * ux))
    hi <- min(c(xr[2] - edge * ux, blocked[blocked > max(a)] - 0.5 - clear * ux))
    cx[k] <- spread_on_line(a, w[k] * ux, lo, hi, gap * ux)
  }
  lab <- data.frame(x = cx, y = ifelse(bot, y_bot, y_top), vjust = ifelse(bot, 0, 1),
                    label = anchors$label)
  sy <- ifelse(bot, y_bot + (asc + 0.4) * uy, y_top - (asc + dsc + 0.4) * uy)
  dx <- (anchors$rank - cx) / ux; dy <- (anchors$y - sy) / uy
  f  <- pmax(0, 1 - (r_ring + 0.3) / sqrt(dx^2 + dy^2))
  lead <- data.frame(x = cx, y = sy, xend = cx + f * dx * ux, yend = sy + f * dy * uy)
  ringed <- paste(stars$rank, stars$y) %in% paste(anchors$rank, anchors$y)
  r  <- ifelse(ringed, r_ring, stars$r_mm)
  ct <- stars$y + ifelse(stars$up, 1, -1) * (r + 0.25 + 0.1435 * em) * uy
  st <- data.frame(x = stars$rank, y = ct - 0.5745 * em * uy)
  list(
    ggplot2::geom_segment(data = lead, ggplot2::aes(x, y, xend = xend, yend = yend),
                          inherit.aes = FALSE, linewidth = 0.2, colour = "grey55"),
    ggplot2::geom_point(data = anchors, ggplot2::aes(rank, y, fill = tier), inherit.aes = FALSE,
                        shape = 21, size = ring, colour = "black", stroke = 0.4, show.legend = FALSE),
    ggplot2::geom_text(data = st, ggplot2::aes(x, y), label = "*", inherit.aes = FALSE, vjust = 0,
                       size = pt(txt), family = NM_FONT, colour = "black"),
    ggplot2::geom_text(data = lab, ggplot2::aes(x, y, label = label, vjust = vjust), inherit.aes = FALSE,
                       size = pt(txt), family = NM_FONT, lineheight = lineheight,
                       colour = "black"))
}

scale_fill_div <- function(limits, name = NULL, ...) {
  if (length(limits) == 1L) limits <- c(-abs(limits), abs(limits))
  ggplot2::scale_fill_gradientn(
    colours = unname(div_cols[c("neg", "zero", "pos")]),
    values = scales::rescale(c(limits[1], 0, limits[2])),
    limits = limits, oob = scales::squish, name = name, labels = lab_signed, ...)
}

lab_num <- function(x) {
  out <- format(x, big.mark = ",", scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
  out[is.na(x)] <- NA_character_
  out
}
lab_signed <- function(x) {
  out <- lab_num(x)
  pos <- !is.na(x) & x > 0
  out[pos] <- paste0("+", out[pos])
  out
}

fmt_p <- function(p, exponent = c("full", "reduced")) {
  style <- c(full = "displaystyle", reduced = "scriptstyle")[[match.arg(exponent)]]
  vapply(p, function(v) {
    if (v >= 0.001) {
      return(sprintf("italic(P)=='%s'", formatC(signif(v, 2), format = "fg", digits = 2, flag = "#")))
    }
    if (v < 1e-300) return(sprintf("italic(P)<10^%s('-300')", style))
    e <- floor(log10(v))
    m <- signif(v / 10^e, 2)
    if (m >= 10) { m <- m / 10; e <- e + 1 }
    sprintf("italic(P)=='%s'%%*%%10^%s('%d')", format(m), style, e)
  }, character(1))
}

brackets <- function(comps, base, step, txt = NM_TXT, line = NM_LINE, tips = TRUE,
                     exponent = "full") {
  if (is.null(comps$level)) {
    comps$level <- if (length(base) > 1L) 1 else seq_len(nrow(comps))
  }
  comps$y.position <- base + (comps$level - 1) * step
  comps$label <- fmt_p(comps$p, exponent)
  layer <- ggpubr::geom_bracket(
    data = comps, inherit.aes = FALSE,
    mapping = ggplot2::aes(xmin = group1, xmax = group2,
                           y.position = y.position, label = label),
    type = "expression", label.size = pt(txt), linewidth = line,
    tip.length = if (tips) 0.012 else 0, vjust = -0.15, colour = "black", family = NM_FONT)
  if (!tips) {
    with_tips <- layer$geom
    layer$geom <- ggplot2::ggproto("GeomBracketBar", with_tips,
      draw_group = function(data, panel_params, coord, type = "text", coord.flip = FALSE,
                            orientation = "horizontal") {
        with_tips$draw_group(data[data$x != data$xend, , drop = FALSE], panel_params, coord,
                             type = type, coord.flip = coord.flip, orientation = orientation)
      })
  }
  tops <- comps$y.position + 0.9 * step
  structure(list(layer), top = max(tops), tops = tops)
}

.nm_axis <- function(step, top, bottom, minor) {
  unit <- if (minor) step / 2 else step
  r  <- function(x) round(x, 10)
  lo <- r(floor(bottom / unit + 1e-9) * unit)
  hi <- r(ceiling(top / unit - 1e-9) * unit)
  list(limits = c(lo, hi),
       breaks = r(seq(ceiling(lo / step - 1e-9) * step, hi + 1e-9 * step, by = step)),
       minor_breaks = if (minor) r(seq(lo, hi + 1e-9 * unit, by = unit)) else NULL,
       guide = ggplot2::guide_axis(minor.ticks = minor))
}

scale_y_nm <- function(step, top, bottom = 0, minor = FALSE, labels = lab_num, ...) {
  a <- .nm_axis(step, top, bottom, minor)
  ggplot2::scale_y_continuous(limits = a$limits, breaks = a$breaks, minor_breaks = a$minor_breaks,
                              guide = a$guide, expand = c(0, 0), labels = labels, ...)
}

scale_x_nm <- function(step, top, bottom = 0, minor = FALSE, labels = lab_num, ...) {
  a <- .nm_axis(step, top, bottom, minor)
  ggplot2::scale_x_continuous(limits = a$limits, breaks = a$breaks, minor_breaks = a$minor_breaks,
                              guide = a$guide, expand = c(0, 0), labels = labels, ...)
}

box_axis <- function(lo, hi, step, graph, below = 0, above = 0) {
  s <- (hi - lo) / (graph - below - above)
  repeat {
    a <- .nm_axis(step, top = hi + above * s, bottom = lo - below * s, minor = TRUE)
    s_axis <- diff(a$limits) / graph
    if (s_axis <= s * (1 + 1e-9)) return(a)
    s <- s_axis
  }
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

stack_parts <- function(..., heights = NULL, widths = NULL, ncol = 1L,
                        collect_guides = FALSE) {
  parts <- list(...)
  structure(list(parts = parts, heights = heights, widths = widths, ncol = ncol,
                 collect = isTRUE(collect_guides)),
            class = "nm_stack")
}
fixed_size <- function(p, width_mm, height_mm) {
  stack_parts(p, widths = grid::unit(width_mm, "mm"), heights = grid::unit(height_mm, "mm"))
}

natural_size <- function(p) {
  grDevices::pdf(NULL, family = NM_FONT)
  on.exit(grDevices::dev.off())
  g <- patchwork::patchworkGrob(.nm_drawable(p))
  fixed <- function(u) !any(grid::unitType(u) == "null")
  c(width  = if (fixed(g$widths))  sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE))  else NA,
    height = if (fixed(g$heights)) sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)) else NA)
}

label_mm <- function(label, txt = NM_TXT) {
  grDevices::pdf(NULL, family = NM_FONT)
  on.exit(grDevices::dev.off())
  vapply(label, function(l) grid::convertHeight(grid::grobHeight(grid::textGrob(
    parse(text = l), gp = grid::gpar(fontsize = txt, fontfamily = NM_FONT))), "mm", valueOnly = TRUE),
    numeric(1), USE.NAMES = FALSE)
}

text_mm <- function(label, txt = NM_TXT, fontface = "plain", lineheight = 0.9) {
  grDevices::pdf(NULL, family = NM_FONT)
  on.exit(grDevices::dev.off())
  gp <- grid::gpar(fontsize = txt, fontfamily = NM_FONT, fontface = fontface, lineheight = lineheight)
  m <- vapply(label, function(l) {
    g <- grid::textGrob(l, gp = gp)
    c(grid::convertWidth(grid::grobWidth(g), "mm", valueOnly = TRUE),
      grid::convertHeight(grid::grobHeight(g), "mm", valueOnly = TRUE))
  }, numeric(2), USE.NAMES = FALSE)
  matrix(m, ncol = 2L, byrow = TRUE, dimnames = list(NULL, c("w", "h")))
}

point_r_mm <- function(size, stroke = 0) {
  (0.375 * (size * ggplot2::.pt + stroke * ggplot2::.stroke / 2) + stroke * ggplot2::.stroke / 4) * 25.4 / 72
}

spread_on_line <- function(anchor, width, lo, hi, gap = 0) {
  n <- length(anchor)
  o   <- order(anchor)
  w   <- width[o]
  off <- c(0, cumsum(w + gap))[seq_len(n)]
  q   <- anchor[o] - w / 2 - off
  if (n > 1L) q <- stats::isoreg(q)$yf
  q   <- pmin(pmax(q, lo), hi - w[n] - off[n])
  out <- numeric(n)
  out[o] <- q + off + w / 2
  out
}

.nm_drawable <- function(p) {
  if (!inherits(p, "nm_stack")) return(p)
  w <- patchwork::wrap_plots(p$parts, ncol = p$ncol, heights = p$heights, widths = p$widths,
                             guides = if (p$collect) "collect" else "auto")
  w <- w + patchwork::plot_annotation(
    theme = theme_nm(legend = if (p$collect) "bottom" else "none") +
      ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0)))
  if (p$collect) w <- w & ggplot2::theme(legend.position = "bottom")
  w
}

save_panel <- function(p, fig, panel, name, width, height, dir = NULL) {
  p <- .nm_drawable(p)
  if (is.null(dir)) dir <- here::here("output", "derived", "natmetab", fig)
  file <- file.path(dir, sprintf("%s%s_%s.pdf", fig, panel, name))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file, p, width = width, height = height, units = "mm",
                  device = function(filename, width, height, ...)
                    grDevices::pdf(filename, width = width, height = height,
                                   family = NM_FONT, useDingbats = FALSE))
  invisible(file)
}
