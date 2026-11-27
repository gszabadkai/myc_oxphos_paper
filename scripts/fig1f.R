# Draws Fig. 1f and writes its source data.
source(here::here("R", "helpers", "_style.R"))

ruler <- as.data.frame(readRDS(here::here("output", "derived", "background_vs_myc.rds"))$ruler)
s43   <- readRDS(here::here("output", "derived", "substrate_specificity_tradeoff.rds"))
comp  <- as.data.frame(s43$comparator)
pn    <- as.data.frame(s43$paired_null)
tv    <- readRDS(here::here("output", "derived", "two_timeline_verification.rds"))
an    <- as.data.frame(tv$arm_null)
wn56  <- as.data.frame(readRDS(here::here("output", "derived", "window_and_chain_statistics.rds"))$window_null)
pw    <- as.data.frame(readRDS(here::here("output", "derived", "mitopps_scores.rds"))$mitopps_pairwise)

TXT   <- 5
TITLE <- 6

GROUPS <- c(dev = "Development\nprogrammes", mito = "Mitochondrial\npathways")

dev <- data.frame(label = c("TEB vs ductal", "Proliferation"),
                  arm = c("TEB vs ductal (HS)", "PROLIF_* pooled"), group = "dev",
                  stringsAsFactors = FALSE)
k <- match(dev$arm, comp$arm)
dev$n <- comp$n_genes[k]
dev$expr_neg <- comp$c_wt_time[k]; dev$expr_pos <- comp$c_myc_time[k]
dev$prio_neg <- NA_real_;          dev$prio_pos <- NA_real_

mito <- data.frame(label = c("OXPHOS subunits", "Mitochondrial ribosome", "OXPHOS assembly factors",
                             "TCA cycle", "Carnitine shuttle", "Fatty acid oxidation"),
                   arm = c("OXPHOS subunits", "mitoribosome", "OXPHOS assembly", "TCA cycle", NA, NA),
                   set = c(NA, NA, NA, NA, "MITOCARTA_CARNITINE_SHUTTLE", "MITOCARTA_FATTY_ACID_OXIDATION"),
                   group = "mito", stringsAsFactors = FALSE)
k <- match(mito$label, ruler$pathway)
mito$n <- ruler$n_genes[k]
mito$expr_neg <- ruler$c_tn[k]; mito$expr_pos <- ruler$c_tp[k]
mito$prio_neg <- ruler$p_tn[k]; mito$prio_pos <- ruler$p_tp[k]
dev$set <- NA_character_

rows <- rbind(dev[, names(mito)], mito)

k <- match(rows$arm, an$arm)
rows$pct_neg <- an$pct_wt[k]; rows$pct_pos <- an$pct_myc[k]

k56 <- match(rows$label[!is.na(rows$set)], wn56$arm)
rows$pct_neg[!is.na(rows$set)] <- wn56$pct_wt[k56]
rows$pct_pos[!is.na(rows$set)] <- wn56$pct_myc[k56]

wt08 <- pw[pw$contrast == "Temporal_Myc-", ]; my08 <- pw[pw$contrast == "Temporal_Myc+", ]
rows$padj_neg <- wt08$padj[match(rows$label, wt08$pathway)]
rows$padj_pos <- my08$padj[match(rows$label, my08$pathway)]

pp <- pn[pn$arm_a == "OXPHOS subunits" & pn$arm_b == "PROLIF_* pooled", ]
p_lab <- if (pp$p_emp_lower == 0) "italic(P)<'0.0005'" else fmt_p(pp$p_emp_lower, exponent = "reduced")

rows <- rows[order(match(rows$group, names(GROUPS)), rows$expr_neg), ]
rows$label_n <- sprintf("%s (%d)", rows$label, rows$n)
LEV <- c(rev(rows$label_n[rows$group == "mito"]), " ", rev(rows$label_n[rows$group == "dev"]))
rows$y <- match(rows$label_n, LEV)

sig_state <- function(sig) factor(ifelse(sig, "sig", "ns"), levels = c("sig", "ns"))
two_sided <- function(pct) pct <= 2.5 | pct >= 97.5
longer <- function(a, b, sa, sb) {
  d <- rbind(data.frame(rows[, c("label_n", "y")], geno = "neg", val = rows[[a]], sig = sa),
             data.frame(rows[, c("label_n", "y")], geno = "pos", val = rows[[b]], sig = sb))
  d$label_n <- factor(d$label_n, levels = LEV)
  d$geno <- factor(d$geno, levels = c("neg", "pos"))
  d$sig  <- sig_state(d$sig)
  d
}
ex <- longer("expr_neg", "expr_pos", two_sided(rows$pct_neg), two_sided(rows$pct_pos))

PT_SIZE <- c(neg = 1.6, pos = 1.1)
pad <- function(v) diff(range(v, na.rm = TRUE)) * 0.04

one_ruler <- function(d, x0, x1, xtitle) {
  seg <- stats::reshape(d[, c("label_n", "geno", "val")], idvar = "label_n",
                        timevar = "geno", direction = "wide")
  g <- ggplot(d, aes(val, label_n)) +
    geom_vline(xintercept = 0, linewidth = NM_LINE, colour = box_line) +
    geom_segment(data = seg, aes(x = val.neg, xend = val.pos, y = label_n, yend = label_n),
                 inherit.aes = FALSE, linewidth = 0.4, colour = "grey70") +
    geom_point(aes(colour = geno, size = geno, shape = sig), stroke = 0.5) +
    scale_colour_manual(values = geno_cols, labels = dev_labels, name = NULL) +
    scale_size_manual(values = PT_SIZE, guide = "none") +
    scale_shape_manual(values = c(sig = 16, ns = 1), drop = FALSE, name = NULL,
                       labels = c(sig = expression(italic(P) < "0.05"), ns = "Not significant")) +
    scale_x_nm(step = 0.2, top = x1, bottom = x0, minor = TRUE, labels = lab_signed) +
    scale_y_discrete(limits = LEV, drop = FALSE) +
    labs(x = xtitle, y = NULL) +
    guides(colour = guide_legend(order = 1, override.aes = list(size = unname(PT_SIZE), shape = 16)),
           shape  = guide_legend(order = 2, override.aes = list(size = 1.4, colour = "black"))) +
    coord_cartesian(clip = "off") +
    theme_nm(legend = "bottom", txt = TXT, txt_title = TITLE) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())
  g
}

XB <- 0.05; TIP <- 0.02
yb <- rows$y[rows$label %in% c("Proliferation", "OXPHOS subunits")]
br <- data.frame(x = c(XB - TIP, XB, XB), xend = c(XB, XB, XB - TIP),
                 y = c(yb[1], yb[1], yb[2]), yend = c(yb[1], yb[2], yb[2]))

p_ex <- one_ruler(ex, min(ex$val) - pad(ex$val), max(ex$val) + pad(ex$val),
                  "Expression\n(log2 fold change)") +
  geom_segment(data = br, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE,
               linewidth = NM_LINE, colour = "black") +
  annotate("text", x = XB + 0.02, y = mean(yb), label = p_lab, parse = TRUE, hjust = 0,
           size = pt(TXT), family = NM_FONT)
r143 <- ruler[!ruler$is_mtdna, ]
sc <- rbind(data.frame(pathway = r143$pathway, geno = "neg", x = r143$c_tn, y = r143$p_tn),
            data.frame(pathway = r143$pathway, geno = "pos", x = r143$c_tp, y = r143$p_tp))
sc$geno <- factor(sc$geno, levels = c("neg", "pos"))
rr <- c(neg = stats::cor(r143$c_tn, r143$p_tn), pos = stats::cor(r143$c_tp, r143$p_tp))

NAMED <- c("OXPHOS subunits", "Carnitine shuttle", "Fatty acid oxidation")
hl   <- sc[sc$pathway %in% NAMED, ]
link <- data.frame(pathway = NAMED,
                   x  = r143$c_tn[match(NAMED, r143$pathway)], y  = r143$p_tn[match(NAMED, r143$pathway)],
                   xe = r143$c_tp[match(NAMED, r143$pathway)], ye = r143$p_tp[match(NAMED, r143$pathway)])
lab <- data.frame(pathway = NAMED,
                  text = c("OXPHOS\nsubunits", "Carnitine\nshuttle", "Fatty acid\noxidation"),
                  lx = c(-0.10, 0.26, 0.30), ly = c(-0.34, 0.34, -0.10), hj = c(0, 0, 0))
lab$x0 <- lab$lx + ifelse(lab$hj == 0, -0.015, 0.015)
lead <- merge(lab[, c("pathway", "x0", "ly")], hl[hl$geno == "neg", c("pathway", "x", "y")], by = "pathway")
xl <- range(sc$x) + c(-1, 1) * 0.03 * diff(range(sc$x))
yl <- range(sc$y) + c(-1, 1) * 0.04 * diff(range(sc$y))
r_lab <- data.frame(y = c(0.38, 0.38 - 0.045),
                    label = sprintf('"%s"~italic(r)=="%.2f"', c("WT", "MYC+"), rr))

p_sc <- ggplot(sc, aes(x, y)) +
  geom_hline(yintercept = 0, linewidth = NM_LINE, colour = "grey80") +
  geom_vline(xintercept = 0, linewidth = NM_LINE, colour = "grey80") +
  geom_point(aes(colour = geno), size = 0.7, alpha = 0.5, stroke = 0) +
  geom_segment(data = lead, aes(x = x0, y = ly, xend = x, yend = y), inherit.aes = FALSE,
               linewidth = 0.25, colour = "grey50") +
  geom_segment(data = link, aes(x = x, y = y, xend = xe, yend = ye), inherit.aes = FALSE,
               linewidth = NM_LINE, linetype = "22", colour = "grey30") +
  geom_point(data = hl, aes(fill = geno), shape = 21, size = 1.4, colour = "black", stroke = 0.35) +
  geom_text(data = lab, aes(x = lx, y = ly, label = text, hjust = hj), inherit.aes = FALSE,
            size = pt(TXT), family = NM_FONT, lineheight = 0.9, colour = "black") +
  geom_text(data = r_lab, aes(x = xl[1] + 0.03, y = y, label = label), inherit.aes = FALSE,
            parse = TRUE, hjust = 0, vjust = 1, size = pt(TXT), family = NM_FONT, colour = "black") +
  scale_colour_manual(values = geno_cols, guide = "none") +
  scale_fill_manual(values = geno_cols, guide = "none") +
  scale_x_nm(step = 0.4, top = xl[2], bottom = xl[1], minor = TRUE, labels = lab_signed) +
  scale_y_nm(step = 0.2, top = yl[2], bottom = yl[1], minor = TRUE, labels = lab_signed) +
  labs(x = "Expression\n(log2 fold change)", y = "Priority (mitoPPS)") +
  coord_cartesian(clip = "off") +
  theme_nm(txt = TXT, txt_title = TITLE)

save_panel(stack_parts(p_ex, p_sc, ncol = 2, widths = c(1, 1.15), collect_guides = TRUE),
           fig = "Fig1", panel = "f", name = "window_reallocation", width = 100, height = 56)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "Fig1", "Fig1f_window_reallocation.pdf"), here::here("output", "panels", "fig1f.pdf"), overwrite = TRUE))
utils::write.csv(dplyr::bind_rows(list(rows = rows, scatter = sc), .id = "layer"), here::here("source_data", "fig1f.csv"), row.names = FALSE)
