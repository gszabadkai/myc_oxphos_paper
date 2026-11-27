# Writes orthotopic_escape_series.rds: the orthotopic sample table and the mitoPPS OXPHOS contrasts.
source(here::here("R", "helpers", "m00_setup_packages.R"))
source(here::here("R", "helpers", "reconcile_gene_symbols.R"))

NBOOT   <- 5000L
MINBM   <- 10

VEC    <- c("EV", "BclxL", "Pgc1a_BclxL")
CRISPR <- c("NTEV", "NTPgc1a", "KOEV", "KOPgc1a")
SET    <- c(VEC, CRISPR)
EXCL   <- c("MYAZ", "FaMY", "BoMY")
ALLGRP <- c("EV", "BclxL", "Pgc1a_BclxL", "NTEV", "KOEV", "NTPgc1a", "KOPgc1a", EXCL)

raw <- data.table::fread(
  here::here("data", "orthotopic_series", "salmon.merged.gene_counts.tsv"),
  data.table = FALSE, check.names = FALSE)
CNT <- as.matrix(raw[, -(1:2)]); rownames(CNT) <- raw$gene_id

PAT <- c("NTEV", "KOEV", "NTPgc1a", "NTPgc", "KOPgc1a", "KOPgc", "BclxL",
         "BoMY1", "BoMY", "FaMY1", "FaMY", "MYAZ", "Pgc1a", "Pgc", "EV")
CANON <- c(NTEV = "NTEV", KOEV = "KOEV", NTPgc1a = "NTPgc1a", NTPgc = "NTPgc1a",
           KOPgc1a = "KOPgc1a", KOPgc = "KOPgc1a", BclxL = "BclxL",
           BoMY1 = "BoMY", BoMY = "BoMY", FaMY1 = "FaMY", FaMY = "FaMY",
           MYAZ = "MYAZ", Pgc1a = "Pgc1a_BclxL", Pgc = "Pgc1a_BclxL", EV = "EV")
core <- sub("^[A-H][0-9]-", "", colnames(CNT))
tok  <- vapply(core, function(s) {
  h <- PAT[vapply(PAT, function(p) grepl(paste0("^", p), s), TRUE)]
  if (length(h)) h[1] else NA_character_ }, "")
grp  <- factor(unname(CANON[tok]), levels = ALLGRP)

vk  <- grp %in% SET
sm  <- data.frame(sample = colnames(CNT)[vk],
                  group  = factor(as.character(grp[vk]), levels = SET),
                  series = factor(ifelse(as.character(grp[vk]) %in% VEC, "vector",
                                  ifelse(as.character(grp[vk]) %in% c("NTEV", "NTPgc1a"),
                                         "CRISPR_NT", "CRISPR_KO")),
                                  levels = c("vector", "CRISPR_NT", "CRISPR_KO")))

dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = round(CNT[, vk, drop = FALSE]), colData = sm, design = ~ group)
dds  <- DESeq2::estimateSizeFactors(dds)
NCv  <- DESeq2::counts(dds, normalized = TRUE)
keep <- rowMeans(NCv) >= MINBM & matrixStats::rowSds(NCv) > 0
L    <- log2(NCv[keep, , drop = FALSE] + 1)

universe_all <- rownames(L)
ens_set <- function(syms) { e <- recon_to_ensembl(syms, universe_all); e[!is.na(e)] }

s4  <- readxl::read_xls(here::here("data", "external", "Mouse.MitoCarta3.0.xls"), sheet = 4)
s4  <- na.omit(dplyr::select(s4, MitoPathway, Genes))
g2p <- suppressWarnings(splitstackshape::cSplit(s4, "Genes", ","))
g2p <- as.data.frame(t(tibble::column_to_rownames(g2p, "MitoPathway")))
g2p <- tidyr::pivot_longer(g2p, cols = colnames(g2p),
                           names_to = "Pathway", values_to = "Gene")
g2p <- dplyr::mutate(na.omit(g2p), Gene = as.character(Gene))
is_mt   <- grepl("^[Mm][Tt]-", g2p$Gene)
mt_syms <- unique(g2p$Gene[is_mt])
g2p_nuc <- g2p[!is_mt, ]

boot_diff <- function(a, b, f = stats::median) {
  set.seed(1)
  d <- vapply(seq_len(NBOOT), function(i)
    f(sample(a, replace = TRUE)) - f(sample(b, replace = TRUE)), 0)
  stats::quantile(d, c(0.025, 0.975), na.rm = TRUE) }
two_group <- function(v, hi, lo, one_sided = FALSE) {
  a <- v[sm$group == hi]; b <- v[sm$group == lo]
  ci <- boot_diff(a, b)
  tibble::tibble(hi = hi, lo = lo, n_hi = length(a), n_lo = length(b),
                 median_hi = stats::median(a), median_lo = stats::median(b),
                 diff_median = stats::median(a) - stats::median(b),
                 ci_lo = ci[[1]], ci_hi = ci[[2]],
                 wilcox_p = suppressWarnings(stats::wilcox.test(
                   a, b, alternative = if (one_sided) "greater" else "two.sided")$p.value)) }

CONTRASTS <- tibble::tribble(
  ~hi,            ~lo,      ~series,       ~status,
  "Pgc1a_BclxL",  "BclxL",  "vector",      "CLEAN -- Bcl-xL held constant, same split pool",
  "NTPgc1a",      "NTEV",   "CRISPR_NT",   "CLEAN -- construct-free PGC1a contrast",
  "KOPgc1a",      "KOEV",   "CRISPR_KO",   "CLEAN -- but the transgene is lost in KOPgc1a",
  "BclxL",        "EV",     "vector",      "Bcl-xL alone")

RULERS <- list()

pw_syms  <- split(g2p_nuc$Gene, g2p_nuc$Pathway)
pw_syms[["mtDNA-encoded OXPHOS subunits"]] <- mt_syms
sym_row  <- function(syms) { e <- ens_set(syms); e <- e[e %in% rownames(NCv)]; e }
pw_ens   <- lapply(pw_syms, sym_row)
pw_ens   <- pw_ens[vapply(pw_ens, length, 0L) >= 3L]
S <- t(vapply(pw_ens, function(e) colMeans(NCv[e, , drop = FALSE]), numeric(ncol(NCv))))
S <- S[rowSums(!is.finite(S)) == 0 & matrixStats::rowMins(S) > 0, , drop = FALSE]

mitopps_of <- function(S) {
  P <- nrow(S)
  R <- lapply(seq_len(ncol(S)), function(s) outer(S[, s], 1 / S[, s]))
  A <- Reduce(`+`, R) / length(R)
  out <- vapply(seq_along(R), function(s) {
    C <- R[[s]] / A; diag(C) <- NA_real_; rowMeans(C, na.rm = TRUE) }, numeric(P))
  dimnames(out) <- list(rownames(S), colnames(S)); out }
MP <- mitopps_of(S)
RULERS$mitopps_oxphos <- as.numeric(MP["OXPHOS subunits", ])

rulers <- dplyr::bind_rows(lapply(names(RULERS), function(rn)
  dplyr::bind_rows(lapply(seq_len(nrow(CONTRASTS)), function(i)
    dplyr::bind_cols(tibble::tibble(ruler = rn, series = CONTRASTS$series[i],
                                    status = CONTRASTS$status[i]),
                     two_group(RULERS[[rn]], CONTRASTS$hi[i], CONTRASTS$lo[i]))))))

res <- list(sample_table = sm, rulers = rulers, params = list(NBOOT = NBOOT))

saveRDS(res, here::here("output", "derived", "orthotopic_escape_series.rds"))
