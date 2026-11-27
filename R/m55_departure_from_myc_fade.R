# Writes departure_from_myc_fade.rds: the departure bands and the BCL-2 family, downstream and PUMA-regulator rosters.
source(here::here("R", "helpers", "m00_setup_packages.R"))
source(here::here("R", "helpers", "reconcile_gene_symbols.R"))

BM_FLOOR   <- 20
LFC6_FLOOR <- 0.2
BAND_Q     <- 0.95
BAND_Q99   <- 0.99

ir  <- readRDS(here::here("output", "derived", "interaction_results.rds"))
cmo <- readRDS(here::here("output", "derived", "collapse_module_ownership.rds"))
pa  <- readRDS(here::here("output", "derived", "priming_arm_teb.rds"))
cdf <- readRDS(here::here("output", "derived", "combined_df_annotated.rds"))

D   <- lapply(ir[c("myc_6W_raw", "myc_12W_raw", "interaction_raw")], as.data.frame)
U   <- rownames(D$myc_6W_raw)
col <- function(k, v) stats::setNames(D[[k]][[v]], U)
m6  <- col("myc_6W_raw", "log2FoldChange");  se6  <- col("myc_6W_raw", "lfcSE")
m12 <- col("myc_12W_raw", "log2FoldChange"); se12 <- col("myc_12W_raw", "lfcSE")
p6a <- col("myc_6W_raw", "padj");            bm   <- col("myc_6W_raw", "baseMean")
mi  <- col("interaction_raw", "log2FoldChange")
pi_ <- col("interaction_raw", "pvalue");     pia  <- col("interaction_raw", "padj")

RATE <- cmo$defs$global_rate_fitted
expressed <- U[is.finite(m6) & is.finite(m12) & is.finite(se6) & is.finite(se12) & bm >= BM_FLOOR]
sym <- cdf$mgi_symbol[match(expressed, cdf$gene)]

genes <- tibble::tibble(
  ens = expressed, gene = sym, baseMean = unname(bm[expressed]),
  lfc6 = unname(m6[expressed]), se6 = unname(se6[expressed]), padj6 = unname(p6a[expressed]),
  lfc12 = unname(m12[expressed]), se12 = unname(se12[expressed]),
  interaction = unname(mi[expressed]), int_p = unname(pi_[expressed]),
  int_padj_ihw = unname(pia[expressed])) |>
  dplyr::mutate(
    expected12  = RATE * lfc6,
    fade_share  = -(1 - RATE) * lfc6,
    departure   = lfc12 - RATE * lfc6,
    se_dep      = sqrt(se12^2 + RATE^2 * se6^2),
    z           = departure / se_dep,
    p_norm      = 2 * stats::pnorm(-abs(z)),
    reference   = ifelse(abs(lfc6) >= LFC6_FLOOR, "responsive", "unmoved"))

band <- genes |>
  dplyr::group_by(reference) |>
  dplyr::summarise(n = dplyr::n(), q_abs_z = unname(stats::quantile(abs(z), BAND_Q)),
                   q99_abs_z = unname(stats::quantile(abs(z), BAND_Q99)),
                   q025 = unname(stats::quantile(z, 0.025)), q975 = unname(stats::quantile(z, 0.975)),
                   .groups = "drop")
BAND <- stats::setNames(band$q_abs_z, band$reference)
BAND99_RESP <- band$q99_abs_z[band$reference == "responsive"]

ref_abs <- split(abs(genes$z), genes$reference)
genes <- genes |>
  dplyr::mutate(
    pct_abs_z = vapply(seq_len(dplyr::n()), function(i)
      100 * mean(ref_abs[[reference[i]]] < abs(z[i])), numeric(1)),
    outside_band = abs(z) > BAND[reference],
    p_emp_resp   = vapply(abs(z), function(a) mean(ref_abs[["responsive"]] >= a), numeric(1)),
    outside_99   = abs(z) > BAND99_RESP)
ROSTER_BCL2 <- tibble::tribble(
  ~gene,      ~role,
  "Bax",      "effector",      "Bak1",    "effector",      "Bok",     "effector",
  "Bid",      "activator",     "Bcl2l11", "activator",     "Bbc3",    "activator",
  "Bad",      "sensitiser",    "Bik",     "sensitiser",    "Bmf",     "sensitiser",
  "Pmaip1",   "sensitiser",    "Hrk",     "sensitiser",
  "Bcl2",     "anti-apoptotic", "Bcl2l1", "anti-apoptotic", "Bcl2l2", "anti-apoptotic",
  "Mcl1",     "anti-apoptotic", "Bcl2a1a", "anti-apoptotic", "Bcl2a1b", "anti-apoptotic",
  "Bcl2a1d",  "anti-apoptotic", "Bcl2l10", "anti-apoptotic")

m42  <- as.data.frame(pa$machinery)
down <- m42[grepl("execution|apoptosome|IAP", m42$arm), c("gene", "arm")]
ROSTER_DOWN <- tibble::tibble(gene = down$gene, role = ifelse(grepl("^brake", down$arm),
                                                              "anti-apoptotic", down$arm))

p53 <- as.data.frame(pa$exclusions$p53_axis)$gene
pin <- as.data.frame(pa$exclusions$puma_inputs)$gene
ROSTER_REG <- tibble::tibble(gene = c("Bbc3", p53, pin),
                             role = c("PUMA", rep("p53 arm", length(p53)),
                                      rep("PUMA inducer", length(pin))))

ens_of <- function(g) {
  e <- tryCatch(recon_to_ensembl(g, U), error = function(e) NA_character_)
  if (length(e) != 1L) NA_character_ else unname(e)
}
build_roster <- function(r, name, signed) {
  r$roster <- name
  r$ens <- vapply(r$gene, ens_of, character(1))
  r$dropped <- ifelse(is.na(r$ens), "not in the count matrix",
                      ifelse(!r$ens %in% genes$ens, "below the expression floor", NA_character_))
  r <- dplyr::left_join(r, dplyr::select(genes, -gene), by = "ens")
  r$fn_sign <- if (signed) ifelse(r$role == "anti-apoptotic", 1, -1) else NA_real_
  r$z_function <- r$fn_sign * r$z
  r
}
rosters <- dplyr::bind_rows(
  build_roster(ROSTER_BCL2, "BCL-2 family", TRUE),
  build_roster(ROSTER_DOWN, "downstream", TRUE),
  build_roster(ROSTER_REG,  "PUMA regulators", FALSE))

rosters <- rosters |>
  dplyr::group_by(roster) |>
  dplyr::mutate(int_p_bh  = ifelse(is.na(dropped), stats::p.adjust(ifelse(is.na(dropped), int_p, NA), "BH"), NA),
                p_norm_bh = ifelse(is.na(dropped), stats::p.adjust(ifelse(is.na(dropped), p_norm, NA), "BH"), NA)) |>
  dplyr::ungroup()

out <- list(band = band, rosters = rosters,
            defs = list(rate = RATE, band_q = BAND_Q, band_q99 = BAND_Q99))

saveRDS(out, here::here("output", "derived", "departure_from_myc_fade.rds"))
