# Writes window_and_chain_statistics.rds: the matched null of the carnitine-shuttle and fatty-acid-oxidation arms.
source(here::here("R", "helpers", "m00_setup_packages.R"))
source(here::here("R", "helpers", "reconcile_gene_symbols.R"))

NEW_ARMS     <- c("Carnitine shuttle"    = "MITOCARTA_CARNITINE_SHUTTLE",
                  "Fatty acid oxidation" = "MITOCARTA_FATTY_ACID_OXIDATION")
ir  <- readRDS(here::here("output", "derived", "interaction_results.rds"))
tv  <- readRDS(here::here("output", "derived", "two_timeline_verification.rds"))
gmt <- fgsea::gmtPathways(here::here("data", "genesets_from_library",
                                     "mammary_mito_myc_metab_v1_mouse.gmt"))

NSET    <- tv$params$NSET
NBIN    <- tv$params$NBIN

CONTRASTS <- c("myc_6W_raw", "myc_12W_raw", "timepoint_neg_raw", "timepoint_pos_raw",
               "interaction_raw")
D <- lapply(ir[CONTRASTS], as.data.frame)
universe_all <- rownames(D$interaction_raw)
V  <- function(k, col = "log2FoldChange") stats::setNames(D[[k]][[col]], universe_all)
tn <- V("timepoint_neg_raw"); tp <- V("timepoint_pos_raw"); it <- V("interaction_raw")
bm <- V("myc_6W_raw", "baseMean")

ens_set  <- function(syms) { e <- recon_to_ensembl(syms, universe_all); e[!is.na(e)] }
set_mean <- function(v, e) if (length(e)) mean(v[e], na.rm = TRUE) else NA_real_

expressed <- names(bm)[is.finite(bm) & bm > 0 & is.finite(tn[names(bm)])]
bin_of <- cut(rank(bm[expressed], ties.method = "first"), breaks = NBIN, labels = FALSE)
by_bin <- split(expressed, bin_of)
draw_matched <- function(e) {
  b <- bin_of[match(e, expressed)]
  b <- b[!is.na(b)]
  unlist(lapply(split(b, b), function(k)
    sample(by_bin[[as.character(k[1])]], length(k), replace = TRUE)), use.names = FALSE)
}
null_row <- function(a, e) {
  e   <- e[e %in% expressed]
  obs <- c(set_mean(tn, e), set_mean(tp, e), set_mean(it, e))
  nul <- vapply(seq_len(NSET), function(i) {
    r <- draw_matched(e)
    c(set_mean(tn, r), set_mean(tp, r), set_mean(it, r))
  }, numeric(3))
  tibble::tibble(
    arm = a, n_matched = length(e),
    obs_wt  = obs[1], null_med_wt  = stats::median(nul[1, ]), pct_wt  = 100 * mean(nul[1, ] < obs[1]),
    obs_myc = obs[2], null_med_myc = stats::median(nul[2, ]), pct_myc = 100 * mean(nul[2, ] < obs[2]),
    obs_int = obs[3], null_med_int = stats::median(nul[3, ]), pct_int = 100 * mean(nul[3, ] < obs[3]),
    null_int_lo = unname(stats::quantile(nul[3, ], 0.025)),
    null_int_hi = unname(stats::quantile(nul[3, ], 0.975)))
}

set.seed(56)
window_null <- dplyr::bind_rows(lapply(names(NEW_ARMS), function(a)
  dplyr::mutate(null_row(a, ens_set(gmt[[NEW_ARMS[[a]]]])), set = NEW_ARMS[[a]], .after = arm)))
window_null <- dplyr::mutate(window_null,
  beyond_wt  = pct_wt  <= 2.5 | pct_wt  >= 97.5,
  beyond_myc = pct_myc <= 2.5 | pct_myc >= 97.5)

out <- list(window_null = window_null)

saveRDS(out, here::here("output", "derived", "window_and_chain_statistics.rds"))
