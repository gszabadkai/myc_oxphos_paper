# Writes substrate_specificity_tradeoff.rds: the arm comparator and the OXPHOS-versus-proliferation paired null.
source(here::here("R", "helpers", "m00_setup_packages.R"))
source(here::here("R", "helpers", "reconcile_gene_symbols.R"))

NSET  <- 2000L
NBIN  <- 20L

ir  <- readRDS(here::here("output", "derived", "interaction_results.rds"))
gmt <- fgsea::gmtPathways(here::here("data", "genesets_from_library",
                                     "mammary_mito_myc_metab_v1_mouse.gmt"))

CONTRASTS <- c("myc_6W_raw", "myc_12W_raw", "timepoint_neg_raw", "timepoint_pos_raw",
               "interaction_raw")
D  <- lapply(ir[CONTRASTS], as.data.frame)

universe_all <- rownames(D$myc_6W_raw)
V   <- function(k) stats::setNames(D[[k]]$log2FoldChange, rownames(D[[k]]))
m6  <- V("myc_6W_raw");        m12 <- V("myc_12W_raw")
tn  <- V("timepoint_neg_raw"); tp  <- V("timepoint_pos_raw")
bm  <- stats::setNames(D$myc_6W_raw$baseMean, rownames(D$myc_6W_raw))

ens_set <- function(syms) {
  e <- recon_to_ensembl(syms, universe_all)
  e[!is.na(e)]
}
set_mean <- function(v, e) if (length(e)) mean(v[e], na.rm = TRUE) else NA_real_

arms <- tibble::tribble(
  ~arm,                    ~set,                                 ~ruler_pathway,
  "OXPHOS subunits",       "MITOCARTA_OXPHOS_SUBUNITS",          "OXPHOS subunits",
  "OXPHOS (all)",          "MITOCARTA_OXPHOS",                   "OXPHOS",
  "OXPHOS assembly",       "MITOCARTA_OXPHOS_ASSEMBLY_FACTORS",  "OXPHOS assembly factors",
  "nucleotide metabolism", "MITOCARTA_NUCLEOTIDE_METABOLISM",    "Nucleotide metabolism",
  "mitoribosome",          "MITOCARTA_MITOCHONDRIAL_RIBOSOME",   "Mitochondrial ribosome",
  "TCA cycle",             "MITOCARTA_TCA_CYCLE",                "TCA cycle",
  "amino-acid metabolism", "MITOCARTA_AMINO_ACID_METABOLISM",    "Amino acid metabolism",
  "lipid metabolism",      "MITOCARTA_LIPID_METABOLISM",         "Lipid metabolism",
  "TEB vs ductal (HS)",    "MG_TEB_VS_DUCTAL_HS_GRAY_UP",        NA_character_)

prolif_sets <- grep("^PROLIF_", names(gmt), value = TRUE)
arm_ens <- c(
  stats::setNames(lapply(arms$set, function(s) ens_set(gmt[[s]])), arms$arm),
  list("PROLIF_* pooled" = ens_set(unique(unlist(gmt[prolif_sets])))))

comparator <- dplyr::bind_rows(lapply(names(arm_ens), function(a) {
  e <- arm_ens[[a]]
  tibble::tibble(arm = a, n_genes = length(e),
                 c_myc_6W = set_mean(m6, e), c_myc_12W = set_mean(m12, e),
                 c_wt_time = set_mean(tn, e), c_myc_time = set_mean(tp, e))
})) |>
  dplyr::mutate(wt_pct_of_myc = round(100 * c_wt_time / c_myc_time)) |>
  dplyr::arrange(c_wt_time)

expressed <- names(bm)[is.finite(bm) & bm > 0 & is.finite(tn[names(bm)])]
bin_of <- cut(rank(bm[expressed], ties.method = "first"),
              breaks = NBIN, labels = FALSE)
by_bin <- split(expressed, bin_of)
draw_matched <- function(e) {
  b <- bin_of[match(e, expressed)]
  b <- b[!is.na(b)]
  unlist(lapply(split(b, b), function(k)
    sample(by_bin[[as.character(k[1])]], length(k), replace = TRUE)), use.names = FALSE)
}

pair_contrasts <- list(
  c("OXPHOS subunits", "PROLIF_* pooled"))
set.seed(1)
paired_null <- dplyr::bind_rows(lapply(pair_contrasts, function(p) {
  ea <- arm_ens[[p[1]]][arm_ens[[p[1]]] %in% expressed]
  eb <- arm_ens[[p[2]]][arm_ens[[p[2]]] %in% expressed]
  obs <- set_mean(tn, ea) - set_mean(tn, eb)
  nul <- vapply(seq_len(NSET), function(i)
    set_mean(tn, draw_matched(ea)) - set_mean(tn, draw_matched(eb)), numeric(1))
  tibble::tibble(arm_a = p[1], arm_b = p[2], observed_diff = obs,
                 null_median = stats::median(nul),
                 percentile  = 100 * mean(nul < obs),
                 p_emp_lower = mean(nul <= obs))
}))

out <- list(comparator = comparator, paired_null = paired_null,
  defs = list(arms = arms, prolif_sets = prolif_sets, n_set_draws = NSET))

saveRDS(out, here::here("output", "derived", "substrate_specificity_tradeoff.rds"))
