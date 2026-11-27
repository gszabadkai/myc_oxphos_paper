# Writes g2_cnv_cooccurrence.rds: MYC amplification against BCL2L1 gain and MCL1 amplification in TCGA-BRCA (Fig. 4g's rows).
source(here::here("R", "helpers", "v00_setup_packages.R"))
library(data.table)

gdc_cases <- readr::read_tsv(PATH_GDC_BRCA_CASES, show_col_types = FALSE)
brca_patients <- unique(gdc_cases$submitter_id)

clinical <- readr::read_tsv(PATH_TCGA_CLINICAL, show_col_types = FALSE,
                            na = "NA") %>%
  dplyr::mutate(
    ANEUPLOIDY_SCORE        = as.numeric(ANEUPLOIDY_SCORE),
    FRACTION_GENOME_ALTERED = as.numeric(FRACTION_GENOME_ALTERED)
  )

clinical <- clinical %>%
  dplyr::mutate(
    pam50 = dplyr::na_if(PAM50_SUBTYPE, "NA")
  )

G2_GENES <- G2_THRESHOLDS$gene

.read_gistic <- function(cmd) {
  dt <- data.table::fread(cmd = cmd, sep = "\t", header = TRUE, showProgress = FALSE)
  setnames(dt, 1:3, c("gene_symbol", "locus_id", "cytoband"))
  dt
}

gistic_isar <- .read_gistic(
  cmd   = paste("gzip -dc", shQuote(PATH_GISTIC_ISAR))
)

.patient_of <- function(bc) {
  vapply(strsplit(bc, "-"), function(p) paste(p[1:3], collapse = "-"), character(1))
}
.stype_of <- function(bc) {
  substr(vapply(strsplit(bc, "-"), `[`, character(1), 4), 1, 2)
}

.build_calls <- function(dt) {
  bc  <- setdiff(names(dt), c("gene_symbol", "locus_id", "cytoband"))
  pat <- .patient_of(bc)
  st  <- .stype_of(bc)

  keep <- bc[pat %in% brca_patients & st == "01"]
  kpat <- .patient_of(keep)

  sub <- dt[gene_symbol %in% G2_GENES, c("gene_symbol", keep),
            with = FALSE]

  m <- as.matrix(sub[, keep, with = FALSE])
  storage.mode(m) <- "integer"
  rownames(m) <- sub$gene_symbol
  colnames(m) <- kpat
  m
}

calls_isar <- .build_calls(gistic_isar)

.apply_rule <- function(v, rule) {
  switch(rule,
    eq2     = v ==  2L,
    ge1     = v >=  1L
  )
}

.binarise <- function(m, gene, rule) .apply_rule(m[gene, ], rule)

.primary_rule_for <- function(g) {
  r <- G2_THRESHOLDS$primary_rule[match(g, G2_THRESHOLDS$gene)]
  r
}

.aneu_for <- function(patients, which = "ANEUPLOIDY_SCORE") {
  idx <- match(patients, clinical$patient_barcode)
  clinical[[which]][idx]
}

.test_pair <- function(m, exposure, partner, source_label,
                       exp_rule, prt_rule, tier, aneu_col = "ANEUPLOIDY_SCORE") {
  x <- .binarise(m, exposure, exp_rule)
  y <- .binarise(m, partner,  prt_rule)
  a <- .aneu_for(colnames(m), aneu_col)

  ok  <- !is.na(a)
  d   <- data.frame(y = y, x = x, aneu = a)[ok, , drop = FALSE]
  fit <- stats::glm(y ~ x + aneu, data = d, family = stats::binomial())
  cf  <- summary(fit)$coefficients
  term <- "xTRUE"

  ci <- tryCatch(suppressMessages(stats::confint(fit))[term, ],
                 error = function(e) {
                   est <- cf[term, "Estimate"]; se <- cf[term, "Std. Error"]
                   c(est - 1.96 * se, est + 1.96 * se)
                 })
  adj_or <- exp(unname(cf[term, "Estimate"]))
  adj_lo <- exp(unname(ci[1]))
  adj_hi <- exp(unname(ci[2]))

  tibble::tibble(
    source = source_label, tier = tier,
    exposure_rule = exp_rule,
    partner = partner, partner_rule = prt_rule,
    n = length(x),
    n_both = sum(x & y),
    aneu_covariate = aneu_col,
    adj_or = adj_or, adj_lo = adj_lo, adj_hi = adj_hi,
    adj_p  = unname(cf[term, "Pr(>|z|)"])
  )
}

myc_rule <- .primary_rule_for("MYC")

primary_pairs <- c("MCL1", "BCL2L1")

res_primary <- purrr::map_dfr(primary_pairs, function(p) {
  .test_pair(calls_isar, "MYC", p, "A_ISAR",
             myc_rule, .primary_rule_for(p), tier = "primary")
})

res_fga <- purrr::map_dfr(primary_pairs, function(p) {
  .test_pair(calls_isar, "MYC", p, "A_ISAR",
             myc_rule, .primary_rule_for(p), tier = "sensitivity_fga",
             aneu_col = "FRACTION_GENOME_ALTERED")
})

cooccurrence <- dplyr::bind_rows(res_primary, res_fga)

.stratified <- function(m, partner, strat_col, source_label) {
  idx  <- match(colnames(m), clinical$patient_barcode)
  lev  <- clinical[[strat_col]][idx]
  keep <- !is.na(lev)
  purrr::map_dfr(sort(unique(lev[keep])), function(l) {
    sel <- which(keep & lev == l)
    out <- .test_pair(m[, sel, drop = FALSE], "MYC", partner, source_label,
                      myc_rule, .primary_rule_for(partner),
                      tier = paste0("stratified_", strat_col))
    dplyr::mutate(out, strat_var = strat_col, stratum = as.character(l))
  })
}

stratified <- purrr::map_dfr(primary_pairs, ~ .stratified(calls_isar, .x, "pam50", "A_ISAR"))

g2 <- list(
  cooccurrence = cooccurrence,
  stratified   = stratified
)

saveRDS(g2, file.path(DIR_RESULTS, "g2_cnv_cooccurrence.rds"))
