# Writes scanb_scores.rds, new_set_scores.rds and set_definitions.rds: SCAN-B and TCGA set scores and the set definitions.
source(here::here("R", "helpers", "x00_setup_packages.R"))
source(here::here("R", "helpers", "mitopps.R"))

PATH_SCANB_SCORES <- file.path(DIR_RESULTS, "scanb_scores.rds")
PATH_NEW_SETS     <- file.path(DIR_RESULTS, "new_set_scores.rds")
PATH_SETDEFS      <- file.path(DIR_RESULTS, "set_definitions.rds")

tcga_vst  <- readRDS(PATH_TCGA_VST)
tcga_mito <- readRDS(PATH_TCGA_MITO)
scanb_vst <- readRDS(PATH_SCANB_VST)
scanb_lin <- readRDS(PATH_SCANB_LINEAR)
g1        <- readRDS(PATH_G1)

collectri_full  <- g1$estimators_raw$COLLECTRI_MYC_ALL
mitocarta_background <- suppressWarnings(readxl::read_xls(PATH_MITOCARTA, sheet = 3))

arm_sets     <- tcga_mito$arm_sets
cov_sets     <- tcga_mito$covariate_sets
mito_paths   <- tcga_mito$mito_paths
arm_univ_map <- tcga_mito$arm_universe_path

gmx <- utils::read.delim(PATH_MYC_GMX, header = TRUE, check.names = FALSE,
                         stringsAsFactors = FALSE, na.strings = c("NA", ""))
gmx <- gmx[-1, , drop = FALSE]
myc_base <- lapply(gmx, function(v) sort(unique(v[!is.na(v) & v != ""])))

hallmark <- fgsea::gmtPathways(here::here("data", "msigdb_hallmark_human.gmt"))
.hm <- function(nm) unique(hallmark[[nm]])
myc_base[["HALLMARK_MYC_TARGETS_V1"]] <- .hm("HALLMARK_MYC_TARGETS_V1")

felsher_full <- g1$estimators_raw$FELSHER
myc_base[["FELSHER"]] <- sort(unique(felsher_full))

MITOCARTA_ALL <- g1$reference_sets$MITOCARTA_ALL
PROLIF_REF    <- unique(c(.hm("HALLMARK_E2F_TARGETS"),
                          .hm("HALLMARK_G2M_CHECKPOINT")))

.variants <- function(g) list(
  `__FULL`        = g,
  `__MITOSTRIP`   = setdiff(g, MITOCARTA_ALL),
  `__PROLIFSTRIP` = setdiff(g, PROLIF_REF),
  `__BOTHSTRIP`   = setdiff(g, union(MITOCARTA_ALL, PROLIF_REF)))
myc_sets <- list()
for (b in names(myc_base)) {
  v <- .variants(myc_base[[b]])
  for (sfx in names(v)) myc_sets[[paste0(b, sfx)]] <- sort(v[[sfx]])
}

collectri_sets <- list()
for (sfx in names(.variants(collectri_full)))
  collectri_sets[[paste0("M_b", sfx)]] <- sort(.variants(collectri_full)[[sfx]])

cdc <- readr::read_csv(PATH_CDC, show_col_types = FALSE, progress = FALSE)

.cdc_stratum <- function(eff, pw, mito) {
  s <- cdc[cdc$effect == eff & cdc$pathway %in% c(pw, "both"), ]
  if (mito) s <- s[s$is_mitochondrial %in% c(TRUE, "TRUE"), ]
  sort(unique(s$human_symbol))
}
cdc_sets <- list()
for (eff in c("pro-death", "pro-survival")) {
  for (pw in c("apoptosis", "CICD")) {
    for (mt in c(FALSE, TRUE)) {
      nm <- sprintf("CDC_%s_%s%s",
                    ifelse(eff == "pro-death", "PRODEATH", "PROSURVIVAL"),
                    toupper(pw), ifelse(mt, "_MITO", ""))
      cdc_sets[[nm]] <- .cdc_stratum(eff, pw, mt)
    }
  }
}
cdc_tab <- tibble::tibble(set = names(cdc_sets),
                          n = vapply(cdc_sets, length, integer(1))) %>%
  dplyr::mutate(scored = n >= MIN_SCORE_N)

death_sets <- cdc_sets[cdc_tab$scored]

NEW_SETS <- c(myc_sets, death_sets)

MC_SYMBOLS <- unique(mitocarta_background$Symbol)
.syn_map <- local({
  syn <- strsplit(ifelse(is.na(mitocarta_background$Synonyms), "",
                         mitocarta_background$Synonyms), "|", fixed = TRUE)
  tibble::tibble(symbol = rep(mitocarta_background$Symbol, lengths(syn)),
                 alias  = unlist(syn)) %>%
    dplyr::filter(!is.na(alias), alias != "", alias != symbol) %>%
    dplyr::distinct()
})
.alias_owners <- split(.syn_map$symbol, .syn_map$alias)

.build_symbol_map <- function(genes, matrix_symbols) {
  genes   <- sort(unique(genes[!is.na(genes) & genes != ""]))
  present <- genes %in% matrix_symbols
  out     <- stats::setNames(genes, genes)
  for (i in which(!present)) {
    g    <- genes[[i]]
    cand <- .syn_map$alias[.syn_map$symbol == g]
    cand <- cand[cand %in% matrix_symbols]
    cand <- cand[!(cand %in% MC_SYMBOLS & cand != g)]
    cand <- cand[vapply(cand, function(cc)
      length(intersect(.alias_owners[[cc]], genes)) == 1L, logical(1))]
    if (length(cand) == 1L)     { out[[g]] <- cand }
  }
  list(map = out)
}

ct <- readr::read_tsv(PATH_COLLECTRI, show_col_types = FALSE, progress = FALSE)
myc_net <- ct %>%
  dplyr::filter(source_genesymbol == "MYC", !is.na(target_genesymbol),
                target_genesymbol != "") %>%
  dplyr::transmute(source = "MYC", target = target_genesymbol,
                   mor = dplyr::if_else(as.logical(is_stimulation), 1, -1)) %>%
  dplyr::distinct(source, target, .keep_all = TRUE)

.ulm <- function(targets, E) {
  net <- myc_net %>% dplyr::filter(target %in% targets, target %in% rownames(E))
  res <- decoupleR::run_ulm(mat = E, network = net, .source = source,
                            .target = target, .mor = mor, minsize = 5L)
  v <- res %>% dplyr::filter(statistic == "ulm", source == "MYC") %>%
    dplyr::select(condition, score)
  stats::setNames(v$score, v$condition)[colnames(E)]
}
.ulm_variants <- function(E, remap) {
  m <- t(vapply(names(collectri_sets), function(nm)
    .ulm(remap(collectri_sets[[nm]]), E), numeric(ncol(E))))
  colnames(m) <- colnames(E); m
}

.gsva_batch <- function(sets, E) {
  wanted <- names(sets)
  syms <- rownames(E)
  sets[[".PIN_A"]] <- syms[c(TRUE, FALSE)]
  sets[[".PIN_B"]] <- syms[c(FALSE, TRUE)]
  par <- GSVA::gsvaParam(exprData = E, geneSets = sets, kcdf = "Gaussian",
                         minSize = MIN_SET_GENES, maxSize = Inf)
  s <- GSVA::gsva(par, verbose = FALSE)
  s[wanted, , drop = FALSE]
}

Es <- scanb_vst$mat
Ls <- scanb_lin$mat
SYM_S <- rownames(Es)

bm_s <- .build_symbol_map(
  c(unlist(arm_sets, use.names = FALSE), unlist(cov_sets, use.names = FALSE),
    unlist(mito_paths, use.names = FALSE), unlist(NEW_SETS, use.names = FALSE)),
  SYM_S)
map_s <- bm_s$map

.remap_s <- function(g) { h <- map_s[g]; unname(ifelse(is.na(h), g, h)) }
.in_s    <- function(g) intersect(.remap_s(unique(g)), SYM_S)

arm_s   <- lapply(arm_sets,   .in_s)
cov_s   <- lapply(cov_sets,   .in_s)
paths_s <- lapply(mito_paths, .in_s)
new_s   <- lapply(NEW_SETS,   .in_s)

all_s <- c(arm_s, cov_s, new_s)
gsva_s <- .gsva_batch(all_s, Es)
S_univ_s <- .path_scores(paths_s, Ls, MIN_SET_GENES)

S_arms_s <- .path_scores(arm_s, Ls, MIN_SET_GENES)
mitopps_s <- t(vapply(rownames(S_arms_s), function(a) {
  hold <- arm_univ_map[[a]]
  U <- if (is.null(hold) || is.na(hold)) S_univ_s
       else S_univ_s[setdiff(rownames(S_univ_s), hold), , drop = FALSE]
  as.numeric(.mitopps_query(S_arms_s[a, , drop = FALSE], U))
}, numeric(ncol(Ls))))
colnames(mitopps_s) <- colnames(Ls)

M_b_s <- .ulm_variants(Es, .remap_s)

Et <- tcga_vst$mat
SYM_T <- rownames(Et)

bm_t <- .build_symbol_map(unlist(NEW_SETS, use.names = FALSE), SYM_T)
map_t <- bm_t$map
.in_t <- function(g) intersect(unname(ifelse(is.na(map_t[unique(g)]),
                                             unique(g), map_t[unique(g)])), SYM_T)
new_t <- lapply(NEW_SETS, .in_t)

gsva_t_new <- .gsva_batch(new_t, Et)

M_b_t <- .ulm_variants(Et, function(g) g)

saveRDS(list(
  gsva_arms    = gsva_s[names(arm_s), , drop = FALSE],
  gsva_cov     = gsva_s[names(cov_s), , drop = FALSE],
  gsva_new     = gsva_s[names(new_s), , drop = FALSE],
  mitopps_arms = mitopps_s,
  M_b_variants = M_b_s), PATH_SCANB_SCORES)

saveRDS(list(
  tcga_gsva_new = gsva_t_new,
  tcga_M_b_variants = M_b_t), PATH_NEW_SETS)

saveRDS(list(
  myc_sets = myc_sets,
  arm_sets = arm_sets, cov_sets = cov_sets), PATH_SETDEFS)
