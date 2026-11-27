# Draws Extended Data Fig. 1c and writes its source data.
source(here::here("R", "helpers", "_style.R"))

fg <- as.data.frame(readRDS(here::here("output", "derived", "fgsea_percategory.rds"))$fgsea)

programme_levels <- c(
  "Curated mitochondrial", "Mitochondrial biogenesis", "OXPHOS", "TCA cycle",
  "Mitochondrial metabolism & dynamics", "MYC signatures", "E2F / cell cycle",
  "Biosynthetic metabolism", "Metabolism, other", "Apoptosis",
  "TF target sets", "Mammary development", "MSigDB Hallmarks")

programme_group <- function(set, category) {
  OX     <- "OXPHOS|COMPLEX_[IV]|_SUBUNITS|ASSEMBLY_FACTORS|ELECTRON_CARRIERS|CRISTAE"
  BIOG   <- "RIBOSOME|CENTRAL_DOGMA|MT_TRNA|MT_RRNA|MTRNA|MTDNA|IMPORT|TRANSLATION"
  BIOSYN <- paste0("NUCLEOTIDE|PURINE|PYRIMIDINE|AMINO|SER_GLY|BCAA|ONE_CARBON|",
                   "PPP|PENTOSE|POLYAMINE|CHOLESTEROL|MEVALONATE|LIPID|FATTY|GLYCOLYSIS")
  constructed <- grepl("_MITO$|_MITO_|MITO_NU|^MITO_|CORE_MITO", set) |
    category %in% c("07_biogenesis_discrimination", "09_biogenesis_apoptosis_intersections")
  g <- ifelse(
    constructed, "Curated mitochondrial",
    ifelse(category == "01_mitocarta",
           ifelse(grepl(BIOG, set), "Mitochondrial biogenesis",
                  ifelse(grepl(OX, set), "OXPHOS", "Mitochondrial metabolism & dynamics")),
    ifelse(category == "04_metabolism",
           ifelse(grepl("OXPHOS|ELECTRON|RESPIRAT", set), "OXPHOS",
                  ifelse(grepl("KREBS|_TCA", set), "TCA cycle",
                         ifelse(grepl(BIOSYN, set), "Biosynthetic metabolism",
                                "Metabolism, other"))),
    ifelse(category == "02_myc_signatures",      "MYC signatures",
    ifelse(category == "05_proliferation",       "E2F / cell cycle",
    ifelse(category == "06_tf_targets",          "TF target sets",
    ifelse(category == "03_mammary_development", "Mammary development",
    ifelse(category == "08_apoptosis",           "Apoptosis",
    ifelse(category == "hallmark_msigdb",        "MSigDB Hallmarks", NA_character_)))))))))
  factor(g, levels = programme_levels)
}

dat <- fg[fg$ranking %in% names(contrast_cols), ]
dat$contrast  <- factor(dat$ranking, levels = names(contrast_cols))
dat$programme <- programme_group(dat$pathway, dat$category)

med <- stats::aggregate(NES ~ contrast + programme, data = dat, FUN = stats::median)
m6  <- med[med$contrast == "myc_6W", ]
dat$programme <- factor(dat$programme, levels = as.character(m6$programme[order(m6$NES)]))
med$programme <- factor(med$programme, levels = levels(dat$programme))
med$yi <- as.integer(med$programme)

SHOW_MEDIAN <- FALSE

p <- ggplot(dat, aes(NES, programme)) +
  geom_vline(xintercept = 0, linewidth = NM_LINE, colour = box_line) +
  ggbeeswarm::geom_quasirandom(aes(colour = contrast), orientation = "y", width = 0.33,
                               size = 0.85, alpha = 0.55, stroke = 0) +
  (if (SHOW_MEDIAN)
    geom_segment(data = med, aes(x = NES, xend = NES, y = yi - 0.38, yend = yi + 0.38),
                 inherit.aes = FALSE, linewidth = 0.3, colour = "grey45")) +
  facet_wrap(~ contrast, nrow = 1, labeller = as_labeller(contrast_labels)) +
  scale_colour_manual(values = contrast_cols, guide = "none") +
  scale_x_nm(step = 2, top = max(dat$NES), bottom = min(dat$NES), minor = TRUE,
             labels = lab_signed) +
  labs(x = "Normalized enrichment score", y = NULL) +
  theme_nm() +
  theme(axis.line.y  = element_blank(),
        axis.ticks.y = element_blank(),
        panel.spacing.x = unit(6, "mm"))

save_panel(p, fig = "EDFig1", panel = "c", name = "nes_by_programme", width = 112, height = 80)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "EDFig1", "EDFig1c_nes_by_programme.pdf"), here::here("output", "panels", "edfig1c.pdf"), overwrite = TRUE))
utils::write.csv(dplyr::mutate(dat, dplyr::across(dplyr::where(is.list), ~ vapply(.x, paste, character(1), collapse = ";"))), here::here("source_data", "edfig1c.csv"), row.names = FALSE)
