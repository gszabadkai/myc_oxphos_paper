# Draws Extended Data Fig. 2b and writes its source data.
source(here::here("R", "helpers", "_style.R"))

prov <- utils::read.csv(here::here("data", "genesets_from_library", "provenance_table.csv"),
                        stringsAsFactors = FALSE)

mito_class3 <- function(set, category) {
  category  <- ifelse(is.na(category), "", category)
  name_mito <- grepl("_MITO$|_MITO_|MITO_NU|^MITO_|CORE_MITO", set)
  mito_defined <- category == "MitoCarta" | name_mito |
    (category == "Metabolism" & grepl("OXPHOS|KREBS|TCA|ELECTRON|RESPIRAT", set))
  ifelse(category == "MitoCarta", "mitocarta_proper",
    ifelse(name_mito, "construction_MITO",
      ifelse(mito_defined, "mitocarta_proper", "non_mito")))
}
lib <- data.frame(set = prov$set_name, category = prov$category_primary,
                  stringsAsFactors = FALSE)
lib$class3 <- mito_class3(lib$set, lib$category)

cat_lab <- c(TF_targets = "TF regulons", Mammary_development = "Mammary development",
             MitoCarta = "MitoCarta", Metabolism = "Metabolism", Apoptosis = "Apoptosis",
             Biogenesis_apoptosis_intersections = "Biogenesis ×\napoptosis",
             MYC_signatures = "MYC signatures",
             Biogenesis_discrimination = "Biogenesis\ndiscrimination",
             Proliferation = "Proliferation")

tab <- as.data.frame(table(category = lib$category, class3 = lib$class3), stringsAsFactors = FALSE)
tab <- tab[tab$Freq > 0, ]
tot <- tapply(tab$Freq, tab$category, sum)
lev <- names(sort(tot))
tab$category <- factor(cat_lab[tab$category], levels = cat_lab[lev])
tab$class3   <- factor(tab$class3, levels = names(mito_class_cols))
tots <- data.frame(category = factor(cat_lab[names(tot)], levels = cat_lab[lev]), n = as.vector(tot))

p <- ggplot(tab, aes(Freq, category, fill = class3)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.15,
           position = position_stack(reverse = TRUE)) +
  geom_text(data = tots, aes(n, category, label = n), inherit.aes = FALSE, hjust = -0.25,
            size = pt(NM_TXT), family = NM_FONT) +
  scale_fill_manual(values = mito_class_cols, name = NULL,
                    labels = replace(mito_class_labels, "construction_MITO",
                                     "Curated (with\nmitochondria)")) +
  scale_x_nm(step = 200, top = max(tot) * 1.2, minor = TRUE, labels = lab_num) +
  labs(x = "Gene sets", y = NULL) +
  guides(fill = guide_legend(ncol = 1)) +
  theme_nm(legend = "inside") +
  theme(legend.position.inside = c(1, 0.03), legend.justification.inside = c(1, 0),
        legend.text = element_text(size = NM_TXT, lineheight = 0.85),
        legend.key.size = unit(2.4, "mm"),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(lineheight = 0.8))

save_panel(p, fig = "EDFig2", panel = "b", name = "geneset_library", width = 58, height = 40)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "EDFig2", "EDFig2b_geneset_library.pdf"), here::here("output", "panels", "edfig2b.pdf"), overwrite = TRUE))
utils::write.csv(dplyr::bind_rows(list(sets = tab, totals = tots), .id = "layer"), here::here("source_data", "edfig2b.csv"), row.names = FALSE)
