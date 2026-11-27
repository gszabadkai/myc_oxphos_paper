# Writes orthotopic_section3_panels.rds and 57_fig3g_ppargc1a_prism.csv: per-animal Ppargc1a and the Fig. 3i contrasts.
source(here::here("R", "helpers", "m00_setup_packages.R"))

VEC    <- c("EV", "BclxL", "Pgc1a_BclxL")
CRISPR <- c("NTEV", "NTPgc1a", "KOEV", "KOPgc1a")
SET    <- c(VEC, CRISPR)

res_path <- here::here("output", "derived", "orthotopic_escape_series.rds")
res <- readRDS(res_path)

raw <- data.table::fread(
  here::here("data", "orthotopic_series", "salmon.merged.gene_counts.tsv"),
  data.table = FALSE, check.names = FALSE)
CNT <- as.matrix(raw[, -(1:2)]); rownames(CNT) <- raw$gene_id

sm <- as.data.frame(res$sample_table)
sm$sample <- as.character(sm$sample)
sm$group  <- factor(as.character(sm$group), levels = SET)
vk <- match(sm$sample, colnames(CNT))

CPM    <- t(t(CNT) / colSums(CNT)) * 1e6
cpm_of <- function(sym) {
  r <- which(raw$gene_name == sym)
  if (length(r) == 1L) CPM[r, vk] else colSums(CPM[r, vk, drop = FALSE]) }

TOKENS <- c("NTEV", "KOEV", "NTPgc1a", "NTPgc", "KOPgc1a", "KOPgc", "BclxL",
            "Pgc1a", "Pgc", "EV")
core   <- sub("^[A-H][0-9]-", "", sm$sample)
tok    <- vapply(core, function(s) {
  h <- TOKENS[vapply(TOKENS, function(p) grepl(paste0("^", p), s), TRUE)]
  if (length(h)) h[1] else NA_character_ }, "")
animal <- unname(mapply(function(c_, t_) sub(paste0("^", t_, "_?"), "", c_), core, tok))

per_animal <- tibble::tibble(
  animal_id          = animal,
  arm                = as.character(sm$group),
  Ppargc1a_cpm       = as.numeric(cpm_of("Ppargc1a")))
per_animal <- per_animal[order(factor(per_animal$arm, levels = SET),
                               per_animal$animal_id), ]

dir.create(here::here("output", "derived", "orthotopic"), showWarnings = FALSE, recursive = TRUE)

g3g  <- per_animal[per_animal$arm %in% c("NTEV", "NTPgc1a"), ]
wide <- data.frame(NTEV    = g3g$Ppargc1a_cpm[g3g$arm == "NTEV"],
                   NTPgc1a = g3g$Ppargc1a_cpm[g3g$arm == "NTPgc1a"])
utils::write.csv(wide,
                 here::here("output", "derived", "orthotopic", "57_fig3g_ppargc1a_prism.csv"),
                 row.names = FALSE)

RU <- as.data.frame(res$rulers)
ARMS <- tibble::tribble(
  ~arm,           ~control, ~route,
  "BclxL",        "EV",     "no transgene (zero arm)",
  "Pgc1a_BclxL",  "BclxL",  "effector blocked",
  "NTPgc1a",      "NTEV",   "pathway intact",
  "KOPgc1a",      "KOEV",   "checkpoint removed")

pick <- function(tab, ruler_or_gene, hi, lo, col) {
  k <- tab$ruler == ruler_or_gene
  r <- tab[k & tab$hi == hi & tab$lo == lo, ]
  as.numeric(r[[col]][1]) }

summary_numbers <- dplyr::bind_rows(lapply(seq_len(nrow(ARMS)), function(i) {
  a <- ARMS$arm[i]; c_ <- ARMS$control[i]
  tibble::tibble(
    route = ARMS$route[i], arm = a, control = c_,
    mitopps_diff       = pick(RU, "mitopps_oxphos", a, c_, "diff_median"),
    mitopps_lo         = pick(RU, "mitopps_oxphos", a, c_, "ci_lo"),
    mitopps_hi         = pick(RU, "mitopps_oxphos", a, c_, "ci_hi")) }))

out <- list(per_animal = per_animal, summary_numbers = summary_numbers)

saveRDS(out, here::here("output", "derived", "orthotopic_section3_panels.rds"))
