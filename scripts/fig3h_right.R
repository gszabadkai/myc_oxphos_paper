# Writes Fig. 3h (right)'s source data, the values Prism draws.
source(here::here("R", "helpers", "m00_setup_packages.R"))

GENE  <- "Cdkn2a"
ARMS  <- c("NTEV", "NTPgc1a", "BclxL", "Pgc1a_BclxL")
LABEL <- c(NTEV        = "NT, EV",
           NTPgc1a     = "NT, PGC-1a",
           BclxL       = "Bcl-xL",
           Pgc1a_BclxL = "PGC-1a + Bcl-xL")

ALLGRP <- c("EV", "BclxL", "Pgc1a_BclxL", "NTEV", "KOEV", "NTPgc1a", "KOPgc1a",
            "MYAZ", "FaMY", "BoMY")
SET    <- c("EV", "BclxL", "Pgc1a_BclxL", "NTEV", "NTPgc1a", "KOEV", "KOPgc1a")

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

CPM <- t(t(CNT) / colSums(CNT)) * 1e6
cpm_of <- function(sym) {
  r <- which(raw$gene_name == sym)
  if (length(r) == 1L) CPM[r, ] else colSums(CPM[r, , drop = FALSE]) }

vk <- grp %in% SET
sm <- data.frame(sample = colnames(CNT)[vk],
                 group  = factor(as.character(grp[vk]), levels = SET))

g_cpm <- cpm_of(GENE)[vk]
arm   <- as.character(sm$group)

wide <- function(v, digits) {
  m <- vapply(ARMS, function(a) round(v[arm == a], digits), numeric(7))
  colnames(m) <- sprintf("%s (%s)", LABEL[ARMS], ARMS)
  as.data.frame(m) }

cpm_block <- wide(g_cpm, 2)
utils::write.csv(cpm_block, here::here("source_data", "fig3h_right.csv"), row.names = FALSE)
