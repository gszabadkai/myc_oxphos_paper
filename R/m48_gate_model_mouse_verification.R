# Writes gate_model_verification.rds: the scores M54 fits (OXPHOS ruler, PUMA ratio, composition, genotype).
source(here::here("R", "helpers", "m00_setup_packages.R"))

dds <- readRDS(here::here("output", "derived", "dds_int_run.rds"))
cdf <- readRDS(here::here("output", "derived", "combined_df_annotated.rds"))

NC <- DESeq2::counts(dds, normalized = TRUE)
L  <- log2(NC + 1)
sm <- as.data.frame(SummarizedExperiment::colData(dds))
sm$group <- factor(sm$group, levels = c("6W_neg", "6W_pos", "12W_neg", "12W_pos"))
sm$tp    <- stats::relevel(as.factor(sm$timepoint),  "6W")
sm$myc   <- stats::relevel(as.factor(sm$myc_status), "neg")

sym2ens <- cdf[!is.na(cdf$mgi_symbol) & !duplicated(cdf$mgi_symbol),
               c("mgi_symbol", "gene")]
ens_of  <- function(s) sym2ens$gene[match(s, sym2ens$mgi_symbol)]
zrow    <- function(m) t(scale(t(m)))
comp_e  <- function(e) {
  e <- e[!is.na(e) & e %in% rownames(L)]
  colMeans(zrow(L[e, , drop = FALSE]))
}
comp_of <- function(syms) comp_e(ens_of(syms))
ratio <- function(a, b) as.numeric(L[ens_of(a), ] - L[ens_of(b), ])

epi <- comp_of(c("Epcam", "Krt8", "Krt18", "Krt5", "Krt14", "Cdh1", "Krt17"))
imm <- comp_of(c("Ptprc", "Cd52", "Cd3e", "Lyz2", "Cd74", "H2-Aa", "Itgam", "Ms4a1"))

mp <- readRDS(here::here("output", "derived", "mitopps_scores.rds"))$mitopps_scores
mp <- mp[match(colnames(L), mp$sample), , drop = FALSE]

X <- list(
  ox_ppd      = as.numeric(mp[["OXPHOS subunits"]]))

Y <- list(PUMA  = ratio("Bbc3", "Bcl2l1"))

res <- list(
  scores = list(X = X, Y = Y, epi = epi, imm = imm,
                group = sm$group, tp = sm$tp, myc = sm$myc))

saveRDS(res, here::here("output", "derived", "gate_model_verification.rds"))
