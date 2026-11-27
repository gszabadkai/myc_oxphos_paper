# Step 4, item 6: tolerance for the resampled quantities of 1f, 1i, 3i left, 4f, ED6b, ED5d
# and ED1c. Five runs (seeds 101, 202, 303, 404, 505) of each resampling script in its own
# sandbox (output/gate/sbx/tol_<seed>, patched copies changing only the seed; script 20 given
# one, E47 and E48 PROJECT_SEED = seed * 10). For each quantity: the SD over the five runs,
# the tolerance 3 SD, and regenerated minus archived in SD units.
# Writes docs/gate/tolerance.csv and docs/gate/tolerance_ed1c_sets.csv.
ROOT <- "/Users/gs/code/myc_oxphos_paper"; setwd(ROOT)
A <- "/Users/gs/work/myc_consolidation/archive"
SEEDS <- c(101, 202, 303, 404, 505)
SBX <- function(s) file.path(ROOT, "output/gate/sbx", paste0("tol_", s))
LOC <- list(reg = list(sd = "source_data", obj = "output/derived", objx = "output/derived"),
            arc = list(sd = "output/gate/sbx/arch_inputs/source_data", obj = file.path(A, "myc_mouse/results"),
                       objx = file.path(A, "myc_human_exploratory/results")))
for (s in SEEDS) LOC[[paste0("s", s)]] <- list(sd = file.path(SBX(s), "source_data"), obj = file.path(SBX(s), "output/derived"),
                                               objx = file.path(SBX(s), "output/derived"))
rd <- function(L, f, x = FALSE) readRDS(file.path(if (x) L$objx else L$obj, f))
rc <- function(L, f) utils::read.csv(file.path(L$sd, f), check.names = FALSE, stringsAsFactors = FALSE)

# --- extractors: a named numeric vector per location -------------------------------------------------------
ex <- list(
  `1f` = function(L) {
    r <- rc(L, "fig1f.csv"); r <- r[r$layer == "rows", ]
    pn <- as.data.frame(rd(L, "substrate_specificity_tradeoff.rds")$paired_null)
    pp <- pn[pn$arm_a == "OXPHOS subunits" & pn$arm_b == "PROLIF_* pooled", ]
    c(stats::setNames(r$pct_neg, paste0(r$label, " | WT: percentile among matched random sets")),
      stats::setNames(r$pct_pos, paste0(r$label, " | MYC+: percentile among matched random sets")),
      `bracket | P, OXPHOS subunits minus proliferation (WT), 2,000 paired draws` = pp$p_emp_lower)
  },
  `1i` = function(L) {
    cp <- as.data.frame(rd(L, "two_timeline_verification.rds")$coupling_perm)
    c(stats::setNames(cp$p_emp, paste0("permutation P, covariates ", cp$covariates)),
      stats::setNames(cp$null_median, paste0("permutation null median, covariates ", cp$covariates)))
  },
  `3i (left)` = function(L) {
    r <- rc(L, "fig3i_left.csv")
    c(stats::setNames(r$ci_low, paste0(r$arm, " vs ", r$control, " | ci_low")),
      stats::setNames(r$ci_high, paste0(r$arm, " vs ", r$control, " | ci_high")),
      stats::setNames(r$err_minus, paste0(r$arm, " vs ", r$control, " | err_minus")),
      stats::setNames(r$err_plus, paste0(r$arm, " vs ", r$control, " | err_plus")))
  },
  `4f` = function(L) {
    s <- as.data.frame(rd(L, "e49_signature_and_fig4g.rds", TRUE)$fig1i$summary)
    c(stats::setNames(s$slope_lo, paste0(s$cohort, " | slope_lo (E48 C3 bootstrap, negated)")),
      stats::setNames(s$slope_hi, paste0(s$cohort, " | slope_hi (E48 C3 bootstrap, negated)")))
  },
  ED6b = function(L) {
    d <- as.data.frame(rd(L, "e48_separation_and_fig4g.rds", TRUE)$displays$ed_b_difference)
    c(stats::setNames(d$lo, paste0(d$block, " ", d$key, " | lo (", d$source, ")")),
      stats::setNames(d$hi, paste0(d$block, " ", d$key, " | hi (", d$source, ")")))
  },
  ED5d = function(L) {
    s <- as.data.frame(rd(L, "orthotopic_tf_activity.rds")$genes$set_test)
    c(stats::setNames(s$NES, paste0("signature ", s$contrast, " | NES")),
      stats::setNames(s$pval, paste0("signature ", s$contrast, " | P")))
  })
SRC <- c(`1f` = "scripts 54 ($arm_null), 56 ($window_null), 43 ($paired_null), through scripts/fig1f.R",
         `1i` = "script 54, $coupling_perm",
         `3i (left)` = "script 52 bootstrap, through 57 and scripts/fig3i.R",
         `4f` = "E48 C3 bootstrap, as stored by E49 ($fig1i$summary)",
         ED6b = "E47 section 9 (diff_without) and E48 C3 (diff_with), $displays$ed_b_difference",
         ED5d = "script 58, fgseaMultilevel, $genes$set_test")

rows <- list()
for (p in names(ex)) {
  V <- lapply(LOC, function(L) tryCatch(ex[[p]](L), error = function(e) { message(p, ": ", conditionMessage(e)); NULL }))
  q <- names(V$reg)
  runs <- sapply(SEEDS, function(s) V[[paste0("s", s)]][q])
  if (is.null(dim(runs))) runs <- matrix(runs, nrow = length(q))
  sdv <- apply(runs, 1, stats::sd)
  d <- V$reg[q] - V$arc[q]
  z <- ifelse(d == 0, 0, d / sdv)
  df <- data.frame(panel = p, quantity = q, source = SRC[[p]], stringsAsFactors = FALSE)
  for (j in seq_along(SEEDS)) df[[paste0("seed_", SEEDS[j])]] <- signif(runs[, j], 6)
  df$sd <- signif(sdv, 4); df$tolerance_3sd <- signif(3 * sdv, 4)
  df$regenerated <- signif(V$reg[q], 6); df$archived <- signif(V$arc[q], 6)
  df$regenerated_minus_archived <- signif(d, 4); df$difference_in_sd <- signif(z, 4)
  df$within_tolerance <- d == 0 | abs(d) <= 3 * sdv
  df$note <- ""
  if (p == "1f") {
    cls <- function(v) v <= 2.5 | v >= 97.5
    pctrows <- grepl("percentile", q)
    flips <- apply(cls(runs[pctrows, , drop = FALSE]) != cls(V$reg[q][pctrows]), 1, sum)
    df$note[pctrows] <- ifelse(flips > 0, sprintf("filled/open differs from the regenerated panel in %d of 5 runs", flips),
                               "filled/open as drawn in all 5 runs")
  }
  if (p == "1i") df$note[grepl("epi \\+ imm", q) & grepl("^permutation P", q)] <- "the legend quotes P = 0.085"
  if (p == "ED5d") df$note <- "the legend quotes NES +0.90 (P = 0.61) vs Bcl-xL + EV and +0.84 (P = 0.70) vs EV + EV"
  rows[[p]] <- df
}

# --- ED1c: 866 sets x 2 ages, and the programme medians that order the rows ---------------------------------
nes <- function(L) { d <- rc(L, "edfig1c.csv"); stats::setNames(d$NES, paste(d$contrast, d$category, d$pathway, sep = " | ")) }
prog <- function(L) { d <- rc(L, "edfig1c.csv"); m <- stats::aggregate(NES ~ contrast + programme, data = d, FUN = stats::median)
  stats::setNames(m$NES, paste0(m$contrast, " | median NES, ", m$programme)) }
order6 <- function(L) { d <- rc(L, "edfig1c.csv"); m <- stats::aggregate(NES ~ contrast + programme, data = d, FUN = stats::median)
  m6 <- m[m$contrast == "myc_6W", ]; paste(m6$programme[order(m6$NES)], collapse = " < ") }
N <- lapply(LOC, nes); q <- names(N$reg)
runs <- sapply(SEEDS, function(s) N[[paste0("s", s)]][q])
sdv <- apply(runs, 1, stats::sd); d <- N$reg[q] - N$arc[q]; z <- d / sdv
sets <- data.frame(set = q, sd = signif(sdv, 4), tolerance_3sd = signif(3 * sdv, 4), regenerated = signif(N$reg[q], 6),
                   archived = signif(N$arc[q], 6), regenerated_minus_archived = signif(d, 4), difference_in_sd = signif(z, 4),
                   within_tolerance = abs(d) <= 3 * sdv, stringsAsFactors = FALSE)
for (j in seq_along(SEEDS)) sets[[paste0("seed_", SEEDS[j])]] <- signif(runs[, j], 6)
utils::write.csv(sets, "docs/gate/tolerance_ed1c_sets.csv", row.names = FALSE)
summ <- function(sel, lab) data.frame(
  panel = "ED1c", quantity = lab, source = "script 20, fgsea multilevel (no seed); per-set rows in tolerance_ed1c_sets.csv",
  sd = signif(stats::median(sdv[sel]), 4), tolerance_3sd = signif(3 * stats::median(sdv[sel]), 4),
  regenerated = NA, archived = NA, regenerated_minus_archived = signif(max(abs(d[sel])), 4),
  difference_in_sd = signif(max(abs(z[sel])), 4), within_tolerance = all(abs(d[sel]) <= 3 * sdv[sel]),
  note = sprintf("%d sets; SD of NES median %.3g, max %.3g; |difference| median %.3g, max %.3g; |difference|/SD median %.2f, 95th pct %.2f, max %.2f; %d of %d beyond 3 SD",
                 sum(sel), stats::median(sdv[sel]), max(sdv[sel]), stats::median(abs(d[sel])), max(abs(d[sel])),
                 stats::median(abs(z[sel])), stats::quantile(abs(z[sel]), 0.95), max(abs(z[sel])), sum(abs(d[sel]) > 3 * sdv[sel]), sum(sel)),
  stringsAsFactors = FALSE)
ed1c <- rbind(summ(rep(TRUE, length(q)), "NES, all 1,732 (866 sets x 2 ages): summary"),
              summ(startsWith(q, "myc_6W"), "NES at 6W (866 sets): summary"),
              summ(startsWith(q, "myc_12W"), "NES at 12W (866 sets): summary"))
for (j in seq_along(SEEDS)) ed1c[[paste0("seed_", SEEDS[j])]] <- NA
P <- lapply(LOC, prog); qp <- names(P$reg)
pr <- sapply(SEEDS, function(s) P[[paste0("s", s)]][qp]); psd <- apply(pr, 1, stats::sd); pd <- P$reg[qp] - P$arc[qp]
pm <- data.frame(panel = "ED1c", quantity = qp, source = "programme medians of NES (they order the rows, at 6W)",
                 sd = signif(psd, 4), tolerance_3sd = signif(3 * psd, 4), regenerated = signif(P$reg[qp], 6),
                 archived = signif(P$arc[qp], 6), regenerated_minus_archived = signif(pd, 4), difference_in_sd = signif(pd / psd, 4),
                 within_tolerance = abs(pd) <= 3 * psd, note = "", stringsAsFactors = FALSE)
for (j in seq_along(SEEDS)) pm[[paste0("seed_", SEEDS[j])]] <- signif(pr[, j], 6)
O <- sapply(LOC, order6)
ord <- data.frame(panel = "ED1c", quantity = "row order (programmes by 6W median NES)", source = "scripts/edfig1c.R",
                  sd = NA, tolerance_3sd = NA, regenerated = NA, archived = NA, regenerated_minus_archived = NA,
                  difference_in_sd = NA, within_tolerance = NA,
                  note = sprintf("archived order reproduced by %d of 5 runs, regenerated order by %d of 5; archived: %s | regenerated: %s",
                                 sum(O[paste0("s", SEEDS)] == O[["arc"]]), sum(O[paste0("s", SEEDS)] == O[["reg"]]), O[["arc"]], O[["reg"]]),
                  stringsAsFactors = FALSE)
for (j in seq_along(SEEDS)) ord[[paste0("seed_", SEEDS[j])]] <- NA
# --- ED1c sensitivity: five more runs of script 20 unseeded, exactly as the build ran it --------------------
U <- sapply(1:5, function(k) nes(list(sd = file.path(ROOT, "output/gate/sbx", paste0("tolu_", k), "source_data")))[q])
A10 <- cbind(runs, U); sd10 <- apply(A10, 1, stats::sd); sdu <- apply(U, 1, stats::sd); z10 <- d / sd10
sets$sd_10runs <- signif(sd10, 4); sets$difference_in_sd_10runs <- signif(z10, 4)
for (k in 1:5) sets[[paste0("unseeded_", k)]] <- signif(U[, k], 6)
utils::write.csv(sets, "docs/gate/tolerance_ed1c_sets.csv", row.names = FALSE)
pd <- unlist(lapply(1:9, function(i) lapply((i + 1):10, function(j) A10[, i] - A10[, j])))
sens <- data.frame(panel = "ED1c", quantity = "NES, all 1,732: sensitivity, SD from 10 runs (the 5 seeded + 5 unseeded as the build ran)",
  source = "script 20; output/gate/sbx/tolu_1..5", sd = signif(stats::median(sd10), 4), tolerance_3sd = signif(3 * stats::median(sd10), 4),
  regenerated = NA, archived = NA, regenerated_minus_archived = signif(max(abs(d)), 4), difference_in_sd = signif(max(abs(z10)), 4),
  within_tolerance = all(abs(d) <= 3 * sd10),
  note = sprintf("SD of NES median %.3g (5 seeded %.3g, 5 unseeded %.3g); |difference|/SD median %.2f, 95th pct %.2f, max %.2f; %d of 1,732 beyond 3 SD; |run_i - run_j| over the 45 pairs of reruns: median %.3g, 95th pct %.3g, max %.3g, against |regenerated - archived| median %.3g, 95th pct %.3g, max %.3g; mean |NES| per run %s (seeded) and %s (unseeded), regenerated %.4f, archived %.4f",
                 stats::median(sd10), stats::median(apply(runs, 1, stats::sd)), stats::median(sdu), stats::median(abs(z10)), stats::quantile(abs(z10), 0.95), max(abs(z10)),
                 sum(abs(d) > 3 * sd10), stats::median(abs(pd)), stats::quantile(abs(pd), 0.95), max(abs(pd)),
                 stats::median(abs(d)), stats::quantile(abs(d), 0.95), max(abs(d)),
                 paste(sprintf("%.4f", colMeans(abs(runs))), collapse = ", "), paste(sprintf("%.4f", colMeans(abs(U))), collapse = ", "),
                 mean(abs(N$reg[q])), mean(abs(N$arc[q]))), stringsAsFactors = FALSE)
for (j in seq_along(SEEDS)) sens[[paste0("seed_", SEEDS[j])]] <- NA
OU <- sapply(1:5, function(k) order6(list(sd = file.path(ROOT, "output/gate/sbx", paste0("tolu_", k), "source_data"))))
ord$note <- paste0(ord$note, sprintf(" | the five unseeded runs: archived order %d of 5, regenerated order %d of 5", sum(OU == O[["arc"]]), sum(OU == O[["reg"]])))
cols <- names(rows[[1]])
R <- rbind(do.call(rbind, lapply(rows, `[`, cols)), ed1c[, cols], sens[, cols], pm[, cols], ord[, cols])
utils::write.csv(R, "docs/gate/tolerance.csv", row.names = FALSE)
options(width = 250)
print(R[, c("panel", "quantity", "sd", "regenerated_minus_archived", "difference_in_sd", "within_tolerance")], right = FALSE)
cat("\n", ord$note, "\n")
