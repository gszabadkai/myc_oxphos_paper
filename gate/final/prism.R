# Item 3b: the five Prism-drawn panels, the code's table (SD: source_data/) against the Prism export
# (figures/prism_csv/; for 3i left the sheet dated 2026-11-27), value by value at the precision the
# sheet prints. 3i left: every row must hold distances (err_plus, err_minus), not interval ends.
#   SD=<source_data folder> Rscript output/scratch_final/item3/prism.R
PR <- "/Users/gs/work/myc_consolidation/figures/prism_csv"
SD <- Sys.getenv("SD", "output/reference_final/source_data")
rd <- function(f, ...) utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE, ...)
dec <- function(x) { s <- format(x, scientific = FALSE, trim = TRUE, drop0trailing = FALSE); ifelse(grepl("[.]", s), nchar(sub(".*[.]", "", s)), 0L) }
cmpv <- function(code, prism, digits) { stopifnot(length(code) == length(prism)); max(abs(round(code, digits) - prism)) }
out <- list(); add <- function(panel, what, n, d, digits, note = "") out[[length(out) + 1]] <<- data.frame(panel, compared = what, values = n, decimals = digits, max_abs_diff_at_print = d, result = if (d < 10^(-digits) / 2) "equal to the digit" else "DIFFERS", note)
# 1b (ii): four columns, one decimal; the code's long table by group, in its sample order
b <- rd(file.path(SD, "fig1b_ii.csv")); bp <- rd(file.path(PR, "fig1b.csv"))
grp <- c("6W_neg", "6W_pos", "12W_neg", "12W_pos")
for (k in 1:4) { v <- bp[[k]]; v <- v[!is.na(v)]; cv <- b$y[b$group == grp[k]]
  add("1b (ii)", paste0(names(bp)[k], " <- ", grp[k]), length(v), cmpv(cv, v, 1), 1, if (length(v) != length(cv)) "lengths differ" else "in the code's sample order") }
# 3g right: the EV and PGC-1a columns of the sheet (the sheet's Ndi1 and Nrf1 columns belong to no code panel)
g <- rd(file.path(SD, "fig3g_right.csv")); gp <- utils::read.csv(file.path(PR, "fig3g.csv"), check.names = FALSE, colClasses = "character")
# each value at the significant digits it prints (trailing zeros after the point are padding: Prism
# exports 9 significant digits); the difference in units of the last significant digit
each <- function(code, txt) max(mapply(function(v, t) {
  if (as.numeric(t) == 0) return(abs(v) * 1e8)
  dg <- sub("0+$", "", gsub("[.]", "", sub("^0[.]0*", "", t))); k <- nchar(sub("^0+", "", dg))
  abs(signif(v, k) - as.numeric(t)) / 10^(floor(log10(abs(as.numeric(t)))) - k + 1) }, code, txt))
for (k in list(c("EV", "NTEV"), c("PGC-1α", "NTPgc1a"))) {
  txt <- gp[[k[1]]][seq_len(nrow(g))]; d <- range(nchar(sub(".*[.]", "", txt)))
  u <- each(g[[k[2]]], txt)
  out[[length(out) + 1]] <- data.frame(panel = "3g (right)", compared = paste0(k[1], " <- ", k[2]), values = nrow(g), decimals = paste(unique(d), collapse = "-"),
    max_abs_diff_at_print = u, result = if (u < 0.5) "equal to the digit" else "DIFFERS", note = "each value at the significant digits it prints (up to 9, Prism's export); difference in units of the last") }
# 3h right (Cdkn2a): four columns, two decimals
h <- rd(file.path(SD, "fig3h_right.csv")); hp <- utils::read.delim(file.path(PR, "fig3h.csv"), check.names = FALSE)
for (k in 1:4) add("3h (right, Cdkn2a)", names(h)[k], nrow(h), cmpv(h[[k]], hp[[k]], 2), 2, if (!identical(names(h)[k], names(hp)[k])) "column names differ" else "in order")
# 3i right: one row per arm, seven tumours, four decimals
r <- rd(file.path(SD, "fig3i_right.csv")); rp <- utils::read.delim(file.path(PR, "fig3i_right.csv"), header = FALSE, check.names = FALSE)
map <- c("Bcl-xL" = "no transgene (BclxL)", NTPGC1a = "pathway intact (NTPgc1a)", "Bcl-xL PGC1a" = "effector blocked (Pgc1a_BclxL)", KOPgc1a = "checkpoint disrupted (KOPgc1a)")
for (i in seq_len(nrow(rp))) { k <- map[[rp[i, 1]]]; add("3i (right)", paste0(rp[i, 1], " <- ", k), 7, cmpv(r[[k]], unlist(rp[i, 3:9]), 4), 4, "in order") }
# 3i left: the sheet dated 2026-11-27; value, upper distance, lower distance per arm
l <- rd(file.path(SD, "fig3i_left.csv")); lp <- rd(file.path(PR, "fig3i_left_2026-11-27.csv"), header = FALSE)
mapl <- c("Bcl-xL" = "BclxL", NTPGC1a = "NTPgc1a", "Bcl-xL PGC1a" = "Pgc1a_BclxL", KOPgc1a = "KOPgc1a")
for (i in seq_len(nrow(lp))) { a <- mapl[[lp[i, 1]]]; x <- l[l$arm == a, ]
  d <- cmpv(c(x$value, x$err_plus, x$err_minus), unlist(lp[i, 3:5]), 4)
  ends <- isTRUE(all.equal(unname(unlist(lp[i, 4:5])), round(c(x$ci_high, -x$ci_low), 4)))
  add("3i (left)", sprintf("%s <- %s vs %s: value, upper and lower distance", lp[i, 1], a, x$control), 3, d, 4,
      sprintf("distances (code: +%.4f / -%.4f; interval ends would be %.4f / %.4f)%s", x$err_plus, x$err_minus, x$ci_high, x$ci_low, if (ends) "; HOLDS INTERVAL ENDS" else "")) }
O <- do.call(rbind, out); options(width = 250); print(O, row.names = FALSE)
utils::write.csv(O, "output/scratch_final/item3/prism.csv", row.names = FALSE)
cat("\nrows differing:", sum(O$result != "equal to the digit"), "\n")
