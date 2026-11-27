# Writes Fig. 3i's source data (left and right), the values Prism draws.
source(here::here("R", "helpers", "_style.R"))

o  <- readRDS(here::here("output", "derived", "orthotopic_section3_panels.rds"))
pa <- as.data.frame(o$per_animal)
sn <- as.data.frame(o$summary_numbers)

ROUTE <- c("BclxL", "KOPgc1a", "NTPgc1a", "Pgc1a_BclxL")
CTRL  <- c(BclxL = "EV", KOPgc1a = "KOEV", NTPgc1a = "NTEV", Pgc1a_BclxL = "BclxL")

wide <- function(arms, col, digits = NULL) {
  m <- vapply(arms, function(a) {
    v <- pa[[col]][pa$arm == a]
    if (!is.null(digits)) v <- round(v, digits)
    v }, numeric(7))
  colnames(m) <- sprintf("%s (%s)", background_labels[arms], arms)
  as.data.frame(m)
}

contrast <- function(val, lo, hi) {
  data.frame(
    order        = seq_along(ROUTE),
    route        = unname(background_labels[ROUTE]),
    arm          = ROUTE,
    control      = unname(CTRL[ROUTE]),
    value        = round(val, 4),
    ci_low       = round(lo, 4),
    ci_high      = round(hi, 4),
    err_minus    = round(val - lo, 4),
    err_plus     = round(hi - val, 4),
    excludes_zero = ifelse(hi < 0 | lo > 0, "yes", "no"),
    stringsAsFactors = FALSE) }

i <- match(ROUTE, sn$arm)
mp <- contrast(sn$mitopps_diff[i], sn$mitopps_lo[i], sn$mitopps_hi[i])
utils::write.csv(mp, here::here("source_data", "fig3i_left.csv"), row.names = FALSE)
utils::write.csv(wide(ROUTE, "Ppargc1a_cpm", 4), here::here("source_data", "fig3i_right.csv"), row.names = FALSE)
