# Writes Fig. 3g (right)'s source data, the values Prism draws.
x <- utils::read.csv(here::here("output", "derived", "orthotopic", "57_fig3g_ppargc1a_prism.csv"), check.names = FALSE)
utils::write.csv(x, here::here("source_data", "fig3g_right.csv"), row.names = FALSE)
