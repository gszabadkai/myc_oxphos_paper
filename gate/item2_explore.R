P <- read.csv("output/gate/item2_pairs.csv", stringsAsFactors = FALSE)
D <- P[!is.na(P$archived) & P$ext %in% c("rds","csv","txt") & !P$seeded, ]
D$arc_abs <- sub("^archive/", "/Users/gs/work/myc_consolidation/archive/", D$archived)
D$md5_reg <- unname(tools::md5sum(D$regenerated)); D$md5_arc <- unname(tools::md5sum(D$arc_abs))
D$byte_identical <- D$md5_reg == D$md5_arc
cat("byte-identical:", sum(D$byte_identical), "of", nrow(D), "\n")
print(table(D$ext, D$byte_identical))
nb <- D[!D$byte_identical, c("rel", "writer", "ext", "size")]
nb$size_arc <- file.size(D$arc_abs[!D$byte_identical])
print(nb, row.names = FALSE)
write.csv(D, "output/gate/item2_md5.csv", row.names = FALSE)
