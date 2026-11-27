# Attaches the packages the mouse scripts use.
cran_packages <- c(
  "dplyr", "tibble", "tidyr", "purrr",
  "readxl",
  "splitstackshape"
)

bioc_packages <- c(
  "DESeq2", "IHW",
  "AnnotationDbi"
)

library(here)
for (pkg in cran_packages) library(pkg, character.only = TRUE)
for (pkg in bioc_packages) library(pkg, character.only = TRUE)
