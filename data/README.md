# Data

What the analysis in `R/` reads, where each file came from, how to check it, and the terms
it comes under. Compiled for step 3 of the consolidation (2026-11-14), rewritten in step 6a
(2026-11-17) and brought up to date in the final pass (2026-11-27), from:

- `docs/2026-11-11_human_datasets_sources.md`, the human datasets audit, with its one error
  corrected (section 7);
- the data READMEs of the three source repositories (`myc_mouse` `76e832f`,
  `myc_human_exploratory` `2c49de2`, `myc_human_validation` `d3ac60e`) and
  `docs/2026-11-13_pipeline_summary.md`;
- the licence pages of OmniPath, CollecTRI and MitoCarta, read on 2026-11-17 (section 8);
- the MitoCarta3.0 files the Broad Institute serves, and the public release of the gene-set
  library (`mammary_geneset_library` v1.0.1, its `outputs/` and `data/raw/`), read on
  2026-11-27 (sections 1, 2 and 8).

Every committed file was copied byte for byte from the archive of the source repositories'
working copies, but for those written here: the two Hallmark GMTs (section 5) and, on
2026-11-27, the CollecTRI MYC rows, cut from the download the analysis had read (section 2),
the orthotopic count matrix, cut to the 49 tumours analysed (section 1), and the MYC signature
compendium, cut to the one signature whose scores a script reads (section 2).
Nothing was downloaded during the build.

## Layout and verification

| place | what | in git |
|---|---|---|
| `data/` (outside the two folders below) | entry points: the files the analysis starts from | committed |
| `data/checkpoints/` | saved outputs of the analysis, shipped where the script that writes them cannot run | committed |
| `data/external/` | downloads | not committed; fetched by `data/fetch_external.R` |

`data/checksums.txt` holds a SHA-256 for every file in all three places, 44 lines: 24 entry
points, 1 checkpoint, 19 downloads. The values are those recorded in step 2
(`docs/consolidation/entry_points_sha256.txt`, `checkpoints_sha256.txt`), except for the files
written here (the two Hallmark GMTs; the CollecTRI MYC rows and the MYC compendium cut to
`MYC_UP.V1_UP`, section 2; the orthotopic count matrix cut to 49 tumours, section 1) and the
two MitoCarta workbooks, re-pinned on 2026-11-27
to the files the Broad serves (section 8); the tables below give each value shortened, and the
file gives it in full. From the repository root:

```
shasum -a 256 -c --ignore-missing data/checksums.txt
```

`run_all.R` runs the same check (`data/fetch_external.R --verify`) before anything else. The
two METABRIC files are listed but absent unless you hold access to them, which is why
`--ignore-missing` is needed.

What left this folder during the consolidation: step 5 (phase C) removed seven checkpoints
that no script read any longer and four downloads (`docs/build/prune_notes.md`); step 6a
removed the MC3 mutation file, the frozen copy of the G2 result (`scripts/fig4g.R` now reads
it as `R/v05_gate_cnv_cooccurrence.R` writes it), six entry points no script read and the ten
checkpoints shipped only for a reader to check intermediate values
(`docs/build/tidy_notes.md`); the final pass (2026-11-27) took the full CollecTRI table out of
the downloads, its 891 MYC rows being committed in its place (section 2), removed
`genesets_from_library/gray_chea_mito_tf_shortlist.csv`, a library file no script read, and,
in its second part, removed the 15 RCDdb cell-death modality lists and 15 of the 16 signatures
of the MYC compendium, whose scores no script read (section 2).

Paths under `data/` keep the folder names of the source repositories, so the transplanted
scripts read them unchanged. Downloads keep their source folder names under `data/external/`
(the source repositories had them under `data/raw/`).

**Licence lines.** Each file below has one. A committed file is redistributed by this
repository, so its terms matter here; a download is fetched by each reader from its source,
under that source's terms, and is never redistributed. "Not checked" means its terms were not
read in this consolidation.

---

## 1. Entry points, mouse

| file | what | source | read by | SHA-256 | licence |
|---|---|---|---|---|---|
| `FULL.DAT.csv` | gene-level count matrix, 24 mice (purified mammary epithelial cells, 6 and 12 weeks, MYC+ and WT) | `myc_mouse` `data/`, not tracked there (its `data/README.md`: a shared Drive folder); the reads go to GEO (Data availability) | `R/m01` | `ff40223a…1005` | the authors' data, released by them under CC BY 4.0 |
| `coldata.csv` | sample table for `FULL.DAT.csv` (age, genotype) | `myc_mouse` `data/`, tracked | `R/m01` | `87badeb6…e542` | the authors' data: the sample table of `FULL.DAT.csv`, released with it under CC BY 4.0 |
| `orthotopic_series/salmon.merged.gene_counts.tsv` | salmon merged gene counts (nf-core naming), 78,334 genes x the 49 orthotopic tumours analysed, seven groups of seven (EV, BclxL, Pgc1a_BclxL, NTEV, NTPgc1a, KOEV, KOPgc1a), the 49 GEO is to hold; Fig. 3g right, 3h right, 3i and ED5d | copied 2026-09-07 from the author's data folder with 67 tumours (MD5 `fba3f8fb41de4d4a2c2b76091f933c69`, its README; SHA-256 `c88ead43…8b3b`); cut on 2026-11-27 to the 49 columns `R/m52` keeps, every value as written, leaving out 18 tumours of three series no script uses (MYAZ, BoMY, FaMY, six each). Every output of the scripts that read it is unchanged (`docs/build/tidy_notes.md`). No sample table ships with it: `R/m52` builds one from the column names | `R/m52`, `m57`, `m58`; `scripts/fig3h_right.R` | `a27a849c…7aeb` | the authors' data, released by them under CC BY 4.0 |
| `genesets_from_library/` (11 files) | nine category GMTs (`by_category/`), the master GMT `mammary_mito_myc_metab_v1_mouse.gmt`, `provenance_table.csv` | `mammary_geneset_library` tag `v1.0`, commit `cbd8f16d2b0f95c5d4e86bed6aa112e42538a34b`, snapshot 2026-07-02; cited as `mammary_geneset_library` v1.0.1 (https://github.com/gszabadkai/mammary_geneset_library, DOI: 10.5281/zenodo.24608994), its first public release, whose `outputs/` hold the same ten GMTs and `provenance_table.csv` (the same SHA-256, checked 2026-11-27) | category GMTs and `provenance_table.csv`: `R/m15`, `m20`; master GMT: `R/m32`, `m43`, `m54`, `m56`; `provenance_table.csv` also `scripts/edfig2b.R` | `checksums.txt` | compiled by the authors from published resources, named per set in `provenance_table.csv` (`source`): among them 127 MitoCarta3.0 pathway sets (section 8), 107 MSigDB sets, 70 sets from DoRothEA and Chung et al., and sets taken from papers. The terms are the library's (v1.0.1, `LICENSE-DATA`): the compilation and the author's own sets CC BY 4.0, every other set the terms of its source |
| `ortholog_table.rds` | Ensembl gene ID to MGI symbol table | Ensembl BioMart through `biomaRt::useMart("ensembl", dataset = "mmusculus_gene_ensembl")`, queried and cached by `myc_mouse` script 01 on 2026-02-07. **The Ensembl release was not recorded** | `R/m02a`, `m08`, `m15`, `m20`; `R/helpers/reconcile_gene_symbols.R` | `bc77d785…ec08` | Ensembl data; Ensembl's terms, not checked |
| `msigdb_hallmark_mouse.gmt` | MSigDB Hallmark, 50 sets, mapped to mouse | written here, section 5 | `R/m20` | `45eda1a1…5ec8` | MSigDB's terms, not checked |

## 2. Entry points, human

| file | what | source | read by | SHA-256 | licence |
|---|---|---|---|---|---|
| `tcga_clinical/gdc_brca_cases_2026-08-28.tsv` | TCGA-BRCA case list, 1,098 cases | GDC API `api.gdc.cancer.gov/cases`, `project_id = TCGA-BRCA`, 2026-08-28 | `R/v05` (and `v00`'s paths) | `15aa4689…d9d9` | TCGA open-access data from the GDC; the GDC's terms, not checked |
| `tcga_clinical/gdc_brca_rnaseq_aliquots_2026-08-28.tsv` | STAR-Counts aliquots and their sequencing plates, 1,231 | GDC API `api.gdc.cancer.gov/files`, 2026-08-28 | `R/v03` | `703ac03b…28ad` | as above |
| `tcga_clinical/tcga_brca_clinical_snapshot_2026-08-28.tsv` | PAM50, aneuploidy score and fraction genome altered (`brca_tcga_pan_can_atlas_2018`); receptor status (`brca_tcga`, the PanCanAtlas study has no receptor IHC) | cBioPortal API, `www.cbioportal.org/api/studies/<study>/clinical-data`, one call per attribute, 2026-08-28 | `R/v03`, `v05` | `40fd7403…c181` | TCGA data through cBioPortal; their terms, not checked |
| `genesets_from_library_human/felsher_integrative_signature.csv` | Felsher integrative MYC signature, 67 genes (61 after the MitoCarta strip): **the reference MYC activity score of Fig. 4e and 4f** (section 7) | the 67-gene signature of Sullivan et al., *Oncogene* 41:4960–4970 (2022), doi:10.1038/s41388-022-02458-9; through `mammary_geneset_library` `v1.0`, blob `193a18f5…` (the library's `data/raw/` pins the same file: Supplementary Table 8 of the paper) | `R/v04` (its `Symbol` column, all 67 rows) | `ef399ed0…2e56` | from Sullivan et al. 2022, cited (section 9). The article: "© 2022. The Author(s), under exclusive licence to Springer Nature Limited." (PubMed, as the library records it); no licence is stated for its supplement |
| `genesets_myc_human/myc_signature_genesets.gmx` | `MYC_UP.V1_UP`, 198 genes, human-native: the one signature of the MYC signature compendium whose scores a script reads, the comparator MYC score of ED6a and ED6c (MitoCarta-stripped; `R/x47`, then `x48`, `x49`) | the compendium, 16 signatures, as `mammary_geneset_library` `v1.0` holds it, path `data/raw/from_myc_mouse/` (the library's record: "Felsher MYC compendium (original human GMX)"; its `data/raw/` pins the same file, SHA-256 `2eee59bd…bcf5`); cited as `mammary_geneset_library` v1.0.1 (https://github.com/gszabadkai/mammary_geneset_library, DOI: 10.5281/zenodo.24608994). Cut on 2026-11-27 to its `MYC_UP.V1_UP` column, the header, the description cell and the 198 genes as written: `R/x02` scored all 16 signatures, and no later script read the scores of the other 15. Every output a later script reads is unchanged (`docs/build/tidy_notes.md`) | `R/x02` | `4148ebd4…848c` | `MYC_UP.V1_UP`, the MSigDB oncogenic signature of Bild et al. 2006, as the compendium of Sullivan et al. 2022 gives it; MSigDB's terms, not checked |
| `genesets_celldeath_human/cell_death_genes_consolidated.csv` | the consolidated cell-death list (human columns), from which `R/x02` builds six cell-death sets and scores them; no later script reads those scores. The 15 RCDdb modality lists that shared this folder until 2026-11-27 (`tang_modalities/`; Wang et al. 2024) were removed then: `R/x02` scored 12 of them, and no later script read the scores | `myc_mouse` commit `6a9c7dd5…` | `R/x02` | `74911f16…f026` | the consolidated list compiled by the authors |
| `msigdb_hallmark_human.gmt` | MSigDB Hallmark, 50 sets | written here, section 5 | `R/v07`, `x02` | `e3452a29…9a9b` | MSigDB's terms, not checked |
| `collectri_human/collectri_human_omnipath_myc.tsv` | the CollecTRI MYC regulon: the header and the 891 rows of the CollecTRI network whose source is MYC (`source_genesymbol == "MYC"`, the only rows `R/v04` and `R/x02` read), byte for byte as served and in its order; 886 distinct targets | CollecTRI through OmniPath, as served on 2026-08-28: `https://omnipathdb.org/interactions?resources=CollecTRI&genesymbols=yes&fields=sources,references,curation_effort&format=tsv&organisms=9606`, 64,723 interactions (SHA-256 of that TSV `d7266070…287d`; of the gzipped copy the analysis read until 2026-11-27, `42f79edb…412f`), which OmniPath no longer serves; the rows cut from that copy on 2026-11-27 | `R/v04`, `x02` | `c188497e…d475` | CollecTRI's twelve component resources, all twelve among these edges, with their licences (section 8): ExTRI, TFactS, IntAct, GOA, SIGNOR, CytReg, Pavlidis and NTNUcuration, CC BY 4.0; TRRUST, CC BY-SA 4.0; HTRIdb, LGPLv3; GEREDB, AFL 3.0; DoRothEA-A, an informal licence. The subset has no licence of its own: it is composite, as OmniPath gives CollecTRI's, each edge keeping the licences of the resources it is drawn from. Inclusion confirmed by the CollecTRI principal investigators on 24 November 2026. |

## 3. Checkpoint (`data/checkpoints/`)

`run_all.R` copies the checkpoint into `output/derived/` only when the script that would write
it does not run.

| file | written by | what it holds | SHA-256 | licence |
|---|---|---|---|---|
| `e41_metabric_ladder.rds` | `R/x41_metabric_ladder.R`, which needs METABRIC (controlled access) | `$frame`: the 1,981 patients, 26 columns: sample ID, ER status (IHC and expression), PAM50, HER2 expression call, treatment, breast-cancer-specific and overall survival (times and events), the OXPHOS, proliferation and MYC scores (raw and Blom-scored), z-scores of *MCL1* and *BCL2L1*, the buffer composite and the Menegollo forkscale values; and the model tables of the METABRIC ladder. Fig. 4i needs it when METABRIC is absent | `0e991ab6…81a8` | derived from METABRIC under its terms of access, read on 2026-11-13: derived data may be public (plan v4.5, decision 7). The frame also carries per-patient clinical and survival variables as METABRIC gives them, not only derived scores. The table ships. Confirmed by the METABRIC principal investigators on 24 November 2026. |

## 4. Downloads (`data/external/`, not committed)

`data/fetch_external.R` downloads the open files below and verifies every file present against
`data/checksums.txt`. Where a file cannot be fetched by URL (METABRIC) it says what to do.
Every licence line of this table is the same unless it says otherwise: fetched by each
reader from the source, under the source's terms (not checked), and never redistributed here.

| file under `data/external/` | source | retrieved | read by | SHA-256 | licence |
|---|---|---|---|---|---|
| `Mouse.MitoCarta3.0.xls` | Broad Institute MitoCarta3.0, https://sites.broadinstitute.org/files/mitocarta/files/documents/mouse.mitocarta3.0.xls (sheets 4 and 2); 11,000,832 bytes | 2026-11-27; the analysis was built with an archived copy of 2026-02-20, the same in every cell (section 8) | `R/m08`, `m52`; `R/helpers/reconcile_gene_symbols.R` | `07a366b9…be03` | section 8 |
| `mitocarta_human/Human.MitoCarta3.0.xls` | Broad Institute MitoCarta3.0, https://sites.broadinstitute.org/files/mitocarta/files/documents/human.mitocarta3.0.xls; MD5 `664be479d71ddf25762313f3bacf0ad6`, 10,196,992 bytes | 2026-11-27; the analysis was built with the copy of 2026-08-28, the same in every cell (section 8) | `R/v04`, `v07`, `v13`, `v16`, `x02`, `x39`; `scripts/supp_table4_coverage.R` (v07, v13, x39 and the table script through `R/helpers/symbol_map.R`) | `ac297e10…dcd` | section 8 |
| `tcga_expression_xena/TCGA-BRCA.star_counts.tsv.gz` | UCSC Xena GDC hub, https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-BRCA.star_counts.tsv.gz (GDC STAR counts, GENCODE v36, log2(count + 1)) | 2026-08-28 | `R/v01` | `058d7912…daa4` | |
| `tcga_brca_expression/GDCdata/…/00469928-b243-4cae-acd7-134508e99ceb/2f51534b-….augmented_star_gene_counts.tsv` | GDC, https://api.gdc.cancer.gov/data/00469928-b243-4cae-acd7-134508e99ceb; one per-file STAR count, for the GENCODE v36 annotation (Xena's probe map is v22) | 2026-08-28 | `R/v01` | `1ce5761f…911a` | |
| `tcga_pancanatlas/TCGA_mastercalls.abs_tables_JSedit.fixed.txt` | GDC `4f277128-f793-4354-a13d-30cc7fe9f6b5` (ABSOLUTE purity) | 2026-08-28 | `R/v02` | `f430a975…63cd` | |
| `tcga_pancanatlas/TCGA_all_leuk_estimate.masked.20170107.tsv` | GDC `6f75c9d7-5134-4ed1-b8f3-72856c98a4e8` (leukocyte fraction) | 2026-08-28 | `R/v02` | `5a8268ca…82d9` | |
| `gistic_tcga_brca/ISAR_GISTIC.all_thresholded.by_genes.txt.gz` | GDC `a9dae2ab-9462-4f9a-9730-5bad520ab2d7` (ISAR-corrected GISTIC2, PanCanAtlas; 24,203 genes x 9,991 samples) | 2026-08-28 | `R/v03`, `v05` | `bbd82167…0331` | |
| `scanb/GSE202203_RawCounts_gene_3207.tsv.gz` | GEO GSE202203 (SCAN-B), https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202203/suppl/ | 2026-08-31 | `R/v16` | `db38c17f…3709` | |
| `scanb/GSE202203-GPL11154_series_matrix.txt.gz`, `GSE202203-GPL18573_series_matrix.txt.gz` | GEO GSE202203, `…/matrix/` | 2026-08-31 | `R/v16` | `59613566…1350`, `762b437c…2079` | |
| `neoadjuvant/GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz`, `GSE194040-GPL20078_series_matrix.txt.gz`, `GSE194040-GPL30493_series_matrix.txt.gz` | GEO GSE194040 (I-SPY2-990), https://ftp.ncbi.nlm.nih.gov/geo/ | 2026-08-30 | `R/v12` | `9d8d1d35…72c4`, `8a7e5d56…2a98`, `20aa7bd2…cb19` | |
| `neoadjuvant/GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt.gz`, `GSE164458_series_matrix.txt.gz` | GEO GSE164458 (BrighTNess) | 2026-08-30 | `R/v12` | `7209cd0e…d9e8`, `8e80fd0c…7d24` | |
| `neoadjuvant/GSE25066_series_matrix.txt.gz`, `GPL96.annot.gz` | GEO GSE25066 (Hatzis) and the GPL96 annotation | 2026-08-30 | `R/v12` | `beef319f…60fb`, `88e0b223…51c4` | |
| `menegollo_biclusters/METABRIC_DATA.RData` | METABRIC, Synapse `syn1757063` (collection `syn1688369`), **controlled access**; the author's copy, md5 `1d1069ef983b6609e5c9037d1f584a2d`, 331,447,619 bytes | copied 2026-10-02 | `R/x41` (full route only) | `66d6fd3a…9d32` | the METABRIC terms of access; never redistributed |
| `menegollo_biclusters/METABRIC_starting_data_final_corr_groups.Rdata` | the compile output of Menegollo et al. 2024 (`all.clinical.df`: sample IDs and `MB{1,2,3}.forkscale`), from the author's Drive (`…/Data compilation/`; a different file of the same name in `…/Data visualisation/` is not this one); md5 `6b64b2b396ec4d6af6ad506501db5fa0` | file dated 2024-02-26 | `R/x41`, which asserts it | `eda1321b…8a69` | derived from METABRIC, from the authors of Menegollo et al.; never redistributed |

## 5. MSigDB Hallmark GMTs

Written once, on 2026-11-14, from the installed packages:

- `msigdbr` **26.1.0**, MSigDB release **2026.1.Hs** (`db_version` of every row), from
  msigdbr's cached release archive `msigdb.2026.1.zip` (md5
  `512ba99c6827141a9d471972b812d4ac`);
- mouse sets: the human Hallmark sets mapped to mouse orthologs by msigdbr
  (`db_species = "HS"`, `babelgene` 22.9), as the mouse scripts received them;
- 50 sets each; 4,384 human and 4,393 mouse symbols.

```r
write_gmt <- function(df, path) {
  sets <- split(df, df$gs_name)
  writeLines(vapply(names(sets), function(s) {
    d <- sets[[s]]
    desc <- if (nzchar(d$gs_url[1])) d$gs_url[1] else d$gs_description[1]
    paste(c(s, desc, unique(d$gene_symbol)), collapse = "\t")
  }, character(1)), path)
}
write_gmt(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
          "data/msigdb_hallmark_human.gmt")
write_gmt(msigdbr::msigdbr(species = "Mus musculus", collection = "H"),
          "data/msigdb_hallmark_mouse.gmt")
```

Since step 5 the scripts read these files instead of calling `msigdbr()` at run time: the
mouse GMT `R/m20`, the human GMT `R/v07` and `R/x02`. `msigdbr` is not in `renv.lock` and is
not needed to run the code. The original analysis read the Hallmark sets through `msigdbr`:
the human side from release 2026.1.Hs, the mouse side from an earlier release, whose archived
gene-set list differs from 2026.1.Hs in two sets that no panel draws (BILE_ACID_METABOLISM, 7
of 112 genes; MITOTIC_SPINDLE, 12 of 199; `docs/gate.md`).

## 6. Not shipped, regenerated

- `tcga_brca_vst.rds`, `tcga_brca_linear.rds` (`R/v01`), `scanb_vst.rds`, `scanb_linear.rds`
  (`R/v16`) and `neoadjuvant_cohorts.rds` (`R/v12`), 76 to 228 MB each, rebuilt from the
  downloads.
- No caches: the scripts rebuild from the downloads on every run.

---

## 7. The human cohorts and catalogues

From the human datasets audit of 2026-11-11, for what this repository reads; the audit has the
records behind each line and the datasets the paper does not draw.

**Correction to the audit.** Its sections 1 and 4 name `MYC_UP.V1_UP` as the reference MYC
activity score of Fig. 4f and 4g (since 2026-11-27 lettered 4e and 4f). That is wrong. **The
reference MYC activity score is the Felsher integrative signature with the MitoCarta genes
removed (`M_a`, `FELSHER__MITOSTRIP`)**: `R/helpers/x00_setup_packages.R` sets `MYC_REF` to
it, `R/x47` and `R/x49` take `M_a` as the primary and reference estimator, `scripts/fig4e.R`
draws the `M_a` models (`EST_REF`) and `scripts/fig4f.R` the `M_a` partial regressions.
`MYC_UP.V1_UP` is one of the MYC estimators compared in ED6a and ED6c.

| cohort | what is used | n | Fig. |
|---|---|---|---|
| TCGA-BRCA | GDC STAR counts (GENCODE v36) through the UCSC Xena GDC hub, 60,660 genes x 1,226 samples, `log2(count + 1)`; counts recovered as `round(2^x − 1)`; five `-01A` columns that Xena averaged over replicate aliquots dropped for the patient's clean `-01B`/`-01C`; primary tumours (`-01`) only | 1,095 primary tumours; **938** complete on PAM50, purity and leukocyte fraction | 4e, 4f, ED6 |
| TCGA-BRCA annotation | PAM50 (PanCanAtlas call), ABSOLUTE purity and leukocyte fraction (PanImmune), the covariates of 4e and 4f; aneuploidy score and fraction genome altered, the covariates of 4g; receptor status from the legacy study | 938 (4e, 4f); 1,043 (4g) | 4e, 4f, 4g |
| TCGA-BRCA copy number | ISAR-corrected GISTIC2 thresholded calls (PanCanAtlas); membership by the GDC case list, `-01` only, one column per patient | **1,043** | 4g |
| SCAN-B, GSE202203 | raw counts (GRCh38; HISAT2 2.1.0; StringTie 1.3.3b `-e`; protein-coding only), StringTie estimates **rounded**; 19 of 89 OXPHOS-subunit symbols are 2014 names, harmonised through MitoCarta's `Synonyms`; survival, treatment and ESR fields dropped on load; no purity or leukocyte estimate, so subtype-only models. Not GSE96058 (FPKM, logged) | 3,207; **3,143** with a PAM50 call | 4e, 4f, ED6 |
| I-SPY2-990, GSE194040 | Agilent arrays (GPL20078, GPL30493), gene-level log2, **ComBat-adjusted as deposited**; symbols harmonised through MitoCarta's `Synonyms` against the matrix (since 2026-11-26), OXPHOS subunits 88 of 89 scored (Supplementary Table 4) | **988** (319 pCR) | 4h, ED6a |
| BrighTNess, GSE164458 | RNA-seq (GPL21290), deposited log2; all TNBC; symbols harmonised likewise, OXPHOS subunits 88 of 89 scored (COX8C is 0 in every sample, so GSVA drops it) | **482** (236 pCR) | 4h, ED6a |
| Hatzis, GSE25066 | HG-U133A (GPL96), the normalised table in the series matrix; probes with exactly one gene symbol kept, the highest-mean probe per gene; 508 → 470 complete → 465 without the five HER2-positive; **BBC3 absent** (its one probe maps to several genes); symbols harmonised likewise, OXPHOS subunits 74 of 89 scored | **465** (93 pCR) | 4h, ED6a |
| METABRIC | `METABRIC_DATA.RData`: `METABRIC.data`, 23,043 genes, log2, per-gene median-centred, and the clinical tables; array data, so GSVA only (no mitoPPS); OXPHOS subunits 69 of 89, proliferation set 293 of 318; **BBC3 absent**; endpoint breast-cancer-specific death | 1,981 (623 events); ER-positive (IHC) 1,505 (431), ER-positive (`ER.Expr`) 1,512 (432), ER-negative (IHC) 435 (183) | 4i |

No neoadjuvant cohort supports mitoPPS: all three are deposited on a log scale, so they are
scored by GSVA only. GSE25066's four published predictors are not used as covariates, being
derived from the same expression matrix.

| catalogue | version and pin | used for |
|---|---|---|
| Human MitoCarta3.0 | `Human.MitoCarta3.0.xls`, the Broad's file, MD5 `664be479…` (section 4); the analysis was built with the copy of 2026-08-28, MD5 `3c0bd24e…`, the same in every cell (section 8) | OXPHOS subunits (89 scored after the mtDNA strip), the mitochondrial arms, mitoPPS, symbol harmonisation, the MitoCarta strip of every MYC set |
| CollecTRI, human | OmniPath, `organisms=9606`, 2026-08-28; 64,723 interactions, 891 with MYC as the source, committed (section 2) | the MYC regulon: the estimator `M_b` (`decoupleR::run_ulm`, mode of regulation +1 if `is_stimulation`, else −1, `minsize = 5`) |
| MSigDB | 2026.1.Hs, from the GMT (section 5) | Hallmark E2F and G2M: the proliferation score (`PROLIF_STD`, 327 genes; `PROLIF_DISJOINT`, 318, without the Felsher genes); `HALLMARK_MYC_TARGETS_V1`, an estimator |
| Felsher integrative MYC signature (Sullivan et al. 2022) | section 2 | **the reference MYC estimator `M_a`** (GSVA), MitoCarta-stripped |
| `MYC_UP.V1_UP` (Bild et al. 2006), the one signature kept from the MYC signature compendium | section 2 | a comparator MYC estimator (`clean`), compared in ED6a and ED6c with the reference, the Hallmark MYC targets and the CollecTRI regulon |
| Cell-death sets, from the consolidated list | section 2 | scored by `R/x02`; no later script reads the scores |

Every MYC set has a MitoCarta-stripped variant (`__MITOSTRIP`); the strip set is every symbol
of Human MitoCarta3.0's sheet 2, alias-harmonised.

---

## 8. Licences of OmniPath, CollecTRI and MitoCarta

Read on 2026-11-17. The questions (`docs/consolidation/STEP6_RUN.md`, 6a.3): whether the
CollecTRI table may be committed as data, with attribution, or only the MYC subset the
scripts read; whether the MitoCarta workbooks stay downloads (the manifest's position) or may
be committed. Both were decided on 2026-11-27 (below).

### OmniPath

- https://omnipathdb.org/, "Frequently asked questions", "I am a company, can I use
  OmniPath?": "The data redistributed by the OmniPath web service doesn't have a license,
  each original resource carries over its license." and "You can use the license =
  "commercial" parameter in the web service queries and in the R and Python clients. This
  way you get only the records which allow commercial use."
- https://omnipathdb.org/info, on how the licences were collected: "Where we could not find
  anything about licensing, we assumed no license." and "Unfortunately due to todays
  restrictive copyright legislations, users don't have the freedom to use, modify and
  redistribute the data without a license explicitely granting these to them." Its entry for
  CollecTRI: License "Constituting databases carry their own licenses (Composite)", webpage
  https://github.com/saezlab/CollecTRI.

What it permits: OmniPath grants nothing itself. Each record carries the licences of the
resources behind it, and the query that made the file (`resources=CollecTRI`, no `license`
parameter) did not restrict them.

### CollecTRI

- https://github.com/saezlab/CollecTRI, README, "License": "The CollecTRI-derived regulons are
  freely available." and "The original licenses of all resources included in CollecTRI can be
  found here", linking to
  https://github.com/saezlab/pypath/blob/master/pypath/resources/data/resources.json. The
  repository's own licence (its code) is GPL-3.0.
- That file, entry `CollecTRI`: `"license": "Composite"`, `"components"`: ExTRI, TFactS,
  HTRIdb, IntAct, GOA, TRRUST, SIGNOR, CytReg, GEREDB, Pavlidis, DoRothEA_A, NTNUcuration. Their
  `license` fields: **CC BY 4.0** (ExTRI, TFactS, IntAct, GOA, SIGNOR, CytReg, Pavlidis,
  NTNUcuration), **CC BY-SA 4.0** (TRRUST), **LGPLv3** (HTRIdb), **AFL 3.0** (GEREDB),
  **Informal** (DoRothEA-A; on https://omnipathdb.org/info "Informal license (Informal)",
  linked to GNU's description of informal licences, which could not be read: the server
  refused the request, HTTP 429).

In the file the analysis used, the 891 MYC edges (the only rows `R/v04` and `R/x02` read)
draw on all twelve components, counted from the CollecTRI entries of the `sources` column:
ExTRI 562 edges, DoRothEA-A 379, HTRIdb 359, TFactS 333, GEREDB 104, TRRUST 98, NTNUcuration
96, SIGNOR 54, Pavlidis 26, IntAct 9, GOA 6, CytReg 1. 302 edges rest on one component, 589
on two or more. No edge rests on DoRothEA-A alone; four rest on TRRUST alone.

What they permit: CC BY 4.0 allows copying, redistribution and adaptation for any purpose,
with attribution; CC BY-SA 4.0 the same, with adaptations under the same licence; LGPLv3 and
AFL 3.0 allow redistribution with their licence texts and notices. An informal licence states
no terms, so it grants redistribution no more clearly than no licence at all, which OmniPath
reads as no permission (above). So the whole table and the MYC subset carry the same mix:
eleven of the twelve components allow redistribution with attribution (share-alike for
TRRUST's records), and DoRothEA-A does not say.

**Decided on 2026-11-27: the MYC subset is committed**,
`data/collectri_human/collectri_human_omnipath_myc.tsv` (section 2): the header and the 891 MYC
rows of the table, byte for byte and in their order (checked line by line against the table, by
another route than the one that cut them). `R/v04` and `R/x02` read it in place of the table
(`PATH_COLLECTRI` in `R/helpers/v00_setup_packages.R` and `x00_setup_packages.R`), and each
builds from it what it built from the table, `identical()`: V04's 886 targets, X02's network of
886 edges (810 stimulating). The table is no longer fetched, pinned or supplied to the
workflow. The subset has no licence of its own: as OmniPath gives CollecTRI's, it is composite,
each edge keeping the licences of the resources it is drawn from (above). Inclusion confirmed by
the CollecTRI principal investigators on 24 November 2026.

### MitoCarta

- https://www.broadinstitute.org/mitocarta: no licence, terms of use or permitted-use text;
  the footer "© Broad Institute 2026", for the website; header and footer link only to a
  privacy policy. The page lists the downloads:
  https://sites.broadinstitute.org/files/mitocarta/files/documents/human.mitocarta3.0.xls and
  https://sites.broadinstitute.org/files/mitocarta/files/documents/mouse.mitocarta3.0.xls
  (whether they match `checksums.txt` was not tested then: no downloads in that session; tested
  on 2026-11-27, below).
- https://sites.broadinstitute.org/mitocarta/human-mitocarta30: "When using this data, please
  cite:" Rath et al., *Nucleic Acids Res* (PMID 33174596). No licence or terms in the part of
  the page that could be read.
- The paper: PubMed records "© The Author(s) 2020. Published by Oxford University Press on
  behalf of Nucleic Acids Research." and no licence type.

What they permit: use, with the citation asked for; nothing grants redistribution of the
workbooks. **Decided on 2026-11-27: the workbooks stay downloads**, which
`data/fetch_external.R` fetches from the two URLs above. The MitoCarta-derived gene sets of the
library (127 sets in `genesets_from_library/`) stay committed with the library's other files
(section 1), under the manifest's rule that "the derived mapping ships in place of the
workbook".

**The check of 2026-11-27.** Both workbooks were downloaded from the URLs above (01:18 UTC; the
server's Last-Modified, 8 October 2026) and compared with the copies the analysis was built
with, which were in `data/external/` until then. They differ in their bytes and in size (mouse
11,000,832 bytes against 10,983,424, human 10,196,992 against 10,179,584; the document
properties give the same author and the same last save as the copies', mouse 11 January 2022,
human 20 March 2023), and not in what they hold:

- the same four sheets in the same order (`Description`; `A`, `B` and `C`: MitoCarta3.0, All
  Genes, MitoPathways);
- every cell of every sheet the same as text (readxl, `col_types = "text"`, whitespace kept):
  mouse 1,045,674 cells, 567,539 of them not empty, human 979,220 and 534,410; none differs;
- every cell the same in type and value (`col_types = "list"`), and every sheet as the scripts
  read it (`readxl::read_xls(path, sheet = k)`) `identical()`.

`data/checksums.txt` now pins the downloaded files, and `data/fetch_external.R` fetches them
(tested from an empty slot: both fetched, byte-identical to the files compared, and verified).
The run from empty of 2026-11-27 read the downloaded workbooks, and every output is identical
to the run before (`docs/build/tidy_notes.md`, last section).
The copies the analysis was built with: mouse SHA-256
`8415a7d0d24b291354aa0072d7c7a6df875114f63781702723ef259a71e6042b` (also
`docs/consolidation/entry_points_sha256.txt`), human SHA-256
`da0c80f7e5c8590915de73a38a37c24f560f2533a20d400c2e8dd2d891e3b260`, MD5
`3c0bd24e362238216e142bc708e41286`. The mouse workbook's new value,
`07a366b941d0a1e79edd96635bf8377ef83fb09e49a666bf0ced6e4f080fbe03`, is the one the public
release of the gene-set library pins for its copy of the same file
(`mammary_geneset_library` v1.0.1, `data/raw/SHA256SUMS`).

---

## 9. Citations

- TCGA-BRCA: Cancer Genome Atlas Network, *Nature* 2012;490:61, PMID 23000897.
- ABSOLUTE: Carter 2012, *Nat Biotechnol* 30:413, PMID 22544022. Leukocyte fraction:
  Thorsson 2018, *Immunity* 48:812, PMID 29628290. ISAR GISTIC: Taylor 2018, *Cancer Cell*
  33:676, PMID 29622463. PAM50: Hoadley 2018, *Cell* 173:291, PMID 29625048.
- SCAN-B GSE202203: Dalal 2022, *Sci Rep*, PMID 35304506.
- GSE194040: Wolf 2022, *Cancer Cell*, PMID 35623341. GSE164458: Loibl 2018,
  *Lancet Oncol* 19:497, PMID 29501363; Metzger-Filho 2021, *NPJ Breast Cancer* 7:142,
  PMID 34764307. GSE25066: Hatzis 2011, *JAMA* 305:1873, PMID 21558518.
- METABRIC: Curtis 2012, *Nature* 486:346, PMID 22522925; Pereira 2016, *Nat Commun*
  7:11479, PMID 27161491. Menegollo 2024, *Cancer Res*, PMID 38924467.
- MitoCarta3.0: Rath 2021, *Nucleic Acids Res* 49:D1541, PMID 33174596.
- CollecTRI: Müller-Dott 2023, *Nucleic Acids Res*, PMID 37843125.
- The reference MYC signature (Felsher integrative, 67 genes) and the MYC signature compendium
  `MYC_UP.V1_UP` was taken from: Sullivan et al. 2022, *Oncogene* 41:4960–4970,
  doi:10.1038/s41388-022-02458-9.
- `MYC_UP.V1_UP`: Bild et al. 2006, *Nature* 439:353–357, doi:10.1038/nature04296 (MSigDB
  oncogenic signatures).
- The gene-set library: `mammary_geneset_library` v1.0.1,
  https://github.com/gszabadkai/mammary_geneset_library, DOI: 10.5281/zenodo.24608994.
