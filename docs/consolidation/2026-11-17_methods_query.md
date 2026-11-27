# Methods query: answers from the shipped code and the frozen sources

| | |
|---|---|
| Date | 2026-11-17 |
| Repository state | `9a449ce` (step 6a closed), working tree clean |
| Sources read | this repository; the frozen clones under `~/work/myc_consolidation/src/` and the archive beside them |
| How | read only: no analysis script run, nothing edited. One read-only R call listed the column names of `data/checkpoints/e41_metabric_ladder.rds` |

Every answer gives the value, then the file and line it was read from. "Not recorded" means
nothing on disk records it; nothing has been inferred. Repository paths are relative to
`~/code/myc_oxphos_paper`; `src/…` means `~/work/myc_consolidation/src/…`.

Noted 2026-11-27, after the final pass, part 1 (`docs/build/tidy_notes.md`, last section): the
answers stand as given on 2026-11-17, with the panel letters of that day (Fig. 4f to 4j, now 4e
to 4i: `docs/panels.md`, v5). Where an answer has since changed, a note in square brackets says
so (sections 1, 7 and 13).

---

## A. Reads to counts

### 1. MEC dataset (`FULL.DAT.csv`)

*Asked: pipeline and version, STAR and RSEM versions, genome build and annotation release;
whether the matrix holds RSEM expected counts; how non-integers were handled before
`DESeqDataSetFromMatrix`.*

- Pipeline, its version, STAR and RSEM versions, genome build and annotation release:
  **not recorded**. The source data README says only that the file is on a shared Drive
  (`src/myc_mouse/data/README.md:17-19`).
- RSEM expected counts: **not recorded as such**. The header is `gene_id,transcript_id(s)`
  (`data/FULL.DAT.csv:1`). The source repo calls the counts "RSEM/tximport-style" because of
  that header (`src/myc_mouse/scripts/29_attenuation_decomposition.R:55`;
  `src/myc_mouse/docs/deconvolution_subproject_plan.md:80`).
- The file holds non-integer values, e.g. 1179.06 (`data/FULL.DAT.csv:5`).
- Handling: `round()`, then integer storage, then `DESeqDataSetFromMatrix`
  (`R/m01_load_data.R:13-18, 21-23`). Genes are kept if they have ≥10 counts in ≥4 samples
  (`R/m01_load_data.R:25-26`).

### 2. Orthotopic dataset (`salmon.merged.gene_counts.tsv`)

*Asked: what produced it (pipeline, version, aligner, annotation); how many samples and groups;
which 49 are analysed; the arms with n per arm; the control matched to each arm in the
mitoPPS contrasts.*

- What produced it: salmon merged gene-level estimated counts, non-integer, with the file named
  in nf-core's convention (`src/myc_mouse/data/orthotopic_series/README.md:136-137, 155-157`).
  Pipeline version, aligner and annotation release: **not recorded**. Gene IDs are Ensembl
  ENSMUSG (`README.md:12-13`).
- Size: 78,334 genes × 67 samples in ten groups (`README.md:3, 12, 24-35`). [Since
  2026-11-27 the committed matrix holds only the 49 analysed (`data/README.md`, section 1).]
- The 49 analysed are seven groups of n = 7 (`README.md:26-32`;
  `R/m52_orthotopic_escape_series.R:8-12, 19-31`): EV, BclxL, Pgc1a_BclxL (labelled `Pgc1a` in
  the file; it carries PGC1a + Bcl-xL), NTEV, NTPgc1a, KOEV and KOPgc1a. MYAZ, FaMY and BoMY
  (n = 6 each) are excluded.
- Counts are rounded and given size factors (`m52:39-42`).
- Matched controls (`m52:75-80`):

  | arm | control |
  |---|---|
  | Pgc1a_BclxL | BclxL |
  | NTPgc1a | NTEV |
  | KOPgc1a | KOEV |
  | BclxL | EV |

---

## B. mitoPPS (shipped implementation, mouse and human)

### 3. Per-sample summary and aggregation

*Asked: how a pathway is summarised per sample; how the corrected ratios are aggregated per
pathway, and any scaling.*

- Each pathway is the **mean** of its genes' linear DESeq2-normalised counts. Mouse:
  `R/m08_mitoPPS_analysis.R:5, 155`; orthotopic: `m52:89`; human:
  `R/v07_score_mitochondrial.R:107` and `R/helpers/mitopps.R:13`.
- Correction: each pairwise ratio is divided by the mean of that ratio across all samples in
  the cohort. mitoPPS is then the arithmetic **mean** of the corrected ratios over partner
  pathways. There is **no further scaling** (`m08:195-204`; `m52:94-97`; `v07:116-123`).
- The pathway's ratio to itself is excluded in mouse (`m08:185`; `m52:97`, diagonal set to NA).
- In human, the query's own MitoCarta pathway is held out of the universe, but only for
  single-pathway arms. The fatty-acid-oxidation arm (FAO + carnitine shuttle) gets the full
  universe (`v07:127-137`).

### 4. Changes to the MitoCarta3.0 annotation

*Asked: how many mtDNA genes move and where; whether Apoptosis-PRO and Apoptosis-ANTI are in
the shipped code; anything else.*

- mtDNA genes: **13** (recorded in `src/myc_mouse/CLAUDE.md:348-350`;
  `data/genesets_from_library/provenance_table.csv:3`). Every `^mt-` gene in Sheet 4 is removed
  from every pathway and placed in one new pathway, "mtDNA-encoded OXPHOS subunits", under
  OXPHOS > OXPHOS subunits (`m08:63-87`). The same is done in the orthotopic code
  (`m52:56-58, 84-85`) and in human (`^MT-` from Sheet 2, `v07:36-39`). The code itself does
  not print the count.
- **Apoptosis-PRO (25 genes) and Apoptosis-ANTI (9 genes) are in the shipped mouse code**
  (`m08:89-127`). They are added as two extra pathways under Apoptosis; their genes stay in
  Apoptosis too. They are **not** in the orthotopic (`m52`) or human (`v07`) code.
- Also:
  - MitoCarta symbols are updated to current symbols (`m08:137-140`).
  - Ensembl IDs are mapped to symbols through the ortholog table; for duplicate symbols the
    highest-mean row is kept (`m08:9-18, 129-135`).
  - A pathway needs ≥3 genes (`m08:152-153`).
  - Human symbols are remapped through the Sheet 3 synonyms (`R/helpers/symbol_map.R:2-31`,
    moved there from v07 on 2026-11-26; `v07:71-78`). Since then the neoadjuvant scores use
    the same map, built against each cohort's matrix (`v13:38-39`, `x39:65-66`); the genes
    scored per cohort and set are `source_data/supp_table4_coverage.csv`.

### 5. The 143 nuclear MitoPathways

*Asked: what defines them; which are dropped, by what rule.*

- Script 08 scores **144** pathways (`src/myc_mouse/paper/analysis_record.qmd:575`).
- Rule chain:
  - pathways with fewer than 3 genes among expressed symbols are dropped (`m08:152-153, 165`);
  - pathways missing from the hierarchy map, or with an NA set-mean LFC or mitoPPS difference,
    are dropped (`R/m40_background_vs_myc_decomposition.R:20, 47`);
  - the panel scripts drop the mtDNA pathway, `ruler[!ruler$is_mtdna, ]`
    (`scripts/fig1d.R:73`; `edfig2d.R:6`; `fig1f.R:107`; `edfig2e.R:5`; `edfig2f.R:11`;
    `edfig2g.R:11`).
- **The 143 include Apoptosis-PRO and Apoptosis-ANTI** and pathways from all three hierarchy
  levels (`source_data/edfig2d.csv`; e.g. row 2 is the top-level "Mitochondrial central
  dogma").
- Which MitoCarta pathways are dropped: **not recorded**.

### 6. The mitoPPS group difference

*Asked: means, medians or a log ratio.*

- Difference of **group means** of per-mouse mitoPPS, `mean(b) − mean(a)` (`m08:247-249`). It
  is tested by Welch's t-test (`t.test` default, `m08:237`) with BH adjustment within each
  contrast (`m08:254`). Script 40 copies it (`m40:31, 42-43`).
- The orthotopic contrasts use a **difference of medians** instead (`m52:70`).
- No log ratio is used anywhere.

---

## C. Gene sets and set scores

### 7. Library v1.0

*Asked: the nine categories with set counts from `provenance_table.csv`; the source of each;
how human sets were mapped to mouse; the rules that yield the 816 sets of ED1c and the 885 of
ED2c.*

Category counts and sources (columns `category_primary` and `source` of
`provenance_table.csv`; counts also in `src/mammary_geneset_library/README.md:26-36`):

| Category | Sets | Source |
|---|---|---|
| MitoCarta | 127 | MitoCarta3.0 Sheet 4 + the script 08 convention |
| MYC signatures | 17 | 16 Felsher MYC compendium GMX + 1 Felsher integrative signature |
| Mammary development | 203 | MSigDB 37, Henry 36, García-Solá 31, METABRIC bicluster lists 18, Gray 15, Pal 2017 15, Giraddi 12, Chung 11, Saeki 10, Scheele 9, Pommier 6, consensus 3 |
| Metabolism | 103 | GS_metabolic 64 (pre-mapped), MSigDB 39 |
| Proliferation | 14 | MSigDB |
| TF targets | 444 | Gray ChEA-mito 218, Gray ChEA 142, DoRothEA+Chung 70, ChIP-Atlas 6, DoRothEA 6, MSigDB 2 |
| Biogenesis discrimination | 16 | set intersections |
| Apoptosis | 36 | MSigDB 15, Tang 2024 15 [RCDdb, Wang et al. 2024, `data/README.md`, section 2], `cell_death_genes_consolidated` 6 |
| Biogenesis × apoptosis | 26 | set intersections |

**Human-to-mouse mapping** depends on the source:

- Tang, METABRIC/Pommier and Gray ChEA sets go through `human_to_mouse()`. It uses the cached
  biomaRt table, keeps one2one and one2many orthologs, and expands to every mouse paralog
  (`src/mammary_geneset_library/R/03_ortholog_utilities.R:5-14, 40-46`; called at `05:164`,
  `04:190, 232`, `07:312`).
- MSigDB sets are pulled as mouse by msigdbr (`01:45-48`).
- GS_metabolic uses its file's own mouse-ortholog sheet (`04:147`).
- The CDC sets were mapped via MyGene.info + HomoloGene (`05:278`).
- The MYC compendium and Felsher sets are taken verbatim from myc_mouse, which mapped them with
  `deframe()`, one paralog per human gene (`provenance_table.csv:129-145`, notes column;
  `03:12-14`).
- The atlas sets are mouse-native (`06:25`).

**816 (ED1c):**

- 817 sets have `fgsea_eligible == TRUE` (`R/m20_fgsea_percategory.R:9, 38`).
- fgsea then applies `minSize = 10`, `maxSize = 500` against the ranked list (`m20:50, 56-57`).
  This leaves 816: 421 of the 422 eligible TF-target sets appear in `source_data/edfig1c.csv`.
- The 50 Hallmark sets are added (`m20:48`), giving 866 per contrast.

**885 (ED2c):**

- 902 sets have `method` = `gsva` or `both` (`R/m15_gsva_scoring.R:41-42`); the selection uses
  `method`, not `gsva_eligible`.
- GSVA is run with `minSize = 5` (`m15:50-58`).
- Sets are then kept if they have ≥5 genes in the row-z-scored VST matrix and complete GSVA
  scores (`scripts/edfig2c.R:13-19`; `R/m37_pathway_loading_and_technical_resolution.R:24-35`).
  The 885 is the gate's quoted value.

### 8. GSVA in the mouse panels

*Asked: whether GSVA scores feed any drawn value in 1g or ED2c, or only the mean z-scored VST
expression.*

- **No drawn value in 1g or ED2c is a GSVA score.**
- 1g draws per-gene z-scores of VST expression, averaged per group
  (`scripts/fig1g.R:10, 19-20`).
- ED2c draws a PCA of per-set mean z-scored VST expression (`edfig2c.R:13-25`). GSVA only
  decides which sets enter, through `complete.cases(M_gsva)` (`edfig2c.R:17-18`).

---

## D. Resampling and tests

### 9. Matched random sets (scripts 43, 54, 56 as shipped)

*Asked: how the 20 bins are built and over which gene universe; whether draws exclude the
set's own genes; with or without replacement; the empirical P formula.*

- Bins: 20 equal-count bins of `rank(baseMean, ties = "first")` (`m43:54-57`; `m54:66-68`;
  `m56:26-28`).
- Universe: genes in the DESeq2 results (after m01's filter) with finite, positive `baseMean`
  and a finite WT 12W-vs-6W LFC.
- The set's own genes are **not excluded** from the draws: draws come from the whole bin.
- Draws are **with replacement**, one per set gene from that gene's bin (`m43:58-63`;
  `m54:69-74`; `m56:29-34`).
- P: `percentile = 100·mean(null < obs)` (`m54:86-88`; `m56:44-46`). "Beyond" means ≤2.5 or
  ≥97.5 (`m56:54-56`). Script 43's paired null uses `p_emp_lower = mean(null ≤ obs)`
  (`m43:76-77`). No +1 correction anywhere.
- Seeds: 1, 54 and 56 (`m43:67`; `m54:76`; `m56:51`).

### 10. Attenuation statistic (scripts 44, 55)

*Asked: which standard error is the denominator of z; the empirical P formula; n genes in the
fit and in the reference set.*

- Denominator of z: `sqrt(se12² + rate²·se6²)`, using the unshrunken DESeq2 `lfcSE` at 12W and
  6W; the rate is treated as fixed (`m55:38-39`; `m44:33`).
- Empirical P: `mean(|z_ref| ≥ |z|)` over the responsive reference (`m55:52, 58`). The bands
  are the 95th and 99th percentiles of |z| (`m55:45-46`).
- Fit: **2,648** genes (|LFC6| ≥ 0.2, baseMean ≥ 20, finite LFC12, IHW padj < 0.1;
  `m44:25-28`). Rate = 0.4872.
- Reference: **8,774** genes (`m55:25, 41`). Both counts are quoted values in
  `docs/gate_step6/quoted_values.csv`.

### 11. Fig. 1i (scripts 48, 54)

*Asked: the marker genes of the epithelial and immune composites; any pseudocount in log2
normalised counts; the permutation P formula.*

- Epithelial markers: Epcam, Krt8, Krt18, Krt5, Krt14, Cdh1, Krt17. Immune markers: Ptprc,
  Cd52, Cd3e, Lyz2, Cd74, H2-Aa, Itgam, Ms4a1 (`R/m48_gate_model_mouse_verification.R:25-26`).
- Each composite is the mean of per-gene z-scores of **log2(normalised count + 1)**
  (`m48:7-8, 17-22`).
- Permutation: the OXPHOS score is shuffled within each age, 5,000 times, under
  `y ~ m*a + epi + imm`. P = `mean(null ≥ obs)`, one-sided, no +1 (`m54:112-124`).

### 12. Bootstraps

*Asked: what script 52's `boot_diff` resamples; the interval type and the resampling unit in
E47 and E48.*

- Script 52's `boot_diff` resamples each arm's per-tumour OXPHOS mitoPPS values
  **separately**, with replacement. It takes the difference of medians over 5,000 draws, gives
  2.5th/97.5th percentiles, and calls `set.seed(1)` at every call (`m52:60-64`).
- E47: the unit is the **tumour** (rows of the m1 design), so BCL2L1 and BBC3 are resampled
  together. Both OLS models are refitted and the difference of their OX coefficients taken;
  2,000 draws; percentile interval, `quantile` type 7 (`R/x47_mutual_adjustment.R:218-227`).
- E48: the same procedure at m3 (`R/x48_separation_and_fig4g.R:129-146`). Seed
  `20260831 + k` (`R/helpers/x00_setup_packages.R:41`).

---

## E. Human

### 13. Literature source of the Felsher integrative MYC signature

**Not recorded.** The library says only "Felsher integrative signature (myc_mouse snapshot)"
(`provenance_table.csv:145`) and "downloaded from Felsher paper"
(`src/mammary_geneset_library/gene_set_history.md:5-6`). No author, year, PMID or DOI is given.
[Recorded since 2026-11-27: Sullivan et al., *Oncogene* 41:4960–4970 (2022),
doi:10.1038/s41388-022-02458-9, its 67-gene signature (`data/README.md`, section 2).]

### 14. MitoCarta-stripped MYC sets, CollecTRI and the linear model

*Asked: which MYC sets had MitoCarta genes removed; whether CollecTRI activity used the
stripped regulon; the package and function behind the univariate linear model.*

- Every MYC set gets a `__MITOSTRIP` variant: the 16 GMX sets, Hallmark MYC V1, Felsher and the
  CollecTRI regulon (`R/x02_score_cohorts.R:39-52`).
- All four estimators used are stripped: `MYC_UP.V1_UP`, `FELSHER` (M_a),
  `HALLMARK_MYC_TARGETS_V1` and `M_b` (`x47:15-18`). M_a in V06 is also stripped
  (`R/v06_score_myc_activity.R:8`).
- The strip set is every Human MitoCarta Sheet 2 symbol, alias-harmonised
  (`R/v04_snapshot_human_genesets.R:57-58, 76-78`).
- CollecTRI activity **does** use the stripped regulon (`M_b__MITOSTRIP`).
- The univariate linear model is `decoupleR::run_ulm`, with `minsize = 5`. Mode of regulation
  is +1 if `is_stimulation`, else −1 (`x02:120-130`).

### 15. The six-gene signature score (E47 addendum 4a.7, item 5)

- Genes and signs: BBC3, BID, BIK, BAD and BCL2L1 at +1; MCL1 at −1
  (`R/x34_quadrant_configuration.R:14`).
- Each gene's log2(normalised count + 1) is z-scored across tumours within the cohort; the
  signed z-scores are averaged (`x34:40-57`); the mean is then Blom-scored (`x34:126`).
- The addendum's text is at
  `src/myc_human_exploratory/docs/2026-10-22_E47_mutual_adjustment_declaration.md:466-505`.

### 16. Blom scoring

*Asked: the input for genes (log2 of what, pseudocount); which variables are Blom-scored.*

- Gene input: log2(DESeq2 size-factor-normalised count + 1), pseudocount 1 (`x34:42`;
  `x47:65`; the linear matrices come from `R/v01_fetch_tcga_expression.R:92-95` and
  `R/v16_fetch_scanb.R:194-196`).
- Formula: `qnorm((rank − 0.375)/(n + 0.25))`, then `scale()` (`x34:103-107`).
- Blom-scored variables:
  - purity and leukocyte fraction;
  - the proliferation score (`PROLIF`);
  - the composite, the two arms and the 12 genes (`x34:115-127`);
  - OX by GSVA and by mitoPPS, and the four MYC estimators (`x47:118-121`);
  - the S5 and S7 signatures (`x47:76, 123-124`).

### 17. ED6d MYC × OXPHOS median splits

**Yes, within each cohort.** `build_state` takes medians of the vector it is given
(`R/v11_build_state_variable.R:46-47`), and x34 calls it separately on TCGA and on SCAN-B
(`x34:92-101`). The TCGA median is over tumours with a non-missing GISTIC buffer value
(`v11:42`).

### 18. GSE25066 probe collapse

GPL96 probes with exactly one gene symbol are kept (empty and `///` annotations dropped), and
for each gene the probe with the highest mean expression is used
(`R/v12_fetch_neoadjuvant_cohorts.R:221-233`).

### 19. Outcome models

*Asked: the covariates of the pCR models in each cohort and of the METABRIC Cox models; the
packages for the Cox models and the meta-analysis; the primary ER definition of Fig. 4j.*

- **pCR models:** OX plus whichever of subtype and treatment is not constant in the cohort
  (`R/x40_ladder.R:43-56, 84-95`); m1 adds proliferation (`x40:15-16`).

  | cohort | covariates (m0) | why |
  |---|---|---|
  | GSE25066 | subtype (HR+/HER2− vs TNBC) | treatment is constant (`v12:240`) |
  | GSE194040 | four HR/HER2 classes + treatment arm | `v12:178-184` |
  | GSE164458 | treatment arm | subtype is constant, all TNBC (`v12:202-204`) |

- **METABRIC Cox (Fig. 4j):**
  `Surv(bcss_time_years, bcss_event) ~ OX + PAM50 (ref LumA) + treatment (ref NONE) + PROLIF`
  (`R/x43_retrieve_proliferation_coefficient.R:44-50, 90-100`;
  `R/x41_metabric_ladder.R:72-76, 380`).
- Cox package: `survival::coxph`.
- **Meta-analysis: no package.** DerSimonian–Laird is written out in base R (`x40:69-82`;
  `x43:125-138`).
- Primary ER definition for 4j: **`ER_IHC_status`** (IHC); ER.Expr is a sensitivity row
  (`x41:71-72`; `R/x45_fig4_human_panels.R:12-16`).

### 20. MSigDB release behind the shipped Hallmark GMTs

**2026.1.Hs**, from msigdbr 26.1.0. The mouse sets are mapped by msigdbr from human
(`db_species = "HS"`, babelgene 22.9) (`data/README.md:98-105`).

---

## F. Environment and gate

### 21. From `renv.lock`

| Item | Version | Where |
|---|---|---|
| R | 4.6.1 | `renv.lock:3` |
| Bioconductor | 3.23 | `renv.lock:32` |
| DESeq2 | 1.52.0 | `:481` |
| IHW | 1.40.0 | `:956` |
| fgsea | 1.38.0 | `:3327` |
| GSVA | 2.6.15 | `:737` |
| msigdbr | **not in the lock** (dropped at step 5) | `docs/build/prune_notes.md:1626-1631` |
| survival | 3.8-9 | `:6153` |
| meta-analysis package | **none** | — |
| decoupleR | 2.17.0 | `:3000` |
| biomaRt | **not in the lock** | `prune_notes.md:1629` |
| org.Mm.eg.db | 3.23.0 | `:5037` |

This is the reproduction environment. The archived objects carry DESeq2 1.48.2
(`docs/gate_step6.md:118`).

*Updated after the session: GSVA was 2.6.2 until the seven r-universe records of
`renv.lock` were re-recorded from Bioconductor 3.23 (`docs/build/tidy_notes.md`, section
on the r-universe records); the line numbers are those of the lockfile since then.*

### 22. From `docs/gate_step6.md`

*Asked: which panels reproduce exactly; the four that moved, each with its deviation and unit;
whether all match after step 6b; the ED1c NES spread between unseeded runs; the Fig. 1i
permutation P before and after re-export.*

- 29 of 33 panels pass with no deviation (`:13`).
  - `source_data` identical to the archive in 21: 1b (ii), 1e, 1i, ED2b, ED2c, ED2f, ED2g,
    ED3b, 3g right, 3h right, 3i right, ED5d, 4f, 4g, 4h, 4i, 4j, ED6a, ED6b, ED6c, ED6d. 1i's
    source data is identical but its legend P moved, so it is counted among the four that
    moved.
  - Equal within 1e-8 in 9: 1d, 1g, 1h, ED1a, ED1b, ED2d, ED2e, ED3a, ED3c
    (`:15, 41-73`).
- The four that moved (`:83-99`):

  | panel | deviation | unit |
  |---|---|---|
  | 1f | four matched-null percentiles; worst FAO MYC+ 75.65 → 72.25 | −4.25 SD (−3.5 binomial SD) |
  | 1i | permutation P 0.0846 → 0.0814 | −0.97 SD |
  | 3i left | Bcl-xL vs EV upper interval end 0.0869 → 0.0609; NTPgc1a vs NTEV 0.1162 → 0.1155 | −1.94 SD |
  | ED1c | NES median 1.23 SD, max 15.97; 227 of 1,732 beyond 3 SD (78 against all ten reruns) | SD of the five seeded reruns |

- Whether all match after step 6b: **not recorded.** 6b has not run. Re-exporting the four
  panels from the shipped code is still an open decision
  (`docs/consolidation/STEP6_RUN.md:156-160`).
- ED1c spread: the record pools the ten reruns (five seeded, five unseeded) and gives no spread
  for the unseeded runs alone. Per-set NES SD median 0.0197 over the ten; reruns differ from one
  another by up to 0.24 NES, median 0.017. The five seeded runs alone: SD median 0.0155, max
  0.097 (`docs/gate.md:139-149`). Unseeded, fgsea also returned NA for one set in 2 of 3 runs
  (`prune_notes.md:112-114`).
- **Fig. 1i permutation P: 0.0846 before (printed 0.085), 0.0814 after (printed 0.081)**
  (`gate_step6.md:88-89`).

---

## Notes for the Methods text

- The "143 nuclear MitoPathways" include the two added apoptosis subgroups and mix hierarchy
  levels (items 4 and 5).
- The 1i model adjusts for both the epithelial and immune composites; the legend names only
  immune.
- The ED3b slope of 0.43 is fitted over eight ratios, not "all ratios"
  (`docs/2026-11-13_pipeline_summary.md:255-257`).

## Outdated statements found for the 6a docs

- `README.md` says `renv.lock` has 333 packages and that msigdbr is fetched on first use.
- `data/README.md:122-124` says no script reads the Hallmark GMTs yet and that msigdbr is
  pinned.

Since step 5 the scripts read the GMTs, and msigdbr is no longer in the lock.
