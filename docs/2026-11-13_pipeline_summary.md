# Pipeline summary: the build plan

Step 2 of the consolidation, written last, from the three inventory notes:

- `docs/inventory/2026-11-13_myc_mouse_inventory.md`
- `docs/inventory/2026-11-13_myc_human_exploratory_inventory.md`
- `docs/inventory/2026-11-13_myc_human_validation_inventory.md`

This document records what exists. Nothing in it is a recommendation.

| | |
|---|---|
| Date | 2026-11-13 |
| Manuscript read | `~/work/myc_consolidation/manuscript/2026-11-13_nat_metab_tab.md`, Doc revision modified 2026-11-13T10:59:51Z |
| Source commits | `myc_mouse` `76e832f`; `myc_human_exploratory` `2c49de2`; `myc_human_validation` `d3ac60e`; `mammary_geneset_library` `v1.0` `cbd8f16` |
| Code panels | 33: 24 `myc_mouse`, 8 `myc_human_exploratory`, 1 `myc_human_validation` |
| Status | 33 resolved, 0 ambiguous, 0 not found |
| Drawn | 28 in R, 5 in Prism (1b (ii), 3g right, 3h right *Cdkn2a*, 3i left, 3i right) |
| Distinct analysis scripts | **48**: 22 `myc_mouse`, 13 `myc_human_exploratory`, 13 `myc_human_validation` |

Step IDs (M, A, X, V) are those of the inventory notes. `M` and `A` are `myc_mouse`,
`X` is `myc_human_exploratory`, and `V` is `myc_human_validation`.

---

## 1. Analysis scripts to transplant

There are 48 distinct scripts, each with its method sentence, the panels resting on it and
its entry point. Where a script feeds different panels from different slots, the sentence
covers the slots read. The per-slot sentences are in the inventory notes.

### myc_mouse (22)

| step | script | method | panels resting on it | entry point |
|---|---|---|---|---|
| M01 | `scripts/01_load_data.R` | DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. | 1b (ii), 1d, 1e, 1f, 1g, 1h, 1i, ED1a, ED1b, ED1c, ED2c, ED2d, ED2e, ED2f, ED2g, ED3a, ED3b, ED3c | `data/FULL.DAT.csv`, `data/coldata.csv`; `results/ortholog_table.rds` (biomaRt cache) |
| M03 | `scripts/03_deseq_results_qc.R` | DESeq2 negative binomial fit of the age × genotype design with unshrunken Wald contrasts, P values adjusted by independent hypothesis weighting with mean normalised count as covariate. | as M01 | via M01 |
| A02 | `scripts/archive_main_pipeline/02_deseq_interaction_model.R` | DESeq2 fit of the age × genotype design with Ensembl gene IDs joined to MGI symbols from the cached biomaRt table. | 1d, 1g, 1h, 1i, ED1b, ED3a, ED3b, ED3c | via M01; `results/ortholog_table.rds` |
| A03 | `scripts/archive_main_pipeline/03_lfc_classification.R` | Per-gene log2 fold change evidence classes added to the annotated gene table, whose gene and symbol columns pass through unchanged. | as A02 | via A02 |
| A04 | `scripts/archive_main_pipeline/04_group_comparison.R` | Group-model DESeq2 contrast of MYC+ 12W against 6W added to the annotated gene table, whose gene and symbol columns pass through unchanged. | as A02 | via A03, M01 |
| M08 | `scripts/08_mitoPPS_analysis.R` | mitoPPS per mouse for each MitoCarta3.0 MitoPathway, with mtDNA-encoded genes moved into one separate pathway, from linear DESeq2 size-factor-normalised counts by pairwise ratio normalisation, compared between groups by two-sided Welch's t-test with Benjamini–Hochberg adjustment. | 1d, 1e, 1f, 1i, ED2d, ED2e, ED2f, ED2g | `data/Mouse.MitoCarta3.0.xls` sheet 4; ortholog table |
| M15 | `scripts/15_gsva_scoring.R` | Variance-stabilising transformation (blind = FALSE) collapsed to mouse symbols, and GSVA scores (Gaussian kernel) for the GSVA-tagged library sets. | 1g, ED2c | library category GMTs and `provenance_table.csv` (`v1.0`); ortholog table |
| M20 | `scripts/20_fgsea_percategory.R` | fGSEA (sets of 10–500 genes, eps = 0) on the unshrunken DESeq2 Wald statistic, per library category and for the MSigDB Hallmark sets, Benjamini–Hochberg within category. | ED1c | library GMTs and `provenance_table.csv` (`v1.0`); `msigdbr` Hallmark; ortholog table |
| M21 | `scripts/21_ap6_permutation_null.R` | Mean absolute unshrunken log2 fold change of each compartment against 5,000 random gene sets matched on mean-expression and dispersion deciles. | ED1c (printed legend numbers only) | library GMTs (`v1.0`); `msigdbr`; ortholog table |
| M32 | `scripts/32_mito_content_proxies.R` | Per-mouse fraction of the nuclear-encoded transcriptome carried by each mitochondrial module, with a linear model of log2 fraction on age and genotype. | 1d | library master GMT (`v1.0`); via M01, M03, M08, ANN |
| M37 | `scripts/37_pathway_loading_and_technical_resolution.R` | Each scored library set classed as MitoCarta, curated with mitochondria or not mitochondrial from its category and name. | ED2c | via M15 |
| M40 | `scripts/40_background_vs_myc_decomposition.R` | Per nuclear MitoPathway, the mean unshrunken log2 fold change of its genes and its mitoPPS group difference for the four contrasts, with the least-squares regression of the 12W on the 6W MYC effect across pathways. | 1d, 1e, 1f, ED2d, ED2e, ED2f, ED2g | via M03, M08 |
| M42 | `scripts/42_priming_arm_and_teb_substrate.R` | Rosters of apoptotic genes with their DESeq2 contrasts, and per-mouse log2 ratios of nine BCL-2 pro:anti pairs each fitted by a linear model on age × genotype. | 1g, 1h, ED3a, ED3b, ED3c | via M03, ANN |
| M43 | `scripts/43_substrate_specificity_and_tradeoff.R` | Set-average WT 12W-versus-6W log2 fold change of each arm against 2,000 expression-bin-matched random sets, and OXPHOS subunits minus proliferation against 2,000 paired matched draws. | 1f | library master GMT (`v1.0`); via M03 |
| M44 | `scripts/44_collapse_module_and_ownership.R` | Attenuation rate by least squares through the origin of the 12W on the 6W MYC log2 fold change over genes changed at 6W, with each gene's standardised departure from it. | 1g, 1h, ED1b, ED3a, ED3c | via M03, ANN |
| M48 | `scripts/48_gate_model_mouse_verification.R` | Per-mouse OXPHOS-subunit mitoPPS, Bbc3:Bcl2l1 log2 ratio, and epithelial and immune marker composites. | 1i | library master GMT (`v1.0`); via M03, M08, ANN |
| M52 | `scripts/52_orthotopic_escape_series.R` | OXPHOS-subunit mitoPPS per tumour from size-factor-normalised linear counts of 49 tumours, arm against matched control as a difference of medians with a 5,000-resample percentile bootstrap interval; sample-to-arm table. | 3g right, 3i left, 3i right, ED5d | `data/orthotopic_series/salmon.merged.gene_counts.tsv`; `data/Mouse.MitoCarta3.0.xls` sheet 4 |
| M54 | `scripts/54_two_timeline_verification.R` | Matched-set nulls of set-average 12W-versus-6W change per arm; genotype × OXPHOS-priority model of the Bbc3:Bcl2l1 ratio with 5,000 within-age permutations; fit through the origin of the 12W on the 6W effect of eight BCL-2 ratios. | 1f, 1i, ED3b | library master GMT (`v1.0`); via M03, M43, M48, M42 |
| M55 | `scripts/55_departure_from_myc_fade.R` | Per-gene departure of the 12W MYC log2 fold change from the fitted rate times the 6W effect, over its Wald standard error, with a two-sided empirical P among genes changed at 6W. | 1g, 1h, ED3a, ED3c | via M03, M42, M44, ANN |
| M56 | `scripts/56_window_and_chain_statistics.R` | Set-average 12W-versus-6W change of the carnitine shuttle and fatty acid oxidation genes against 2,000 expression-bin-matched random sets. | 1f | library master GMT (`v1.0`); via M03, M54 |
| M57 | `scripts/57_section3_panel_readout.R` | Ppargc1a counts per million per tumour, and script 52's mitoPPS contrasts copied per arm. | 3g right (also writes its values table), 3i left, 3i right | salmon counts |
| M58 | `scripts/58_orthotopic_tf_activity.R` | DESeq2 Wald fit (~ arm) of the 21 vector-series tumours with IHW-adjusted contrasts, variance-stabilised expression z-scored and averaged per arm, and fgsea multilevel of the 22-gene signature on the Wald statistic. | ED5d | salmon counts |

ANN is the lineage A02 → A03 → A04 behind `results/combined_df_annotated.rds`. Only its gene
and symbol columns are read downstream.

Helpers, not counted: `functions/reconcile_gene_symbols.R` (reads the ortholog table,
`Mouse.MitoCarta3.0.xls` sheet 2 and `org.Mm.eg.db`) and `figures/natmetab/_style.R`.

### myc_human_exploratory (13)

| step | script | method | panels resting on it | entry point |
|---|---|---|---|---|
| X01 | `scripts/E01_load_and_assert.R` | Per-tumour covariate frames (PAM50 subtype, purity and leukocyte fraction in TCGA-BRCA; subtype in SCAN-B) joined to the validation study's scores. | 4f, 4g, ED6a, ED6b, ED6c, ED6d | validation objects (V03, V06, V07, V16) |
| X02 | `scripts/E02_score_cohorts.R` | GSVA scores (Gaussian kernel, VST, universe pinned) for the MYC activity sets with mitochondrial genes removed and, in SCAN-B, the OXPHOS-subunit and proliferation sets, with mitoPPS on linear counts and CollecTRI MYC regulon activity. | all eight | `data/genesets_myc_human/myc_signature_genesets.gmx` (`v1.0`); `data/collectri_human/collectri_human_omnipath.tsv.gz`; `msigdbr` Hallmark; validation objects |
| X34 | `scripts/E34_quadrant_configuration.R` | Analysis sets and MYC × OXPHOS quadrants from the validation study's frozen state constructor, with quadrant means of Blom-scored BCL-2 genes and the signature from linear models without and with proliferation. | 4f, 4g, ED6a, ED6b, ED6c, ED6d | validation objects, including `results/state_definition.rds` |
| X39 | `scripts/E39_prepare_and_gate.R` | Proliferation GSVA scores in the three neoadjuvant cohorts with Spearman correlations of OXPHOS and of the reference MYC score with proliferation. | 4i, ED6a | `results/neoadjuvant_cohorts.rds`, `results/h4_outcome_models.rds` (validation) |
| X40 | `scripts/E40_ladder.R` | Logistic regression of pCR on standardised OXPHOS with the subtype and treatment spine per cohort, pooled by DerSimonian–Laird meta-analysis with I². | 4i | via X39; `h4_outcome_models.rds` |
| X41 | `scripts/E41_metabric_ladder.R` | GSVA OXPHOS and proliferation scores on the METABRIC matrix and Cox models of breast-cancer-specific death with the PAM50 spine, in all patients and by ER status. | 4j | `data/menegollo_biclusters/METABRIC_DATA.RData` (Synapse `syn1757063`) |
| X43 | `scripts/E43_retrieve_proliferation_coefficient.R` | Rung m1 logistic and Cox models refitted with OXPHOS and proliferation together, both coefficients kept, pooled by DerSimonian–Laird meta-analysis. | 4i, 4j | via X39, X41 |
| X44 | `scripts/E44_contrast_test.R` | Within-model contrast of the proliferation minus the OXPHOS coefficient with variance from the model's covariance matrix, as a ratio of odds or hazard ratios. | 4i, 4j | via X43 |
| X45 | `scripts/E45_fig4_human_panels.R` | Odds and hazard ratios per within-cohort SD for OXPHOS alone, OXPHOS and proliferation together and their ratio, assembled with the pooled row and I². | 4i, 4j | via X39–X44 |
| X46 | `scripts/E46_fig4_quadrant_heatmap.R` | Signature quadrant means and 95% intervals from E34's m1 and m3 models, assembled per cohort and OXPHOS split. | ED6d | via X34 |
| X47 | `scripts/E47_mutual_adjustment.R` | OLS models of each Blom-scored gene and the signature on Blom-scored OXPHOS, a MYC activity score and the subtype spine, proliferation added at m3, t-based intervals, and a 2,000-resample paired bootstrap of BCL2L1 minus BBC3. | 4f, 4g, ED6a, ED6b, ED6c | via X02, X34; validation objects |
| X48 | `scripts/E48_separation_and_fig4g.R` | E47's coefficients re-read; BCL2L1 minus BBC3 at m3 with a 2,000-resample paired bootstrap reseeded per cell; Spearman correlations among the scores. | 4f, 4g, ED6a, ED6b | via X47, X39 |
| X49 | `scripts/E49_signature_and_fig4g.R` | m3 coefficients per gene and signature assembled from E47 and E48 with three effectors fitted; partial-regression slope of BBC3 minus BCL2L1 on OXPHOS mitoPPS and decile means; Spearman correlations of genes with scores. | 4f, 4g, ED6c | via X47, X48, X02; validation objects |

Helpers, not counted: `scripts/E00_setup_packages.R`, `functions/gene_matrix.R` and
`functions/mitopps.R`.

### myc_human_validation (13)

| step | script | method | panels resting on it | entry point |
|---|---|---|---|---|
| V01 | `scripts/01_fetch_tcga_expression.R` | Raw counts recovered as round(2^x − 1) from the Xena log2(count + 1) STAR counts, averaged replicate aliquots dropped, primary tumours kept, with size-factor-normalised linear counts and a blind VST. | all eight exploratory panels | `data/raw/tcga_expression_xena/TCGA-BRCA.star_counts.tsv.gz`; one GDC per-file STAR count (GENCODE v36 annotation) |
| V02 | `scripts/02_fetch_tcga_genomics.R` | ABSOLUTE purity, leukocyte fraction and arm-level aneuploidy from the PanCanAtlas files, matched to TCGA-BRCA primary tumours. | 4f, 4g, ED6a, ED6b, ED6c, ED6d | `data/raw/tcga_pancanatlas/` (GDC PanCanAtlas downloads) |
| V03 | `scripts/03_build_covariate_table.R` | Per-patient table of PAM50 subtype, purity, leukocyte fraction, ISAR GISTIC calls with the derived buffer variable, and sequencing plate. | 4f, 4g, ED6a, ED6b, ED6c, ED6d | `data/tcga_clinical/*.tsv` (committed); ISAR GISTIC (download) |
| V04 | `scripts/04_snapshot_human_genesets.R` | Snapshot of the MitoCarta3.0 sets, the Felsher MYC signature and the CollecTRI MYC regulon, each also with MitoCarta genes removed. | all eight exploratory panels | `data/mitocarta_human/Human.MitoCarta3.0.xls`; `data/genesets_from_library_human/felsher_integrative_signature.csv` (`v1.0`); CollecTRI |
| V05 | `scripts/05_gate_cnv_cooccurrence.R` | Logistic regression of BCL2L1 gain and MCL1 amplification on MYC amplification from ISAR GISTIC2 calls, adjusted for aneuploidy score or fraction genome altered, overall and within PAM50 subtypes. | 4h | ISAR GISTIC (download); committed GDC and cBioPortal tables |
| V06 | `scripts/06_score_myc_activity.R` | MYC activity as GSVA of the Felsher signature without MitoCarta genes, CollecTRI MYC regulon activity, and the GISTIC MYC call. | 4f, 4g, ED6a, ED6b, ED6c, ED6d | CollecTRI; via V01, V03, V04 |
| V07 | `scripts/07_score_mitochondrial.R` | GSVA and mitoPPS scores of MitoCarta3.0 arms with mtDNA-encoded genes removed, and GSVA of the proliferation sets from MSigDB Hallmark E2F and G2M. | all eight exploratory panels | MitoCarta3.0 workbook; `msigdbr` Hallmark; via V01, V04 |
| V08 | `scripts/08_score_priming.R` | Per-tumour log2 linear expression of BCL-2 family genes and priming ratios. | 4f, 4g, ED6a, ED6b, ED6c, ED6d (through V11) | via V01 |
| V09 | `scripts/09_interaction_models.R` | Means and standard deviations of the MYC and OXPHOS scores saved with the Block C models. | as V08 | via V03, V06, V07, V08 |
| V11 | `scripts/11_build_state_variable.R` | Frozen state constructor (median splits of the reference MYC and OXPHOS-subunit scores; buffer by GISTIC or expression tertile) with the TCGA-BRCA states. | 4f, 4g, 4i, ED6a, ED6b, ED6c, ED6d | via V03, V06, V07, V08, V09 |
| V12 | `scripts/12_fetch_neoadjuvant_cohorts.R` | Expression and phenotypes of GSE194040, GSE164458 and GSE25066 harmonised to gene symbols, GSE25066 probes collapsed by a fixed rule. | 4i, ED6a | `data/raw/neoadjuvant/` (GEO downloads) |
| V13 | `scripts/13_outcome_models.R` | GSVA OXPHOS-subunit and reference MYC scores in each neoadjuvant cohort, standardised and joined to pCR, subtype and treatment, with states from the frozen constructor. | 4i, ED6a | via V12, V07, V04, V11 |
| V16 | `scripts/16_fetch_scanb.R` | SCAN-B counts rounded, size-factor-normalised linear counts and a blind VST, with phenotypes and a symbol map harmonised through MitoCarta3.0 synonyms. | 4f, 4g, 4j, ED6a, ED6b, ED6c, ED6d | `data/raw/scanb/GSE202203_*` (GEO downloads) |

### Cross-repository joins

The exploratory chains hand over to the validation chains at these objects. The joined
length is the exploratory steps up to the hand-off plus the validation steps behind it, on
the longest path.

| panel | longest hand-off | exploratory steps | validation steps | joined |
|---|---|---|---|---|
| 4f | X49a → X48a → X47 → X34 → `state_definition.rds` | 4 | 6 | 10 |
| 4g | X49b → X48b → X47 → X34 → `state_definition.rds` | 4 | 6 | 10 |
| 4i | X45 → X44 → X43 → X39 → `h4_outcome_models.rds` | 4 | 4 | 8 |
| 4j | X45 → X44 → X43 → X41 → `scanb_pheno.rds` | 4 | 3 | 7 |
| ED6a | X48c → X47 → X34 → `state_definition.rds` | 3 | 6 | 9 |
| ED6b | X48b → X47 → X34 → `state_definition.rds` | 3 | 6 | 9 |
| ED6c | X49c → X47 → X34 → `state_definition.rds` | 3 | 6 | 9 |
| ED6d | X46 → X34 → `state_definition.rds` | 2 | 6 | 8 |
| 4h | (no hand-off; E54 draws V05's object) | 0 | 1 | 1 |

The objects handed over are the `data/from_validation/` copies (taken at `d3ac60e`) and four
`results/` objects that E34, E39, E40, E41 and E43 read through absolute paths into the
validation working copy. The second group is in no commit.

---

## 2. Panel scripts

| panel | panel script | reads | drawn |
|---|---|---|---|
| 1b (ii) | `myc_mouse/figures/natmetab/fig1b_myc_transcript.R` | `results/dds_int_run.rds`, `results/interaction_results.rds` (M03) | **Prism** (sheet `1b Myc mRNA`; no values table on disk) |
| 1d | `myc_mouse/figures/natmetab/fig1d_mito_content.R` | `mito_content_proxies.rds` (M32), `background_vs_myc.rds` (M40) | R |
| 1e | `myc_mouse/figures/natmetab/fig1e_myc_reallocation.R` | `background_vs_myc.rds` (M40) | R |
| 1f | `myc_mouse/figures/natmetab/fig1f_window_reallocation.R` | M40, M43, M54, M56 objects; `mitopps_scores.rds` (M08) | R |
| 1g | `myc_mouse/figures/natmetab/fig1g_bcl2_heatmap.R` | `gsva_scores.rds` (M15), `departure_from_myc_fade.rds` (M55) | R |
| 1h | `myc_mouse/figures/natmetab/fig1h_bcl2_fade.R` | `departure_from_myc_fade.rds` (M55) | R |
| 1i | `myc_mouse/figures/natmetab/fig1i_coupling.R` | `two_timeline_verification.rds` (M54) | R |
| ED1a | `myc_mouse/figures/natmetab/edfig1a_myc_network.R` | `interaction_results.rds` (M03) | R |
| ED1b | `myc_mouse/figures/natmetab/edfig1b_myc_effect_rescaled.R` | `collapse_module_ownership.rds` (M44) | R |
| ED1c | `myc_mouse/figures/natmetab/edfig1c_nes_by_programme.R` | `fgsea_percategory.rds` (M20); `ap6_permutation_null.rds` (M21, legend numbers) | R |
| ED2b | `myc_mouse/figures/natmetab/edfig2b_geneset_library.R` | `data/genesets_from_library/provenance_table.csv` (`v1.0`) | R |
| ED2c | `myc_mouse/figures/natmetab/edfig2c_pathway_axis.R` | `gsva_scores.rds` (M15), `pathway_loading.rds` (M37) | R |
| ED2d | `myc_mouse/figures/natmetab/edfig2e_myc_reallocation_ages.R` | `background_vs_myc.rds` (M40) | R |
| ED2e | `myc_mouse/figures/natmetab/edfig2d_window_independent.R` | `background_vs_myc.rds` (M40) | R |
| ED2f | `myc_mouse/figures/natmetab/edfig2f_reallocation_ranked.R` | `mitopps_scores.rds` (M08), `background_vs_myc.rds` (M40) | R |
| ED2g | `myc_mouse/figures/natmetab/edfig2g_reallocation_window_ranked.R` | `mitopps_scores.rds` (M08), `background_vs_myc.rds` (M40) | R |
| ED3a | `myc_mouse/figures/natmetab/edfig3a_fade_downstream.R` | `departure_from_myc_fade.rds` (M55) | R |
| ED3b | `myc_mouse/figures/natmetab/edfig3b_ratio_expected.R` | `two_timeline_verification.rds` (M54) | R |
| ED3c | `myc_mouse/figures/natmetab/edfig3c_puma_regulators.R` | `departure_from_myc_fade.rds` (M55) | R |
| 3g (right) | `myc_mouse/scripts/57_section3_panel_readout.R` | `orthotopic_escape_series.rds` (M52); salmon counts → `outputs/orthotopic/57_fig3g_ppargc1a_prism.csv` | **Prism** (sheet `3g MYAZ orthotopic RNAseq counts PGC1`) |
| 3h (right, *Cdkn2a*) | `myc_mouse/figures/natmetab/cdkn2a_prism_table.R` | salmon counts → `outputs/natmetab/EDFig5/EDFig5_prism_cdkn2a_per_animal.csv` | **Prism** (sheet `3h MYAZ orthotopic Cdkn2a cpm`) |
| 3i (left) | `myc_mouse/figures/natmetab/fig3i_prism_tables.R` | `orthotopic_section3_panels.rds` (M57) → `outputs/natmetab/Fig3/Fig3i_prism_mitopps_contrast.csv` | **Prism** (sheet `3i Orthotopic OXPHOS mitoPPS`) |
| 3i (right) | `myc_mouse/figures/natmetab/fig3i_prism_tables.R` | `orthotopic_section3_panels.rds` (M57) → `outputs/natmetab/Fig3/Fig3i_prism_retained_dose.csv` | **Prism** (sheet `3i Orthotopic Ppargc1a retained`) |
| ED5d | `myc_mouse/figures/natmetab/edfig5d_invasion_genes.R` | `orthotopic_tf_activity.rds` (M58) | R |
| 4f | `myc_human_exploratory/scripts/E50_fig4g_in_fig1g_style.R` (panel `ed_f`) | `e49_signature_and_fig4g.rds` (X49) | R |
| 4g | `myc_human_exploratory/scripts/E52_puma_bclxl_panel_26mm.R` | `e49_signature_and_fig4g.rds` (X49) | R |
| 4h | `myc_human_exploratory/scripts/E54_myc_coamplification_panel.R` | `data/from_validation_g2/g2_cnv_cooccurrence.rds` (V05) | R |
| 4i | `myc_human_exploratory/scripts/E57_outcome_forest_panels.R` | `e45_fig4_human_panels.rds` (X45) | R |
| 4j | `myc_human_exploratory/scripts/E57_outcome_forest_panels.R` | `e45_fig4_human_panels.rds` (X45) | R |
| ED6a | `myc_human_exploratory/scripts/E53_half_width_ed_panels.R` | `e48_separation_and_fig4g.rds` (X48) | R |
| ED6b | `myc_human_exploratory/scripts/E53_half_width_ed_panels.R` | `e48_separation_and_fig4g.rds` (X48) | R |
| ED6c | `myc_human_exploratory/scripts/E55_raw_correlations_heatmap.R` | `e49_signature_and_fig4g.rds` (X49) | R |
| ED6d | `myc_human_exploratory/scripts/E56_quadrant_configuration_fifteen_genes.R` | `e34_quadrant_configuration.rds` (X34), `e46_fig4_quadrant_panels.rds` (X46); validation linear matrices | R |

---

## 3. Entry points

### Mouse

The categories are those of `docs/panels.md`, "What goes in `data/`".

| entry point | category in `docs/panels.md` | panels | notes |
|---|---|---|---|
| `data/FULL.DAT.csv` + `data/coldata.csv` (24-sample count matrix) | entry point, commits | 18 mouse panels via M01 | `FULL.DAT.csv` is not tracked in `myc_mouse` git (its `data/README.md`: on Drive); 7.4 MB in the archive |
| `data/orthotopic_series/salmon.merged.gene_counts.tsv` (67-sample count matrix) | count matrix, not named in `docs/panels.md`'s list | 3g right, 3h right, 3i left, 3i right, ED5d | MD5 `fba3f8fb…` in its README; 16.4 MB |
| `data/genesets_from_library/` GMTs and `provenance_table.csv` | entry point, commits (library `v1.0`) | 1d, 1f, 1g, 1i, ED1c, ED2b, ED2c and others via M15, M20, M32, M43, M48, M54, M56 | snapshot of `mammary_geneset_library` `v1.0` (`cbd8f16`) |
| `data/Mouse.MitoCarta3.0.xls` (sheets 4 and 2) | the workbook is referenced; the derived gene-to-pathway mapping commits | via M08, M52 and the symbol helper | Broad download |
| `results/ortholog_table.rds` (Ensembl BioMart query, no release pinned) | not declared | 16 mouse panels | self-check failure, `myc_mouse` note |
| MSigDB Hallmark via `msigdbr` (run time) | not declared | ED1c | self-check failure |
| `org.Mm.eg.db` (in the symbol helper) | not declared | paths through the helper | self-check failure |

### Human

Downloads with recorded sources. The SHA-256 and MD5 values are as the source repos'
READMEs pin them (`docs/2026-11-11_human_datasets_sources.md`).

| entry point | access | panels |
|---|---|---|
| `TCGA-BRCA.star_counts.tsv.gz` (UCSC Xena GDC hub) + one GDC per-file STAR count (annotation) | open | all eight exploratory panels |
| PanCanAtlas ABSOLUTE purity, leukocyte fraction, arm calls (GDC UUIDs) | open | 4f, 4g, ED6a–d |
| `gdc_brca_cases`, `gdc_brca_rnaseq_aliquots`, `tcga_brca_clinical_snapshot` TSVs (2026-08-28) | open; committed in `myc_human_validation` | 4h; covariates for 4f, 4g, ED6a–d |
| `ISAR_GISTIC.all_thresholded.by_genes.txt.gz` (GDC) | open | 4h; buffer variable in V03, V11 |
| GSE202203 raw counts and two series matrices | open | 4f, 4g, 4j (symbol map), ED6a–d |
| GSE194040, GSE164458, GSE25066 (+ `GPL96.annot.gz`) | open | 4i, ED6a |
| `METABRIC_DATA.RData` (Synapse `syn1757063`) | controlled access | 4j |
| `Human.MitoCarta3.0.xls` | open (Broad) | all eight exploratory panels |
| `felsher_integrative_signature.csv`, `myc_signature_genesets.gmx` | library `v1.0` | all eight exploratory panels (Felsher); ED6a, ED6c (MYC_UP.V1_UP) |
| `collectri_human_omnipath.tsv.gz` (OmniPath, 2026-08-28) | open; not declared in `docs/panels.md` | ED6a, ED6c (regulon); V06, V08 |
| MSigDB Hallmark via `msigdbr` (run time; 2026.1.Hs per the sources note) | open; not declared, no file | every panel adjusting for proliferation (via V07); ED6a, ED6c (Hallmark MYC targets) |

---

## 4. Checkpoints

`docs/panels.md` names the human per-sample analysis table and the GISTIC calls as
checkpoints. Its stated reasons are that the cohort matrices are large and that METABRIC is
controlled access. The chains show these saved objects sitting between the human entry
points and the exploratory analysis. They are listed with what is above each.

| saved object (size in the archive) | made by | entry point above it | what the chains show about obtaining that entry point |
|---|---|---|---|
| `tcga_brca_vst.rds` (91 MB), `tcga_brca_linear.rds` (76 MB) | V01 | Xena counts, 138.5 MB | open, large |
| `tcga_brca_covariates.rds`, `tcga_brca_mito_scores.rds` (3.6 MB), `tcga_brca_myc_scores.rds` | V03, V07, V06 | as V01–V07 | open; `msigdbr` unpinned |
| `scanb_vst.rds` (228 MB), `scanb_linear.rds` (192 MB), `scanb_pheno.rds` | V16 | GSE202203 | open, large |
| `neoadjuvant_cohorts.rds` (180 MB), `h4_outcome_models.rds` | V12, V13 | GEO series | open, large |
| `state_definition.rds`, `g1_overlap_audit.rds` | V11, V04 | as V03–V09; gene-set files | open; in no commit |
| `g2_cnv_cooccurrence.rds` (10 kB; copied to exploratory `data/from_validation_g2/`, tracked) | V05 | ISAR GISTIC | open (GDC) |
| `e41_metabric_ladder.rds` `$frame` (METABRIC per-sample scores) | X41 | `METABRIC_DATA.RData` | controlled access; METABRIC terms read 2026-11-13, derived data may be public (plan, decision 7) |

---

## 5. Ambiguous rows

**None.** No row has two candidate scripts that output file and visual match leave
unseparated, and no chain needs a seventh step within a repository. Three of the manifest's
"?" rows were checked:

- **3i left, `script 52 ?`.** Script 52 is upstream, through script 57. The values table is
  written by `fig3i_prism_tables.R`.
- **4f, `E47 ?`.** E47 holds the fits, re-read through E48 and E49. The drawing script is E50
  (its panel `ed_f`). E50's other variant (`fig4g`) differs in the MYC score (MYC_UP.V1_UP
  against Felsher `M_a`) and in 41 of 90 printed cells, so the visual match separates them.
- **4g, `E48/E49 ?`.** Both are upstream: E49 computes the slopes and decile means, and E48's
  bootstrap gives the stored interval. The drawing script is E52. E51 has identical numbers
  and a different layout.

Their `?` cells are left unchanged in `docs/panels.md`, as instructed.

Open points recorded during the passes. These are not ambiguous rows.

1. **Step counting across the repository boundary.** The passes apply the six-step limit
   within each repository and hand over at cross-repository inputs. Joined, the eight
   exploratory rows run 7 to 10 steps (section 1, "Cross-repository joins"). If the limit is
   meant to span repositories, those eight rows exceed it.
2. **Six mouse rows reach the count matrix at exactly step 6**: 1g, 1h, 1i, ED3a, ED3b and
   ED3c, all through the annotation lineage A02 → A03 → A04.
3. **3i left.** The Prism sheet's Bcl-xL row has +0.087/−0.05 as errors. These are the
   interval ends; the CSV's distances are +0.1076/−0.0295. The exploratory repo's audit
   (`docs/legends/2026-11-06_panel_inventory_and_stats.md`, F13 and the 11-09 section) gives
   the same values for the sheet.
4. **1b (ii) is Prism-drawn with no values table on disk.** The R export holds the same values
   and P values.
5. **Legend against code.** In 1i, the model adjusts for epithelial and immune composites;
   the legend says immune. In ED3b, the 0.43 slope is fitted over eight ratios; the legend
   says "all ratios".
6. **4f's MYC score.** The human sources note says MYC_UP.V1_UP; the published values are
   those of the Felsher `M_a` model.
7. **Reproduction.** ED1c's fgsea run (M20) has no seed. The seed report's other findings
   stand as written.

---

## 6. Not found

**None.** A script was reached for every one of the 33 code panels.

---

## 7. Shared objects: the orthotopic tumour panels (3g right, 3h right, 3i, ED5d)

**The chains do not share one DESeq2 object.**

| panel | quantity | built in | from | DESeq2 |
|---|---|---|---|---|
| 3g right | *Ppargc1a* counts per million | script 57 (M57c) | salmon counts; script 52's sample-to-arm table | none |
| 3h right | *Cdkn2a* counts per million | `cdkn2a_prism_table.R` | salmon counts; its own group parse | size factors only, for the control column it writes beside the CPM |
| 3i left | OXPHOS-subunit mitoPPS, arm against matched control | script 52 (M52m), copied by script 57 | salmon counts | script 52's own 49-sample DESeqDataSet, `estimateSizeFactors` only, no `DESeq()` |
| 3i right | *Ppargc1a* counts per million | script 57 (M57c) | salmon counts; script 52's sample table | none |
| ED5d | Wald contrasts (IHW), VST z-scores, fgsea | script 58 | salmon counts; script 52's sample table | the series' one `DESeq()` fit: 21 vector-series tumours, design ~ arm |

What they share:
- one count file, `data/orthotopic_series/salmon.merged.gene_counts.tsv`;
- for 3g right, 3i and ED5d, script 52's sample-to-arm table.
