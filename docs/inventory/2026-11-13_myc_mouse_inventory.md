# Inventory: myc_mouse

Step 2 of the consolidation (`docs/consolidation/STEP2_RUN.md`), first of the three
repository passes. The record follows `docs/panels.md` v3.1, "Record, one row per panel".

| | |
|---|---|
| Date | 2026-11-13 |
| Repository | `myc_mouse`, tag `paper-final`, commit `76e832ff5565c8e97c36318d1fa7cb4fea542637` (`manifests/source_commits.txt`) |
| Code read from | `~/work/myc_consolidation/src/myc_mouse/` |
| Saved objects and exports read from | `~/work/myc_consolidation/archive/myc_mouse/` |
| Published panels compared against | `~/work/myc_consolidation/figures/` (`NM_Fig1.pdf`, `NM_Fig3.pdf`, `NM_Extended_Data_Fig1.pdf`, `_Fig2.pdf`, `_Fig3.pdf`, `_Fig5.pdf`; `NM_all_figs.prism`) |
| Manuscript read | `~/work/myc_consolidation/manuscript/2026-11-13_nat_metab_tab.md`, **Doc revision modified 2026-11-13T10:59:51Z** |
| Code panels in this repository | 24 |

Nothing was run. Each chain was traced by reading the code at the tag; values were compared
by reading saved CSV files and the tables inside `NM_all_figs.prism`.

## Conventions used in this note

- **Step.** One upstream script that produced a file the next script reads. A step is named
  for the slot of its output that is read, where one script feeds different panels from
  different slots (`M54a`, `M54b`, `M54c`).
- **Slot-level tracing.** A script often loads more files than the panel's slot depends on.
  Only the inputs on the path of the slot read downstream are recorded. Files read only by an
  assertion, or only for numbers printed for a legend, are named under "notes", not as
  upstream steps. The one exception is ED1c, whose legend-numbers script (21) is listed
  because the seed report names it.
- **Termini.** A chain ends at a count matrix (`data/FULL.DAT.csv`,
  `data/orthotopic_series/salmon.merged.gene_counts.tsv`), a downloaded file
  (`data/Mouse.MitoCarta3.0.xls`; the biomaRt table cached as `results/ortholog_table.rds`;
  MSigDB Hallmark through `msigdbr`), or a `mammary_geneset_library` object at `v1.0`
  (`data/genesets_from_library/`, snapshot of tag `v1.0`, commit `cbd8f16`).
- **Step count.** This is the number of upstream scripts on the longest path from the panel
  script to a terminus. A chain is counted as reaching its terminus when the script at step
  6 or earlier reads it. Chains that would need a seventh script are ambiguous. Every chain
  in this repository reaches a terminus within six steps. Six rows (1g, 1h, 1i, ED3a, ED3b,
  ED3c) reach the count matrix exactly at step 6, through the annotation lineage ANN below,
  and are flagged in their rows.
- **Helpers.** These are sourced by many steps and produce no file: `functions/reconcile_gene_symbols.R`
  (symbol reconciliation; reads `results/ortholog_table.rds`, `data/Mouse.MitoCarta3.0.xls`
  sheet 2 and `org.Mm.eg.db`) and `figures/natmetab/_style.R` (panel style and
  `save_panel()`). They are not counted as steps.
- Paths in rows are relative to the repository (code) or to `archive/myc_mouse/` (data,
  `results/`, `outputs/`).

---

## Shared steps

Each step is recorded in full once here and named from the rows below.

| step | script | slot read downstream | inputs on that slot's path | method (one sentence) |
|---|---|---|---|---|
| M01 | `scripts/01_load_data.R` | `results/dds_int.rds`, `results/count_matrix.rds`, `results/coldata.rds`, `results/ortholog_table.rds` | `data/FULL.DAT.csv` (count matrix, 24 samples); `data/coldata.csv`; `results/ortholog_table.rds` (read from cache; queried from Ensembl BioMart, `useMart("ensembl")`, no release pinned, when absent; archived copy dated 2026-02-07) | DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. |
| M03 | `scripts/03_deseq_results_qc.R` | `results/dds_int_run.rds`, `results/interaction_results.rds` | `results/dds_int.rds` (M01) | DESeq2 negative binomial fit of the age × genotype design with unshrunken Wald contrasts for genotype at each age, age within each genotype and their interaction, P values adjusted by independent hypothesis weighting with mean normalised count as covariate. |
| A02 | `scripts/archive_main_pipeline/02_deseq_interaction_model.R` | `results/combined_df_annotated.rds`, columns `gene`, `mgi_symbol` | `results/dds_int.rds` (M01); `results/ortholog_table.rds` (M01 cache) | DESeq2 fit of the age × genotype design with Ensembl gene IDs joined to MGI symbols from the cached biomaRt table. |
| A03 | `scripts/archive_main_pipeline/03_lfc_classification.R` | the same file, rewritten | `results/combined_df_annotated.rds` (A02); `results/dds_int_run.rds` | Per-gene log2 fold change evidence classes added to the annotated gene table, whose gene and symbol columns pass through unchanged. |
| A04 | `scripts/archive_main_pipeline/04_group_comparison.R` | the same file, rewritten (the archived copy, 2026-02-07 00:37) | `results/combined_df_annotated.rds` (A03); `results/count_matrix.rds`, `results/coldata.rds` (M01) | Group-model DESeq2 contrast of MYC+ 12W against 6W added to the annotated gene table, whose gene and symbol columns pass through unchanged. |
| ANN | lineage A02 → A03 → A04 → `results/combined_df_annotated.rds` | symbol ↔ Ensembl map | as A02–A04 | (the three sentences of A02, A03, A04) |
| M08 | `scripts/08_mitoPPS_analysis.R` | `results/mitopps_scores.rds` (`$mitopps_pairwise`, `$mitopps_scores`, `$pathway_tier1_map`, `$gene_to_pathway`, `$mtdna_genes_separated`) | `results/dds_int_run.rds` (M03); `results/coldata.rds`, `results/ortholog_table.rds` (M01); `data/Mouse.MitoCarta3.0.xls` sheet 4 (download) | mitoPPS per mouse for each MitoCarta3.0 MitoPathway, with mtDNA-encoded genes moved into one separate pathway, computed from linear DESeq2 size-factor-normalised counts by pairwise ratio normalisation and compared between groups by two-sided Welch's t-test with Benjamini–Hochberg adjustment across pathways. |
| M15a | `scripts/15_gsva_scoring.R` | `results/gsva_scores.rds` `$expr_mat`, `$sample_meta` | `results/dds_int_run.rds` (M03); `results/ortholog_table.rds` (M01) | Variance-stabilising transformation (blind = FALSE) of the DESeq2 dataset, with Ensembl IDs collapsed to mouse symbols by keeping the highest-mean row. |
| M15b | `scripts/15_gsva_scoring.R` | `results/gsva_scores.rds` `$scores`, `$pathways`, `$set_meta` | as M15a; `data/genesets_from_library/by_category/*_mouse.gmt` and `provenance_table.csv` (library `v1.0`) | GSVA scores (Gaussian kernel) per mouse for the GSVA-tagged library sets on the symbol-level VST matrix. |
| M20 | `scripts/20_fgsea_percategory.R` | `results/fgsea_percategory.rds` `$fgsea` | `results/interaction_results.rds` (M03); `results/ortholog_table.rds` (M01); `data/genesets_from_library/by_category/*_mouse.gmt`, `provenance_table.csv` (library `v1.0`); MSigDB Hallmark, mouse, through `msigdbr` at run time | fGSEA (sets of 10–500 genes, eps = 0) on the unshrunken DESeq2 Wald statistic of each contrast, run separately for each library category of fGSEA-eligible sets and for the MSigDB Hallmark sets, with duplicate symbols collapsed by largest absolute statistic and Benjamini–Hochberg adjustment within category. |
| M21 | `scripts/21_ap6_permutation_null.R` | `results/ap6_permutation_null.rds` `$null_table` (legend numbers only) | `results/interaction_results.rds`, `results/dds_int_run.rds` (M03); `results/ortholog_table.rds` (M01); four library category GMTs (`v1.0`); `msigdbr` Hallmark | Mean absolute unshrunken log2 fold change of each compartment compared against 5,000 random gene sets matched on mean-expression and dispersion deciles. |
| M32 | `scripts/32_mito_content_proxies.R` | `results/mito_content_proxies.rds` `$shares`, `$share_stats` | `results/count_matrix.rds` (M01); `results/dds_int_run.rds` (M03, sample table); `results/mitopps_scores.rds` `$mtdna_genes_separated` (M08); `results/combined_df_annotated.rds` (ANN); `data/genesets_from_library/mammary_mito_myc_metab_v1_mouse.gmt` (`v1.0`) | Per-mouse fraction of the nuclear-encoded transcriptome (raw counts, mtDNA-encoded genes removed from the denominator) carried by each mitochondrial module, with a linear model of log2 fraction on age and genotype. |
| M37 | `scripts/37_pathway_loading_and_technical_resolution.R` | `results/pathway_loading.rds` `$mito_classification` | `results/gsva_scores.rds` `$scores`, `$set_meta` (M15b) | Each scored library set classed as MitoCarta, curated with mitochondria or not mitochondrial from its library category and name. |
| M40a | `scripts/40_background_vs_myc_decomposition.R` | `results/background_vs_myc.rds` `$ruler` | `results/interaction_results.rds` (M03); `results/mitopps_scores.rds` (M08) | For each nuclear MitoPathway, the mean unshrunken log2 fold change of its genes and its mitoPPS group difference, for genotype at each age and for age within each genotype. |
| M40b | `scripts/40_background_vs_myc_decomposition.R` | `results/background_vs_myc.rds` `$regressions` | `$ruler` (M40a) | Least-squares regression across nuclear MitoPathways of the 12W on the 6W MYC+ versus WT difference, the mtDNA pathway excluded. |
| M42r | `scripts/42_priming_arm_and_teb_substrate.R` | `results/priming_arm_teb.rds` `$machinery`, `$exclusions` | `results/interaction_results.rds` (M03); `results/combined_df_annotated.rds` (ANN) | Rosters of downstream apoptotic genes, p53-axis genes and PUMA inducers, each gene annotated with its DESeq2 contrasts. |
| M42p | `scripts/42_priming_arm_and_teb_substrate.R` | `results/priming_arm_teb.rds` `$priming` | `results/dds_int_run.rds` (M03); `results/combined_df_annotated.rds` (ANN) | Per-mouse log2 expression ratios of nine BCL-2 family pro:anti pairs from log2 normalised counts, each fitted by a linear model on age × genotype. |
| M43 | `scripts/43_substrate_specificity_and_tradeoff.R` | `results/substrate_specificity_tradeoff.rds` `$comparator`, `$paired_null`, `$defs` | `results/interaction_results.rds` (M03); `data/genesets_from_library/mammary_mito_myc_metab_v1_mouse.gmt` (`v1.0`) | Set-average WT 12W-versus-6W unshrunken log2 fold change of each arm compared against 2,000 random gene sets drawn from the same 20 mean-expression bins, and the OXPHOS subunits minus proliferation difference against 2,000 paired matched draws. |
| M44 | `scripts/44_collapse_module_and_ownership.R` | `results/collapse_module_ownership.rds` `$collapse_genes`, `$defs$global_rate_fitted` | `results/interaction_results.rds` (M03); `results/combined_df_annotated.rds` (ANN) | Attenuation rate fitted by least squares through the origin of the 12W on the 6W MYC+ versus WT log2 fold change over genes with IHW-adjusted 6W P < 0.1, absolute 6W log2 fold change at least 0.2 and mean normalised count at least 20, with each gene's standardised departure from it. |
| M48 | `scripts/48_gate_model_mouse_verification.R` | `results/gate_model_verification.rds` `$scores` | `results/dds_int_run.rds` (M03); `results/mitopps_scores.rds` `$mitopps_scores` (M08); `results/combined_df_annotated.rds` (ANN); library GMT (`v1.0`) | Per-mouse OXPHOS-subunit mitoPPS, Bbc3:Bcl2l1 log2 ratio from log2 normalised counts, and epithelial and immune marker composites as mean z-scored log2 expression. |
| M52m | `scripts/52_orthotopic_escape_series.R` | `results/orthotopic_escape_series.rds` `$rulers` (`mitopps_oxphos`), `$mitopps_matrix` | `data/orthotopic_series/salmon.merged.gene_counts.tsv` (count matrix); `data/Mouse.MitoCarta3.0.xls` sheet 4 | OXPHOS-subunit mitoPPS per tumour from DESeq2 size-factor-normalised linear counts of the 49 vector and CRISPR tumours (size factors only, no model fitted), each arm compared with its matched control as the difference of medians with a 2.5th–97.5th percentile interval from 5,000 bootstrap resamples. |
| M52s | `scripts/52_orthotopic_escape_series.R` | `results/orthotopic_escape_series.rds` `$sample_table` | `data/orthotopic_series/salmon.merged.gene_counts.tsv` | Sample-to-arm table for the 49 vector and CRISPR tumours, parsed from the count-matrix column names. |
| M54a | `scripts/54_two_timeline_verification.R` | `results/two_timeline_verification.rds` `$arm_null`, `$params` | `results/interaction_results.rds` (M03); library GMT (`v1.0`); `results/substrate_specificity_tradeoff.rds` `$defs` (M43, arm definitions) | Set-average 12W-versus-6W unshrunken log2 fold change of each arm in each genotype compared against 2,000 random gene sets drawn from the same 20 mean-expression bins. |
| M54b | `scripts/54_two_timeline_verification.R` | `results/two_timeline_verification.rds` `$coupling_panel`, `$coupling_lines`, `$coupling_fits`, `$coupling_interaction`, `$coupling_perm` | `results/gate_model_verification.rds` `$scores` (M48) | Linear model of the z-scored Bbc3:Bcl2l1 log2 ratio on genotype × z-scored OXPHOS-subunit mitoPPS with epithelial and immune composites as shared covariates, the interaction tested by two-sided t-test and against 5,000 permutations of the OXPHOS axis within age. |
| M54c | `scripts/54_two_timeline_verification.R` | `results/two_timeline_verification.rds` `$ratios`, `$ratio_line` | `results/priming_arm_teb.rds` `$priming` (M42p) | Least-squares fit through the origin of the 12W on the 6W genotype effect over the eight BCL-2 ratios other than Bbc3:Bcl2l1. |
| M55 | `scripts/55_departure_from_myc_fade.R` | `results/departure_from_myc_fade.rds` `$rosters`, `$band`, `$defs` | `results/interaction_results.rds` (M03); `results/collapse_module_ownership.rds` (M44); `results/priming_arm_teb.rds` `$machinery`, `$exclusions` (M42r); `results/combined_df_annotated.rds` (ANN) | Per-gene departure of the 12W MYC+ versus WT log2 fold change from the fitted rate times the 6W effect, divided by its Wald standard error, with a two-sided empirical P from the absolute departures of genes with absolute 6W log2 fold change at least 0.2 and mean normalised count at least 20. |
| M56 | `scripts/56_window_and_chain_statistics.R` | `results/window_and_chain_statistics.rds` `$window_null` | `results/interaction_results.rds` (M03); library GMT (`v1.0`); `results/two_timeline_verification.rds` `$params` (M54a, draw count and bins) | Set-average 12W-versus-6W unshrunken log2 fold change of the carnitine shuttle and fatty acid oxidation genes in each genotype compared against 2,000 random gene sets drawn from the same 20 mean-expression bins. |
| M57c | `scripts/57_section3_panel_readout.R` | `results/orthotopic_section3_panels.rds` `$per_animal` (`Ppargc1a_cpm`); `outputs/orthotopic/57_fig3g_ppargc1a_prism.csv` | `data/orthotopic_series/salmon.merged.gene_counts.tsv`; `results/orthotopic_escape_series.rds` `$sample_table` (M52s) | Ppargc1a counts per million per tumour from the salmon gene counts. |
| M57m | `scripts/57_section3_panel_readout.R` | `results/orthotopic_section3_panels.rds` `$summary_numbers` (`mitopps_diff`, `_lo`, `_hi`) | `results/orthotopic_escape_series.rds` `$rulers` (M52m) | Script 52's OXPHOS-subunit mitoPPS contrasts and bootstrap intervals copied per arm and matched control. |
| M58 | `scripts/58_orthotopic_tf_activity.R` | `results/orthotopic_tf_activity.rds` `$heatmap`, `$genes` | `data/orthotopic_series/salmon.merged.gene_counts.tsv`; `results/orthotopic_escape_series.rds` `$sample_table` (M52s) | DESeq2 Wald fit (~ arm) of the 21 vector-series tumours, keeping genes with at least 10 counts in at least 2 tumours, with IHW-adjusted contrasts of Bcl-xL + Pgc-1α against each control, variance-stabilised expression (blind = FALSE) z-scored per gene and averaged per arm, and fgsea multilevel of the 22-gene signature on the Wald statistic. |

---

## Panel rows

### 1b (ii): *Myc* mRNA

| field | content |
|---|---|
| panel | 1b (ii) |
| panel script | `figures/natmetab/fig1b_myc_transcript.R` |
| drawn | **Prism** |
| output file | No values table on disk. The script writes `outputs/natmetab/Fig1/Fig1b_myc_transcript.pdf`, an R export of the same 24 values and the three drawn P values. |
| Prism sheet | `1b Myc mRNA` (four columns of six, e.g. 6 wk neg 2508.3 … 2234.5). The ranges match the R export. Exact equality with `counts(dds_int_run, normalized = TRUE)` was not checked, because nothing was run. |
| upstream | M01 → M03 |
| inputs | M01: `data/FULL.DAT.csv`, `data/coldata.csv`. M03: `results/dds_int.rds`. Panel: `results/dds_int_run.rds`, `results/interaction_results.rds` |
| entry point | `data/FULL.DAT.csv` (with `data/coldata.csv`) |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design with unshrunken Wald contrasts, P values adjusted by independent hypothesis weighting with mean normalised count as covariate. Panel: *Myc* DESeq2-normalised counts per mouse, with the IHW-adjusted Wald P of the genotype contrast at each age and of the MYC+ age contrast. |
| visual match | partial. Groups, values and P values (2.7 × 10⁻¹⁷, 0.76, 2.1 × 10⁻²⁰) are the same. The published axis (0–15,000, "normalised counts") and styling are Prism's; the R export runs 0–12.5 (×1,000). |
| status | resolved |
| notes | The Prism file also holds "Ordinary one-way ANOVA of Myc mRNA" sheets. The P values on the published panel are the DESeq2 ones. Longest chain: 2 steps. |

### 1d: mitochondrial content

| field | content |
|---|---|
| panel | 1d |
| panel script | `figures/natmetab/fig1d_mito_content.R` |
| drawn | R |
| output file | `outputs/natmetab/Fig1/Fig1d_mito_content.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → ANN (A02 → A03 → A04) → M08 → M32 (top); M08 → M40a (bottom) |
| inputs | M01, M03, ANN, M08 as recorded. M32: `results/count_matrix.rds`, `results/dds_int_run.rds`, `results/mitopps_scores.rds`, `results/combined_df_annotated.rds`, library GMT. M40a: `results/interaction_results.rds`, `results/mitopps_scores.rds`. Panel: `results/mito_content_proxies.rds` (`$shares`, `$share_stats`), `results/background_vs_myc.rds` (`$ruler`) |
| entry point | `data/FULL.DAT.csv`; `data/Mouse.MitoCarta3.0.xls` (download); `data/genesets_from_library/mammary_mito_myc_metab_v1_mouse.gmt` (library `v1.0`); `results/ortholog_table.rds` (biomaRt download) |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design with unshrunken IHW-adjusted Wald contrasts. A02: DESeq2 fit of the same design with Ensembl gene IDs joined to MGI symbols from the cached biomaRt table. A03: Per-gene evidence classes added to the annotated gene table, whose gene and symbol columns pass through unchanged. A04: Group-model contrast added to the annotated gene table, whose gene and symbol columns pass through unchanged. M08: mitoPPS per mouse for each MitoCarta3.0 MitoPathway, mtDNA-encoded genes in one separate pathway, from linear DESeq2-normalised counts by pairwise ratio normalisation, compared by two-sided Welch's t-test with Benjamini–Hochberg adjustment. M32: Per-mouse fraction of the nuclear-encoded transcriptome (raw counts, mtDNA-encoded genes removed from the denominator) carried by each mitochondrial module, with a linear model of log2 fraction on age and genotype. M40a: For each nuclear MitoPathway, the mean unshrunken log2 fold change of its genes and its mitoPPS group difference, for genotype at each age and for age within each genotype. |
| visual match | yes (four module boxes with genotype P values; the 143-pathway strip at 6W and 12W with medians) |
| status | resolved |
| notes | Longest chain 5 steps (M32 → A04 → A03 → A02 → M01). |

### 1e: mitoPPS, MYC+ vs WT, selected MitoPathways

| field | content |
|---|---|
| panel | 1e |
| panel script | `figures/natmetab/fig1e_myc_reallocation.R` |
| drawn | R |
| output file | `outputs/natmetab/Fig1/Fig1e_myc_reallocation.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → M08 → M40a |
| inputs | as recorded for those steps; panel: `results/background_vs_myc.rds` (`$ruler`) |
| entry point | `data/FULL.DAT.csv`; `data/Mouse.MitoCarta3.0.xls`; `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design with unshrunken IHW-adjusted Wald contrasts. M08: mitoPPS per mouse for each MitoCarta3.0 MitoPathway, mtDNA-encoded genes in one separate pathway, from linear DESeq2-normalised counts by pairwise ratio normalisation, compared between genotypes at each age by two-sided Welch's t-test with Benjamini–Hochberg adjustment across pathways. M40a: The mitoPPS group difference and its adjusted P assembled per nuclear MitoPathway for genotype at each age. |
| visual match | yes |
| status | resolved |
| notes | Longest chain 4 steps. |

### 1f: 6W→12W within genotype

| field | content |
|---|---|
| panel | 1f |
| panel script | `figures/natmetab/fig1f_window_reallocation.R` |
| drawn | R |
| output file | `outputs/natmetab/Fig1/Fig1f_window_reallocation.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → M43 → M54a → M56; M03 → M08 → M40a |
| inputs | as recorded; panel: `results/background_vs_myc.rds` (`$ruler`), `results/substrate_specificity_tradeoff.rds` (`$comparator`, `$paired_null`), `results/two_timeline_verification.rds` (`$arm_null`), `results/window_and_chain_statistics.rds` (`$window_null`), `results/mitopps_scores.rds` (`$mitopps_pairwise`) |
| entry point | `data/FULL.DAT.csv`; `data/Mouse.MitoCarta3.0.xls`; library GMT `v1.0`; `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design with unshrunken IHW-adjusted Wald contrasts. M08: mitoPPS per mouse for each MitoCarta3.0 MitoPathway from linear DESeq2-normalised counts by pairwise ratio normalisation, compared by two-sided Welch's t-test with Benjamini–Hochberg adjustment. M40a: For each nuclear MitoPathway, the mean unshrunken log2 fold change of its genes and its mitoPPS group difference for age within each genotype. M43: Set-average WT 12W-versus-6W log2 fold change of each arm against 2,000 random gene sets from the same 20 mean-expression bins, and the OXPHOS subunits minus proliferation difference against 2,000 paired matched draws. M54a: Set-average 12W-versus-6W log2 fold change of each arm in each genotype against 2,000 random gene sets from the same 20 mean-expression bins. M56: The same matched-set test for the carnitine shuttle and fatty acid oxidation genes in each genotype. |
| visual match | yes (left: expression rows with filled and open symbols and the WT bracket; right: 143-pathway expression against priority scatter with WT and MYC+ r) |
| status | resolved |
| notes | Resampling in M43, M54a, M56 (seed report). Longest chain 4 steps. |

### 1g: Bcl-2 family heatmap

| field | content |
|---|---|
| panel | 1g |
| panel script | `figures/natmetab/fig1g_bcl2_heatmap.R` |
| drawn | R |
| output file | `outputs/natmetab/Fig1/Fig1g_bcl2_heatmap.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → M15a; M01 → ANN → M42r, M44 → M55 |
| inputs | as recorded; panel: `results/gsva_scores.rds` (`$expr_mat`, `$sample_meta`), `results/departure_from_myc_fade.rds` (`$rosters`: genes, roles, 6W log2 fold change for ordering) |
| entry point | `data/FULL.DAT.csv`; `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design with unshrunken IHW-adjusted Wald contrasts. A02: DESeq2 fit with Ensembl gene IDs joined to MGI symbols from the cached biomaRt table. A03: Evidence classes added to the annotated gene table, gene and symbol columns unchanged. A04: Group-model contrast added to the annotated gene table, gene and symbol columns unchanged. M15a: Variance-stabilising transformation (blind = FALSE) of the DESeq2 dataset, Ensembl IDs collapsed to mouse symbols by keeping the highest-mean row. M42r: Rosters of downstream apoptotic genes, p53-axis genes and PUMA inducers annotated with their DESeq2 contrasts. M44: Attenuation rate fitted by least squares through the origin of the 12W on the 6W log2 fold change over genes changed at 6W, with each gene's standardised departure. M55: Per-gene departure of the 12W log2 fold change from the fitted rate times the 6W effect divided by its Wald standard error, assembled per roster with roles. Panel: VST expression of 16 BCL-2 family genes z-scored per gene across the 24 mice and averaged per group. |
| visual match | yes |
| status | resolved |
| notes | Longest chain **6 steps** (M55 → M44 → A04 → A03 → A02 → M01). The panel uses only the roster, role and 6W log2 fold change columns of M55. |

### 1h: Bcl-2 family ranked by departure

| field | content |
|---|---|
| panel | 1h |
| panel script | `figures/natmetab/fig1h_bcl2_fade.R` |
| drawn | R |
| output file | `outputs/natmetab/Fig1/Fig1h_bcl2_fade.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → ANN → M42r, M44 → M55 |
| inputs | as recorded; panel: `results/departure_from_myc_fade.rds` (`$rosters`, `$band`) |
| entry point | `data/FULL.DAT.csv`; `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design with unshrunken IHW-adjusted Wald contrasts. A02: DESeq2 fit with Ensembl gene IDs joined to MGI symbols from the cached biomaRt table. A03: Evidence classes added to the annotated gene table, gene and symbol columns unchanged. A04: Group-model contrast added to the annotated gene table, gene and symbol columns unchanged. M42r: Rosters of downstream apoptotic genes, p53-axis genes and PUMA inducers annotated with their DESeq2 contrasts. M44: Attenuation rate fitted by least squares through the origin of the 12W on the 6W log2 fold change over genes with IHW-adjusted 6W P < 0.1, absolute 6W log2 fold change at least 0.2 and mean normalised count at least 20. M55: Per-gene departure of the 12W log2 fold change from the fitted rate times the 6W effect divided by its Wald standard error, with a two-sided empirical P from the absolute departures of genes with absolute 6W log2 fold change at least 0.2 and mean normalised count at least 20. |
| visual match | yes |
| status | resolved |
| notes | No resampling (seed report); the chain ends at script 55, as STEP2_RUN.md expects. Longest chain **6 steps**. |

### 1i: *Bbc3*:*Bcl2l1* against OXPHOS priority

| field | content |
|---|---|
| panel | 1i |
| panel script | `figures/natmetab/fig1i_coupling.R` |
| drawn | R |
| output file | `outputs/natmetab/Fig1/Fig1i_coupling.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → M08, ANN → M48 → M54b |
| inputs | as recorded; panel: `results/two_timeline_verification.rds` (`$coupling_panel`, `$coupling_lines`, `$coupling_fits`, `$coupling_interaction`, `$coupling_perm`) |
| entry point | `data/FULL.DAT.csv`; `data/Mouse.MitoCarta3.0.xls`; library GMT `v1.0`; `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design with unshrunken IHW-adjusted Wald contrasts. A02: DESeq2 fit with Ensembl gene IDs joined to MGI symbols from the cached biomaRt table. A03: Evidence classes added to the annotated gene table, gene and symbol columns unchanged. A04: Group-model contrast added to the annotated gene table, gene and symbol columns unchanged. M08: mitoPPS per mouse for each MitoCarta3.0 MitoPathway from linear DESeq2-normalised counts by pairwise ratio normalisation. M48: Per-mouse OXPHOS-subunit mitoPPS, Bbc3:Bcl2l1 log2 ratio from log2 normalised counts, and epithelial and immune marker composites as mean z-scored log2 expression. M54b: Linear model of the z-scored Bbc3:Bcl2l1 log2 ratio on genotype × z-scored OXPHOS-subunit mitoPPS with epithelial and immune composites as shared covariates, the interaction tested by two-sided t-test and against 5,000 permutations of the OXPHOS axis within age. |
| visual match | yes |
| status | resolved |
| notes | The model's shared covariates are the epithelial **and** immune composites (fit "P pooled, shared covariates: epi + imm"). The published axis title and legend say "adjusted for immune content" and "immune marker scores as covariates". Recorded, not resolved here. Resampling in M54b (seed report). Longest chain **6 steps** (M54b → M48 → A04 → A03 → A02 → M01). |

### ED1a: Myc/Max/Mxd network

| field | content |
|---|---|
| panel | ED1a |
| panel script | `figures/natmetab/edfig1a_myc_network.R` |
| drawn | R |
| output file | `outputs/natmetab/EDFig1/EDFig1a_myc_network.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 |
| inputs | as recorded; panel: `results/interaction_results.rds` |
| entry point | `data/FULL.DAT.csv` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design with unshrunken Wald contrasts for genotype at each age, log2 fold change with 95% Wald interval, P values adjusted by independent hypothesis weighting. |
| visual match | yes |
| status | resolved |
| notes | Longest chain 2 steps. |

### ED1b: 12W vs 6W log2 fold change

| field | content |
|---|---|
| panel | ED1b |
| panel script | `figures/natmetab/edfig1b_myc_effect_rescaled.R` |
| drawn | R |
| output file | `outputs/natmetab/EDFig1/EDFig1b_myc_effect_rescaled.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → ANN → M44 |
| inputs | as recorded; panel: `results/collapse_module_ownership.rds` (`$collapse_genes`, `$defs`) |
| entry point | `data/FULL.DAT.csv`; `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design with unshrunken IHW-adjusted Wald contrasts. A02: DESeq2 fit with Ensembl gene IDs joined to MGI symbols from the cached biomaRt table. A03: Evidence classes added to the annotated gene table, gene and symbol columns unchanged. A04: Group-model contrast added to the annotated gene table, gene and symbol columns unchanged. M44: Least-squares fit through the origin of the 12W on the 6W MYC+ versus WT log2 fold change over genes with IHW-adjusted 6W P < 0.1, absolute 6W log2 fold change at least 0.2 and mean normalised count at least 20. |
| visual match | yes (slope and R² printed on the panel) |
| status | resolved |
| notes | Longest chain 5 steps. |

### ED1c: fGSEA NES by programme

| field | content |
|---|---|
| panel | ED1c |
| panel script | `figures/natmetab/edfig1c_nes_by_programme.R` |
| drawn | R |
| output file | `outputs/natmetab/EDFig1/EDFig1c_nes_by_programme.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → M20; M03 → M21 (legend numbers only) |
| inputs | as recorded; panel: `results/fgsea_percategory.rds` (`$fgsea`), `results/ap6_permutation_null.rds` (`$null_table`, printed for the legend, not drawn) |
| entry point | `data/FULL.DAT.csv`; library category GMTs and `provenance_table.csv` (`v1.0`); MSigDB Hallmark through `msigdbr` (package data, version not pinned in the code); `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design with unshrunken Wald contrasts. M20: fGSEA (sets of 10–500 genes, eps = 0) on the unshrunken Wald statistic of each genotype contrast, run separately per library category of fGSEA-eligible sets and for the MSigDB Hallmark sets, Benjamini–Hochberg within category. M21: Mean absolute unshrunken log2 fold change of each compartment compared against 5,000 random gene sets matched on mean-expression and dispersion deciles. |
| visual match | yes |
| status | resolved |
| notes | M20's fgsea call has no seed on its path (seed report), so the NES cannot be reproduced to the digit. The published ED1c legend quotes no number from M21. Longest chain 3 steps. |

### ED2b: gene-set library composition

| field | content |
|---|---|
| panel | ED2b |
| panel script | `figures/natmetab/edfig2b_geneset_library.R` |
| drawn | R |
| output file | `outputs/natmetab/EDFig2/EDFig2b_geneset_library.pdf` |
| Prism sheet | — |
| upstream | none: the panel script reads the library snapshot directly |
| inputs | panel: `data/genesets_from_library/provenance_table.csv` (library `v1.0`). Assertion only: `results/pathway_loading.rds` (M37). Legend count only: `results/gsva_scores.rds` (M15b). |
| entry point | `data/genesets_from_library/provenance_table.csv` (library `v1.0`, commit `cbd8f16`) |
| method | Panel: Number of library sets per primary category, each set classed as MitoCarta, curated with mitochondria or not mitochondrial from its category and name. |
| visual match | yes (nine categories, 986 sets) |
| status | resolved |
| notes | Longest chain 0 steps. |

### ED2c: PCA of per-mouse set scores

| field | content |
|---|---|
| panel | ED2c |
| panel script | `figures/natmetab/edfig2c_pathway_axis.R` |
| drawn | R |
| output file | `outputs/natmetab/EDFig2/EDFig2c_pathway_axis.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → M15a, M15b → M37 |
| inputs | as recorded; panel: `results/gsva_scores.rds` (`$expr_mat`, `$scores`, `$pathways`, `$set_meta`, `$sample_meta`), `results/pathway_loading.rds` (`$mito_classification` for colour; `$sample_pca_var`, `$loading_movement`, `$ox_gate`, `$n_sets` for assertions) |
| entry point | `data/FULL.DAT.csv`; library category GMTs and `provenance_table.csv` (`v1.0`); `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design. M15a: Variance-stabilising transformation (blind = FALSE), Ensembl IDs collapsed to mouse symbols by keeping the highest-mean row. M15b: GSVA scores (Gaussian kernel) per mouse for the GSVA-tagged library sets. M37: Each scored set classed as MitoCarta, curated with mitochondria or not mitochondrial from its library category and name. Panel: Principal component analysis (centred, unscaled) of per-mouse set scores, the mean of z-scored VST expression of each set's genes over sets with at least five genes, with each set's PC1 loading as its correlation with PC1. |
| visual match | yes |
| status | resolved |
| notes | The PCA is computed in the panel script and asserted against script 37's saved variance fractions. Longest chain 4 steps. |

### ED2d: mitoPPS, 12W against 6W

| field | content |
|---|---|
| panel | ED2d |
| panel script | `figures/natmetab/edfig2e_myc_reallocation_ages.R` |
| drawn | R |
| output file | `outputs/natmetab/EDFig2/EDFig2e_myc_reallocation_ages.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → M08 → M40a → M40b |
| inputs | as recorded; panel: `results/background_vs_myc.rds` (`$ruler`, `$regressions`) |
| entry point | `data/FULL.DAT.csv`; `data/Mouse.MitoCarta3.0.xls`; `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design. M08: mitoPPS per mouse for each MitoCarta3.0 MitoPathway from linear DESeq2-normalised counts by pairwise ratio normalisation. M40a: The mitoPPS MYC+ versus WT group difference per nuclear MitoPathway at each age. M40b: Least-squares regression across nuclear MitoPathways of the 12W on the 6W MYC+ versus WT mitoPPS difference, mtDNA pathway excluded. |
| visual match | yes (slope 0.64, R² 0.79 on the panel) |
| status | resolved |
| notes | The published letter is d. The script and its export carry the letter e (`LEGENDS.md`, ED Fig. 2 note: letters swapped on the figure, scripts left as named). Longest chain 4 steps. |

### ED2e: priority change, WT timeline against MYC effect

| field | content |
|---|---|
| panel | ED2e |
| panel script | `figures/natmetab/edfig2d_window_independent.R` |
| drawn | R |
| output file | `outputs/natmetab/EDFig2/EDFig2d_window_independent.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → M08 → M40a |
| inputs | as recorded; panel: `results/background_vs_myc.rds` (`$ruler`) |
| entry point | `data/FULL.DAT.csv`; `data/Mouse.MitoCarta3.0.xls`; `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design. M08: mitoPPS per mouse for each MitoCarta3.0 MitoPathway from linear DESeq2-normalised counts by pairwise ratio normalisation. M40a: The mitoPPS group difference per nuclear MitoPathway for genotype at 6W and for age within each genotype. Panel: Pearson correlation across pathways for each pair of contrasts drawn. |
| visual match | yes |
| status | resolved |
| notes | The published letter is e. The script and its export carry the letter d (see ED2d). Longest chain 4 steps. |

### ED2f: MitoPathways ranked by MYC effect at 6W

| field | content |
|---|---|
| panel | ED2f |
| panel script | `figures/natmetab/edfig2f_reallocation_ranked.R` |
| drawn | R |
| output file | `outputs/natmetab/EDFig2/EDFig2f_reallocation_ranked.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → M08 → M40a |
| inputs | as recorded; panel: `results/mitopps_scores.rds` (`$mitopps_pairwise`, `$pathway_tier1_map`), `results/background_vs_myc.rds` (`$ruler`) |
| entry point | `data/FULL.DAT.csv`; `data/Mouse.MitoCarta3.0.xls`; `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design. M08: mitoPPS per mouse for each MitoCarta3.0 MitoPathway from linear DESeq2-normalised counts by pairwise ratio normalisation, compared between genotypes at each age by two-sided Welch's t-test with Benjamini–Hochberg adjustment across pathways. M40a: The mitoPPS group difference per nuclear MitoPathway for genotype at each age, with its MitoCarta3.0 top-level tier. |
| visual match | yes |
| status | resolved |
| notes | Longest chain 4 steps. |

### ED2g: as ED2f, ranked by the WT 6W→12W change

| field | content |
|---|---|
| panel | ED2g |
| panel script | `figures/natmetab/edfig2g_reallocation_window_ranked.R` |
| drawn | R |
| output file | `outputs/natmetab/EDFig2/EDFig2g_reallocation_window_ranked.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → M08 → M40a |
| inputs | as recorded; panel: `results/mitopps_scores.rds` (`$mitopps_pairwise`, `$pathway_tier1_map`), `results/background_vs_myc.rds` (`$ruler`) |
| entry point | `data/FULL.DAT.csv`; `data/Mouse.MitoCarta3.0.xls`; `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design. M08: mitoPPS per mouse for each MitoCarta3.0 MitoPathway from linear DESeq2-normalised counts by pairwise ratio normalisation, compared between ages within each genotype by two-sided Welch's t-test with Benjamini–Hochberg adjustment across pathways. M40a: The mitoPPS group difference per nuclear MitoPathway for age within each genotype, with its MitoCarta3.0 top-level tier. |
| visual match | yes |
| status | resolved |
| notes | Longest chain 4 steps. |

### ED3a: downstream apoptotic genes, departure

| field | content |
|---|---|
| panel | ED3a |
| panel script | `figures/natmetab/edfig3a_fade_downstream.R` |
| drawn | R |
| output file | `outputs/natmetab/EDFig3/EDFig3a_fade_downstream.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → ANN → M42r, M44 → M55 (as 1h) |
| inputs | as recorded; panel: `results/departure_from_myc_fade.rds` (`$rosters`, `$band`, `$defs`) |
| entry point | `data/FULL.DAT.csv`; `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design with unshrunken IHW-adjusted Wald contrasts. A02: DESeq2 fit with Ensembl gene IDs joined to MGI symbols from the cached biomaRt table. A03: Evidence classes added to the annotated gene table, gene and symbol columns unchanged. A04: Group-model contrast added to the annotated gene table, gene and symbol columns unchanged. M42r: Roster of downstream execution and IAP genes annotated with their DESeq2 contrasts. M44: Attenuation rate fitted by least squares through the origin of the 12W on the 6W log2 fold change over genes changed at 6W. M55: Per-gene departure of the 12W log2 fold change from the fitted rate times the 6W effect divided by its Wald standard error, with a two-sided empirical P from the absolute departures of genes changed at 6W. |
| visual match | yes |
| status | resolved |
| notes | Longest chain **6 steps**. |

### ED3b: Bcl-2 family expression ratios

| field | content |
|---|---|
| panel | ED3b |
| panel script | `figures/natmetab/edfig3b_ratio_expected.R` |
| drawn | R |
| output file | `outputs/natmetab/EDFig3/EDFig3b_ratio_expected.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → ANN → M42p → M54c |
| inputs | as recorded; panel: `results/two_timeline_verification.rds` (`$ratios`, `$ratio_line`) |
| entry point | `data/FULL.DAT.csv`; `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design. A02: DESeq2 fit with Ensembl gene IDs joined to MGI symbols from the cached biomaRt table. A03: Evidence classes added to the annotated gene table, gene and symbol columns unchanged. A04: Group-model contrast added to the annotated gene table, gene and symbol columns unchanged. M42p: Per-mouse log2 expression ratios of nine BCL-2 family pro:anti pairs from log2 normalised counts, each fitted by a linear model on age × genotype with the genotype term at 6W tested by two-sided t-test. M54c: Least-squares fit through the origin of the 12W on the 6W genotype effect over the eight ratios other than Bbc3:Bcl2l1. |
| visual match | yes |
| status | resolved |
| notes | The fit is over the eight ratios other than *Bbc3*:*Bcl2l1* (as `LEGENDS.md` says). The manuscript legend says "the slope of the overall change of all ratios". Recorded, not resolved here. Longest chain **6 steps** (M54c → M42p → A04 → A03 → A02 → M01). |

### ED3c: *Bbc3* regulators, signed departure

| field | content |
|---|---|
| panel | ED3c |
| panel script | `figures/natmetab/edfig3c_puma_regulators.R` |
| drawn | R |
| output file | `outputs/natmetab/EDFig3/EDFig3c_puma_regulators.pdf` |
| Prism sheet | — |
| upstream | M01 → M03 → ANN → M42r, M44 → M55 (as 1h) |
| inputs | as recorded; panel: `results/departure_from_myc_fade.rds` (`$rosters`, `$band`, `$defs`) |
| entry point | `data/FULL.DAT.csv`; `results/ortholog_table.rds` |
| method | M01: DESeqDataSet built from the 24-sample gene count matrix with design ~ age × genotype, keeping genes with at least 10 counts in at least 4 samples. M03: DESeq2 negative binomial fit of the age × genotype design with unshrunken IHW-adjusted Wald contrasts. A02: DESeq2 fit with Ensembl gene IDs joined to MGI symbols from the cached biomaRt table. A03: Evidence classes added to the annotated gene table, gene and symbol columns unchanged. A04: Group-model contrast added to the annotated gene table, gene and symbol columns unchanged. M42r: Rosters of p53-axis genes and PUMA inducers annotated with their DESeq2 contrasts. M44: Attenuation rate fitted by least squares through the origin of the 12W on the 6W log2 fold change over genes changed at 6W. M55: Per-gene departure of the 12W log2 fold change from the fitted rate times the 6W effect divided by its Wald standard error, unsigned for this roster, with a two-sided empirical P from the absolute departures of genes changed at 6W. |
| visual match | yes |
| status | resolved |
| notes | Longest chain **6 steps**. |

### 3g (right): *Ppargc1a* per tumour, EV vs Pgc-1α

| field | content |
|---|---|
| panel | 3g (right) |
| panel script | `scripts/57_section3_panel_readout.R` (writes the values table) |
| drawn | **Prism** |
| output file | `outputs/orthotopic/57_fig3g_ppargc1a_prism.csv` (columns NTEV, NTPgc1a; 7 rows) |
| Prism sheet | `3g MYAZ orthotopic RNAseq counts PGC1`. Its first two columns equal the CSV to the CSV's precision. The sheet also holds a copy of the second column and a third column of three values that are not in the CSV. |
| upstream | M52s → M57c |
| inputs | M52s: `data/orthotopic_series/salmon.merged.gene_counts.tsv`. M57c: the same file; `results/orthotopic_escape_series.rds` (`$sample_table`) |
| entry point | `data/orthotopic_series/salmon.merged.gene_counts.tsv` |
| method | M52s: Sample-to-arm table for the 49 vector and CRISPR tumours parsed from the count-matrix column names. M57c: Ppargc1a counts per million per tumour from the salmon gene counts, for the NTEV and NTPgc1a arms. |
| visual match | yes (two groups of seven on a log axis) |
| status | resolved |
| notes | The test on the panel (Welch's t) is Prism's own; script 57 prints a Mann–Whitney P for comparison. Longest chain 1 step. |

### 3h (right, *Cdkn2a*): *Cdkn2a* per tumour, four groups

| field | content |
|---|---|
| panel | 3h (right, *Cdkn2a*) |
| panel script | `figures/natmetab/cdkn2a_prism_table.R` (writes the values table) |
| drawn | **Prism** |
| output file | `outputs/natmetab/EDFig5/EDFig5_prism_cdkn2a_per_animal.csv` |
| Prism sheet | `3h MYAZ orthotopic Cdkn2a cpm`: all 28 values and the four column titles equal the CSV |
| upstream | none: the panel script reads the count matrix directly |
| inputs | panel: `data/orthotopic_series/salmon.merged.gene_counts.tsv`. Printed comparison only: `results/orthotopic_escape_series.rds` (`$p53_panel`, M52m). |
| entry point | `data/orthotopic_series/salmon.merged.gene_counts.tsv` |
| method | Panel: Cdkn2a counts per million per tumour from the salmon gene counts for the NTEV, NTPgc1a, BclxL and Pgc1a_BclxL arms, with the group parse of script 52 reproduced in the script. |
| visual match | yes |
| status | resolved |
| notes | The output path and file name carry "EDFig5" (provisional figure number in the script header); the published panel is Fig. 3h right. The test on the panel (one-way ANOVA, Dunnett) is Prism's own. Longest chain 0 steps. |

### 3i (left): OXPHOS priority across arms

| field | content |
|---|---|
| panel | 3i (left) |
| panel script | `figures/natmetab/fig3i_prism_tables.R` (writes the values table) |
| drawn | **Prism** |
| output file | `outputs/natmetab/Fig3/Fig3i_prism_mitopps_contrast.csv` |
| Prism sheet | `3i Orthotopic OXPHOS mitoPPS` (XY, value with + and − error). The NTPGC1a, Bcl-xL PGC1a and KOPgc1a rows equal the CSV's `value`, `err_plus`, `err_minus`. The Bcl-xL row's value (−0.0207) equals the CSV, but its errors (+0.087, −0.05) are the CSV's `ci_high` and `−ci_low` (0.0869, 0.0502), not its `err_plus` and `err_minus` (0.1076, 0.0295). |
| upstream | M52m → M57m |
| inputs | M52m: `data/orthotopic_series/salmon.merged.gene_counts.tsv`, `data/Mouse.MitoCarta3.0.xls`. M57m: `results/orthotopic_escape_series.rds` (`$rulers`). Panel: `results/orthotopic_section3_panels.rds` (`$summary_numbers`) |
| entry point | `data/orthotopic_series/salmon.merged.gene_counts.tsv`; `data/Mouse.MitoCarta3.0.xls` |
| method | M52m: OXPHOS-subunit mitoPPS per tumour from DESeq2 size-factor-normalised linear counts of the 49 vector and CRISPR tumours, each arm compared with its matched control as the difference of medians with a 2.5th–97.5th percentile interval from 5,000 bootstrap resamples. M57m: Script 52's mitoPPS contrasts and bootstrap intervals copied per arm and matched control. Panel: Each contrast tabulated with its distances to the interval ends for Prism. |
| visual match | partial (four arms and values as the CSV; the Bcl-xL error bar as entered in Prism, above) |
| status | resolved |
| notes | The manifest marks this row `script 52 ?`. The output-file values trace to script 52's `boot_diff` through script 57, and no other script writes them. The Prism Bcl-xL error entries do not match any written file. That row is left as it is in `docs/panels.md`. The comments in `fig3i_prism_tables.R` call the Ppargc1a table "Fig. 3i LEFT" and the mitoPPS contrast "RIGHT"; the published figure has them the other way round. Resampling in M52m (seed report). Longest chain 2 steps. |

### 3i (right): *Ppargc1a* per tumour, three arms

| field | content |
|---|---|
| panel | 3i (right) |
| panel script | `figures/natmetab/fig3i_prism_tables.R` (writes the values table) |
| drawn | **Prism** |
| output file | `outputs/natmetab/Fig3/Fig3i_prism_retained_dose.csv` |
| Prism sheet | `3i Orthotopic Ppargc1a retained`: all 28 values equal the CSV |
| upstream | M52s → M57c |
| inputs | M52s: `data/orthotopic_series/salmon.merged.gene_counts.tsv`. M57c: the same file; `results/orthotopic_escape_series.rds` (`$sample_table`). Panel: `results/orthotopic_section3_panels.rds` (`$per_animal`) |
| entry point | `data/orthotopic_series/salmon.merged.gene_counts.tsv` |
| method | M52s: Sample-to-arm table for the 49 vector and CRISPR tumours parsed from the count-matrix column names. M57c: Ppargc1a counts per million per tumour from the salmon gene counts. Panel: The per-tumour values tabulated one column per arm for Prism. |
| visual match | yes |
| status | resolved |
| notes | The NTPgc1a column equals the NTPgc1a column of 3g right (the same data, as the manifest says). The table has four arms (BclxL, KOPgc1a, NTPgc1a, Pgc1a_BclxL). Longest chain 2 steps. |

### ED5d: 35 PGC-1α-linked genes

| field | content |
|---|---|
| panel | ED5d |
| panel script | `figures/natmetab/edfig5d_invasion_genes.R` |
| drawn | R |
| output file | `outputs/natmetab/EDFig5/EDFig5d_invasion_genes.pdf` |
| Prism sheet | — |
| upstream | M52s → M58 |
| inputs | M52s: `data/orthotopic_series/salmon.merged.gene_counts.tsv`. M58: the same file; `results/orthotopic_escape_series.rds` (`$sample_table`). Panel: `results/orthotopic_tf_activity.rds` (`$heatmap`, `$genes`) |
| entry point | `data/orthotopic_series/salmon.merged.gene_counts.tsv` |
| method | M52s: Sample-to-arm table for the 49 vector and CRISPR tumours parsed from the count-matrix column names. M58: DESeq2 Wald fit (~ arm) of the 21 vector-series tumours, keeping genes with at least 10 counts in at least 2 tumours, with IHW-adjusted contrasts of Bcl-xL + Pgc-1α against each control, variance-stabilised expression (blind = FALSE) z-scored per gene and averaged per arm, and fgsea multilevel of the 22-gene signature on the Wald statistic. |
| visual match | yes (identical to the archived export) |
| status | resolved |
| notes | `set.seed(42)` before each fgsea call (seed report). Script 58 also reads `data/collectri_mouse/` for TF activity, which is not on this panel's path. Longest chain 2 steps. |

---

## Cross-repository inputs

None. No `myc_mouse` panel reads an object produced in another repository. The library
GMTs and `provenance_table.csv` are `mammary_geneset_library` objects at `v1.0` (termini).

## For the summary: the orthotopic tumour panels

- All five rows (3g right, 3h right, 3i left, 3i right, ED5d) read one count file,
  `data/orthotopic_series/salmon.merged.gene_counts.tsv`.
- **No DESeq2 object is shared between them.**
  - 3g right and 3i right are counts per million (script 57).
  - 3h right is counts per million computed in `cdkn2a_prism_table.R`.
  - 3i left is mitoPPS from script 52's own 49-sample DESeqDataSet, used for size factors
    only (`estimateSizeFactors`, no `DESeq()`).
  - ED5d is the one DESeq2 Wald fit in the series (script 58, 21 vector-series tumours,
    design ~ arm).
- Scripts 57 and 58 take their sample-to-arm table from script 52's saved object. The
  Cdkn2a table script re-parses the column names itself.

## Counts

| status | n |
|---|---|
| resolved | 24 |
| ambiguous | 0 |
| not found | 0 |

Drawn in Prism: 5 (1b (ii), 3g right, 3h right *Cdkn2a*, 3i left, 3i right). Drawn in R: 19.

Distinct upstream analysis scripts reached: 22. They are 01, 03, the archived main-pipeline
02, 03 and 04, then 08, 15, 20, 21, 32, 37, 40, 42, 43, 44, 48, 52, 54, 55, 56, 57 and 58.
Script 57 also writes the 3g right values table. Script 21 feeds ED1c's printed legend
numbers only.

---

## Self-checks (docs/panels.md), run on this note

| check | result |
|---|---|
| every `code` panel assigned to `myc_mouse` has a row, with `drawn` filled | pass: 24 of 24 rows, `drawn` filled in all |
| every named script exists in its repo | pass: every script and helper named was found under `src/myc_mouse/` at the tag |
| every upstream chain terminates at a declared entry point | **fail**, see failures 1–3 |
| every method field holds one sentence per step, and no field is empty | pass: one sentence per listed step (and per computing panel script) in every row; no empty cell. `Prism sheet` reads "—" in the 19 R-drawn rows, where it does not apply |
| no method sentence carries a result, a significance claim or an interpretation | pass: the thresholds named (IHW P < 0.1, absolute log2 fold change ≥ 0.2, mean count ≥ 20, ≥ 10 counts in ≥ 2 or ≥ 4 samples) select genes and report no outcome |
| every output file named is present on disk | pass for every file named: all 24 are under `archive/myc_mouse/outputs/`. See failure 4 for the one Prism-drawn row with no values table |
| no script appears under two different names | pass. ED2d is drawn by `edfig2e_myc_reallocation_ages.R` and ED2e by `edfig2d_window_independent.R`; each script carries one name throughout |

### Failures (listed, not fixed)

1. **`results/ortholog_table.rds` is not a declared entry point.** It is the Ensembl BioMart
   query cached by script 01 (`useMart("ensembl")`, no release pinned; archived copy dated
   2026-02-07). It terminates the chains of 1d, 1e, 1f, 1g, 1h, 1i, ED1b, ED1c, ED2c, ED2d,
   ED2e, ED2f, ED2g, ED3a, ED3b and ED3c, through M08, M15, M20 and ANN. `docs/panels.md`
   ("What goes in `data/`") names only the count matrix, the GMTs and the gene-to-pathway
   mapping as entry points.
2. **MSigDB Hallmark is read at run time through `msigdbr`** (M20, M21; ED1c), with no file
   and no version pinned in the code. It is not a declared entry point.
3. **The helper `functions/reconcile_gene_symbols.R` reads `org.Mm.eg.db`** (alias map) and
   MitoCarta3.0 sheet 2, besides the ortholog table. It is sourced on the paths of M15, M20,
   M32, M40, M43, M48, M52, M54, M55, M56 and M57. Neither the helper nor `org.Mm.eg.db` is a
   declared entry point.
4. **1b (ii) is drawn in Prism, but no values table written by any script was found.** The
   `output file` field names the R export instead. Equality of the Prism values with the
   DESeq2-normalised counts was judged on ranges, not checked to the digit.

### Notes carried to the summary (not failures of the checks)

- Six rows reach the count matrix exactly at step 6: 1g, 1h, 1i, ED3a, ED3b and ED3c, all
  through the annotation lineage ANN (archived main-pipeline 02 → 03 → 04).
- `results/combined_df_annotated.rds` (2026-02-07) predates the archived
  `results/dds_int.rds` (2026-02-26). The symbol and gene columns read downstream are the
  only part used.
- Two manuscript legends differ from the code. 1i: the model adjusts for epithelial and
  immune composites; the legend says immune. ED3b: the fit uses eight ratios; the legend says
  "all ratios".
- 3i left: in the Prism sheet, the Bcl-xL row's error entries are the interval ends, not the
  distances written in the CSV.
