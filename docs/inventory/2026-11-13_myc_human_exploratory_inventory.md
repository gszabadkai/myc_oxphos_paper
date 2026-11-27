# Inventory: myc_human_exploratory

Step 2 of the consolidation (`docs/consolidation/STEP2_RUN.md`), second of the three
repository passes. The record follows `docs/panels.md` v3.1, "Record, one row per panel".

| | |
|---|---|
| Date | 2026-11-13 |
| Repository | `myc_human_exploratory`, tag `paper-final`, commit `2c49de2fcf61371871c0aa0e3ce6144777a1bf6e` (`manifests/source_commits.txt`) |
| Code read from | `~/work/myc_consolidation/src/myc_human_exploratory/` |
| Saved objects and exports read from | `~/work/myc_consolidation/archive/myc_human_exploratory/` |
| Published panels compared against | `~/work/myc_consolidation/figures/NM_Fig4.pdf`, `NM_Extended_Data_Fig6.pdf`; `NM_all_figs.prism` (no sheet for any panel below) |
| Manuscript read | `~/work/myc_consolidation/manuscript/2026-11-13_nat_metab_tab.md`, **Doc revision modified 2026-11-13T10:59:51Z** |
| Code panels in this repository | 8 (4f, 4g, 4i, 4j, ED6a, ED6b, ED6c, ED6d) |
| Leads used | `docs/2026-11-11_human_datasets_sources.md` (this repository); `myc_human_exploratory/docs/legends/2026-11-06_panel_inventory_and_stats.md`. The chains below were read from the code, not taken from these. |

Nothing was run. Visual matches were made against the archived exports (PDF and the PNG
written beside each). Values were compared by reading the archived CSV tables.

## Conventions used in this note

The same conventions as the `myc_mouse` note, with one addition for the repository
boundary.

- **Step**, **slot-level tracing** and **step count**: as in
  `2026-11-13_myc_mouse_inventory.md`. Files read only by an assertion, or only for labels,
  are named under "notes", not as steps.
- **Cross-repository inputs.** Every human expression matrix, score, covariate table and
  outcome frame enters this repository from `myc_human_validation`, in one of two ways:
  - as the copies in `data/from_validation/` (taken from validation `d3ac60e` on
    2026-08-31);
  - by direct read of the validation working copy at run time, through absolute paths
    `/Users/gs/code/myc_human_validation/results/…` in E34, E39, E40, E41 and E43.

  Each is recorded on this side as "input: `<file>` from myc_human_validation". The chain is
  handed over at that file, and its producer is traced in the `myc_human_validation` note.
  For the working-copy reads, the archived copy under `archive/myc_human_validation/results/`
  was used, and the working copy was not opened.
- Step counts below are for this repository's side of the chain, up to the hand-off. The
  joined length is given in the summary.
- **Helpers.** These are sourced, produce no file and are not counted as steps:
  `scripts/E00_setup_packages.R` (paths, packages, `PROJECT_SEED = 20260831`),
  `functions/gene_matrix.R` (gene-row resolution) and `functions/mitopps.R` (mitoPPS, used
  by E02).
- Paths are relative to the repository (code) or to `archive/myc_human_exploratory/` (data,
  `results/`, `outputs/`).

---

## Cross-repository inputs (consumer side)

| file read here | from | read by (on a panel's path) |
|---|---|---|
| `data/from_validation/tcga_brca_covariates.rds` | myc_human_validation | X01 |
| `data/from_validation/tcga_brca_mito_scores.rds` | myc_human_validation | X01, X02, X34, X47, X49 |
| `data/from_validation/tcga_brca_myc_scores.rds` | myc_human_validation | X01 |
| `data/from_validation/tcga_brca_vst.rds` | myc_human_validation | X02 |
| `data/from_validation/tcga_brca_linear.rds` | myc_human_validation | X02, X34, X47, X49, E56 |
| `data/from_validation/scanb_vst.rds` | myc_human_validation | X02 |
| `data/from_validation/scanb_linear.rds` | myc_human_validation | X02, X34, X47, X49, E56 |
| `data/from_validation/scanb_pheno.rds` | myc_human_validation | X01, X02, X34, X41 (symbol map), X47, X49, E56 |
| `data/from_validation/g1_overlap_audit.rds` | myc_human_validation | X02 |
| `results/state_definition.rds` (working-copy path; archived copy read) | myc_human_validation | X34 |
| `results/neoadjuvant_cohorts.rds` (working-copy path; archived copy read) | myc_human_validation | X39 |
| `results/h4_outcome_models.rds` (working-copy path; archived copy read) | myc_human_validation | X39, X40, X43 |
| `results/g1_overlap_audit.rds` (working-copy path; archived copy read) | myc_human_validation | X41 |
| `data/from_validation_g2/g2_cnv_cooccurrence.rds` | myc_human_validation | E54, which draws **Fig. 4h**. The manifest assigns 4h to `myc_human_validation`, so its row is in that note. |

---

## Shared steps

| step | script | slot read downstream | inputs on that slot's path | method (one sentence) |
|---|---|---|---|---|
| X01 | `scripts/E01_load_and_assert.R` | `results/frames.rds` `$frames` | input: `tcga_brca_covariates.rds`, `tcga_brca_mito_scores.rds`, `tcga_brca_myc_scores.rds`, `scanb_pheno.rds` from myc_human_validation | Per-tumour covariate frames (PAM50 subtype, tumour purity and leukocyte fraction in TCGA-BRCA; PAM50 subtype in SCAN-B) joined to the validation study's scores. |
| X02 | `scripts/E02_score_cohorts.R` | `results/set_definitions.rds`, `results/scanb_scores.rds`, `results/new_set_scores.rds` | input: `tcga_brca_vst.rds`, `tcga_brca_linear.rds`, `tcga_brca_mito_scores.rds` (arm and covariate sets), `scanb_vst.rds`, `scanb_linear.rds`, `scanb_pheno.rds`, `g1_overlap_audit.rds` (Felsher and CollecTRI MYC sets) from myc_human_validation; `data/genesets_myc_human/myc_signature_genesets.gmx` (library `v1.0`); `data/collectri_human/collectri_human_omnipath.tsv.gz` (OmniPath download); MSigDB Hallmark through `msigdbr` at run time | GSVA scores (Gaussian kernel, VST input, one call per cohort with the gene universe pinned) for the MYC activity sets with mitochondrial genes removed and, in SCAN-B, for the OXPHOS-subunit and proliferation sets, with OXPHOS-subunit mitoPPS on linear normalised counts and univariate-linear-model activity of the CollecTRI MYC regulon. |
| X34 | `scripts/E34_quadrant_configuration.R` | `results/e34_quadrant_configuration.rds` `$analysis_frames`, `$groups`, `$contrasts` | `results/frames.rds` (X01); `results/new_set_scores.rds`, `results/scanb_scores.rds` (X02); input: `results/state_definition.rds`, `tcga_brca_mito_scores.rds`, `scanb_pheno.rds`, `tcga_brca_linear.rds`, `scanb_linear.rds` from myc_human_validation | Analysis sets (TCGA-BRCA tumours complete on subtype, purity and leukocyte fraction; SCAN-B tumours with a PAM50 call) and MYC × OXPHOS quadrants from the validation study's frozen state constructor, with quadrant means of Blom-scored log2 expression of twelve BCL-2 family genes and the six-gene signature from linear models on quadrant and subtype (plus purity and leukocyte fraction in TCGA-BRCA), without (m1) and with (m3) proliferation. |
| X46 | `scripts/E46_fig4_quadrant_heatmap.R` | `results/e46_fig4_quadrant_panels.rds` `$strip` | `results/e34_quadrant_configuration.rds` (X34) | Signature quadrant means and 95% intervals from E34's m1 and m3 models assembled per cohort and OXPHOS split. |
| X47 | `scripts/E47_mutual_adjustment.R` | `results/e47_mutual_adjustment.rds` `$coefficient_matrix`, `$vcov`, `$results`, `$frame`, section 9 display frames | `results/e34_quadrant_configuration.rds` `$analysis_frames` (X34); `results/new_set_scores.rds`, `results/scanb_scores.rds`, `results/set_definitions.rds` (X02); input: `tcga_brca_mito_scores.rds`, `scanb_pheno.rds`, `tcga_brca_linear.rds`, `scanb_linear.rds` from myc_human_validation | Ordinary least-squares models of each Blom-scored gene and of the signature on Blom-scored OXPHOS (GSVA level or mitoPPS priority), a MYC activity score and the subtype spine (plus purity and leukocyte fraction in TCGA-BRCA), with proliferation added at rung m3, t-based 95% intervals, and for BCL2L1 minus BBC3 a 2,000-resample paired bootstrap of tumours. |
| X48a | `scripts/E48_separation_and_fig4g.R` | `results/e48_separation_and_fig4g.rds` `$coefficients` | `results/e47_mutual_adjustment.rds` (X47) | Coefficients and 95% intervals of E47's m1 and m3 gene fits re-read from the saved coefficient and variance matrices without refitting. |
| X48b | `scripts/E48_separation_and_fig4g.R` | `results/e48_separation_and_fig4g.rds` `$c3`, `$displays$ed_b_coefficients`, `$displays$ed_b_difference` | `results/e47_mutual_adjustment.rds` (X47: frame, m3 fits, section 9 bootstrap) | OXPHOS coefficient of BCL2L1 minus that of BBC3 at m3, with a 2,000-resample paired bootstrap of tumours reseeded per cell (`PROJECT_SEED + k`), set beside E47's m1 values. |
| X48c | `scripts/E48_separation_and_fig4g.R` | `results/e48_separation_and_fig4g.rds` `$displays$ed_a`, `$displays$ed_a_e39` | `results/e47_mutual_adjustment.rds` (X47 frame); `results/e39_prepare_and_gate.rds` `$gate` (X39) | Spearman correlations among the two OXPHOS scores, four MYC activity scores and proliferation in each cohort's analysis set, with E39's correlations of the reference MYC score and proliferation in the three neoadjuvant cohorts. |
| X49a | `scripts/E49_signature_and_fig4g.R` | `results/e49_signature_and_fig4g.rds` heatmap cells (`ed_f_a`; `ALLX`) | `results/e47_mutual_adjustment.rds` (X47: signature fits, frame); `results/e48_separation_and_fig4g.rds` `$coefficients` (X48a: twelve genes); `results/scanb_scores.rds`, `results/set_definitions.rds` (X02); input: `tcga_brca_mito_scores.rds`, `scanb_pheno.rds`, `tcga_brca_linear.rds`, `scanb_linear.rds` from myc_human_validation | The m3 coefficients on OXPHOS level (GSVA), MYC activity (reference score) and proliferation per gene and for the signature, assembled from E47 (signature) and E48 (twelve genes), with BAX, BAK1 and BOK fitted by E47's model. |
| X49b | `scripts/E49_signature_and_fig4g.R` | `results/e49_signature_and_fig4g.rds` `$fig1i` (summary, deciles) | `results/e47_mutual_adjustment.rds` (X47 frame and fits); `results/e48_separation_and_fig4g.rds` `$c3` (X48b) | BBC3 minus BCL2L1 and OXPHOS mitoPPS each residualised on the reference MYC score, proliferation and the subtype spine (plus purity and leukocyte fraction in TCGA-BRCA), with the partial-regression slope, its interval taken from E48's bootstrap, and residual means in deciles of residualised OXPHOS. |
| X49c | `scripts/E49_signature_and_fig4g.R` | `results/e49_signature_and_fig4g.rds` `$raw_correlations` | `results/e47_mutual_adjustment.rds` (X47 frame); input: `tcga_brca_linear.rds`, `scanb_linear.rds`, `scanb_pheno.rds` from myc_human_validation | Spearman correlations of the fifteen genes and the signature with the seven scores in each cohort's analysis set. |
| X39 | `scripts/E39_prepare_and_gate.R` | `results/e39_prepare_and_gate.rds` `$frame`, `$prolif`, `$gate` | `results/set_definitions.rds` (X02, proliferation set); input: `results/neoadjuvant_cohorts.rds`, `results/h4_outcome_models.rds` from myc_human_validation | Proliferation GSVA scores (Gaussian kernel) in the three neoadjuvant cohorts joined to the validation study's OXPHOS and MYC scores and covariates, with Spearman correlations of OXPHOS and of the reference MYC score with proliferation. |
| X40 | `scripts/E40_ladder.R` | `results/e40_ladder.rds` `$pcr`, `$meta` | `results/e39_prepare_and_gate.rds` (X39); input: `results/h4_outcome_models.rds` from myc_human_validation | Logistic regression of pCR on the standardised OXPHOS score with the subtype and treatment spine in each cohort (rung m0), pooled by DerSimonian–Laird inverse-variance meta-analysis with I². |
| X41 | `scripts/E41_metabric_ladder.R` | `results/e41_metabric_ladder.rds` `$frame`, `$ladder`, `$er_stratified` | `data/menegollo_biclusters/METABRIC_DATA.RData` (author's copy; Synapse `syn1757063`); `results/set_definitions.rds` (X02); input: `scanb_pheno.rds` (symbol map), `results/g1_overlap_audit.rds` from myc_human_validation | GSVA scores (Gaussian kernel) of the OXPHOS-subunit and proliferation sets on the METABRIC matrix, and Cox proportional-hazards models of breast-cancer-specific death on the standardised scores with the PAM50 spine, in all patients and by ER status (IHC, with ER expression as a second definition). |
| X43 | `scripts/E43_retrieve_proliferation_coefficient.R` | `results/e43_proliferation_coefficient.rds` `$fits`, `$prolif_focused`, `$meta` | `results/e39_prepare_and_gate.rds` (X39); `results/e41_metabric_ladder.rds` (X41); input: `results/h4_outcome_models.rds` from myc_human_validation | Rung m1 logistic (pCR) and Cox (METABRIC) models refitted with OXPHOS and proliferation together, both coefficients kept, and pooled across the three pCR cohorts by DerSimonian–Laird meta-analysis. |
| X44 | `scripts/E44_contrast_test.R` | `results/e44_contrast_test.rds` `$pcr`, `$metabric`, `$meta` | `results/e43_proliferation_coefficient.rds` (X43) | Within-model contrast of the proliferation minus the OXPHOS coefficient of each m1 fit, with variance from that model's covariance matrix, as a ratio of odds or hazard ratios with 95% interval, pooled across the pCR cohorts. |
| X45 | `scripts/E45_fig4_human_panels.R` | `results/e45_fig4_human_panels.rds` `$plot_frame`, `$exposure_rho`, `$contrast_column` | `results/e39_prepare_and_gate.rds` (X39); `results/e40_ladder.rds` (X40); `results/e41_metabric_ladder.rds` (X41); `results/e43_proliferation_coefficient.rds` (X43); `results/e44_contrast_test.rds` (X44) | Odds and hazard ratios per within-cohort SD for OXPHOS alone (m0), OXPHOS and proliferation together (m1) and their ratio, assembled per cohort or stratum with the pooled row and I². |

---

## Panel rows

### 4f: fifteen BCL-2 genes and the signature, standardised coefficients

| field | content |
|---|---|
| panel | 4f |
| panel script | `scripts/E50_fig4g_in_fig1g_style.R` (its panel `ed_f`) |
| drawn | R |
| output file | `outputs/figures/E50_bcl2_family_heatmap_reference_score.pdf` |
| Prism sheet | — |
| upstream | X01, X02 → X34 → X47 → X48a → X49a |
| inputs | as recorded per step; panel: `results/e49_signature_and_fig4g.rds` |
| entry point | No file on this side: the scores on this panel's path (OXPHOS level, the reference MYC score built from the Felsher set in `g1_overlap_audit.rds`, proliferation) and the expression matrices all enter from myc_human_validation; the entry points are in that note. |
| method | X01: Per-tumour covariate frames (PAM50 subtype, tumour purity and leukocyte fraction in TCGA-BRCA; PAM50 subtype in SCAN-B) joined to the validation study's scores. X02: GSVA scores (Gaussian kernel, VST input) for the MYC activity sets with mitochondrial genes removed and, in SCAN-B, for the OXPHOS-subunit and proliferation sets, with OXPHOS-subunit mitoPPS on linear normalised counts and univariate-linear-model activity of the CollecTRI MYC regulon. X34: Analysis sets (TCGA-BRCA tumours complete on subtype, purity and leukocyte fraction; SCAN-B tumours with a PAM50 call) and MYC × OXPHOS quadrants from the validation study's frozen state constructor. X47: Ordinary least-squares models of each Blom-scored gene and of the signature on Blom-scored OXPHOS, a MYC activity score and the subtype spine (plus purity and leukocyte fraction in TCGA-BRCA), with proliferation added at rung m3 and t-based 95% intervals. X48a: Coefficients and 95% intervals of E47's m1 and m3 gene fits re-read without refitting. X49a: The m3 coefficients on OXPHOS level (GSVA), MYC activity (reference score) and proliferation per gene and for the signature, assembled from E47 and E48, with BAX, BAK1 and BOK fitted by E47's model. |
| visual match | yes. All 96 printed cells of E50's `ed_f` (`outputs/tables/E50_heatmap_cells.csv`, 15 genes and the signature, 6 columns) equal the published 4f. E50's panel `fig4g` (the MYC_UP.V1_UP score) differs in 41 of the 90 gene cells, e.g. BAX OXPHOS SCAN-B +0.2 against the published +0.3. |
| status | resolved |
| notes | The manifest marks this row `E47 ?`. The fits are E47's: X49a re-reads E47 for the signature and E48 for the twelve genes, and E48 re-reads E47. The drawing script is E50. The two E50 variants differ in the MYC activity score (`M_a`, FELSHER__MITOSTRIP, against `clean`, MYC_UP.V1_UP__MITOSTRIP) and also in the printed cells, so the visual match separates them. The row is left as it is in `docs/panels.md`. The human sources note (section 4) says MYC_UP.V1_UP is "the reference MYC activity score in Fig. 4f and 4g"; the code calls `M_a` (Felsher) the reference score, and the published 4f values are the `M_a` model's. The binding code, signature brackets and labels on the published panel were added in Illustrator (E50 header, item 3). Longest chain on this side: 5 steps (X49a → X48a → X47 → X34 → X02 or X01). |

### 4g: *BBC3*:*BCL2L1* against OXPHOS priority

| field | content |
|---|---|
| panel | 4g |
| panel script | `scripts/E52_puma_bclxl_panel_26mm.R` |
| drawn | R |
| output file | `outputs/figures/E52_puma_bclxl_against_priority_26mm.pdf` |
| Prism sheet | — |
| upstream | X01, X02 → X34 → X47 → X48b → X49b |
| inputs | as recorded per step; panel: `results/e49_signature_and_fig4g.rds` (`$fig1i`) |
| entry point | No file on this side: every input on this panel's path enters from myc_human_validation (see that note). |
| method | X01: Per-tumour covariate frames joined to the validation study's scores. X02: GSVA scores (Gaussian kernel, VST input) for the MYC activity sets with mitochondrial genes removed and, in SCAN-B, the OXPHOS-subunit and proliferation sets, with OXPHOS-subunit mitoPPS on linear normalised counts. X34: Analysis sets and MYC × OXPHOS quadrants from the validation study's frozen state constructor. X47: Ordinary least-squares models of each Blom-scored gene on Blom-scored OXPHOS, a MYC activity score and the subtype spine (plus purity and leukocyte fraction in TCGA-BRCA), with proliferation at rung m3. X48b: OXPHOS coefficient of BCL2L1 minus that of BBC3 at m3 with a 2,000-resample paired bootstrap of tumours reseeded per cell. X49b: BBC3 minus BCL2L1 and OXPHOS mitoPPS each residualised on the reference MYC score, proliferation and the subtype spine (plus purity and leukocyte fraction in TCGA-BRCA), with the partial-regression slope and residual means in deciles of residualised OXPHOS. Panel: Two-sided t-test of each cohort's slope from the partial correlation. |
| visual match | yes. The published panel has E52's layout (key above the plot; axis titles without "adjusted"), and its P values (0.017; 7.8 × 10⁻⁹) are E52's `outputs/tables/E52_slopes_and_p.csv`. E51's export (key inside the plot, axis titles ending "adjusted") does not match. |
| status | resolved |
| notes | The manifest marks this row `E48/E49 ?`. Both are upstream: E49 computes the drawn slopes and decile means, and E48's bootstrap supplies the slope interval stored beside them (not drawn). The drawing script is E52. E51 writes the same slopes table (`E51_slopes_and_p.csv` and `E52_slopes_and_p.csv` are byte-identical) and differs only in appearance. The row is left as it is in `docs/panels.md`. Resampling: E48's C3 bootstrap, seeds 20260833 (TCGA) and 20260835 (SCAN-B) (seed report). Longest chain on this side: 5 steps. |

### 4i: pCR odds ratios, three cohorts, meta-analysis

| field | content |
|---|---|
| panel | 4i |
| panel script | `scripts/E57_outcome_forest_panels.R` |
| drawn | R |
| output file | `outputs/figures/E57_pcr_forest.pdf` |
| Prism sheet | — |
| upstream | X02 → X39 → X40, X43 → X44 → X45 |
| inputs | as recorded per step; panel: `results/e45_fig4_human_panels.rds` |
| entry point | No file on this side: `results/neoadjuvant_cohorts.rds`, `results/h4_outcome_models.rds` and `tcga_brca_mito_scores.rds` (proliferation set) enter from myc_human_validation (see that note). |
| method | X02: The proliferation set definition carried from the validation study's TCGA-BRCA score object into the shared set definitions. X39: Proliferation GSVA scores in the three neoadjuvant cohorts joined to the validation study's OXPHOS scores and covariates. X40: Logistic regression of pCR on the standardised OXPHOS score with the subtype and treatment spine in each cohort (rung m0), pooled by DerSimonian–Laird inverse-variance meta-analysis with I². X43: Rung m1 logistic models refitted with OXPHOS and proliferation together, both coefficients kept, and pooled by DerSimonian–Laird meta-analysis. X44: Within-model contrast of the proliferation minus the OXPHOS coefficient of each m1 fit, with variance from that model's covariance matrix, as a ratio of odds ratios with 95% interval. X45: Odds ratios per within-cohort SD for OXPHOS alone (m0), OXPHOS and proliferation together (m1) and their ratio, assembled per cohort with the pooled row and I². |
| visual match | yes |
| status | resolved |
| notes | E39, E40 and E43 read the validation `results/` objects through absolute paths into the validation working copy. E43 reads E40 only to assert its refit against E40's stored values. Longest chain on this side: 5 steps (X45 → X44 → X43 → X39 → X02). |

### 4j: METABRIC hazard ratios by stratum

| field | content |
|---|---|
| panel | 4j |
| panel script | `scripts/E57_outcome_forest_panels.R` |
| drawn | R |
| output file | `outputs/figures/E57_metabric_survival_forest.pdf` |
| Prism sheet | — |
| upstream | X02 → X41 → X43 → X44 → X45 |
| inputs | as recorded per step; panel: `results/e45_fig4_human_panels.rds` |
| entry point | `data/menegollo_biclusters/METABRIC_DATA.RData` (author's copy, md5 `1d1069ef983b6609e5c9037d1f584a2d`; Synapse `syn1757063`, controlled access). Beyond the boundary: `scanb_pheno.rds`, `results/g1_overlap_audit.rds`, `tcga_brca_mito_scores.rds` (set definitions) from myc_human_validation. |
| method | X02: OXPHOS-subunit and proliferation set definitions carried from the validation study's TCGA-BRCA score object. X41: GSVA scores (Gaussian kernel) of the OXPHOS-subunit and proliferation sets on the METABRIC matrix, and Cox proportional-hazards models of breast-cancer-specific death on the standardised scores with the PAM50 spine, in all patients and by ER status (IHC, with ER expression as a second definition). X43: Rung m1 Cox models refitted with OXPHOS and proliferation together, both coefficients kept. X44: Within-model contrast of the proliferation minus the OXPHOS coefficient of each m1 fit, with variance from that model's covariance matrix, as a ratio of hazard ratios with 95% interval. X45: Hazard ratios per within-cohort SD for OXPHOS and proliferation together (m1) and their ratio, assembled per stratum. |
| visual match | yes (no open circles, as published) |
| status | resolved |
| notes | X41 also loads `METABRIC_starting_data_final_corr_groups.Rdata` for its forkscale rungs, which are not on this panel's path. Longest chain on this side: 5 steps. |

### ED6a: Spearman correlations among the scores

| field | content |
|---|---|
| panel | ED6a |
| panel script | `scripts/E53_half_width_ed_panels.R` |
| drawn | R |
| output file | `outputs/figures/E53_score_correlations_half_width.pdf` |
| Prism sheet | — |
| upstream | X01, X02 → X34 → X47; X02 → X39 → X48c |
| inputs | as recorded per step; panel: `results/e48_separation_and_fig4g.rds` (`$displays$ed_a`, `$displays$ed_a_e39`) |
| entry point | On this side: `data/genesets_myc_human/myc_signature_genesets.gmx` (library `v1.0`; MYC_UP.V1_UP); `data/collectri_human/collectri_human_omnipath.tsv.gz` (OmniPath download; CollecTRI MYC regulon); MSigDB Hallmark MYC targets through `msigdbr` at run time. Beyond the boundary: validation inputs, including `results/neoadjuvant_cohorts.rds`. |
| method | X01: Per-tumour covariate frames joined to the validation study's scores. X02: GSVA scores (Gaussian kernel, VST input) for the MYC activity sets and, in SCAN-B, the OXPHOS-subunit and proliferation sets, with OXPHOS-subunit mitoPPS on linear normalised counts and CollecTRI MYC regulon activity. X34: Analysis sets of the two cohorts. X47: The per-tumour analysis frame of Blom-scored OXPHOS, MYC activity and proliferation scores. X39: Proliferation GSVA scores in the three neoadjuvant cohorts, with Spearman correlations of the reference MYC score with proliferation. X48c: Spearman correlations among the two OXPHOS scores, four MYC activity scores and proliferation in each cohort's analysis set. |
| visual match | yes (all printed correlations as the export) |
| status | resolved |
| notes | Longest chain on this side: 4 steps (X48c → X47 → X34 → X02). |

### ED6b: *BCL2L1* and *BBC3* on OXPHOS with MYC fixed, and the difference

| field | content |
|---|---|
| panel | ED6b |
| panel script | `scripts/E53_half_width_ed_panels.R` |
| drawn | R |
| output file | `outputs/figures/E53_bcl2l1_against_bbc3_half_width.pdf` |
| Prism sheet | — |
| upstream | X01, X02 → X34 → X47 → X48b |
| inputs | as recorded per step; panel: `results/e48_separation_and_fig4g.rds` (`$displays$ed_b_coefficients`, `$displays$ed_b_difference`) |
| entry point | No file on this side: every input on this panel's path enters from myc_human_validation (see that note). |
| method | X01: Per-tumour covariate frames joined to the validation study's scores. X02: GSVA scores (Gaussian kernel, VST input) for the MYC activity sets and, in SCAN-B, the OXPHOS-subunit and proliferation sets, with OXPHOS-subunit mitoPPS on linear normalised counts. X34: Analysis sets of the two cohorts. X47: Ordinary least-squares models of Blom-scored BCL2L1 and BBC3 on Blom-scored OXPHOS (level or priority), the reference MYC score and the subtype spine (plus purity and leukocyte fraction in TCGA-BRCA), with proliferation at rung m3, and for BCL2L1 minus BBC3 at m1 a 2,000-resample paired bootstrap of tumours. X48b: The same difference at m3 with a 2,000-resample paired bootstrap of tumours reseeded per cell, set beside E47's m1 values. |
| visual match | yes |
| status | resolved |
| notes | The coefficient bars are model-based 95% intervals; only the difference carries bootstrap intervals (seed report). Seeds 20260832 to 20260835 (E47:706, E48:742). Longest chain on this side: 4 steps. |

### ED6c: unadjusted correlations, 15 genes and the signature

| field | content |
|---|---|
| panel | ED6c |
| panel script | `scripts/E55_raw_correlations_heatmap.R` |
| drawn | R |
| output file | `outputs/figures/E55_raw_correlations_heatmap.pdf` |
| Prism sheet | — |
| upstream | X01, X02 → X34 → X47 → X49c |
| inputs | as recorded per step; panel: `results/e49_signature_and_fig4g.rds` (`$raw_correlations`). Labels only: `results/e48_separation_and_fig4g.rds` (`$displays$ed_a` factor levels). |
| entry point | On this side: `data/genesets_myc_human/myc_signature_genesets.gmx` (library `v1.0`); `data/collectri_human/collectri_human_omnipath.tsv.gz` (OmniPath download); MSigDB Hallmark MYC targets through `msigdbr` at run time. Beyond the boundary: validation inputs. |
| method | X01: Per-tumour covariate frames joined to the validation study's scores. X02: GSVA scores (Gaussian kernel, VST input) for the MYC activity sets and, in SCAN-B, the OXPHOS-subunit and proliferation sets, with OXPHOS-subunit mitoPPS on linear normalised counts and CollecTRI MYC regulon activity. X34: Analysis sets of the two cohorts. X47: The per-tumour analysis frame of Blom-scored scores and genes. X49c: Spearman correlations of the fifteen genes and the signature with the seven scores in each cohort's analysis set. |
| visual match | yes |
| status | resolved |
| notes | Longest chain on this side: 4 steps. |

### ED6d: 15 genes across four MYC × OXPHOS groups

| field | content |
|---|---|
| panel | ED6d |
| panel script | `scripts/E56_quadrant_configuration_fifteen_genes.R` |
| drawn | R |
| output file | `outputs/figures/E56_quadrant_configuration_fifteen_genes.pdf` |
| Prism sheet | — |
| upstream | X01, X02 → X34 → X46 |
| inputs | as recorded per step; panel: `results/e34_quadrant_configuration.rds` (`$analysis_frames`, `$groups`), `results/e46_fig4_quadrant_panels.rds` (`$strip`, and `$heatmap_cells` for a gate); input: `tcga_brca_linear.rds`, `scanb_linear.rds`, `scanb_pheno.rds` from myc_human_validation |
| entry point | No file on this side: every input on this panel's path enters from myc_human_validation, including `results/state_definition.rds` (see that note). |
| method | X01: Per-tumour covariate frames joined to the validation study's scores. X02: GSVA scores (Gaussian kernel, VST input) for the MYC activity sets and, in SCAN-B, the OXPHOS-subunit sets, with OXPHOS-subunit mitoPPS on linear normalised counts. X34: MYC × OXPHOS quadrants from the validation study's frozen state constructor, with quadrant means of Blom-scored log2 expression of twelve BCL-2 family genes and the six-gene signature from linear models on quadrant and subtype (plus purity and leukocyte fraction in TCGA-BRCA), without (m1) and with (m3) proliferation. X46: Signature quadrant means and 95% intervals from E34's m1 and m3 models assembled per cohort and OXPHOS split. Panel: Quadrant means of BAX, BAK1 and BOK fitted by E34's m1 model on Blom-scored log2 expression. |
| visual match | yes |
| status | resolved |
| notes | Longest chain on this side: 3 steps (X46 → X34 → X02). |

---

## Counts

| status | n |
|---|---|
| resolved | 8 |
| ambiguous | 0 |
| not found | 0 |

Drawn in Prism: 0. Drawn in R: 8.

Distinct upstream analysis scripts reached: 13. They are E01, E02, E34, E39, E40, E41,
E43, E44, E45, E46, E47, E48 and E49. The panel scripts are E50, E52, E53 (two panels),
E55, E56 and E57 (two panels). E54 draws Fig. 4h (`myc_human_validation` row).

---

## Self-checks (docs/panels.md), run on this note

| check | result |
|---|---|
| every `code` panel assigned to `myc_human_exploratory` has a row, with `drawn` filled | pass: 8 of 8 rows, `drawn` filled in all |
| every named script exists in its repo | pass: every script and helper named was found under `src/myc_human_exploratory/` at the tag |
| every upstream chain terminates at a declared entry point | **fail**, see failures 1–3. On this side every chain ends at a cross-repository input or at a downloaded file within five steps; the producers are traced in the `myc_human_validation` note |
| every method field holds one sentence per step, and no field is empty | pass: one sentence per listed step (and per computing panel script) in every row; no empty cell (`Prism sheet` reads "—" in all 8 R-drawn rows, where it does not apply) |
| no method sentence carries a result, a significance claim or an interpretation | pass |
| every output file named is present on disk | pass: all 8 under `archive/myc_human_exploratory/outputs/figures/` |
| no script appears under two different names | pass. E49 and E50 call the heatmap "Fig. 4g" internally (the lettering before the assembled figure); the published panel is 4f. The script names are used throughout |

### Failures (listed, not fixed)

1. **Validation `results/` objects are read through absolute paths into the validation working
   copy**, `/Users/gs/code/myc_human_validation/results/`:
   - `state_definition.rds` in E34, which is on the path of 4f, 4g, ED6a, ED6b, ED6c and ED6d;
   - `neoadjuvant_cohorts.rds` and `h4_outcome_models.rds` in E39, E40 and E43 (4i, 4j, ED6a);
   - `g1_overlap_audit.rds` in E41 (4j).

   These files are in no commit of either repository (human sources note, section 6). This
   pass read their archived copies instead.
2. **MSigDB Hallmark is read at run time through `msigdbr`** in E02 (the Hallmark MYC targets
   score on ED6a and ED6c), with no file and no version pinned in the code. It is not a
   declared entry point.
3. **`data/collectri_human/collectri_human_omnipath.tsv.gz`** (OmniPath download, pinned by
   SHA-256 in its README) terminates the CollecTRI MYC regulon on ED6a and ED6c. It is not
   among the entry points `docs/panels.md` declares.

### Notes carried to the summary (not failures of the checks)

- 4f and 4g: the "?" candidates in the manifest (E47; E48/E49) are upstream steps. The drawing
  scripts settled by output file and visual match are E50 (panel `ed_f`) and E52.
- 4f is drawn from the Felsher reference score (`M_a`). The human sources note says
  MYC_UP.V1_UP; the published values say `M_a`.
- Fig. 4h is drawn here, by E54, from `data/from_validation_g2/g2_cnv_cooccurrence.rds`; the
  manifest assigns it to `myc_human_validation`.
