# Methods check — the manuscript as submitted

2026-11-27. The final pass, part 2, item 2: the Methods of the manuscript snapshot
`~/work/myc_consolidation/manuscript/2026-11-27_nat_metab_tab.md` read against the code of this
repository at `87122b3` (the code and data of `3828aaf`, whose run from empty is
`output/reference_final/`). Read-only: no code or data changed for this item. Line numbers are
those of `87122b3`. Each sentence is marked **matches**, **differs** (with what the code does)
or **not checkable** from the repository (the step happened before the counts, or outside the
code).

## The differences, worded for the manuscript

The items to edit, most consequential first. Each gives the sentence, what the code does, and a
wording that would match it. The quoted values of item 3 add one in the text: the pooled ratio of
proliferation to OXPHOS odds ratios, "1.93; 95% CI, 1.56–2.39", is 1.56–2.38 in the code
(`docs/gate_final.md`, c).

1. **Statistics and reproducibility**: "The deposited data, code and seeds reproduce the values of
   every computed panel to within numerical precision." True of the panels the code draws, not of
   two panels in the figure files as submitted (`docs/gate_final.md`): **ED Fig. 1c** in
   `NM_Extended_Data_Fig1.pdf` (the file of 16 October, byte-identical to the earlier one) is the
   unseeded fgsea draw, whose NES differ from the code's (median 1.23 SD of the run-to-run spread)
   and which orders two near-tied programme rows the other way; **Fig. 4h** in `NM_Fig4.pdf` (23
   November) predates the symbol harmonisation of 26 November: every ratio label differs in the
   second decimal (GSE194040 1.72 (1.28, 2.31) against the code's 1.70 (1.27, 2.29); GSE164458
   2.07 (1.42, 3.04) against 2.10 (1.44, 3.07); GSE25066 2.40 (1.44, 4.00) against 2.38 (1.42,
   3.98); pooled 1.93 (1.56, 2.39) against 1.93 (1.56, 2.38)), the first of the three I² values reads 49%
   where the code gives 53%, and the pooled unadjusted OXPHOS mark is the fixed-effect estimate where the code
   draws the random-effects one. Either re-export ED1c and 4h from the shipped code, or qualify
   the sentence.
2. **RNA-seq processing**: "Ensembl gene identifiers were mapped to MGI symbols and to human
   orthologues through Ensembl BioMart (February 2026), and the cached table is deposited with the
   code." The table (`data/ortholog_table.rds`, cached 2026-02-07, Ensembl release not recorded)
   holds only genes with a one-to-one or one-to-many human orthologue: 19,275 Ensembl genes. Of
   the 18,523 MEC genes DESeq2 tests, **4,400 (23.8%) have no symbol in it**, among them 23
   MitoCarta3.0 genes (`Atp5mc1`, `Atp5mg` and `Cox7b` among the OXPHOS subunits; item i), and no
   script uses its human-orthologue columns. A wording that matches: "Ensembl gene identifiers
   were mapped to MGI symbols through a BioMart query of Ensembl genes with a one-to-one or
   one-to-many human orthologue (cached on 7 February 2026, release not recorded), deposited with
   the code; genes outside it (4,400 of the 18,523 tested) entered no symbol-based analysis of
   the MEC data." That last clause is exact for mitoPPS, the set scores and fgsea (`R/m08`,
   `m15`, `m20`); the set means of `R/m40`, `m43`, `m54`–`m56` recover some of them (item i).
3. **Fig. 1e legend**, "(genes per pathway in parentheses)", with the Methods' "Pathways with
   fewer than three expressed genes were not scored": the counts printed are those of the
   expression measure (`R/m40_background_vs_myc_decomposition.R:9,39`, which maps symbols to
   Ensembl through the table, MitoCarta3.0's own Ensembl IDs and aliases), but the mitoPPS the
   panel plots averages the genes `R/m08_mitoPPS_analysis.R:129` maps (the table only). Five of
   the eleven rows overstate the genes behind the plotted priority: Mitochondrial translation 155
   (154 scored), Chaperones 17 (16), OXPHOS subunits 87 (84), Dynamics and surveillance 100 (97),
   Apoptosis 32 (30); 38 of the 144 pathways differ so. Fig. 1f's counts are right for its
   expression axis. To edit either the code (one symbol route for both) or the legend ("genes per
   pathway, as in the expression change"); the author's call.
4. **Attenuation and Bcl-2 family ratios**: "Expression ratios of nine pro-apoptotic to
   anti-apoptotic Bcl-2 family gene pairs were calculated per mouse from log2 normalised counts":
   the code takes log2(normalised count + 1) (`R/m42_priming_arm_and_teb_substrate.R:14,102`), as
   for the Fig. 1i ratio (`R/m48_gate_model_mouse_verification.R:8,23`). Wording: "from
   log2(normalised count + 1)".
5. **Human cohorts**: "In every cohort, gene-set symbols absent from the expression matrix were
   matched to superseded symbols through the MitoCarta3.0 synonyms, and the number of genes
   scored for each set is given in Supplementary Table 4." Two qualifications. The CollecTRI
   regulon is matched by its targets' own names, not through the synonyms
   (`R/x02_score_cohorts.R:118-125, 184`; README, "Known limits": three targets lost in both
   cohorts, three more in SCAN-B). Supplementary Table 4 gives the genes scored for three sets
   only: OXPHOS subunits, the reference MYC signature and proliferation. Wording: "...through
   the MitoCarta3.0 synonyms (the CollecTRI regulon excepted), and the number of genes scored
   for the OXPHOS, reference MYC and proliferation sets is given in Supplementary Table 4."
6. **BCL-2 family models, ED Fig. 6d**: "tumours were divided at the within-cohort medians of the
   reference MYC score and of the OXPHOS score": the medians are taken over every tumour scored
   (`R/v11_build_state_variable.R:46-47`, called by `R/x34_quadrant_configuration.R:70-94,101`),
   in TCGA-BRCA the 1,040 with a copy-number call (the buffer variable must be present), in
   SCAN-B all 3,207, while the group means use the 938 and 3,143 analysed. Wording: "...at the
   medians of the reference MYC score and of the OXPHOS score among all tumours scored in each
   cohort".
7. **Data and code availability**: "The code that reproduces every computational analysis and
   panel of this study from the gene-count matrices": the human analyses start from the deposited
   expression data, counts for TCGA-BRCA and SCAN-B but log-scale arrays and sequencing values for
   the neoadjuvant cohorts and METABRIC (and Fig. 4i, for readers without access, from the shipped
   per-patient table). Wording: "from the gene-count matrices and the deposited expression data".
8. **Fig. 4g legend** (no Methods sentence differs): "beneath each gene, the PAM50 subtypes": the
   code fits all five (`R/v05_gate_cnv_cooccurrence.R:141`) and the panel draws four
   (`scripts/fig4g.R:12`, `SUBTYPES`); Normal-like (35 tumours; no *MCL1* amplification with *MYC*
   amplification among them) is not drawn. Wording: "the PAM50 subtypes other than Normal-like
   (n = 35)".

Not checkable from the repository and worth a sentence of its own: the rule that chose the
six-gene signature (item a, BCL-2 family models, sentence 5): the code takes the six genes and
their signs as given (`R/x47_mutual_adjustment.R:26`).

## a. Sentence by sentence

### Computational and statistical analysis — RNA-seq processing and differential expression

| # | sentence | verdict | the code |
|---|---|---|---|
| 1 | MEC reads processed with nf-core/rnaseq v3.3 (STAR, RSEM) by the Crick's BABS STP | not checkable | upstream of `data/FULL.DAT.csv` |
| 2 | aligned to GRCm38 (Ensembl 95) with STAR 2.7.6a; counts by RSEM 1.3.3 | not checkable | upstream; the matrix's gene IDs are consistent with it |
| 3 | tumour reads by Source BioScience, nf-core/rnaseq 3.22.2, Trim Galore 0.6.10, GRCm39 (Ensembl 115), STAR 2.7.11b | not checkable | upstream of `data/orthotopic_series/salmon.merged.gene_counts.tsv` |
| 4 | Salmon 1.10.3, summarised with tximport | not checkable | upstream (the file has nf-core's name and Salmon's fractional counts) |
| 5 | counts rounded to integers before DESeq2, both datasets | matches | `R/m01_load_data.R:17`; `R/m52_orthotopic_escape_series.R:40`; `R/m58_orthotopic_tf_activity.R:45` |
| 6 | 24 MEC samples, six per group, design ~ age × genotype, ≥ 10 counts in ≥ 4 samples | matches | `R/m01_load_data.R:21-25` |
| 7 | Wald tests: Myc+ vs WT at each age, 12W vs 6W in each genotype, interaction | matches | `R/m03_deseq_results_qc.R:8-30` (five contrasts) |
| 8 | LFC unshrunken; IHW with the mean normalised count as covariate | matches | `R/m03_deseq_results_qc.R:10` (`filterFun = ihw`, whose covariate is `baseMean`); no shrinkage anywhere since step 6a |
| 9 | size-factor-normalised counts and VST (blind = FALSE) from the same model | matches | `R/m08_mitoPPS_analysis.R:5`; `R/m15_gsva_scoring.R:14` |
| 10 | Ensembl IDs mapped to MGI symbols and human orthologues through BioMart (February 2026), table deposited | **differs** | item 1 of the list above: one-to-one and one-to-many orthologues only; 4,400 of 18,523 tested genes absent; the orthologue columns unused |

### Gene sets, set scores and pathway priority

| # | sentence | verdict | the code |
|---|---|---|---|
| 1 | library v1.0.1, 986 sets in nine categories | matches | `data/genesets_from_library/` (taken at v1.0, the same sets); 986 sets, nine category GMTs (`source_data/edfig2b.csv`) |
| 2 | it combines MitoCarta3.0 MitoPathways with MYC, mammary development, metabolism, proliferation, TF targets (published lists, ChIP-Atlas, June 2026), apoptosis, and their intersections | matches | the nine category files; the eighth, "biogenesis discrimination" (16 sets), is not named in the sentence |
| 3 | source, human-to-mouse mapping and designation recorded in a provenance table | matches | `data/genesets_from_library/provenance_table.csv` |
| 4 | fgsea multilevel, eps = 0, 10 to 500 genes, on the Wald statistic, per category and for the 50 Hallmark sets | matches | `R/m20_fgsea_percategory.R:50-57` |
| 5 | Hallmark release 2026.1.Hs, mapped to mouse with msigdbr 26.1.0 | matches | `data/msigdb_hallmark_mouse.gmt` (`data/README.md`, section 5) |
| 6 | duplicate symbols collapsed to the largest absolute statistic; BH within category | matches | `R/m20_fgsea_percategory.R:24` (`slice_max(abs(stat))`); fgsea's `padj`, one call per category |
| 7 | PCA: sets designated for scoring with ≥ 5 expressed genes, mean of z-scored VST (885 sets) | matches | `scripts/edfig2c.R:7-19`; 885; the code also requires the set's GSVA score to be complete (line 17) |
| 8 | centred, unscaled matrix; loading = correlation with PC1 | matches | `scripts/edfig2c.R:20,25` |
| 9 | mitochondrial content: fraction of nuclear-encoded raw counts in four sets; genotype in a linear model of log2 fraction on age and genotype | matches | `R/m32_mito_content_proxies.R:65-67,83,102` |
| 10 | mitoPPS from size-factor-normalised counts, linear scale | matches | `R/m08_mitoPPS_analysis.R:5` |
| 11 | each MitoPathway summarised as the mean of its genes; ratio to every other pathway | matches | `R/m08_mitoPPS_analysis.R:142-160,175-190` |
| 12 | each ratio divided by its mean across samples; mitoPPS = mean of corrected ratios | matches | `R/m08_mitoPPS_analysis.R:197-204` |
| 13 | scores relative to the samples scored together; each dataset scored separately | matches | MEC in `R/m08` (24 mice), tumours in `R/m52` (49) |
| 14 | two modifications: 13 mtDNA genes in one pathway; pro- and anti-apoptotic subgroups (MEC only) | matches | `R/m08_mitoPPS_analysis.R:65-75,92-114`; `R/m52_orthotopic_escape_series.R:55-58` (mtDNA only) |
| 15 | pathways with < 3 expressed genes not scored; 143 nuclear MitoPathways | matches | `R/m08_mitoPPS_analysis.R:142`; 143. "Expressed" is "tested and in the BioMart table" (item i) |
| 16 | two-sided Welch's t-test on per-mouse scores; BH across MitoPathways within each contrast | matches | `R/m08_mitoPPS_analysis.R:237,254` (`t.test`, default Welch) |
| 17 | expression change = mean unshrunken LFC of the genes; priority change = difference of group means | matches | `R/m40_background_vs_myc_decomposition.R:24-27`; `R/m08_mitoPPS_analysis.R:249`; but see list item 3 (the two use different gene lists) |
| 18 | changes related by Pearson correlation or least squares, mtDNA pathway excluded | matches | `scripts/fig1f.R:107-111`; `scripts/edfig2d.R`, `edfig2e.R` (the ruler without `is_mtdna`) |

### Tests against matched random gene sets

| # | sentence | verdict | the code |
|---|---|---|---|
| 1 | change of a set = mean unshrunken LFC 6W→12W within genotype | matches | `R/m54_two_timeline_verification.R:61,79`; `R/m56_window_and_chain_statistics.R` |
| 2 | 2,000 random sets, each gene replaced from its expression bin, with replacement, 20 equal-sized bins of mean count | matches | `R/m54_two_timeline_verification.R:5-6,66-74` (bins by rank of `baseMean`, cut in 20) |
| 3 | changed (two-sided empirical P < 0.05) at or beyond the 2.5th or 97.5th percentile | matches | item d |
| 4 | OXPHOS minus proliferation in WT against 2,000 paired draws; one-sided P = fraction at or below | matches | item d |

### Attenuation of the Myc effect and Bcl-2 family ratios

| # | sentence | verdict | the code |
|---|---|---|---|
| 1 | attenuation = slope of a fit through the origin of 12W on 6W LFC | matches | `R/m44_collapse_module_and_ownership.R:28` |
| 2 | fit on genes with IHW P < 0.1, \|LFC\| ≥ 0.2, mean count ≥ 20 | matches | `R/m44_collapse_module_and_ownership.R:25-26` |
| 3 | z = (12W LFC − slope × 6W LFC) / SE of that difference | matches | `R/m55_departure_from_myc_fade.R:37-39` |
| 4 | SE = √(SE12W² + slope² × SE6W²), slope fixed | matches | `R/m55_departure_from_myc_fade.R:38` |
| 5 | two-sided empirical P among genes passing the 6W fold-change and expression thresholds | matches | `R/m55_departure_from_myc_fade.R:41,58` (8,774 genes; the IHW threshold is not part of the reference, as the sentence says) |
| 6 | nine ratios from log2 normalised counts; linear model on age × genotype | **differs** | list item 4: log2(normalised count + 1); the model matches (`R/m42_priming_arm_and_teb_substrate.R:104-107`) |
| 7 | Myc effect at 6W by two-sided t-test, unadjusted | matches | `R/m42_priming_arm_and_teb_substrate.R:108-110` |
| 8 | 12W against 6W × slope of a fit through the origin over the eight other ratios | matches | `R/m54_two_timeline_verification.R:29-32` |
| 9 | *Bbc3:Bcl2l1* coupling: z-scored ratio on genotype × z-scored OXPHOS-subunit mitoPPS | matches | `R/m54_two_timeline_verification.R:96-108`; `R/m48_gate_model_mouse_verification.R:23,32,34` |
| 10 | epithelial (7 genes) and immune (8 genes) composites, mean z-score of log2(count + 1) | matches | `R/m48_gate_model_mouse_verification.R:8,17-26` |
| 11 | interaction by two-sided t-test and against 5,000 permutations of OXPHOS priority within age | matches | item c |
| 12 | permutation P one-sided, the fraction at least as large | matches | item c |

### Orthotopic tumour RNA-seq

| # | sentence | verdict | the code |
|---|---|---|---|
| 1 | one dataset for every tumour measurement; seven randomly selected tumours per group | matches, but for "randomly", not checkable | one count file; seven per group (`R/m52`, `sample_table`) |
| 2 | 49 tumours, a vector series (3 groups) and a CRISPR series (4) | matches | `R/m52_orthotopic_escape_series.R:8-10,30-37` |
| 3 | *Ppargc1a* and *Cdkn2a* as counts per million of the Salmon counts, no modelling | matches | item f |
| 4 | OXPHOS-subunit mitoPPS from size-factor-normalised counts of the 49; each arm against its matched control as a difference of medians | matches | `R/m52_orthotopic_escape_series.R:39-43,84-97,70`; "expressed" here is a mean normalised count ≥ 10 (line 43) |
| 5 | interval: 2.5th to 97.5th percentile of 5,000 bootstrap resamples within group | matches | `R/m52_orthotopic_escape_series.R:60-65` (`set.seed(1)` before each contrast) |
| 6 | ED5d: the 21 vector tumours, DESeq2 ~ arm, ≥ 10 counts in ≥ 2 tumours | matches | `R/m58_orthotopic_tf_activity.R:8-9,44-49` |
| 7 | Bcl-xL + Pgc-1α against each control, Wald with IHW | matches | `R/m58_orthotopic_tf_activity.R:53-55` |
| 8 | VST (blind = FALSE) z-scored per gene across the 21, averaged per arm; the 22-gene signature by fgsea on the Wald statistic | matches | `R/m58_orthotopic_tf_activity.R:117,125`; `:99-101` (module C, 22 genes; `set.seed(42)`) |

### Human cohorts: Data and scores

| # | sentence | verdict | the code |
|---|---|---|---|
| 1 | TCGA-BRCA STAR counts (GENCODE v36) through Xena, log2(count + 1) converted to integer counts | matches | `R/v01_fetch_tcga_expression.R:22-26` (`round(2^x − 1)`) |
| 2 | columns averaging replicate aliquots excluded; primary tumours (n = 1,095) | matches | `R/v01`; 1,095 columns |
| 3 | SCAN-B (GSE202203, n = 3,207) rounded to integers | matches | `R/v16_fetch_scanb.R:181` |
| 4 | DESeq2 size factors for linear-scale counts; a blind VST for the log scale | matches | `R/v01_fetch_tcga_expression.R:92,97`; `R/v16_fetch_scanb.R:194,198` |
| 5 | tumours with complete covariates: TCGA-BRCA 938, SCAN-B 3,143 | matches | `e49 $all_readouts_m3$n` |
| 6 | neoadjuvant cohorts and METABRIC on the log scale as deposited | matches | `R/v12_fetch_neoadjuvant_cohorts.R`; `R/x41_metabric_ladder.R` |
| 7 | symbols matched through the MitoCarta3.0 synonyms in every cohort; genes scored in Supplementary Table 4 | **differs** | list item 5 |
| 8 | OXPHOS level: GSVA of the 89 nuclear OXPHOS subunits (Gaussian kernel, log scale); priority: their mitoPPS | matches | `R/v07_score_mitochondrial.R:93`; `R/x02_score_cohorts.R:134` |
| 9 | priority needs linear counts, so TCGA-BRCA and SCAN-B only | matches | |
| 10 | proliferation: GSVA of Hallmark E2F + G2M without the reference signature's genes (318) | matches | `PROLIF_DISJOINT`, 318 genes |
| 11 | reference MYC score: GSVA of an integrated mouse and human signature | matches | `R/helpers/x00_setup_packages.R:41` (`FELSHER__MITOSTRIP`); `R/v04_snapshot_human_genesets.R:61` |
| 12 | three comparators: MYC_UP.V1_UP, Hallmark MYC targets V1 (GSVA), CollecTRI regulon (OmniPath, 28 August 2026, deposited; decoupleR ULM) | matches | `R/x47_mutual_adjustment.R:15-18`; `R/x02_score_cohorts.R:118-125` (`run_ulm`, `minsize = 5`); `data/collectri_human/` |
| 13 | MitoCarta3.0 genes removed from all four MYC sets; 61 left in the reference | matches | `R/x02_score_cohorts.R:41` (`__MITOSTRIP`); 61 |
| 14 | scores within cohort, never pooled | matches | every score is computed per matrix |

### BCL-2 family models

| # | sentence | verdict | the code |
|---|---|---|---|
| 1 | twelve BH3-only and anti-apoptotic genes, with BAX, BAK1, BOK | matches | `R/x47_mutual_adjustment.R:21-23`; `R/x49_signature_and_fig4g.R:26` |
| 2 | log2(normalised count + 1), all scores, purity, leukocyte fraction to normal scores (Blom) | matches | `R/x47_mutual_adjustment.R:48-51,65,120`; `R/x34_quadrant_configuration.R:122` |
| 3 | OLS on OXPHOS, MYC and proliferation together, PAM50, and in TCGA-BRCA purity and leukocyte fraction | matches | `R/x47_mutual_adjustment.R:33-37` (rung m3) |
| 4 | SD per SD, t-based 95% CI | matches | `R/x47_mutual_adjustment.R:176` |
| 5 | the six MitoCarta3.0 members of the twelve with an averaged partial Spearman ≥ 0.20 | not checkable | the six and their signs are fixed (`R/x47_mutual_adjustment.R:26`); the rule is not in the code. All six are in MitoCarta3.0; 11 of the 12 are (all but BMF) |
| 6 | scored as the mean of the six within-cohort z-scores of log2 expression, MCL1 negative, then a normal score | matches | `R/x47_mutual_adjustment.R:72-76` |
| 7 | association with OXPHOS descriptive | not checkable | a reading, not a computation |
| 8 | effectors fitted for comparison, not candidates | matches | S6 holds no effector |
| 9 | Fig. 4f: BBC3 − BCL2L1 and OXPHOS priority residualised on MYC, proliferation, covariates; slope by two-sided t-test | matches | `R/x49_signature_and_fig4g.R:211-222`; `scripts/fig4f.R:50-64` |
| 10 | ED6b: difference of OXPHOS coefficients, percentile interval of 2,000 bootstrap resamples, both models refitted | matches | `R/x48_separation_and_fig4g.R:33,137-146` (seeded) |
| 11 | ED6d: divided at the within-cohort medians; adjusted means with the same covariates | **differs** | list item 6 (the medians' reference set); the models match (`R/x34_quadrant_configuration.R:137-153`) |
| 12 | unadjusted associations are Spearman correlations within cohort (ED6a, c) | matches | `R/x48_separation_and_fig4g.R:164`; `R/x49_signature_and_fig4g.R:206-207` |

### Copy number, treatment response and survival

| # | sentence | verdict | the code |
|---|---|---|---|
| 1 | 1,043 primary tumours, ISAR-corrected GISTIC2 thresholded calls (PanCanAtlas) | matches | `R/v05`; 1,043 |
| 2 | *BCL2L1* gain ≥ +1, *MCL1* amplification +2, on *MYC* amplification +2; logistic; aneuploidy score or FGA | matches | `R/helpers/v00_setup_packages.R:37-43`; `R/v05_gate_cnv_cooccurrence.R:86,120-126` |
| 3 | repeated within each PAM50 subtype (aneuploidy) | matches | `R/v05_gate_cnv_cooccurrence.R:128-141` (all five; the panel draws four: list item 8) |
| 4 | pCR by logistic regression on OXPHOS, without and with proliferation, receptor subtype and arm where they vary | matches | `R/x40_ladder.R:19,37-49,91` |
| 5 | scores standardised within cohort | matches | `R/x39_prepare_and_gate.R:24,84` |
| 6 | inverse-variance pooling, fixed effect at I² < 50%, DerSimonian–Laird otherwise; I² reported | matches | item j |
| 7 | METABRIC: Cox PH for breast-cancer death on both scores, PAM50 and treatment, all and by ER (IHC, expression) | matches | `R/x41_metabric_ladder.R:36,639` (not run on the checkpoint route; its tables are in the checkpoint) |
| 8 | contrast = difference of the two log coefficients, variance from the covariance matrix; reported as a ratio | matches | `R/x44_contrast_test.R:28-34` |
| 9 | the pooled contrast is the meta-analysis of the per-cohort contrasts | matches | `R/x44_contrast_test.R:64` |

### Statistics and reproducibility (the computational sentences)

| # | sentence | verdict | the code |
|---|---|---|---|
| 1 | run in R, reproduced in the deposited environment (R 4.6.1, Bioconductor 3.23, DESeq2 1.52.0, IHW 1.40.0, fgsea 1.38.0, GSVA 2.6.15, decoupleR 2.17.0, survival 3.8-9); lockfile and container definition | matches | `renv.lock`; `Dockerfile` |
| 2 | gene-level P by IHW; across MitoPathways or sets by BH, as the legends say | matches | |
| 3 | random sets, permutations and bootstrap resamples under fixed seeds carried in the code | matches | `R/m43:67`, `m52:61`, `m54:76,116`, `m56:51`, `x47:218`, `x48:137` |
| 4 | fgsea seeded; across ten runs the NES varied with a median SD of 0.02 and by up to 0.24 | matches | `R/m20_fgsea_percategory.R:54`, `R/m58:100`; 0.0197 (`docs/gate_step5/tolerance_ed1c_sets.csv`, `sd_10runs`); 0.24 (`docs/gate.md`, ED1c) |
| 5 | the code reproduces every computed panel to within numerical precision | **differs** | list item 1 (ED1c and 4h as submitted) |
| 6 | an independent container rebuild reproduced every plotted value within 1e-8 and every panel pixel for pixel | matches | the run of 2026-11-18 (`docs/gate_container.md`); repeated on the code of this pass by item 4, whose result that document records |
| 7 | BCL-2 models exploratory and post hoc; CIs unadjusted across genes | matches (the reading not checkable) | no adjustment in `R/x47` |

### Data and code availability

| # | sentence | verdict | the code |
|---|---|---|---|
| 1 | the MEC and orthotopic RNA-seq being deposited in GEO | not checkable | GEO is to hold the 49 tumours analysed (`data/README.md`, section 1) |
| 2 | human data from TCGA-BRCA, PanCanAtlas, SCAN-B, METABRIC and three neoadjuvant cohorts, with accessions and access in Supplementary Table 4 | matches | `data/README.md`, sections 2, 4, 7 |
| 3 | source data provided with the paper | not checkable | `source_data/` holds the 33 code panels' |
| 4 | code reproducing every analysis and panel from the gene-count matrices; repository and Zenodo DOI | **differs** (wording) | list item 7; the URL and DOI are placeholders |
| 5 | the repository holds the gene-set files, the per-patient METABRIC table behind Fig. 4i, the lockfile, a container definition | matches | `data/`, `data/checkpoints/`, `renv.lock`, `Dockerfile` |
| 6 | open data downloaded and verified against checksums | matches | `data/fetch_external.R:45,70-80`; `data/checksums.txt` |
| 7 | MIT licence; `data/` files keep their sources' terms, file by file | matches | `LICENSE`; `data/README.md` |
| 8 | the library deposited separately, v1.0.1 | matches | cited as v1.0.1 (README); URL and DOI placeholders |

### Supplementary Table 4

| row | verdict | the code |
|---|---|---|
| TCGA-BRCA RNA-seq: Xena GDC hub, log2(count + 1), GENCODE v36; 938 of 1,095 | matches | |
| TCGA-BRCA covariates: PAM50, aneuploidy, FGA (cBioPortal, `brca_tcga_pan_can_atlas_2018`); ABSOLUTE purity, leukocyte fraction (GDC PanCanAtlas); 938 | matches | aneuploidy score and FGA are the covariates of the copy-number models, whose n is 1,043 |
| TCGA-BRCA copy number: ISAR GISTIC2; 1,043 | matches | |
| SCAN-B: GSE202203, StringTie gene counts; 3,143 of 3,207 | matches | |
| I-SPY2: GSE194040, Agilent, gene-level log2, ComBat-adjusted; 988 (319 pCR) | matches | |
| BrighTNess: GSE164458, RNA-seq log2; 482 (236 pCR) | matches | |
| Hatzis: GSE25066, HG-U133A normalised; 465 of 508 (93 pCR) | matches | 508 columns in `neoadjuvant_cohorts.rds` |
| METABRIC: Synapse syn1757063, controlled; arrays, log2, median-centred per gene; 1,981 (623 deaths) | matches | the checkpoint's frame |
| footnote: retrieval dates; GSE25066's exclusions and probe rule; the 157 and 64 excluded | matches | `data/README.md`, sections 4 and 7; 1,095 − 938 = 157; 3,207 − 3,143 = 64 |
| genes scored, 18 numbers | matches | `source_data/supp_table4_coverage.csv`, every number |
| footnote †: the genes found after synonym matching; not scored = absent or constant | matches | METABRIC's 59 include two scored through a declared alias, not the map (the table's note) |

## b. Panel letters against `docs/panels.md` v5

Every panel the Methods name, and every cross-reference in the legends, names the panel v5
gives it. The Methods: Fig. 3g–i and ED Fig. 5d (the orthotopic RNA-seq), Fig. 4f (the *BBC3*:*BCL2L1*
slope), ED Fig. 6a and 6c (Spearman correlations), 6b (the bootstrap difference), 6d (the
quadrants), Fig. 4i (the METABRIC table, in Data and code availability). The legends' cross-references: ED2c
"coloured as in b", ED2d "the MitoPathways shown in Fig. 1e", ED2g "as in f", ED3a and ED3c
"as in Fig. 1h", Fig. 4f "n as in e" and "the covariates in e", Fig. 4i "keys as in h", ED6c
"the fifteen genes of Fig. 4e" and, with ED6d, "rows, groups and colours as in Fig. 4e", ED6b
and ED6d "n as in a". The legends' own letters match v5 for every code panel (Fig. 1b (ii),
1d–i; ED1a–c; ED2b–g; ED3a–c; Fig. 3g right, 3h right (*Cdkn2a*), 3i; ED5d; Fig. 4e–i;
ED6a–d). One description in v5 does not match the legend: bench panel 4d, "representative
lungs" in v5, is lung colonisation by EV or Ndi1 cells over 21 days by bioluminescence in the
legend (v5's 4a–4d letters were inferred, not checked: part 1); the letter is right.

## c. Fig. 1i: the permutation

`R/m54_two_timeline_verification.R:112-124`. The statistic compared with the null is the
**interaction coefficient** (the `Estimate` of `mpos:a`, line 115, and line 120 for each
permutation), not its t value. The z-scored OXPHOS priority is permuted within each age (line
119), 5,000 times, seed 54. **P is one-sided**: `mean(nul >= obs)` (line 123), the fraction of
permutations giving an interaction at least as large as the observed, with no +1 in numerator
or denominator. Observed +0.779 (the null's median +0.390, the observed at its 91.9th percentile); P = 0.0814 (0.081 in the legend). As the Methods say.

## d. Fig. 1f: the filled symbols and the bracket

- **Filled symbol**: the observed change's percentile among the 2,000 matched random sets,
  `100 × mean(null < observed)` (`R/m54_two_timeline_verification.R:86-88`; for carnitine shuttle
  and fatty acid oxidation `R/m56_window_and_chain_statistics.R`), is at most 2.5 or at least
  97.5 (`scripts/fig1f.R:59`, `pct <= 2.5 | pct >= 97.5`). That is "at or beyond the 2.5th or
  97.5th percentile", two-sided P < 0.05, as the Methods and legend say.
- **Bracket P**: `p_emp_lower = mean(null <= observed)` (`R/m43_substrate_specificity_and_tradeoff.R:77`),
  where observed = mean WT 12W-vs-6W LFC of the OXPHOS subunits minus that of the pooled
  proliferation sets (−0.2076) and each of the 2,000 null values is the same difference between
  two matched random sets drawn as above (seed 1). One-sided, lower tail, no +1. Observed: 0 of
  2,000, drawn as "P < 0.0005" (`scripts/fig1f.R:51`, the bound 1/2,000).

## e. Pseudocounts in the Bcl-2 family ratios

- The nine ratios (`R/m42_priming_arm_and_teb_substrate.R:14,100-103`): log2(normalised count
  + 1) of the pro-apoptotic gene minus that of the anti-apoptotic gene, the counts DESeq2's
  size-factor-normalised counts of `dds_int_run`. **Pseudocount 1.**
- *Bbc3:Bcl2l1* of Fig. 1i (`R/m48_gate_model_mouse_verification.R:7-8,23,34`): the same,
  **pseudocount 1**, then z-scored in `R/m54` (line 98).

## f. Counts per million for *Ppargc1a* and *Cdkn2a*

`R/m57_section3_panel_readout.R:21` (*Ppargc1a*, Fig. 3g right and 3i right) and
`scripts/fig3h_right.R:32` (*Cdkn2a*): `CPM = count / colSums(count) × 10^6` on the **unrounded**
Salmon counts as the file holds them (291,441 of its cells are not integers). The denominator
is **each tumour's total over all 78,334 genes of the file**, not restricted to expressed or
protein-coding genes. One row each (`ENSMUSG00000029167`, `ENSMUSG00000044303`). Since
2026-11-27 the file holds the 49 tumours analysed; the totals are per column, so the cut changed
no value.

## g. Fig. 3i left, as the code gives it

`source_data/fig3i_left.csv` (`R/m52`, `R/m57`): difference of group medians of OXPHOS-subunit
mitoPPS, arm minus its matched control, with the 2.5th and 97.5th percentiles of 5,000 bootstrap
resamples.

| arm | control | difference | lower end | upper end | distance below | distance above |
|---|---|---|---|---|---|---|
| Bcl-xL | EV | −0.0207 | −0.0502 | +0.0609 | 0.0295 | 0.0815 |
| *p19arf* KO, Pgc-1α | *p19arf* KO, EV | +0.0711 | −0.0644 | +0.1054 | 0.1355 | 0.0343 |
| NT, Pgc-1α | NT, EV | +0.0530 | +0.0304 | +0.1155 | 0.0226 | 0.0625 |
| Bcl-xL + Pgc-1α | Bcl-xL + EV | +0.5699 | +0.4746 | +0.6218 | 0.0953 | 0.0519 |

The Prism sheet of 2026-11-27 holds the distances in every row, equal to the digit, and the
final Fig. 3 draws these values (`docs/gate_final.md`).

## h. The original environment of the archived objects, beyond DESeq2 1.48.2

Read from the archive (read-only), every `.rds` under 50 MB searched for what records its
making (`output/scratch_final/item2/archive_env_hits.tsv`):

- **myc_mouse**: DESeq2 1.48.2 in `metadata$version` of `dds_int.rds`, `dds_int_run.rds` and
  `dds_group_run.rds`. `orthotopic_tf_activity.rds` (ED5d) records its own environment: R 4.6.1,
  **DESeq2 1.52.0**, IHW 1.40.0, decoupleR 2.17.0, fgsea 1.38.0, org.Mm.eg.db 3.23.0, the
  versions of this reproduction. `interaction_gene_characterisation.rds` (no panel) records the
  g:Profiler data version `e113_eg59_p19` (Ensembl 113). No R version for the rest.
- **myc_human_validation**: four `sessionInfo()` records, `session_info_20260828.rds` to
  `…0831.rds`: R 4.6.1 (2026-06-24), aarch64-apple-darwin23, macOS Tahoe 26.7, **BLAS from
  Apple's Accelerate (vecLib)**; DESeq2 1.52.0, **GSVA 2.6.2**, decoupleR 2.17.0, survival 3.8-9,
  msigdbr 26.1.0, biomaRt 2.68.0, limma 3.68.4, SummarizedExperiment 1.42.0, BiocParallel
  1.46.0, data.table 1.18.4, dplyr 1.2.1, readxl 1.5.0, matrixStats 1.5.0, Matrix 1.7-6.
- **myc_human_exploratory**: `run_info` in the E50–E57 objects: R 4.6.1, the build time, the
  bitmap type (quartz); `curated_comparators.rds` and `machinery_and_priming.rds` record MSigDB
  2026.1.Hs.
- Recorded already (`docs/gate.md`): the mouse side's Hallmark sets came from an earlier MSigDB
  release (two sets differ).

Against this reproduction: GSVA 2.6.15 (2.6.2 then; the run from empty is identical with
either, `docs/build/tidy_notes.md`), and R's reference BLAS (`libRblas`) where the validation
runs used Accelerate. The source repositories hold no lockfile.

## i. Gene identifiers without a symbol in the BioMart table of February 2026

`data/ortholog_table.rds`: 19,772 rows, 19,275 Ensembl genes, every row a one-to-one (17,105)
or one-to-many (2,667) human orthologue, so genes with a many-to-many orthologue or none are not
in it (`output/scratch_final/item2/gene_ids.R`, `gene_ids_*.csv`).

| counts | genes tested | no symbol in the table | of these, in MitoCarta3.0 | in the Bcl-2 family lists | in a library or Hallmark set shown in a figure |
|---|---|---|---|---|---|
| MEC (Ensembl 95), the genes DESeq2 tests | 18,523 | 4,400 (23.8%); 1,623 have a symbol elsewhere (org.Mm.eg.db, MitoCarta3.0) | 23 by Ensembl ID, 26 by symbol | none | 404 genes, in 397 sets drawn in ED1c or ED2c |
| tumours (Ensembl 115), the genes `R/m58` tests (21 tumours) | 17,973 | 4,470 (24.9%) | 20 by ID, 23 by symbol | none | 414 genes, 396 sets |
| tumours, the genes `R/m52` scores (49 tumours) | 15,788 | 3,041 (19.3%) | 21 by ID, 23 by symbol | none | 372 genes, 362 sets |

The MitoCarta3.0 genes (MEC): `Atp5mc1` (*Atp5g1*), `Atp5mg` (*Atp5l*), `Cox7b` (OXPHOS
subunits), `Nipsnap3b`, `Tha1`, `Glrx2`, `Fdxr`, `Septin4`, `Acot2`, `Nudt8`, `Cbr2`, `Aldh9a1`,
`Tstd3`, `Nsun4`, `Pde2a`, `Afg3l1`, `Cryzl2`, `Pyurf`, `Timm8a1`, `Ifi27`, `Timm8a2`, `Tomm5`,
`Tmlhe`, `Timm10b`, `Gcat`. None is in the Bcl-2 family lists of Fig. 1g, 1h, ED3a–c or the
ratios; two (`Ifi27`, `Septin4`) are in the pro-apoptotic subgroup `R/m08` adds under Apoptosis.

What it does to the analysis depends on the route a script takes from symbols to genes:

- **MEC mitoPPS** (`R/m08_mitoPPS_analysis.R:11-18,129`), set scores (`R/m15`) and fgsea
  (`R/m20`) map Ensembl IDs to symbols through the table alone, so these genes drop out: 40 of
  the 149 MitoPathways lose at least one gene; the OXPHOS subunits are scored on 84 of 89, missing
  `Atp5mc1`, `Atp5mg` and `Cox7b` (and `Cox8c`, `Cyct`, not expressed).
- The set means of `R/m40`, the random-set tests of `R/m43`, `m54`, `m56` and the rosters of
  `R/m55` map symbols to Ensembl IDs through the table, then MitoCarta3.0's own Ensembl IDs, then
  org.Mm.eg.db aliases (`R/helpers/reconcile_gene_symbols.R`), and recover the MitoCarta genes:
  the expression ruler counts 87 OXPHOS subunits where the mitoPPS uses 84 (list item 3).
- The tumours' mitoPPS (`R/m52`) takes the same three-step route and recovers them; `R/m58`
  maps through org.Mm.eg.db; the CPM panels read the Salmon file's own gene names.

## j. The pooling sentence, `R/x45` and the E39 declaration

- **Methods**: "pooled by inverse-variance meta-analysis, as a fixed-effect estimate where I²
  was below 50% and with the DerSimonian–Laird random-effects estimator otherwise; heterogeneity
  is given as I²."
- **Code**: `R/x45_fig4_human_panels.R:28`, `.summary_for(I2)`: random effects if `I2 >= 50`, else
  fixed effect; the estimates from `.meta()` (`R/x40_ladder.R:69-82`, the same in `x43` and
  `x44`): inverse-variance fixed effect; τ² by DerSimonian–Laird, `max(0, (Q − df)/C)`; I² =
  `100 × max(0, (Q − df)/Q)`; normal-theory 95% intervals. In Fig. 4h: unadjusted OXPHOS I² 53.1%,
  random effects, OR 1.083 (0.926, 1.268); adjusted OXPHOS I² 0%, fixed effect, OR 0.852 (0.756,
  0.961); proliferation I² 66.9%, random effects, OR 1.719 (1.357, 2.178); the pooled contrast,
  fixed effect, 1.93 (1.56, 2.38).
- **E39 declaration** (`myc_human_exploratory`, `docs/2026-10-02_E39_respiratory_axis_decomposition_declaration.md`,
  section 9): "At I2 >= 50% the random-effects estimate is the summary and the fixed-effect
  estimate is reported beside it, never instead of it"; section 5 asks for "the pooled estimate and
  heterogeneity (Q, I2, both fixed and random) wherever more than one cohort contributes".
- **Verdict**: the threshold and the estimator match in all three. What the declaration adds is
  not in the manuscript: the fixed-effect estimate beside each random-effects summary (it is in
  `source_data/fig4h.csv`, `fe_ratio`, `fe_lo`, `fe_hi`: unadjusted OXPHOS 1.059 (0.955, 1.173),
  proliferation 1.639 (1.441, 1.864)), and Q. If the declaration binds the paper, a sentence or a
  legend clause would carry them.

## k. The closing check: the snapshot of 09:51 (v2)

2026-11-27, closing session, item 2. `~/work/myc_consolidation/manuscript/2026-11-27_nat_metab_tab_v2.md`
(saved 09:51 UTC; sha256 `978e92de…a39810`) read against the code at `e390b90`, whose code and data
are those of `87122b3` above (`git diff 87122b3 e390b90 -- R scripts data run_all.R renv.lock` is
empty). Read-only, as before. A word diff against the snapshot of 00:45 finds the ten edits the new
snapshot's header lists and nothing else beyond the header; every other passage is word for word
the one checked above.

**Quoted values.** `gate/final/quoted.R`, its v2 edition, writes `docs/gate_final/quoted_values.csv`:
**182 numbers and statements, all 182 match.** The 171 rows the edits leave alone give the same values
as before. Two rows changed with the text: the pooled interval's upper end, now printed 2.38 (the one
difference before, 2.39), and the composite claim, which now names the six immune genes. Nine rows are
new, one for each new number or statement: 84 of the 87 OXPHOS subunits (Fig. 1e legend); 18,523,
4,400 and the three OXPHOS subunits (RNA-seq processing); the subtypes drawn and Normal-like's 35
(Fig. 4g legend); log2(normalised count + 1) (the ratios); the three sets of Supplementary Table 4.
128 rows quote the v2 text verbatim (column `text_v2`); the other 54 name a passage (a table cell, a
claim, a drawn mark), and the edits touch none of those passages.

**The sentences marked "differs", against v2**, numbered as in the list at the top:

| item | v2 | verdict | the code |
|---|---|---|---|
| 1. Statistics and reproducibility: "reproduce the values of every computed panel to within numerical precision" | unchanged | **matches** | the final figure files re-exported on 27 November, `NM_Extended_Data_Fig1.pdf` (09:57) and `NM_Fig4.pdf` (09:58), carry the shipped ED1c and 4h; all 33 panels pass (`docs/gate_final.md`) |
| 2. RNA-seq processing: the BioMart sentence | "mapped to MGI symbols and to human orthologues through an Ensembl BioMart query of genes with a one-to-one or one-to-many human orthologue (February 2026); the cached table is deposited with the code. Genes outside it (4,400 of the 18,523 tested in the MEC data) entered no symbol-based analysis; three OXPHOS subunits are among them (*Atp5mc1*, *Atp5mg* and *Cox7b*)." | **matches**, with the caveat the list gave its wording | the table: 17,105 one-to-one and 2,667 one-to-many rows, cached 2026-02-07; 4,400 of the 18,523 tested genes outside it; the three OXPHOS subunits by MitoCarta3.0's own Ensembl IDs (`Cox8c` and `Cyct` are not tested). "No symbol-based analysis" is exact for the scripts that take symbols from the table alone (mitoPPS, the set scores, fgsea). The expression measure (`R/m40`), Fig. 1d's sets (`R/m32`) and the random-set tests (`R/m43`, `m54`, `m56`) also reach genes through MitoCarta3.0's IDs and aliases, so the three OXPHOS subunits are among the 87 that the expression measure averages, as the Fig. 1e legend now says. "And to human orthologues": the table holds them, and no script uses them |
| 3. Fig. 1e legend | "(genes per pathway in parentheses; the priority score uses those with a mapped symbol, for example 84 of the 87 OXPHOS subunits)" | **matches** | 87 is the label's count (`R/m40`), 84 the genes `R/m08` scores; recounted for all eleven rows, the other four that differ (Mitochondrial translation 155/154, Chaperones 17/16, Dynamics and surveillance 100/97, Apoptosis 32/30) are covered by the clause, and six are equal |
| 4. Attenuation and Bcl-2 family ratios | "from log2(normalised count + 1)" | **matches** | `R/m42:14,100-103`; Fig. 1i's ratio the same (`R/m48:8,23`) |
| 5. Human cohorts | "through the MitoCarta3.0 synonyms (the CollecTRI regulon excepted), and the number of genes scored for the OXPHOS, reference MYC and proliferation sets is given in Supplementary Table 4" | **matches** | the list's wording; `R/x02_score_cohorts.R:118-125, 184`; the table's three sets |
| 6. BCL-2 family models, ED Fig. 6d | "at the within-cohort medians of the reference MYC score and of the OXPHOS score among all tumours scored in each cohort" | **matches**, with the caveat the list gave | the medians are taken over every tumour `R/v11` can place (`R/v11_build_state_variable.R:42-47`): in SCAN-B all 3,207 scored; in TCGA-BRCA the 1,040 of the 1,095 scored that have a copy-number call. Exact would be "...in each cohort (in TCGA-BRCA, those with a copy-number call)" |
| 7. Data and code availability | "from the gene-count matrices and the deposited expression data" | **matches** | the URL and the DOI are still placeholders |
| 8. Fig. 4g legend | "the PAM50 subtypes other than Normal-like (n = 35)" | **matches** | Normal-like 35 tumours (`g2_cnv_cooccurrence.rds`, `$stratified`); the panel draws Basal, Her2, LumA and LumB |
| the text, pCR paragraph | "1.93; 95% CI, 1.56–2.38" | **matches** | `e45 $contrast_column`, pooled (`docs/gate_final.md`, c) |

**The two findings of the mouse symbol sensitivity run** (its note is filed by item 3 in
`docs/sensitivity/2026-11-27_mouse_symbols/`):

- **The immune composite.** v2: "immune (*Ptprc, Cd52, Cd3e, Cd74, Itgam* and *Ms4a1*)". **Matches**:
  of the eight genes `R/m42:29` and `R/m48:26` list, these six reach the composite, both by the
  scripts' route (`combined_df_annotated.rds`) and by the table read directly; *Lyz2* and *H2-Aa*
  have no symbol in the table. All seven epithelial genes reach theirs.
- **OXPHOS level in the signature rule.** v2: "whose partial Spearman correlation with OXPHOS level at
  fixed proliferation, averaged over the two cohorts, was at least 0.20 in absolute value".
  **Matches**: recomputed here by another route than the sensitivity run's (partial correlation from
  the inverse of the rank correlation matrix, on `R/x47`'s analysed tumours, 938 and 3,143;
  `output/scratch_closing/item2/signature_rule_check.R`), the rule returns `R/x47:26`'s six with
  their signs. *BID* passes at +0.208; *BMF* (−0.217) is out because it is not in MitoCarta3.0, and
  the nearest member below is *BCL2L11* (−0.174). With OXPHOS priority the rule would return four.
  The rule is still not in the code (a, BCL-2 family models, sentence 5): it is checked outside it.

**Left in the v2 text**, none of it a difference from the code: the immune gene list closes with two
parentheses ("*Ms4a1*))"), one too many; Fig. 4g's "(n = 35)" sets *n* in roman, where the legends
italicise it; the placeholders "\[repository URL\]" and "Zenodo \[DOI\]" (Data and code
availability) and "\[repository URL; Zenodo DOI\]" (the gene-set library). Not part of this recheck,
because it was not marked "differs": the open point of j (the fixed-effect estimates the E39
declaration asks for beside each random-effects summary) is still not in the text.
