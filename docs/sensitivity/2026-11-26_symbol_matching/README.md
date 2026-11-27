# Symbol matching in the neoadjuvant scores, 2026-11-26

The sensitivity check behind the change of `e63eaaf`, from which the neoadjuvant scores
(`R/v13_outcome_models.R`, `R/x39_prepare_and_gate.R`) resolve gene symbols through v07's
MitoCarta3.0 synonym map, built against each cohort's own matrix. In the note, "shipped" is the
code before that commit and "harmonised" the code after it; `source_data/` and the panels now hold
the harmonised values. Copied on 2026-11-26 from the author's scratch folders, which are gitignored.

- `2026-11-26_symbol_matching_sensitivity.md`: the note, copied byte for byte from
  `output/scratch_symbol_check/`.
- `tables/`: its tables, one CSV per table of the note. Not copied: the Markdown fragments the
  note was assembled from, and the scripts, sandboxes and renders it names (`common/`,
  `pipe_*/`, `h4_*/`, `render/`), which stay in the scratch folder.
- `per_cohort_counts.csv` and `probe_presence.csv`: the two count tables of the session before it
  (`output/scratch_myc_count/`). Per cohort and set, the genes each scorer received before the
  change (the neoadjuvant rows are the scoring without the map), and twelve probe symbols'
  presence in each matrix.

**One correction.** The note and `per_cohort_counts.csv` count a gene as scored when it is a row
of the matrix GSVA receives. GSVA drops rows that are constant, and in BrighTNess COX8C is 0 in
all 482 samples. So the BrighTNess OXPHOS-subunit score used 69 genes before the change and 88
after it, not 70 and 89 (the note's sections 1 and 5, `tables/t1_coverage_by_cohort_and_set.csv`,
`tables/t5_*`), and the note's "BrighTNess already scored it" of COX8C does not hold. No score
or estimate in the note changes. The genes scored per cohort and set, as GSVA receives them, are
in `source_data/supp_table4_coverage.csv`.
