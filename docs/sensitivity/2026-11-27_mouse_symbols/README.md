# Mouse gene symbols: the gap in the BioMart table, 2026-11-27

A sensitivity run on `53b39d8`. The mouse chain was run twice from the committed tree, once as
shipped and once with `data/ortholog_table.rds` extended by the tested genes it lacks, under the
symbols the count file or `org.Mm.eg.db` give them (in the MEC data 1,620 of the 4,400; the other
2,780 have a symbol in neither), to see what the table's gap (4,400 of the 18,523 genes the MEC
analysis tests) does to the mouse panels, the text and the Methods. It changed no conclusion. Nothing in the code or data was
changed, then or since: the shipped code keeps the table as it is (README, "Known limits"). Filed
on 2026-11-27, in the closing session, from the scratch folder `output/scratch_mouse_symbols/`,
which is gitignored.

- `2026-11-27_mouse_symbol_sensitivity.md`: the note, copied byte for byte. "Scratch only" in its
  first paragraph describes the run; this folder is a copy made afterwards. Its paths
  (`scripts/`, `tables/`, `boxes/`, `logs/`) are those of the scratch folder, of which only
  `tables/` is filed here.
- `tables/`: the 16 tables the note draws on, copied byte for byte.
  - `extent_summary.csv` and `extent_genes_MEC_ensembl95.csv`, `extent_genes_tumour_m52_scored_49.csv`,
    `extent_genes_tumour_m58_tested_21.csv`, `extent_genes_tumour_union.csv`: the gap in each data
    set, and every gene in it with its candidate symbols (the count file's, `org.Mm.eg.db`'s,
    MitoCarta3.0's) and the one the extended table gave it (`assigned`). The note's section 1.
  - `named_genes.csv`: the 168 genes the mouse code names, by the route each script takes, in both
    runs.
  - `set_genes_summary.csv`: every set of every figure, its genes in both runs, and the genes it
    gains or loses, by name.
  - `compare_source_data.csv`, `compare_cells.csv`, `compare_order.csv`, `compare_panels.csv`: the
    two runs' source-data files (each file, every changed cell, every moved row) and panels. The
    note's section 2.
  - `panel_values.csv`, `panel_marks.csv`, `panel_order.csv`: the values, marks and order the panel
    scripts' own rules give in both runs. The note's section 3.
  - `quoted_side_by_side.csv`: the final gate's quoted numbers of the mouse side, in both runs.
  - `signature_rule.csv`: the six-gene signature rule with OXPHOS level and with OXPHOS priority.
    The note's section 4.

Not filed, and left in the scratch folder: the sandboxes (`boxes/`: the two copies of the tree with
their derived objects and panels, and `m58_filled`); the scripts and logs; `fragments.md`, the pieces
the note was assembled from; the two extended tables, `ortholog_table_mec.rds` and
`ortholog_table_tumour.rds`, which are the shipped table plus the `assigned` rows of the
`extent_genes_*` tables; `set_genes_long.csv` (60 MB, one row per gene and set, which
`set_genes_summary.csv` summarises); and `quoted_shipped.csv` and `quoted_extended.csv`, the two
columns of `quoted_side_by_side.csv`.

The author acted on its two findings for the Methods: the manuscript snapshot of 27 November, 09:51
(v2), builds the immune composite from six genes and names OXPHOS level in the signature rule
(`docs/2026-11-27_methods_check.md`, k).
