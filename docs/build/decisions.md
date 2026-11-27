# Step 3 build — decisions taken after Part 1 (2026-11-14)

Binding for every build session, alongside STEP3_RUN.md. Recorded on 2026-11-17 from
the consolidation chat, where they were given.

1. All seven helpers transplanted under the discipline, path edits only; the three
   setup scripts as R/helpers/{m,x,v}00_setup_packages.R. The mouse setup script
   installs nothing; packages are checked before any script runs.
2. The seven out-of-map objects (attenuation_decomposition, biogenesis_discrimination,
   reframe_supp3, myc_mito_centrality, mtdna_axis_and_coupling_null,
   attenuation_mechanism, machinery_and_priming) ship in data/checkpoints/, hashed in
   data/checksums.txt, seeded by run_all.R; marked "read, not on a panel path".
3. E54 keeps reading the committed frozen G2 copy; V05 writes to output/derived/ for
   the gate. The one exception to rule 2, recorded with its reason.
4. Validation order: V04, V01, V02, V05, V03, then the rest in numeric order.
5. 3g (right): a two-line scripts/fig3g_right.R reading M57's table and writing
   source_data. R/ holds analysis only.
6. 29 panel PDFs: 1b (ii)'s R export stays in output/panels/.
7. Layout as proposed: entry points keep their source paths under data/; downloads
   mirror data/raw/ under data/external/; caches to output/derived/; ruling docs to
   docs/; results/ -> output/derived/, outputs/<sub>/ -> output/derived/<sub>/;
   here::here() inline, no config.R; reads of other scripts' source text get path
   edits.
8. CollecTRI (both files): external downloads for now, copied from the archive, hashed,
   not committed; commit-or-reference decided at step 6 after the licence check.
9. The six msigdbr() calls stay; the Hallmark GMT is written and recorded (msigdbr
   version, MSigDB release in data/README.md), unread until step 5.
10. E01 line 53: the absolute path in the stop() message is a path edit, recorded.

Also: mc3 MAF, RPPA file and the Firehose tarball come from the archive into
data/external/ because V02 and V05 stop without them; recorded as "present only
because the script asserts it".

Later steps changed 2, 3 and 9 (step 5 removed the out-of-map reads and switched the
msigdbr reads to the GMTs; step 6a redirects E54 to the regenerated object); the
prune and tidy notes record those changes. This file records what the build ran on.
