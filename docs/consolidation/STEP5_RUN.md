# Step 5 — cut to the standard (v1, 2026-11-16)

Companion to `CONSOLIDATION_myc_v4.md` (v4.11), `docs/panels.md` (v4, "How the
code is written") and `docs/gate.md`. Step 4 must be closed.

One session, four phases, each committed and each vetted by the gate before the
next begins. The transplant proved that the code reproduces the published
panels; this step removes everything that is not needed to do so, and leaves the
proof intact. The standard is the manifest's: the minimum that produces the
published quantity and then the panel; one opening line stating what a script
produces; no rationale, interpretation, superseded code, exploratory branches,
diagnostics, or checks that do not change the output.

The rule for every cut is delete, rerun, compare. A cut that changes any
regenerated object or source data, beyond what this procedure says to expect, is
reverted and recorded.

---

## The reference for the comparisons

Two references, used in order:

1. **The step 4 state**, a frozen copy of what the transplant produced, made
   before the first cut: `output/reference_step4/` holding `derived/`,
   `panels/` and `source_data/`. Fast and exact; every phase is compared to it
   first. Expected: identical, except the quantities a phase is told to expect
   to move.
2. **The archive**, as in step 4, at the end of the step: the same four
   comparisons as `STEP4_RUN.md` items 2 to 5, run by the same scripts.

The gate scripts are committed under `gate/` (see "Before running") so that the
same code vets every phase.

---

## The cuts, by phase

**Phase A — enabling cuts.** Checks that stop scripts or change nothing.

- The E49 digest guard in `scripts/fig4f.R`, `fig4g.R`, `edfig6c.R` (gate
  decision: the tagged state; the guard goes, not re-pinned), and the `.assert()`
  helper if nothing else uses it.
- The reads of the nine `docs/*_ruling.md` and declaration files by the human
  panel scripts, and their stop-if-missing checks. The documents stay in
  `docs/`, unread by code.
- The reads of other scripts' source text in `edfig6ab`, `edfig6c`, `edfig6d`,
  `fig4ij`.
- Install-on-missing in the three setup scripts; the lockfile is the
  installer.
- `R/m04a_group_comparison.R` (A04): removed; its two columns in
  `combined_df_annotated*` are read by nothing.

Expected after A: 33 source_data files and 29 panel PDFs; every object and file
identical to the step 4 state except the nine outputs that did not exist in it.

**Phase B — seeds.** Decision 6 as measured by the gate.

- `R/m20_fgsea_percategory.R`: `set.seed()` immediately before the fgsea call,
  one fixed value, recorded. ED1c moves; record the regenerated-minus-archived
  difference in SD units against `docs/gate/tolerance.csv`.
- Scripts 54, 56, 43 and 52: `set.seed()` immediately before each resampling
  call, so that cuts in phase C cannot shift the draws. The draws change
  (they fell mid-sequence before). Expected: 1f, 1i and 3i left move within
  the tolerance of `docs/gate/tolerance.csv`; nothing else moves. If the
  session finds that no planned phase C cut precedes a given draw, it may
  leave that seed where it is and say so, which keeps the panel exact.
- E47, E48 and 58 already seed per cell; unchanged.

**Phase C — dead code.** Script by script, in the script map's order, with the
inventory chain as the definition of "needed": every statement not on a path
to a panel's output file goes. This includes, from the gate and the build:

- the ashr-shrunken results and priors in M03 (the panels use the unshrunken);
- the out-of-map checkpoint reads in M32, M37, M40 and X47, and with them the
  seven objects under `data/checkpoints/` and their checksum lines;
- V02's reads of the MC3 MAF and the RPPA table, and V05's Firehose extraction
  if V03's read of the extract is not on 4h's path; the files then leave
  `fetch_external.R`, `data/checksums.txt` and `data/README.md`;
- the six run-time `msigdbr()` reads replaced by reads of the two shipped
  Hallmark GMTs (expected identical, since the GMTs were written from the same
  installed package);
- the unadjusted 5,000-permutation run before 1i in 54, the control rows in 56
  not drawn, and any null or bootstrap block whose result reaches no panel;
- caches and diagnostic images written under `output/derived/` that no panel
  script reads;
- every exploratory branch, `if (FALSE)` block and sensitivity run.

Expected after C: everything identical to the end of phase B.

**Phase D — the text.** Comments reduced to the one opening line per script;
rationale, interpretation and discussion removed; no code change. Then
`renv::snapshot()`, which should drop the packages the cuts no longer load.
Expected: identical to the end of phase C. Then the archive comparison.

---

## Before running

1. Commit the gate's scratch scripts as tooling so step 5 reuses them, under
   their own names:

   ```zsh
   cd ~/code/myc_oxphos_paper \
   && cp output/gate/*.R gate/ \
   && git add gate && git commit -m "Gate scripts as tooling" && git push
   ```

   `gate/` then holds `compare_objects.R` (objects), `item2_pairs.R` and
   `item2_explore.R` (the pair list), `item3_compare.R` (source data),
   `item4_images.R`, `item4_finalize.R` and `raster_lib.R` (images),
   `item5_quoted.R` (quoted values), `item6_tolerance.R` (tolerances),
   `panel_objects.R` (the panel-to-object map).
2. `output/derived/`, `output/panels/` and `source_data/` hold the step 4
   state. If `output/` is gone, `Rscript run_all.R` first.
3. `caffeinate -i` in a spare tab; phase C reruns chains.

- [ ] Gate scripts under `gate/`, committed
- [ ] `output/` populated

---

## Launch

```zsh
cd ~/code/myc_oxphos_paper && claude --model opus --add-dir ~/work/myc_consolidation
```

Never `--resume` into this workspace.

---

## The prompt

```
Run and report:
  pwd
  git status --short --branch
  git log --oneline -3
  ls gate; ls output/derived | wc -l; ls source_data | wc -l; ls output/panels | wc -l
  touch ~/work/myc_consolidation/src/.probe 2>&1 | head -1

Expected: cwd is ~/code/myc_oxphos_paper, on main, clean tree; gate/ holds the
comparison scripts; 30 source_data CSVs and 26 panel PDFs; the touch is refused.
STOP and report otherwise.

## Read before starting

docs/consolidation/STEP5_RUN.md in full: its phases and expectations are the
specification. docs/panels.md, "How the code is written": the standard.
docs/gate.md and docs/gate/*.csv: what reproduces and the tolerances.
docs/build/transplant_notes.md and docs/build/decisions.md. The three notes
under docs/inventory/: the chain of each panel defines what is needed.
docs/consolidation/2026-11-13_seed_audit_report.md: where the draws are.

Sources, read-only, as in every session: the archive under
~/work/myc_consolidation for the final comparison only. The working copies
under ~/code/ other than this repository are out of scope.

## Step 0 — freeze the reference

Copy output/derived, output/panels and source_data to output/reference_step4/
(gitignored). Confirm the copy is complete. Nothing else is written before this.

## Phases A to D

Work through the phases of STEP5_RUN.md in order. For every script you cut:
make the cuts, rerun the script and every script downstream of it on the chain,
then run gate/compare_objects.R and gate/item3_compare.R against
output/reference_step4/ for the objects and panels affected (the scripts take
the archive as their reference; point them at output/reference_step4/ for the
phase comparisons, and say in the prune notes how). Record in
docs/build/prune_notes.md: the script, each cut as a one-line description with
the line range removed, the rerun, and the comparison result. A cut that moves
anything the phase does not say to expect is reverted, and the note says why.

Commit at the end of each phase: "Step 5, phase A: enabling cuts", and so on.
Stop and report after phase A with the counts (33 and 29 expected) and the
comparison, and wait for confirmation before phase B. Stop and report again
after phase B with the tolerance table for 1f, 1i, 3i left and ED1c, and wait.
Phases C and D may run on to the end.

After phase D, run the full archive comparison as in STEP4_RUN.md items 2 to 5
with the committed gate scripts, write docs/gate_step5.md in the same form as
docs/gate.md, and commit it with the phase D commit.

## Hard stops

Do NOT change what any script computes: cuts remove, they do not alter. The one
exception is the seed placement of phase B, exactly as specified.
Do NOT touch data/ except to remove the seven out-of-map checkpoints and the
unused downloads, with their lines in checksums.txt and README.md, in phase C.
Do NOT write outside this repository; do NOT read the working copies; do NOT
download anything.
Where the inventory chain and the code disagree about whether a statement is
needed, run the comparison; if the comparison cannot settle it, leave the
statement and record the question.

## Final report

Lines of code before and after, per repo side; packages in renv.lock before and
after; the phase B tolerance table; the gate_step5 verdict counts; every
reverted cut with its reason; every question left open. Nothing else.
```

---

## Reading the result

- The phase B tolerance table is the reproducibility statement's numbers: for
  1f, 1i, 3i left and ED1c, how far the shipped code sits from the published
  values in SD units. If any seed was left in place because no cut preceded
  its draw, that panel stays exact, and the statement says so.
- `docs/gate_step5.md` must show the same 28 passes as step 4 plus the four
  that the guard's removal admits, with ED1c and the reseeded panels as
  recorded deviations within tolerance. Anything else goes back.
- The reverted cuts are the remaining judgement calls; each is either a
  statement that is needed after all, which the prune notes now document, or a
  statement to cut by hand with a reason.

- [ ] Phase A confirmed (33 and 29)
- [ ] Phase B confirmed (tolerances)
- [ ] `docs/gate_step5.md` read; deviations accepted or returned
- [ ] Reverted cuts settled

---

## Record

```
Step 5 — cut to the standard, <dates>
Lines:                  <before> -> <after> (mouse / exploratory / validation / panels)
renv.lock packages:     <before> -> <after>
Seeds:                  ED1c seeded (<value>); 54/56/43/52 reseeded before each draw / left in place
Tolerances (SD units):  1f <..>, 1i <..>, 3i left <..>, ED1c <..>
Gate after step 5:      pass N, with deviation N, fail N
Reverted cuts:          <n, with reasons in prune_notes.md>
Commits:                phases A–D
```

Save as `docs/consolidation/step5.log`, commit, push. Step 6, publication, is
planned from `docs/gate_step5.md`, the README skeleton and the two licence
questions.
