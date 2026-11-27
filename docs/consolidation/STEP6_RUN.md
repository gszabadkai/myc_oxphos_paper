# Step 6 — finish and publish (v1, 2026-11-17)

Companion to `CONSOLIDATION_myc_v4.md` (v4.12), `docs/gate_step5.md` and
`docs/build/prune_notes.md`. Step 5 must be closed.

Two parts. **6a** is done now, with the repository private: the seven
alterations the prune notes left open, the environment, the documentation and
the licences. At its end the repository is ready to publish. **6b** is a short
closing routine run once the collaborators are done and the manuscript is
declared final; it is written so that it can be run weeks later without this
conversation.

---

## 6a.1 — the tidy session

The rule of step 5 was cut, never alter. These are alterations, each allowed
because the gate can show it changes no number, and each checked that way.

| # | change | where | check |
|---|---|---|---|
| 1 | The MC3 MAF read goes, with `TP53_status` from the Block C variable set; the MAF leaves `fetch_external.R`, `checksums.txt`, `data/README.md` | V02, V03, V09 | `tcga_brca_covariates.rds`, `block_c_models.rds`, `state_definition.rds` identical in every element kept; 4f, 4g, 4h, ED6 unchanged |
| 2 | E54 reads the regenerated G2 object from `output/derived/`; its md5 check and `data/from_validation_g2/` go | fig4h, V05 | 4h source data and panel identical |
| 3 | M02a takes its row names from the unshrunken result; the ashr shrinkage and `library(ashr)` go | M02a | `combined_df_annotated.rds` identical |
| 4 | The three unread entry points go: `mitocarta_pathways.csv`, `genesets_metabolic_human/gs_metabolic_human.csv`, `collectri_mouse/uniprot_accessions_2026-11-07.tsv`, with their checksum lines and README mentions | `data/` | pipeline from empty unchanged |
| 5 | The reader-check checkpoints go (`tcga_brca_*`, `block_c_models`, `state_definition`, `g1_overlap_audit`, `h4_outcome_models`, `scanb_pheno`); `e41_metabric_ladder.rds` stays; `run_all.R`'s seeding and `data/README.md` follow | `data/checkpoints/` | checkpoint route from empty unchanged |
| 6 | X41 stays as it is; the README says why (its input is controlled access) | README | — |
| 7 | `renv`: `library()` calls freed by 1 to 3 go; `renv::clean()`; snapshot type "explicit" with a `DESCRIPTION` naming the direct dependencies; `renv::snapshot()` | `renv/`, `DESCRIPTION` | `renv::status()` consistent; package count recorded |

Before the session, create `docs/build/decisions.md` from the block in the
record of this consolidation (the ten answers after the build's Part 1), and
commit it.

Prompt:

```
Run and report:
  pwd; git status --short --branch; git log --oneline -3
  ls output/derived | wc -l; ls source_data | wc -l; ls output/panels | wc -l
  touch ~/work/myc_consolidation/src/.probe 2>&1 | head -1
Expected: ~/code/myc_oxphos_paper, main, clean; 33 and 29; the touch refused.
STOP otherwise.

Read docs/consolidation/STEP6_RUN.md, section 6a.1: the table is the
specification. Read docs/build/prune_notes.md, "Questions left open" for
phases C and D, and docs/build/decisions.md.

Step 0: freeze the step 5 state as output/reference_step5/ (derived, panels,
source_data) and confirm it is complete.

Make the seven changes in the table's order. After each: rerun the scripts
changed and every script downstream on their chains, run gate/compare_objects.R
and gate/item3_compare.R against output/reference_step5/ for what is affected,
and record in docs/build/tidy_notes.md: the change, the lines, the rerun, the
comparison. A change that moves anything beyond the table's "check" column is
reverted and recorded. Commit after each change: "Step 6a, change N: ...".

Then: run the whole pipeline from empty with run_all.R on the checkpoint
route; compare with output/reference_step5/ (identical expected); run the
archive comparison of STEP4_RUN.md items 2 to 5 with the gate scripts; write
docs/gate_step6.md in the form of docs/gate_step5.md; commit and push.

Hard stops: nothing outside this repository is written or read except the
archive, for the final comparison; no downloads; no change beyond the seven;
where a change cannot be checked by the gate, do not make it and say why.

Final report: the seven changes with their comparison results and any revert;
the package count before and after; the gate_step6 verdicts; lines of code
after.
```

- [ ] `decisions.md` committed before the session
- [ ] Seven changes made or reverted with reasons
- [ ] `docs/gate_step6.md`: pass 29, with deviation 4, fail 0

## 6a.2 — the environment proven on a machine that is not this one

`renv::restore()` from scratch has not yet succeeded anywhere: on this Mac it
needs a compiler toolchain that is missing. A Linux container is the cleanest
proof and the form a reader can use regardless of their machine.

1. Add a `Dockerfile` on `rocker/r-ver:4.6.1` that installs the system
   libraries the lockfile's compiled packages need, copies the repository,
   runs `renv::restore()`, and runs `Rscript run_all.R` on the checkpoint
   route with `data/external/` mounted. The tidy session can write it; it
   cannot run it.
2. Run it on a clean machine. Two routes, either is enough:
   - Docker Desktop on this Mac, if installed: `docker build` then
     `docker run` with `data/external/` mounted; the run log is the record.
   - A GitHub Actions workflow in `.github/workflows/reproduce.yml` that
     builds the image and runs the checkpoint route on a hosted runner, which
     works on a private repository. The open downloads come from
     `fetch_external.R` inside the run; METABRIC is absent, so X41 is skipped
     as designed.
3. Keep the log as `docs/consolidation/step6_container_run.log`.

If neither route is available, the toolchain fix for this Mac described in the
step 3 notes is the fallback, and a second clone with `renv::restore()` is the
test.

- [ ] `Dockerfile` committed
- [ ] A restore-from-scratch run has succeeded, log committed

## 6a.3 — the documentation

- `README.md`, complete: what the repository is; the provenance statement (the
  four source repos by tag and commit); how to run, both routes, and what each
  needs; what is committed, downloaded and regenerated, with the asymmetry
  between the mouse and human sides stated plainly; X41 and METABRIC; the
  reproducibility statement (seeds carried; ED1c seeded; the four panels that
  reproduce within tolerance with their SD units, or "exactly" once 6b
  re-exports them); the accepted deviations from `docs/gate_step6.md`; the
  environment (R, Bioconductor, `renv`, the container); the library cited at
  `v1.0`; the MSigDB release and `msigdbr` version behind the shipped GMTs; the
  ortholog table's query date, release unrecorded; the DESeq2 and MSigDB
  differences between the original and the reproduction environments; code
  availability with a placeholder for the DOI.
- `data/README.md`: from the human datasets audit with the 4f score corrected,
  plus the mouse sources, the checksums, and the licence line for each file.
- A `LICENSE` for the code (your choice; MIT if no reason otherwise) and a
  `CITATION.cff`.
- `docs/consolidation/METHODS_HANDOFF.md` updated with the step 4 to 6
  outputs.

The licence questions: CollecTRI and OmniPath, whether the two files may be
redistributed as committed data (then they move from `data/external/` into
`data/` with attribution) or only the MYC-regulon subset the scripts read;
MitoCarta, whether the workbooks stay downloads (the manifest's position) or
may be committed. Record the answers and their sources in `data/README.md`.

- [ ] README complete
- [ ] `data/README.md` with licences
- [ ] `LICENSE`, `CITATION.cff`

## 6a.4 — housekeeping

- Copy `~/work/myc_consolidation/archive` to a second disk (open since step 1).
- Update `docs/panels.md`'s counts and manuscript actions if 6a changed them.
- `docs/consolidation/step6a.log`, commit, push.

At the end of 6a the repository is ready to publish and stays private.

---

## 6b — at the final manuscript

Run when the collaborators are done. Each part is short.

1. **Refresh the references.** Export the Nat Metab tab again to
   `$WS/manuscript/<date>_nat_metab_tab.md`; copy the final figure PDFs and
   the Prism file into `$WS/figures/` (unlock, copy, relock), keeping the
   earlier files beside them.
2. **Reconcile.** The step 2 reconciliation against the new snapshot: panels
   added, removed, re-lettered, moved; content or class changed. Classify each
   difference under the plan's four post-freeze cases and apply:
   wording only, nothing; a rename, the manifest, the panel script and its
   source data; a new panel from archived output, one row, one chain, one
   panel script, one gate entry; a changed analysis, a second tag on that
   source repo, re-clone and re-archive it, re-trace and re-gate the affected
   panels. Record in the manifest with the new revision date.
3. **The four moved panels.** Decide: re-export 1f, 1i, 3i left and ED1c from
   the shipped code (then the README says every panel reproduces exactly,
   and the 1i legend reads P = 0.081), or keep the published exports and
   state the four deviations in Methods. The Prism row for 3i left is
   re-entered either way.
4. **Final proof.** `run_all.R` from a fresh clone or the container once more;
   the gate against the refreshed figures tree for any panel touched;
   `docs/gate_final.md`.
5. **Release.** Review the history for anything that must not be public
   (`git log --stat`; the consolidation record is fine, the removed
   checkpoints are harmless, nothing else should be there); then either make
   this repository public or create a clean export at `v1.0` as a new public
   repository. Tag `v1.0`, create the GitHub release, mint the Zenodo DOI
   through the GitHub integration, put the DOI in the README and in the
   manuscript's code availability statement.
6. `docs/consolidation/step6b.log`, commit, push. Done.

- [ ] References refreshed and reconciled
- [ ] Re-export decision taken and applied
- [ ] `docs/gate_final.md`
- [ ] `v1.0` tagged, DOI in README and manuscript
