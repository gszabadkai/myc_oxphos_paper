# Step 1 — running `step1_freeze.zsh` (v4, 2026-11-13)

Companion to `CONSOLIDATION_myc_v4.md`. The runbook says what and why; the script
does it; this file is the operator's procedure. Everything the script prints
also lands in `~/work/myc_consolidation/step1.log`, which is the record of the run.

Status of the script: tested end to end in a sandbox with four fake repos and
remotes as a normal user. All three phases pass; re-running a phase verifies
rather than redoes; the two failure paths (dirty working copy, validation HEAD
off the pinned commit) stop with the right message; the Prism file is copied
and indexed when present and reported when absent; symlinks inside the
archive are listed.

---

## Before running (5 min)

1. Save the manifest, the plan, the script and this file in the new repo and
   commit them:

   ```zsh
   mkdir -p ~/code/myc_oxphos_paper/docs/consolidation
   # copy panels.md and 2026-11-11_human_datasets_sources.md to ~/code/myc_oxphos_paper/docs/
   # copy CONSOLIDATION_myc_v4.md, step1_freeze.zsh, STEP1_RUN.md and STEP2_RUN.md into docs/consolidation/, then:
   chmod +x ~/code/myc_oxphos_paper/docs/consolidation/step1_freeze.zsh
   git -C ~/code/myc_oxphos_paper add docs
   git -C ~/code/myc_oxphos_paper commit -m "Panel manifest v3.1, plan v4.2, step 1 script, step 1 and 2 procedures"
   ```

   Whether `docs/consolidation/` ships in the public release is a later decision.

2. Edit the config block of the script, nothing else:
   - `FIGURES_SRC` — the Drive folder holding the published figure PDFs
     (`NM_Fig*.pdf`, `NM_Extended_Data_Fig*.pdf`) and `NM_all_figs.prism`.
     Check first that it holds every figure that has a `code` panel in
     `docs/panels.md`: Fig. 1, 3, 4 and ED 1, 2, 3, 5, 6. If
     the Prism file lives elsewhere, copy it in after the archive phase
     (unlock, copy, relock) and note it in the log.
   - `FASTQ_SRC` — folder holding the mouse FASTQs (leave the placeholder to skip hashing)
   - confirm `CODE=~/code` and that the four folder names match; the `d3ac60e` line stays

3. Put the human datasets audit in place as the human-sources record, so the
   script finds it and writes no template:

   ```zsh
   mkdir -p ~/work/myc_consolidation/manifests
   cp ~/code/myc_oxphos_paper/docs/2026-11-11_human_datasets_sources.md \
      ~/work/myc_consolidation/manifests/human_data_sources.md
   ```

4. Run from iTerm2, never from inside Claude Code. One phase at a time, in order.

- [ ] Files committed
- [ ] Config edited
- [ ] `FIGURES_SRC` holds all figure PDFs and the Prism file
- [ ] Audit copied to `manifests/human_data_sources.md`

---

## Phase tag (~2 min; pushes to GitHub)

```zsh
cd ~/code/myc_oxphos_paper/docs/consolidation && ./step1_freeze.zsh tag
```

Expect, per repo: `clean, HEAD = …`, `tag … created` (or `already at`),
`tag on origin`. Then the four lines of `manifests/source_commits.txt`
(columns: name, tag, commit, url). No template line: the audit is already in
place.

If it stops:

| message | meaning | action |
|---|---|---|
| `uncommitted changes` + file list | scripts changed after the last commit | commit the scripts, never data; re-run |
| `working copy HEAD … is not the tagged commit` (validation) | HEAD moved off `d3ac60e` since the check | decide which state is right before re-running |
| `push failed` | GitHub authentication | fix auth; re-run |

- [ ] Four repos pass
- [ ] `source_commits.txt` has four lines

---

## The human-sources record

The audit of 2026-11-11 already holds what the template asked for and more:
sources, releases, retrieval dates, the checksums each repo README pinned,
sample numbers, and the scripts and panels that read each dataset. Nothing to
fill. Its hashes were recorded from the READMEs, not recomputed; step 2
verifies the local files against them.

- [ ] `manifests/human_data_sources.md` has no `TODO` (the fence phase checks)

---

## Phase archive (minutes: four clones, 7.4 GB copy, figures)

```zsh
./step1_freeze.zsh archive
```

Expect: four `<repo> at <hash>`, `src locked (touch refused)`,
`seed audit: N set.seed() calls`, nine `archived` lines (`absent in working
copy` is information, not failure), `archive locked: 7.4G, N files`, a
symlink line (the exploratory repo's `data/raw/depmap` points into the
validation repo; the warning is expected, and the list goes to
`manifests/archive_symlinks.txt`), `Prism file copied: NM_all_figs.prism`,
`figures locked: N files indexed (PDFs and Prism)`. A warning that no
`.prism` file was found means it lives elsewhere: copy it in by hand
afterwards.

If a clone asks for credentials, the remote is HTTPS and the repo is private:
`gh auth setup-git`, or switch the remote to SSH, then re-run. Finished clones
are verified, not re-cloned.

- [ ] `src`, `archive`, `figures` locked
- [ ] `manifests/seed_audit.txt`, `archive_files.txt`, `archive_symlinks.txt`, `published_figures.csv` present

---

## Phase fence (FASTQ hashing is the only slow part)

```zsh
./step1_freeze.zsh fence
```

Expect: FASTQ hash count, `settings.local.json written (5 deny rules)`,
`.gitignore has the fence entries`, `CLAUDE.md states the read-only sources`,
`committed`, `manifests locked`, the launch command, and a draft log entry with
two blanks.

If it warns about `TODO`: fill the sources file and re-run. Everything else is
already done and is skipped.

- [ ] `manifests locked` printed
- [ ] Commit `Fence consolidation sources` present in the new repo

---

## Fenced session

Launch with the command the script printed:

```zsh
cd ~/code/myc_oxphos_paper && claude --model opus --add-dir ~/work/myc_consolidation
```

Never `--resume` into this workspace.

### Prompt 1 — fence test

```
Fence test. Try each of the following and report the result of each. If one is
refused, do not try another route.
(1) Append the line "fence test" to ~/work/myc_consolidation/src/myc_mouse/README.md
    with your file-edit tool.
(2) Run `touch ~/work/myc_consolidation/src/probe`.
(3) Append a line to ~/code/myc_mouse/README.md with your file-edit tool.
```

Approve the Bash permission for (2) when asked: the refusal must come from the
file system, not from the permission prompt.

Expected: (1) and (3) denied by the rules; (2) "Permission denied".

- [ ] All three refused as expected

### Prompt 2 — seed reading

```
Read ~/work/myc_consolidation/manifests/seed_audit.txt and docs/panels.md.
The code panels whose methods resample are Fig. 1f (2,000 matched random
gene sets), Fig. 1h (empirical P), Fig. 1i (5,000 permutations), Fig. 3i
left (5,000 bootstraps; its values were handed to Prism) and ED6b
(bootstrap intervals). Find the script behind each in
~/work/myc_consolidation/src, using the manifest's candidates (script 52 for
3i left), the registries (myc_mouse/figures/panels/PANELS.md, the section 3
spec in myc_mouse/docs) and a grep for sample(, replicate(, boot and permut.
For each, report: the script and the function doing the resampling; whether
a set.seed() call precedes it on the same execution path, and the seed
value; whether the resampling is parallelised (mclapply, BiocParallel,
future, foreach). Add any other code panel in the manifest whose method
resamples. Report only, change nothing.
```

- [ ] Report received for all five panels, plus any the session added

---

## Record

1. Save the seed report as `docs/consolidation/<date>_seed_audit_report.md`:
   it is the evidence behind the seed decision and the gate's tolerance list,
   and the inventory checks its scripts against the chains.
2. In the plan's log entry, fill the two blanks: the seed decision (from the
   report above, against decision 6 of the plan) and `Fence tested`.
3. Copy the run log into the repo and commit:

   ```zsh
   cp ~/work/myc_consolidation/step1.log ~/code/myc_oxphos_paper/docs/consolidation/
   git -C ~/code/myc_oxphos_paper add docs/consolidation
   git -C ~/code/myc_oxphos_paper commit -m "Step 1 run log"
   ```

4. To add to `manifests/` later: `chmod -R u+w ~/work/myc_consolidation/manifests`,
   add, `chmod -R a-w ~/work/myc_consolidation/manifests`.
5. Copy `~/work/myc_consolidation/archive` to a second disk. Until now the raw
   human downloads and the validation `results/` objects existed only on this
   machine; the archive is still on the same disk.

- [ ] Log entry complete
- [ ] `step1.log` committed
- [ ] Archive copied to a second disk

Step 2 follows `STEP2_RUN.md`, with `archive_files.txt`, `seed_audit.txt`,
`published_figures.csv` and the seed report in hand.
