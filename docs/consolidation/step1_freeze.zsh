#!/usr/bin/env zsh
# step1_freeze.zsh — Step 1 "Freeze and protect" of the consolidation runbook (v2).
#
#   ./step1_freeze.zsh tag       1.1–1.3  check working copies, tag, push, record hashes
#   ./step1_freeze.zsh archive   1.4–1.7  clone at tags, seed audit, archive gitignored trees, published figures
#   ./step1_freeze.zsh fence     1.8–1.9  FASTQ hashes, data-source record, deny rules, CLAUDE.md, commit
#
# Run the phases in order, one at a time, from a plain terminal (not inside Claude Code).
# Every phase is idempotent: re-running verifies what already exists and only does what is missing.
# Every checkbox of the runbook is an assertion here: the script stops at the first failed check.
# Everything printed is appended to $WS/step1.log, which is the record of the run.

setopt pipe_fail nounset
# err_exit is deliberately off: every check is explicit, so a grep that finds nothing cannot abort the run.

# ---- CONFIG: the only part to edit --------------------------------------------------------
WS=~/work/myc_consolidation            # workspace; must not be under Google Drive
NEW=~/code/myc_oxphos_paper            # the new repo (already exists; Claude Code's cwd)
CODE=~/code                            # parent folder of the working copies
TAG=paper-final

# name  ref  tag
#   ref: what to tag — HEAD, a commit, or an existing tag.   tag: the tag name to create or reuse.
REPOS=(
  "myc_mouse                HEAD     $TAG"
  "myc_human_exploratory    HEAD     $TAG"
  "myc_human_validation     d3ac60e  $TAG"
  "mammary_geneset_library  v1.0     v1.0"
)
ARCHIVE_REPOS=(myc_mouse myc_human_exploratory myc_human_validation)   # working copies whose gitignored trees are archived
ARCHIVE_DIRS=(data outputs results)
TAG_MESSAGE="State used for the manuscript panels"

FIGURES_SRC="$HOME/G/data/MK_myc_2022/paper figures/NM_Figs_to_submit"   # EDIT: folder holding the published figure PDFs
FASTQ_SRC="/path/to/fastq"             # EDIT: folder holding the mouse FASTQs (leave the placeholder to skip hashing)
HUMAN_COHORTS=(TCGA SCAN-B METABRIC "Neoadjuvant cohort 1" "Neoadjuvant cohort 2" "Neoadjuvant cohort 3")
# -------------------------------------------------------------------------------------------

mkdir -p $WS
LOG=$WS/step1.log
exec > >(tee -a "$LOG") 2>&1

ok()   { print -r -- "  ok    $*" }
info() { print -r -- "  ..    $*" }
warn() { print -r -- "  !!    $*" }
die()  { print -r -- "  FAIL  $*"; print -r -- "Stopped. Fix the cause and re-run this phase."; exit 1 }
hdr()  { print -r -- ""; print -r -- "== $*  ($(date '+%Y-%m-%d %H:%M:%S'))" }

commit_of() { git -C "$1" rev-list -n 1 "$2" 2>/dev/null }          # full hash of what a ref points to
in_list()   { local x=$1; shift; [[ " $* " == *" $x "* ]] }         # in_list needle item...
rule_path() { local p=${1:A}; [[ $p == $HOME/* ]] && print -r -- "~${p#$HOME}" || print -r -- "/$p" }
not_on_drive() {
  local p=${1:A}
  case $p in (*"/Google Drive"*|*/CloudStorage/*|*"/My Drive"*) die "$2 is on the Google Drive sync tree: $p" ;; esac
}

# ===========================================================================================
phase_tag() {
  hdr "Phase tag (1.0–1.3)"
  not_on_drive $WS WS; not_on_drive $CODE CODE; not_on_drive $NEW NEW
  [[ -d $NEW/.git ]] || die "NEW is not a git repo: $NEW"
  command -v rsync >/dev/null || die "rsync not found"
  mkdir -p $WS/{src,archive,figures,manifests}
  [[ -w $WS/manifests ]] || chmod -R u+w $WS/manifests

  local entry name ref tag repo want head dirty url remote
  : > $WS/manifests/source_commits.txt
  for entry in "${REPOS[@]}"; do
    read -r name ref tag <<< "$entry"
    repo=$CODE/$name
    [[ -d $repo/.git ]] || die "not a git repo: $repo"
    info "$name"
    want=$(commit_of $repo $ref); [[ -n $want ]] || die "$name: cannot resolve ref '$ref'"

    # 1.1 — archived repos: clean working copy, and HEAD at the commit being tagged
    if in_list $name "${ARCHIVE_REPOS[@]}"; then
      dirty=$(git -C $repo status --short | grep -Ev "^\?\? (${(j:|:)ARCHIVE_DIRS})/" || true)
      [[ -z $dirty ]] || { print -r -- "$dirty"; die "$name: uncommitted changes (commit scripts, never data), then re-run" }
      head=$(git -C $repo rev-parse HEAD)
      [[ $head == $want ]] || die "$name: working copy HEAD ${head[1,7]} is not the tagged commit ${want[1,7]}; archive and clone would differ"
      ok "clean, HEAD = ${want[1,7]}"
    fi

    # 1.2 — tag (or verify an existing one), push, verify on origin
    if git -C $repo rev-parse -q --verify "refs/tags/$tag" >/dev/null; then
      [[ $(commit_of $repo $tag) == $want ]] || die "$name: tag $tag exists but points elsewhere"
      ok "tag $tag already at ${want[1,7]}"
    else
      git -C $repo tag -a $tag $want -m "$TAG_MESSAGE (ref $ref)" || die "$name: tagging failed"
      ok "tag $tag created at ${want[1,7]}"
    fi
    git -C $repo push origin "refs/tags/$tag" || die "$name: push failed"
    remote=$(git -C $repo ls-remote --tags origin "refs/tags/${tag}^{}" | cut -f1)
    [[ -n $remote ]] || remote=$(git -C $repo ls-remote --tags origin "refs/tags/$tag" | cut -f1)
    [[ $remote == $want ]] || die "$name: tag on origin is '${remote[1,7]}', expected ${want[1,7]}"
    ok "tag on origin"

    # 1.3 — record: name tag commit url
    url=$(git -C $repo remote get-url origin)
    print -r -- "$name $tag $want $url" >> $WS/manifests/source_commits.txt
  done
  ok "manifests/source_commits.txt:"
  sed 's/^/        /' $WS/manifests/source_commits.txt

  # template for the human-cohort record, to fill while the archive phase copies
  if [[ ! -f $WS/manifests/human_data_sources.md ]]; then
    local c
    {
      print -r -- "# Human cohort data sources"
      print -r -- ""
      for c in "${HUMAN_COHORTS[@]}"; do
        print -r -- "## $c"
        print -r -- "- Accession / portal: TODO"
        print -r -- "- Version / release: TODO"
        print -r -- "- Download date: TODO"
        print -r -- "- Access route: TODO"
        print -r -- "- Local files, sha256 (shasum -a 256 <files>): TODO"
        print -r -- ""
      done
    } > $WS/manifests/human_data_sources.md
    info "template written: manifests/human_data_sources.md — fill it while the archive copies"
  fi
  print -r -- "Phase tag complete. Next: ./step1_freeze.zsh archive"
}

# ===========================================================================================
phase_archive() {
  hdr "Phase archive (1.4–1.7)"
  [[ -s $WS/manifests/source_commits.txt ]] || die "run the tag phase first"
  [[ $FIGURES_SRC != /path/to/* ]] || die "edit FIGURES_SRC in the config block"
  [[ -d $FIGURES_SRC ]] || die "FIGURES_SRC not found: $FIGURES_SRC"
  local name tag want url d n f

  # 1.4 — clone at tags, verify against the recorded hashes, lock
  [[ -w $WS/src ]] || chmod -R u+w $WS/src
  while read -r name tag want url; do
    if [[ -d $WS/src/$name/.git ]]; then
      info "$name: clone exists, verifying"
    else
      git -c advice.detachedHead=false clone --branch $tag "$url" $WS/src/$name < /dev/null \
        || die "$name: clone failed (private HTTPS remote? run 'gh auth setup-git' or switch the remote to SSH)"
    fi
    [[ $(git -C $WS/src/$name rev-parse HEAD) == $want ]] || die "$name: clone HEAD is not ${want[1,7]}"
    ok "$name at ${want[1,7]}"
  done < $WS/manifests/source_commits.txt
  chmod -R a-w $WS/src
  touch $WS/src/.probe 2>/dev/null && die "src is still writable"
  ok "src locked (touch refused)"

  # 1.5 — seed audit over the clones; interpretation is a task for the fenced session
  grep -rn "set.seed" $WS/src --include='*.R' --include='*.Rmd' --include='*.qmd' \
    > $WS/manifests/seed_audit.txt || true
  n=$(wc -l < $WS/manifests/seed_audit.txt | tr -d ' ')
  ok "seed audit: $n set.seed() calls -> manifests/seed_audit.txt"

  # 1.6 — archive the gitignored trees, with timestamps; rsync so a re-run resumes
  [[ ! -d $WS/archive || -w $WS/archive ]] || chmod -R u+w $WS/archive
  for name in "${ARCHIVE_REPOS[@]}"; do
    for d in "${ARCHIVE_DIRS[@]}"; do
      if [[ -d $CODE/$name/$d ]]; then
        mkdir -p $WS/archive/$name/$d
        rsync -a "$CODE/$name/$d/" "$WS/archive/$name/$d/" || die "$name/$d: rsync failed"
        ok "$name/$d archived"
      else
        info "$name/$d: absent in working copy"
      fi
    done
  done
  chmod -R a-w $WS/archive
  find $WS/archive -type f -print0 \
    | xargs -0 stat -f '%Sm  %z  %N' -t '%Y-%m-%dT%H:%M' | sort -k3 > $WS/manifests/archive_files.txt
  ok "archive locked: $(du -sh $WS/archive | cut -f1), $(wc -l < $WS/manifests/archive_files.txt | tr -d ' ') files listed in manifests/archive_files.txt"
  find $WS/archive -type l | while read -r f; do print -r -- "$f -> $(readlink "$f")"; done > $WS/manifests/archive_symlinks.txt
  n=$(wc -l < $WS/manifests/archive_symlinks.txt | tr -d ' ')
  if (( n > 0 )); then
    warn "$n symlink(s) inside the archive point outside it (manifests/archive_symlinks.txt); sessions must not follow them"
  else
    ok "no symlinks inside the archive"
  fi

  # 1.7 — published figures and the Prism file, indexed and locked
  #       PDFs: human checking only. Prism file: the published values of every Prism-drawn panel.
  [[ ! -d $WS/figures || -w $WS/figures ]] || chmod -R u+w $WS/figures
  cp -p "$FIGURES_SRC"/*.pdf $WS/figures/ || die "no PDFs copied from $FIGURES_SRC"
  local prism=("$FIGURES_SRC"/*.prism(N))
  if (( ${#prism} )); then
    cp -p $prism $WS/figures/ || die "Prism file copy failed"
    ok "Prism file copied: ${prism:t}"
  else
    warn "no .prism file in $FIGURES_SRC: copy NM_all_figs.prism into $WS/figures by hand (unlock, copy, relock)"
  fi
  print -r -- "file,sha256" > $WS/manifests/published_figures.csv
  for f in $WS/figures/*(.); do
    print -r -- "$(basename $f),$(shasum -a 256 $f | cut -d' ' -f1)" >> $WS/manifests/published_figures.csv
  done
  chmod -R a-w $WS/figures
  ok "figures locked: $(( $(wc -l < $WS/manifests/published_figures.csv) - 1 )) files indexed (PDFs and Prism)"
  print -r -- "Phase archive complete. Fill manifests/human_data_sources.md, then: ./step1_freeze.zsh fence"
}

# ===========================================================================================
phase_fence() {
  hdr "Phase fence (1.8–1.9)"
  [[ -s $WS/manifests/published_figures.csv ]] || die "run the archive phase first"
  [[ -w $WS/manifests ]] || chmod -R u+w $WS/manifests
  local name tag want url rules i line sources_done=1

  # 1.8 — FASTQ checksums (for the GEO deposit) and the human-cohort record
  if [[ $FASTQ_SRC == /path/to/* ]]; then
    warn "FASTQ_SRC is the placeholder: FASTQ hashing skipped"
  elif [[ ! -d $FASTQ_SRC ]]; then
    warn "FASTQ_SRC not found ($FASTQ_SRC): FASTQ hashing skipped"
  else
    if [[ ! -s $WS/manifests/mouse_fastq_sha256.txt ]]; then
      info "hashing FASTQs in $FASTQ_SRC (this can take a while)"
      (cd $FASTQ_SRC && find . -type f -name '*.fastq.gz' -exec shasum -a 256 {} +) \
        > $WS/manifests/mouse_fastq_sha256.txt
    fi
    ok "$(wc -l < $WS/manifests/mouse_fastq_sha256.txt | tr -d ' ') FASTQ hashes in manifests/mouse_fastq_sha256.txt"
  fi
  if grep -q TODO $WS/manifests/human_data_sources.md; then
    warn "manifests/human_data_sources.md still has TODO entries: manifests stay unlocked until you fill it and re-run fence"
    sources_done=0
  fi

  # 1.9 — deny rules for Claude Code: the whole workspace and every working copy.
  #       An Edit rule covers every file-writing tool (Edit, Write, MultiEdit, NotebookEdit);
  #       Write(...) is not a rule type and never matches.
  rules=("\"Edit($(rule_path $WS)/**)\"")
  while read -r name tag want url; do
    rules+=("\"Edit($(rule_path $CODE/$name)/**)\"")
  done < $WS/manifests/source_commits.txt
  mkdir -p $NEW/.claude
  {
    print -r -- "{"
    print -r -- "  \"permissions\": {"
    print -r -- "    \"deny\": ["
    for (( i = 1; i <= ${#rules}; i++ )); do
      if (( i < ${#rules} )); then print -r -- "      ${rules[i]},"; else print -r -- "      ${rules[i]}"; fi
    done
    print -r -- "    ]"
    print -r -- "  }"
    print -r -- "}"
  } > $NEW/.claude/settings.local.json
  ok ".claude/settings.local.json written (${#rules} deny rules)"

  # .gitignore: append missing entries only
  touch $NEW/.gitignore
  for line in '.claude/settings.local.json' '.DS_Store' 'output/' '.Rhistory' '.RData' '.Rproj.user'; do
    grep -qxF -- "$line" $NEW/.gitignore || print -r -- "$line" >> $NEW/.gitignore
  done
  ok ".gitignore has the fence entries"

  # CLAUDE.md: append the read-only block once
  touch $NEW/CLAUDE.md
  if ! grep -q '^## Read-only sources' $NEW/CLAUDE.md; then
    cat >> $NEW/CLAUDE.md <<EOF

## Read-only sources (never modify, never write into)
- $(rule_path $WS)/src/        original repos at their tags
- $(rule_path $WS)/archive/    original data, outputs and results
- $(rule_path $WS)/figures/    published figure PDFs, human checking only
- $(rule_path $WS)/manifests/  commit hashes, checksums, data sources
The working copies under $(rule_path $CODE)/ are not read or written. All new files go in
this repo: regenerated panels to output/, plotted data to source_data/.
EOF
  fi
  ok "CLAUDE.md states the read-only sources"

  git -C $NEW add .gitignore CLAUDE.md
  if git -C $NEW diff --cached --quiet; then
    info "nothing new to commit in $NEW"
  else
    git -C $NEW commit -q -m "Fence consolidation sources" || die "commit failed"
    ok "committed in $NEW"
  fi

  if (( sources_done )); then
    chmod -R a-w $WS/manifests
    ok "manifests locked"
  fi

  print -r -- ""
  print -r -- "Launch the fenced session (never with --resume):"
  print -r -- "  cd $NEW && claude --model opus --add-dir $WS"
  print -r -- "Then run the fence test and the seed-audit reading, as in the runbook."

  hdr "Draft log entry (complete the two open lines after the fenced session)"
  print -r -- "Date:                  $(date '+%Y-%m-%d')"
  print -r -- "Source commits (name tag commit url):"
  sed 's/^/  /' $WS/manifests/source_commits.txt
  print -r -- "Seeds:                 $(wc -l < $WS/manifests/seed_audit.txt | tr -d ' ') set.seed() calls found; decision: ____"
  print -r -- "Archive:               $(du -sh $WS/archive | cut -f1), $(wc -l < $WS/manifests/archive_files.txt | tr -d ' ') files, $(wc -l < $WS/manifests/archive_symlinks.txt | tr -d ' ') symlinks"
  print -r -- "Published figures:     $(( $(wc -l < $WS/manifests/published_figures.csv) - 1 )) files (PDFs and Prism)"
  if (( sources_done )); then
    print -r -- "Human cohort sources:  complete, manifests locked"
  else
    print -r -- "Human cohort sources:  INCOMPLETE, manifests unlocked"
  fi
  print -r -- "Fence tested:          ____"
}

# ===========================================================================================
case ${1:-} in
  tag)     phase_tag ;;
  archive) phase_archive ;;
  fence)   phase_fence ;;
  *)       print -r -- "usage: $0 tag | archive | fence"; exit 2 ;;
esac
