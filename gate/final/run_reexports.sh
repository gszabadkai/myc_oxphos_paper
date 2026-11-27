#!/bin/zsh
# The final gate (docs/gate_final.md), closing session 2026-11-27, item 1: part a of run.sh again for
# the panels of the two figure files re-exported on 27 Nov (NM_Extended_Data_Fig1.pdf 09:57,
# NM_Fig4.pdf 09:58: ED1a-c, 4e-4i), against output/reference_final, with 4e's colours; then ED1c
# row by row (edfig1c_rows.R) and 4h's labels (fig4h_labels.R). Reads the figures (read only); works in
# output/scratch_closing/item1/ (gitignored), where the gate scripts are copied with their scratch
# path changed; the tables it makes were copied to docs/gate_final/.
set -eu
cd /Users/gs/code/myc_oxphos_paper
F=~/work/myc_consolidation/figures/final_2026-11-27; D=output/scratch_closing/item1; G=gate/final
ONLY=edfig1a,edfig1b,edfig1c,fig4e,fig4f,fig4g,fig4h,fig4i
mkdir -p $D/svg $D/svg_panels
cp $G/*.R $G/*.py $D/
sed -i '' 's#"output/scratch_final/item3"#"output/scratch_closing/item1"#' $D/locate.R $D/crops.R
for f in NM_Fig4 NM_Extended_Data_Fig1; do pdftocairo -svg $F/$f.pdf $D/svg/$f.svg; done
for p in ${(s:,:)ONLY}; do pdftocairo -svg output/reference_final/panels/$p.pdf $D/svg_panels/$p.svg; done
PANELS=output/reference_final/panels ONLY=$ONLY Rscript $D/locate.R
awk -F, 'NR>1{gsub(/"/,""); print $2, $3, $6, $7, $8}' $D/locations.csv |
while read f c s x y; do
  r=$(python3 -I $D/marks.py $D/svg_panels/$f.svg $D/svg/$c.svg $s $x $y 0.3)
  echo "$r" > $D/marks_$f.txt
  p=$(echo "$r" | grep -m1 '^part' | sed -E 's/part: scale ([0-9.]+) dx ([-0-9.]+) dy ([-0-9.]+).*/\1 \2 \3/')
  m=$(echo "$r" | grep '^matched' | sed -E 's/matched ([0-9]+) of ([0-9]+) marks.*in ([0-9]+) part.*/\1 \2 \3/')
  [ -z "$p" ] && p="$s $x $y"; echo "$f $c $p $m"; done > $D/placements.txt
cat $D/placements.txt
ONLY=$ONLY Rscript $D/crops.R
grep "^fig4e " $D/placements.txt | while read pf pc ps px py rest; do
  python3 -I $D/tilecolours.py $D/svg_panels/$pf.svg $D/svg/$pc.svg $ps $px $py; done
Rscript $D/edfig1c_rows.R
Rscript $D/fig4h_labels.R
