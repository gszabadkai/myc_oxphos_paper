#!/bin/zsh
# The final gate (docs/gate_final.md), 2026-11-27: the panels of output/reference_final/ against the
# manuscript as submitted. Reads the figures, the Prism exports and the manuscript snapshot (read
# only); works in output/scratch_final/item3/ (gitignored); the tables it makes were copied to
# docs/gate_final/. The scripts were run from that folder, whose paths they keep.
set -eu
cd /Users/gs/code/myc_oxphos_paper
F=~/work/myc_consolidation/figures/final_2026-11-27; D=output/scratch_final/item3; G=gate/final
mkdir -p $D/svg $D/svg_panels
cp $G/*.R $G/*.py $D/
for f in NM_Fig1 NM_Fig3 NM_Fig4 NM_Extended_Data_Fig1 NM_Extended_Data_Fig2 NM_Extended_Data_Fig3 NM_Extended_Data_Fig5 NM_Extended_Data_Fig6; do
  pdftocairo -svg $F/$f.pdf $D/svg/$f.svg; done
for p in output/reference_final/panels/*.pdf; do pdftocairo -svg $p $D/svg_panels/$(basename $p .pdf).svg; done
# a. placement from the words, then from the graphics, and the marks found (ED2f and ED2g, whose
# words both panels share, placed from their tick labels +0.4 and -0.4: 1.0503, see gate_final.md)
PANELS=output/reference_final/panels Rscript $D/locate.R
{ awk -F, 'NR>1{gsub(/"/,""); print $2, $3, $6, $7, $8}' $D/locations.csv | grep -v -E '^(edfig2f|edfig2g) '
  echo "edfig2f NM_Extended_Data_Fig2 1.0503 43.46 493.09"; echo "edfig2g NM_Extended_Data_Fig2 1.0503 42.456 646.085"; } |
while read f c s x y; do
  r=$(python3 -I $D/marks.py $D/svg_panels/$f.svg $D/svg/$c.svg $s $x $y 0.3)
  p=$(echo "$r" | grep -m1 '^part' | sed -E 's/part: scale ([0-9.]+) dx ([-0-9.]+) dy ([-0-9.]+).*/\1 \2 \3/')
  m=$(echo "$r" | grep '^matched' | sed -E 's/matched ([0-9]+) of ([0-9]+) marks.*in ([0-9]+) part.*/\1 \2 \3/')
  [ -z "$p" ] && p="$s $x $y"; echo "$f $c $p $m"; done > $D/placements.txt
Rscript $D/crops.R
for f in fig1g edfig3a edfig5d edfig6d fig4e; do grep "^$f " $D/placements.txt | while read pf pc ps px py rest; do
  python3 -I $D/tilecolours.py $D/svg_panels/$pf.svg $D/svg/$pc.svg $ps $px $py; done; done
python3 -I $D/tilecolours_rows.py output/reference_final/panels/edfig6c.pdf $D/svg_panels/edfig6c.svg $F/NM_Extended_Data_Fig6.pdf $D/svg/NM_Extended_Data_Fig6.svg 0.999 43.0 266.5
# 3i left as drawn, in the final and the earlier Fig. 3
pdftocairo -svg ~/work/myc_consolidation/figures/NM_Fig3.pdf $D/NM_Fig3_earlier.svg; cp $D/svg/NM_Fig3.svg $D/NM_Fig3_final.svg
for v in earlier final; do python3 -I $D/svg_segments.py $D/NM_Fig3_$v.svg 60 150 640 750 > $D/fig3i_left_paths_$v.txt; done
Rscript $D/fig3i_left_vector.R
# b. Prism; c. quoted values
SD=output/reference_final/source_data Rscript $D/prism.R
Rscript $D/quoted.R
