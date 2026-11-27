#!/bin/zsh
# compare_phase.sh <tag> <reference dir: output/reference_step4 or output/reference_phaseB ...>
# Runs the phase comparisons against a frozen reference and writes output/step5/<tag>_*.
set -u
cd /Users/gs/code/myc_oxphos_paper
tag=$1; ref=${2:-output/reference_step4}
out=output/step5/$tag; mkdir -p $out
echo "source_data: $(ls source_data | wc -l | tr -d ' ')  panels: $(ls output/panels | wc -l | tr -d ' ')" | tee $out/counts.txt
diff <(cd $ref/derived && find . -type f | sort) <(cd output/derived && find . -type f | sort) > $out/files.diff
echo "files only in reference: $(grep -c '^<' $out/files.diff)  only now: $(grep -c '^>' $out/files.diff)" | tee -a $out/counts.txt
# gate/compare_objects.R against the reference through the shim (rebuilt for this reference)
if [[ $ref != output/reference_step4 ]]; then
  sed "s#output/reference_step4/derived#$ref/derived#; s#ref_as_archive#ref_as_archive_$tag#" gate/step5/make_ref_shim.R > $out/make_shim.R
  Rscript $out/make_shim.R > /dev/null 2>&1; shim=output/step5/ref_as_archive_$tag
else
  shim=output/step5/ref_as_archive
fi
MYC_ARCHIVE=$shim Rscript gate/compare_objects.R output/derived $out/objects.csv > $out/objects.log 2>&1
GATE_REF_SOURCE_DATA=$ref/source_data GATE_OUT=$out/source_data.csv Rscript gate/item3_compare.R > $out/source_data.log 2>&1
Rscript gate/step5/compare_panels.R $ref/panels $out/panels.csv > $out/panels.log 2>&1
Rscript gate/step5/compare_subset.R $ref/derived $out/subset.csv > $out/subset.log 2>&1
tail -8 $out/objects.log; grep -v Rprofile $out/panels.log | tail -6; grep -v Rprofile $out/subset.log | head -30
