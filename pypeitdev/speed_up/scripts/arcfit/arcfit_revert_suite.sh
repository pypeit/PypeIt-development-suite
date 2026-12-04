#!/bin/bash
# "Revert to CurveFit?" item 5 (Q21 = (a)): re-run every dev-suite setup whose
# arc line list changes under R (curve_fit + median-width floor + archive-sky
# FWHM cache), i.e. the 143 setups with nremoved > 0 in
# REDUX_OUT_PR/revert_floor_suite.txt.  141 are regular setups; the other two,
# QL_CALIB/keck_{mosfire,nires}_A, come from the QuickLook tests, which run
# through the 'ql' test type of keck_mosfire/{J_multi,Y_long} and
# keck_nires/ABpat_wstandard (all in the 141).
#
# Code: the revert worktree checked out (detached) at speed_up_arcfit
# 38dd4614a (R + floor parameters + origin/develop 3c861ba2a), so that edits in
# the main checkout cannot change the run.  Output: REDUX_OUT_PR/revertR.
#
# Then REDUX_OUT_PR/revertR_merged links every setup to REDUX_OUT_PR/develop
# (develop 90c41e1a9) except the re-run ones, and the vet tests and the
# dev-suite unit test test_maskdesign_matching run against it.
# Safe recipe: one test at a time (-t 1), under systemd-run with MemoryMax
# (C.md, Running).
set -u
DEV=/home/xavier/Projects/PypeIt/PypeIt-development-suite
ENV=/home/xavier/miniconda3/envs/pypeit14b
WT=/mnt/tank/Astronomy/PypeIt/worktrees
OUT=$DEV/REDUX_OUT_PR
export PATH=$ENV/bin:/usr/bin:/bin
export PYPEIT_DEV=$DEV/
export QT_QPA_PLATFORM=offscreen
export PYTHONPATH=$WT/revert
unset PYPEIT_ARCFIT_VARIANT
cd $DEV
SETUPS=$(awk 'NR>1 && $5>0 {print $1}' $OUT/revert_floor_suite.txt | sort -u | grep -v '^QL_CALIB/')
F=$OUT/revertR
rm -rf $F; mkdir -p $F
echo "$SETUPS" > $F/setups.txt
echo "$(date -Is) revertR start (143 setups, reduce afterburn ql); $(git -C $WT/revert log --oneline -1); $(cd /tmp && python -c 'import pypeit, pypeit.core.arc as a; print(pypeit.__file__, hasattr(a, "USE_VECTORIZED_ARCFIT"))' 2>/dev/null | tail -1)" >> $OUT/progress.txt
python ./pypeit_test reduce afterburn ql -s $SETUPS -o $F -t 1 -r $F/report.txt -c $F/perf.csv > $F/stdout.txt 2>&1
echo "$(date -Is) revertR rc=$? $(grep -E 'SUITE' $F/report.txt | tail -1)" >> $OUT/progress.txt

M=$OUT/revertR_merged
rm -rf $M; mkdir -p $M
for inst in $OUT/develop/*/; do
    i=$(basename $inst); mkdir -p $M/$i
    for s in $inst*; do ln -s $s $M/$i/$(basename $s); done
done
for s in $SETUPS; do rm -f $M/$s; ln -s $F/$s $M/$s; done
for q in $F/QL_CALIB/*; do [ -e "$q" ] && { rm -f $M/QL_CALIB/$(basename $q); ln -s $q $M/QL_CALIB/$(basename $q); }; done
python -m pytest vet_tests --redux_out $M -p no:cacheprovider -q > $F/vet.txt 2>&1
echo "$(date -Is) revertR vet: $(tail -1 $F/vet.txt)" >> $OUT/progress.txt
python -m pytest unit_tests/test_maskdesign_matching.py -p no:cacheprovider -q > $F/unit_maskdesign.txt 2>&1
echo "$(date -Is) revertR unit maskdesign: $(tail -1 $F/unit_maskdesign.txt)" >> $OUT/progress.txt
echo "$(date -Is) revertR all done" >> $OUT/progress.txt
