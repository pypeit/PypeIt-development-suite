#!/bin/bash
# "Revert to CurveFit?" item 5: four vet tests failed on revertR_merged only
# because they read develop-90c41e1a9 outputs (Spec2DObj 1.1.1, FlatImages
# 1.1.2) of setups that were not re-run, which the merged code (Spec2DObj
# 1.1.2, FlatImages 1.2.0) refuses to load.  Re-run those five setups with the
# same code into REDUX_OUT_PR/revertR_extra, link them into revertR_merged and
# re-run the four vet tests.
set -u
DEV=/home/xavier/Projects/PypeIt/PypeIt-development-suite
ENV=/home/xavier/miniconda3/envs/pypeit14b
WT=/mnt/tank/Astronomy/PypeIt/worktrees
OUT=$DEV/REDUX_OUT_PR
export PATH=$ENV/bin:/usr/bin:/bin
export PYPEIT_DEV=$DEV/
export QT_QPA_PLATFORM=offscreen
export PYTHONPATH=$WT/revert
cd $DEV
SETUPS="gemini_gnirs_echelle/10_LB_SXD gemini_gnirs_echelle/32_SB_SXD keck_lris_blue/multi_600_4000_d560_slitless magellan_fire/FIRE_Long shane_kast_red/600_5000_d46"
F=$OUT/revertR_extra; M=$OUT/revertR_merged
rm -rf $F; mkdir -p $F
echo "$(date -Is) revertR_extra start; $SETUPS" >> $OUT/progress.txt
python ./pypeit_test reduce afterburn -s $SETUPS -o $F -t 1 -r $F/report.txt -c $F/perf.csv > $F/stdout.txt 2>&1
echo "$(date -Is) revertR_extra rc=$? $(grep -E 'SUITE' $F/report.txt | tail -1)" >> $OUT/progress.txt
for s in $SETUPS; do [ -d $F/$s ] && { rm -f $M/$s; ln -s $F/$s $M/$s; }; done
python -m pytest vet_tests --redux_out $M -p no:cacheprovider -q \
    -k "test_gemini_gnirs_orders or test_magellan_fire_orders or test_spat_flexure_science or test_redoslits_kastr" \
    > $F/vet.txt 2>&1
echo "$(date -Is) revertR_extra vet: $(tail -1 $F/vet.txt)" >> $OUT/progress.txt
