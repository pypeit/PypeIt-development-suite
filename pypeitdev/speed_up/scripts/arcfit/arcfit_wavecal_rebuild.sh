#!/bin/bash
# "Revert to CurveFit?" item 6 (Q22 answer): rebuild the wavelength
# calibrations of the 141 setups of the Q21 run from their stored arcs and
# slits (REDUX_OUT_PR/revertR) with both codes:
#   develop = worktrees/wc_develop at develop acdf11f82
#   R       = worktrees/wc_R at speed_up_arcfit 4818f1836 (develop merged in)
# Output: REDUX_OUT_PR/wcal_{develop,R}/<setup>/Calibrations/WaveCalib_*.fits,
# one log per setup in REDUX_OUT_PR/wcal_<code>/logs.  The source setups are
# made read-only for the run (the driver must write only to OUT).
# Then: arcfit_pr_metrics.py wcal_develop wcal_R -> cmp_wcal, and the same for
# wcal_R vs revertR (the rebuild must reproduce the stored R calibrations).
set -u
DEV=/home/xavier/Projects/PypeIt/PypeIt-development-suite
ENV=/home/xavier/miniconda3/envs/pypeit14b
WT=/mnt/tank/Astronomy/PypeIt/worktrees
OUT=$DEV/REDUX_OUT_PR
SRC=$OUT/revertR
SCR=$DEV/pypeitdev/speed_up/scripts/arcfit
NPROC=${NPROC:-12}
export PATH=$ENV/bin:/usr/bin:/bin
export PYPEIT_DEV=$DEV/
export QT_QPA_PLATFORM=offscreen
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYPEIT_ARCFIT_VARIANT
cd /tmp
SETUPS=$(cat $SRC/setups.txt)
for s in $SETUPS; do chmod -R a-w $SRC/$s; done
for code in develop R; do
    F=$OUT/wcal_$code
    rm -rf $F; mkdir -p $F/logs
    echo "$(date -Is) wcal_$code start; $(git -C $WT/wc_$code log --oneline -1)" >> $OUT/progress.txt
    t0=$(date +%s)
    echo "$SETUPS" | PYTHONPATH=$WT/wc_$code xargs -P $NPROC -I{} sh -c \
        'python '$SCR'/arcfit_wavecal_rebuild.py '$SRC' '$F' {} > '$F'/logs/$(echo {} | tr / _).log 2>&1 || echo "{} rc=$?" >> '$F'/failed.txt'
    echo "$(date -Is) wcal_$code done in $(( $(date +%s) - t0 )) s; failed: $(cat $F/failed.txt 2>/dev/null | wc -l)" >> $OUT/progress.txt
done
for s in $SETUPS; do chmod -R ug+w $SRC/$s; done
cd $DEV; mkdir -p $OUT/cmp_wcal $OUT/cmp_wcal_selfR
PYTHONPATH=$WT/wc_R python $SCR/arcfit_pr_metrics.py $OUT/wcal_develop $OUT/wcal_R $OUT/cmp_wcal > $OUT/cmp_wcal.log 2>&1
PYTHONPATH=$WT/wc_R python $SCR/arcfit_pr_metrics.py $OUT/revertR $OUT/wcal_R $OUT/cmp_wcal_selfR > $OUT/cmp_wcal_selfR.log 2>&1
echo "$(date -Is) wcal metrics done" >> $OUT/progress.txt
