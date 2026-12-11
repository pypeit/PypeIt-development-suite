#!/bin/bash
# "Revert to CurveFit?" item 8: rebuild the wavelength calibrations of the
# echelle setups (REDUX_OUT_PR/wcal_echelle_setups.txt, 50 setups) from the
# stored arcs and slits of the Q21 run (REDUX_OUT_PR/revertR) with R2 = R plus
# the match_to_arxiv change (the archived arc is exempt from the median-width
# floor), i.e. the main PypeIt checkout (speed_up_arcfit, uncommitted).
#   wcal_R2        : all 50 setups, the stored .pypeit files
#   wcal_R2_apf03  : apf_levy/bin2 with the dev-suite pypeit_files version
#                    (min_frac_med_width = 0.3)
# Then arcfit_pr_metrics.py: wcal_R vs wcal_R2 (cmp_wcal_R2, the code change
# alone) and wcal_develop vs wcal_R2 (cmp_wcal_devR2).
set -u
DEV=/home/xavier/Projects/PypeIt/PypeIt-development-suite
ENV=/home/xavier/miniconda3/envs/pypeit14b
CODE=/mnt/tank/Astronomy/PypeIt/PypeIt
OUT=$DEV/REDUX_OUT_PR
SRC=$OUT/revertR
SCR=$DEV/pypeitdev/speed_up/scripts/arcfit
NPROC=${NPROC:-12}
export PATH=$ENV/bin:/usr/bin:/bin
export PYPEIT_DEV=$DEV/
export QT_QPA_PLATFORM=offscreen
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYPEIT_ARCFIT_VARIANT ARCFIT_PFILE_DIR
cd /tmp
SETUPS=$(cat $OUT/wcal_echelle_setups.txt)
for s in $SETUPS; do chmod -R a-w $SRC/$s; done
F=$OUT/wcal_R2
rm -rf $F; mkdir -p $F/logs
echo "$(date -Is) wcal_R2 start; $(git -C $CODE log --oneline -1) + $(git -C $CODE diff --stat | tail -1)" >> $OUT/progress.txt
t0=$(date +%s)
echo "$SETUPS" | PYTHONPATH=$CODE xargs -P $NPROC -I{} sh -c \
    'python '$SCR'/arcfit_wavecal_rebuild.py '$SRC' '$F' {} > '$F'/logs/$(echo {} | tr / _).log 2>&1 || echo "{} rc=$?" >> '$F'/failed.txt'
echo "$(date -Is) wcal_R2 done in $(( $(date +%s) - t0 )) s; failed: $(cat $F/failed.txt 2>/dev/null | wc -l)" >> $OUT/progress.txt
F=$OUT/wcal_R2_apf03
rm -rf $F; mkdir -p $F/logs
ARCFIT_PFILE_DIR=$DEV/pypeit_files PYTHONPATH=$CODE python $SCR/arcfit_wavecal_rebuild.py $SRC $F apf_levy/bin2 > $F/logs/apf_levy_bin2.log 2>&1 || echo "apf_levy/bin2 rc=$?" >> $F/failed.txt
echo "$(date -Is) wcal_R2_apf03 done; failed: $(cat $F/failed.txt 2>/dev/null | wc -l)" >> $OUT/progress.txt
for s in $SETUPS; do chmod -R ug+w $SRC/$s; done
cd $DEV; mkdir -p $OUT/cmp_wcal_R2 $OUT/cmp_wcal_devR2
PYTHONPATH=$CODE python $SCR/arcfit_pr_metrics.py $OUT/wcal_R $OUT/wcal_R2 $OUT/cmp_wcal_R2 > $OUT/cmp_wcal_R2.log 2>&1
PYTHONPATH=$CODE python $SCR/arcfit_pr_metrics.py $OUT/wcal_develop $OUT/wcal_R2 $OUT/cmp_wcal_devR2 > $OUT/cmp_wcal_devR2.log 2>&1
echo "$(date -Is) wcal_R2 metrics done" >> $OUT/progress.txt
