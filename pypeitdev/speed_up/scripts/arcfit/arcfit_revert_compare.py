"""
"Revert to CurveFit?" item 5: summarize the wavelength-calibration comparison
of the Q21 run (REDUX_OUT_PR/revertR, R = curve_fit + median-width floor +
archive-sky FWHM cache) against develop (REDUX_OUT_PR/develop), as written by
arcfit_pr_metrics.py into REDUX_OUT_PR/cmp_revertR/pr_metrics.npz.

Prints:
  - overall counts: slits/orders paired, identical solutions, solutions that
    move by > 0.1 / 0.5 / 1 / 5 px anywhere in the fitted range;
  - the change of RMS, number of final-fit lines and coverage;
  - the per-setup table of the setups with a solution moving by > 0.5 px or
    an RMS change > 0.05 px, or that lost/gained a slit;
  - per instrument: total lines detected (tcent) in develop and R.

Usage: python arcfit_revert_compare.py [CMPDIR]
"""
import sys
from pathlib import Path
import numpy as np

DEV = Path('/home/xavier/Projects/PypeIt/PypeIt-development-suite')
CMP = Path(sys.argv[1]) if len(sys.argv) > 1 else DEV / 'REDUX_OUT_PR' / 'cmp_revertR'

d = dict(np.load(CMP / 'pr_metrics.npz', allow_pickle=True))
n = d['setup'].size
fit = d['fit_a'].astype(bool) & d['fit_b'].astype(bool)
print(f'{n} slits/orders paired; {fit.sum()} with a fit in both')
nofit_a = ~d['fit_a'].astype(bool) & d['fit_b'].astype(bool)
nofit_b = d['fit_a'].astype(bool) & ~d['fit_b'].astype(bool)
print(f'fit only in R: {nofit_a.sum()}; fit only in develop: {nofit_b.sum()}')
for i in np.where(nofit_a | nofit_b)[0]:
    print(f"   {d['setup'][i]} {d['key'][i]} slit {d['slit'][i]}: "
          f"{'R only' if nofit_a[i] else 'develop only'}")

dp = np.asarray(d['dpix_max'], float)[fit]
same = (np.asarray(d['id_lost'])[fit] == 0) & (np.asarray(d['id_gained'])[fit] == 0) \
        & (np.absolute(np.asarray(d['rms_a'], float)[fit]
                       - np.asarray(d['rms_b'], float)[fit]) < 1e-6)
print(f'identical final-fit line list and RMS: {same.sum()} / {fit.sum()}')
for t in [0.01, 0.1, 0.5, 1., 5.]:
    print(f'  max |dlambda| > {t:5.2f} px: {np.sum(dp > t)}')

rms_a = np.asarray(d['rms_a'], float)[fit]
rms_b = np.asarray(d['rms_b'], float)[fit]
nl_a = np.asarray(d['nlin_a'], float)[fit]
nl_b = np.asarray(d['nlin_b'], float)[fit]
print(f'RMS (px): median develop {np.median(rms_a):.4f}, R {np.median(rms_b):.4f}; '
      f'R higher by > 0.05 px: {np.sum(rms_b - rms_a > 0.05)}, lower by > 0.05 px: '
      f'{np.sum(rms_a - rms_b > 0.05)}')
print(f'final-fit lines: develop {int(nl_a.sum())}, R {int(nl_b.sum())} '
      f'(lost {int(np.sum(d["id_lost"][fit]))}, gained {int(np.sum(d["id_gained"][fit]))})')
tca = np.asarray(d['tc_a'], float); tcb = np.asarray(d['tc_b'], float)
print(f'detected lines (tcent): develop {int(tca.sum())}, R {int(tcb.sum())} '
      f'({100 * (tcb.sum() / tca.sum() - 1):+.2f}%)')

print('\nsetups with a solution moving > 0.5 px or |dRMS| > 0.05 px:')
print(f"{'setup':55s} {'n':>4s} {'>0.5px':>6s} {'max px':>8s} {'RMS dev':>8s} "
      f"{'RMS R':>8s} {'lines dev':>9s} {'lines R':>8s}")
setups = np.asarray(d['setup'])
for s in sorted(set(setups[fit])):
    m = setups[fit] == s
    big = dp[m] > 0.5
    drms = rms_b[m] - rms_a[m]
    if np.any(big) or np.any(np.absolute(drms) > 0.05):
        print(f'{s:55s} {m.sum():4d} {big.sum():6d} {dp[m].max():8.2f} '
              f'{np.median(rms_a[m]):8.3f} {np.median(rms_b[m]):8.3f} '
              f'{int(nl_a[m].sum()):9d} {int(nl_b[m].sum()):8d}')
