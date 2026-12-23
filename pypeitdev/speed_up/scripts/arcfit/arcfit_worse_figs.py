"""
"Revert to CurveFit?" item 7: figures for
Reports/Speed_Up_Arcfit_DevSuite_Comparison_Worse.md, the four
slits/orders whose identification is worse under R than under current develop
in the wavecal-only rebuild (REDUX_OUT_PR/wcal_{develop,R}, report §5.1),
plus UVES 860 order 81 (fit only under develop).

Writes Reports/figures/arcfit/worse_{apf,osiris,gmos,uves}.png.

Usage: PYTHONPATH=<worktrees/wc_R> python arcfit_worse_figs.py
"""
import warnings
from pathlib import Path

warnings.simplefilter('ignore')

import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot

from pypeit import log
from pypeit.wavecalib import WaveCalib
from pypeit.core import arc

log.setLevel('ERROR')

DEV = Path('/home/xavier/Projects/PypeIt/PypeIt-development-suite')
OUT = DEV / 'REDUX_OUT_PR'
FIG = DEV / 'pypeitdev' / 'speed_up' / 'Reports' / 'figures' / 'arcfit'
C_DEV, C_R, C_OLD, C_REF = '#0072B2', '#D55E00', '#6B6B6B', '#B0B0B0'


def _load(run, setup, key):
    return WaveCalib.from_file(
        str(OUT / run / setup / 'Calibrations' / f'WaveCalib_{key}.fits'), chk_version=False
    )


def _resid(f):
    """Residuals (px) of every line of a 1D fit, and its good-pixel mask."""
    g = f.pypeitfit.gpm.astype(bool)
    r = (f.wave_fit - f.pypeitfit.eval(f.pixel_fit / (f.spec.size - 1))) / f.cen_disp
    return f.pixel_fit, r, g


def _wave2d(wc, order):
    n = wc.arc_spectra.shape[0]
    x = np.arange(n) / (n - 1)
    return wc.wv_fit2d[0].eval(x, x2=np.full_like(x, order)) / order


def fig_apf():
    setup, key = 'apf_levy/bin2', 'A_0_DET01'
    W = {c: _load(f'wcal_{c}', setup, key) for c in ['develop', 'R']}
    fig, axes = pyplot.subplots(nrows=3, ncols=2, figsize=(12, 9), sharex=True)
    for col, idx in enumerate([8, 41]):
        order = int(W['R'].ech_orders[idx])
        spec = W['R'].arc_spectra[:,idx]
        fwhm = W['R'].wv_fits[idx].fwhm
        a0 = arc.detect_lines(spec, sigdetect=5., fwhm=fwhm, min_frac_med_width=0.)
        a5 = arc.detect_lines(spec, sigdetect=5., fwhm=fwhm, min_frac_med_width=0.5)
        removed = a0[2][np.setdiff1d(a0[5], a5[5])]
        ax = axes[0, col]
        ax.plot(spec, color='k', lw=0.6)
        ax.set_yscale('log')
        ax.set_ylim(bottom=max(np.percentile(spec, 5), 1.))
        for p in removed:
            ax.axvline(p, color=C_R, ls=':', lw=1.2)
        ax.set_title(f'apf_levy/bin2 order {order} (index {idx}): arc; dotted = '
                     'detections removed by the floor', fontsize=9)
        ax.set_ylabel('counts')
        ax = axes[1, col]
        for c, color in [('develop', C_DEV), ('R', C_R)]:
            f = W[c].wv_fits[idx]
            px, r, g = _resid(f)
            ax.plot(px[g], r[g], 'o', color=color, ms=4,
                    label=f'{c}: RMS {f.rms:.3f} px, {g.sum()} lines')
            ax.plot(px[~g], r[~g], 'x', color=color, ms=6, label=f'{c}: rejected')
        ax.axhline(0., color='k', lw=0.5)
        ax.set_ylim(-3, 10)
        ax.set_ylabel('1D fit residual (px)')
        ax.legend(fontsize=7, loc='upper right')
        ax = axes[2, col]
        disp = np.absolute(np.gradient(_wave2d(W['develop'], order)))
        for c, color in [('develop', C_DEV), ('R', C_R)]:
            d = (W[c].wv_fits[idx].wave_soln - _wave2d(W[c], order)) / disp
            ax.plot(d, color=color, label=f'{c}: 1D − own 2D fit')
        d2 = (_wave2d(W['R'], order) - _wave2d(W['develop'], order)) / disp
        ax.plot(d2, color='k', lw=2, label='2D fit: R − develop (what is used)')
        ax.axhline(0., color='k', lw=0.5)
        ax.set_ylim(-16, 4)
        ax.set_xlabel('spectral pixel')
        ax.set_ylabel('Δλ (px)')
        ax.legend(fontsize=7, loc='upper right')
    fig.tight_layout()
    fig.savefig(FIG / 'worse_apf.png', dpi=110)
    pyplot.close(fig)


def _arc_panel(ax, W, idx, refs, title):
    arcs = W.arc_spectra
    for j, i in enumerate([idx] + refs):
        s = arcs[:,i] / np.percentile(arcs[:,i], 99.5)
        ax.plot(s + 1.3 * j, lw=0.6, color='k' if i == idx else C_REF)
        ax.text(arcs.shape[0] * 1.005, 1.3 * j, f'spat {W.spat_ids[i]}', fontsize=7, va='bottom')
    ax.set_title(title, fontsize=9)
    ax.set_xlabel('spectral pixel')
    ax.set_yticks([])


def fig_multislit(setup, key, idx, refs, runs, fname, title, used_ylim=None):
    W = {lab: _load(run, setup, key) for lab, run, _ in runs}
    fig, axes = pyplot.subplots(nrows=1, ncols=2, figsize=(13, 5.5))
    Wr = W['R']
    _arc_panel(axes[0], Wr, idx, refs,
               f'{title}: arc of spat {Wr.spat_ids[idx]} (black) and its neighbors (gray)')
    # Mark the lines each code used on the target slit
    for (lab, _, color), yoff in zip(runs, [-0.25, -0.45, -0.65]):
        f = W[lab].wv_fits[idx]
        if f is None or f.pypeitfit is None:
            continue
        g = f.pypeitfit.gpm.astype(bool)
        axes[0].plot(f.pixel_fit[g], np.full(g.sum(), yoff), '|', color=color, ms=10,
                     label=f'lines in the {lab} fit ({g.sum()})')
    axes[0].legend(fontsize=7, loc='upper left')
    ax = axes[1]
    for i in refs:
        ax.plot(Wr.wv_fits[i].wave_soln, color=C_REF, lw=1)
    ax.plot([], [], color=C_REF, label='neighbors (R = develop)')
    for lab, _, color in runs:
        f = W[lab].wv_fits[idx]
        if f is None or f.pypeitfit is None:
            continue
        ax.plot(f.wave_soln, color=color, lw=2,
                label=f'{lab}: RMS {f.rms:.2f} px, {int(f.pypeitfit.gpm.sum())} lines')
    ax.set_xlabel('spectral pixel')
    ax.set_ylabel('wavelength (Å)')
    ax.set_title(f'wavelength solutions of spat {Wr.spat_ids[idx]}', fontsize=9)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / fname, dpi=110)
    pyplot.close(fig)


def fig_uves():
    setup, key = 'vlt_uves_red/860', 'B_1_MSC01'
    W = {c: _load(f'wcal_{c}', setup, key) for c in ['develop', 'R']}
    orders = list(W['R'].ech_orders)
    fig, axes = pyplot.subplots(nrows=1, ncols=2, figsize=(13, 4.5))
    idx = orders.index(81)
    ax = axes[0]
    ax.plot(W['R'].arc_spectra[:,idx], color='k', lw=0.6)
    f = W['develop'].wv_fits[idx]
    g = f.pypeitfit.gpm.astype(bool)
    ax.plot(f.pixel_fit[g], np.full(g.sum(), -0.03 * W['R'].arc_spectra[:,idx].max()), '|',
            color=C_DEV, ms=10, label=f'develop 1D fit: {g.sum()} lines, RMS {f.rms:.3f} px')
    ax.set_title('vlt_uves_red/860 B_1 order 81: arc (R: no fit, order masked)', fontsize=9)
    ax.set_xlabel('spectral pixel')
    ax.legend(fontsize=7)
    ax = axes[1]
    for o, ls in [(82, ':'), (81, '-'), (80, '--')]:
        i = orders.index(o)
        w2 = _wave2d(W['develop'], o)
        disp = np.absolute(np.gradient(w2))
        ax.plot((W['develop'].wv_fits[i].wave_soln - w2) / disp, color=C_DEV, ls=ls,
                label=f'order {o}: develop 1D − develop 2D')
        ax.plot((_wave2d(W['R'], o) - w2) / disp, color=C_R, ls=ls,
                label=f'order {o}: 2D fit R − develop')
    ax.axhline(0., color='k', lw=0.5)
    ax.set_ylim(-10, 10)
    ax.set_xlabel('spectral pixel')
    ax.set_ylabel('Δλ (px)')
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(FIG / 'worse_uves.png', dpi=110)
    pyplot.close(fig)


if __name__ == '__main__':
    FIG.mkdir(parents=True, exist_ok=True)
    fig_apf()
    fig_multislit('gtc_osiris/R1000RMOS', 'A_0_DET01', 6, [4, 5, 7, 8],
                  [('develop', 'wcal_develop', C_DEV), ('R', 'wcal_R', C_R),
                   ('old develop', 'develop', C_OLD)],
                  'worse_osiris.png', 'gtc_osiris/R1000RMOS DET01')
    fig_multislit('gemini_gmos/GS_HAM_B480_550', 'A_0_MSC01', 0, [1, 2, 3],
                  [('develop', 'wcal_develop', C_DEV), ('R', 'wcal_R', C_R)],
                  'worse_gmos.png', 'gemini_gmos/GS_HAM_B480_550')
    fig_uves()
