"""
"Revert to CurveFit?" item 6 (Q22 answer): rebuild only the wavelength
calibrations of one dev-suite setup from its stored arcs and slits, with
whichever PypeIt is on the PYTHONPATH (develop or R, see
arcfit_wavecal_rebuild.sh).

For every .pypeit file of SRC/<setup> (the files the Q21 run reduced, at the
top of the setup directory or, for setups reduced via pypeit_setup, in its
<spectrograph>_<config> subdirectory), every calibration group and every detector with a stored Arc file:
  - OUT/<setup> gets a copy of the .pypeit file (PypeIt writes the .par and
    .calib files next to it), and OUT/<setup>/Calibrations symlinks to the
    stored Bias, Dark, Arc and Tiltimg frames and a copy of the Slits file
    (the echelle path rewrites it), but no WaveCalib file;
  - a loaded calibration frame takes its directory from its header, i.e. the
    stored run, so the arc's and slits' calib_dir are redirected to OUT before
    wv_calib runs; the driver raises if the stored WaveCalib file changes;
  - the Calibrations steps run up to wv_calib with reuse_calibs=True, so
    every step before it loads the stored frame and only WaveCalib is built
    (stop_at_step='wv_calib' forces the remake); get_slits resets the slit
    mask to mask_init, as in a fresh run.  No QA is written.
The time of each get_wv_calib call goes to OUT/<setup>/wavecal_times.txt.
If ARCFIT_PFILE_DIR is set, a .pypeit file of the same name there replaces
the stored run's copy (keeping its raw-data paths); see _copy_pfile.

So both codes calibrate the very same arc images and slits; differences in
the WaveCalib files are due to the wavelength-calibration code alone (line
detection and fitting, FWHM map, identification), not to the tilts,
extraction or anything upstream.

Usage: python arcfit_wavecal_rebuild.py SRC OUT setup
"""
import os
import sys
import time
import shutil
import warnings
from pathlib import Path

warnings.simplefilter('ignore')

import numpy as np

from pypeit import log
from pypeit import calibrations
from pypeit import slittrace
from pypeit.images import buildimage
from pypeit.pypeit import PypeIt


def _link_calibs(src_cal, out_cal):
    """
    Populate out_cal with the stored frames wv_calib needs: symlinks to the
    Bias, Dark, Arc and Tiltimg frames and a copy of the Slits file.
    """
    out_cal.mkdir(parents=True, exist_ok=True)
    for f in sorted(src_cal.iterdir()):
        name = f.name
        if name.startswith(('Bias_', 'Dark_', 'Arc_', 'Tiltimg_')):
            dst = out_cal / name
            if not dst.exists():
                dst.symlink_to(f)
        elif name.startswith('Slits_'):
            # copyfile, not copy2: the source is read-only during the run and
            # the echelle path rewrites the slits
            shutil.copyfile(f, out_cal / name)


def _copy_pfile(src_pfile, pfile):
    """
    Copy the .pypeit file of the stored run to pfile.  If the environment
    variable ARCFIT_PFILE_DIR names a directory (e.g. the dev suite's
    pypeit_files) holding a file of the same name, that file is used instead,
    so edited user parameters take effect, but with the raw-data "path" lines
    of the stored run's copy.
    """
    pdir = os.environ.get('ARCFIT_PFILE_DIR')
    alt = None if pdir is None else Path(pdir) / src_pfile.name
    if alt is None or not alt.exists():
        shutil.copyfile(src_pfile, pfile)
        return
    paths = [line for line in src_pfile.read_text().splitlines()
             if line.strip().startswith('path ')]
    lines = alt.read_text().splitlines()
    ipath = [i for i, line in enumerate(lines) if line.strip().startswith('path ')]
    if len(ipath) != len(paths):
        raise ValueError(f'{alt}: {len(ipath)} path lines, {src_pfile}: {len(paths)}')
    for i, line in zip(ipath, paths):
        lines[i] = line
    pfile.write_text('\n'.join(lines) + '\n')
    print(f'{pfile.name}: parameters from {alt}', flush=True)


def _run_dirs(src_setup):
    """
    The reduction directories of a setup: the setup directory itself and, for
    setups reduced via pypeit_setup, its <spectrograph>_<config>
    subdirectories; quick-look, ncpu and step-by-step re-runs are skipped.
    """
    dirs = [src_setup] + sorted(d for d in src_setup.iterdir() if d.is_dir()
                                and not d.name.startswith(('QL', 'ncpu', 'step_by_step')))
    return [d for d in dirs if (d / 'Calibrations').is_dir()
            and len(sorted(d.glob('*.pypeit'))) > 0]


def rebuild(src, out, setup):
    times = []
    rdirs = _run_dirs(src / setup)
    if len(rdirs) == 0:
        raise FileNotFoundError(f'{src / setup}: no reduction directory with Calibrations')
    for src_dir in rdirs:
        rebuild_dir(src_dir, out / src_dir.relative_to(src), setup, times)
    (out / setup / 'wavecal_times.txt').write_text('\n'.join(times) + '\n')


def rebuild_dir(src_setup, out_setup, setup, times):
    _link_calibs(src_setup / 'Calibrations', out_setup / 'Calibrations')
    # The echelle redo path (BuildWaveCalib.redo_echelle_orders) writes its
    # arc_fit_qa plot to PNGs/ in the working directory even when QA is off
    (out_setup / 'PNGs').mkdir(exist_ok=True)
    os.chdir(out_setup)
    for src_pfile in sorted(src_setup.glob('*.pypeit')):
        # PypeIt writes the .par and .calib files next to the .pypeit file
        pfile = out_setup / src_pfile.name
        _copy_pfile(src_pfile, pfile)
        pypeIt = PypeIt(str(pfile), reuse_calibs=True, redux_path=str(out_setup),
                        calib_only=True)
        par = pypeIt.par
        fitstbl = pypeIt.fitstbl
        user_slits = slittrace.merge_user_slit(par['rdx']['slitspatnum'],
                                               par['rdx']['maskIDs'])
        frame_indx = np.arange(len(fitstbl))
        for calib_ID in fitstbl.calib_groups:
            in_grp = fitstbl.find_calib_group(calib_ID)
            if not np.any(in_grp):
                continue
            detectors = pypeIt.spectrograph.select_detectors(
                subset=par['rdx']['detnum'] if par['rdx']['slitspatnum'] is None
                else par['rdx']['slitspatnum']
            )
            for det in detectors:
                caliBrate = calibrations.Calibrations.get_instance(
                    fitstbl, par['calibrations'], pypeIt.spectrograph,
                    pypeIt.calibrations_path, calib_ID, frame_indx[in_grp][0], det,
                    qadir=None, reuse_calibs=True, show=False, user_slits=user_slits,
                    chk_version=False
                )
                _, arc_file, calib_key, _, _, _ \
                        = caliBrate.find_calibrations('arc', buildimage.ArcImage)
                if arc_file is None or not Path(arc_file).exists():
                    print(f'{setup} {pfile.name} calib {calib_ID} det {det}: no stored Arc; '
                          'skipped', flush=True)
                    continue
                wv_file = Path(pypeIt.calibrations_path) / f'WaveCalib_{calib_key}.fits'
                if wv_file.exists():
                    # Already rebuilt from another .pypeit file of this setup
                    continue
                # Time only the wavelength calibration: run the steps before it
                # (all loaded from the stored frames) first
                steps = caliBrate.steps
                caliBrate.steps = steps[:steps.index('wv_calib')]
                caliBrate.run_the_steps()
                caliBrate.steps = steps
                # A loaded calibration frame takes its directory from its
                # header, i.e. the stored run; redirect the WaveCalib (which
                # copies it from the arc) and any rewrite of the slits to OUT
                caliBrate.msarc.calib_dir = str(pypeIt.calibrations_path)
                caliBrate.slits.calib_dir = str(pypeIt.calibrations_path)
                src_wv = src_setup / 'Calibrations' / wv_file.name
                src_mtime = src_wv.stat().st_mtime if src_wv.exists() else None
                t0 = time.perf_counter()
                try:
                    caliBrate.get_wv_calib(force='remake')
                    status = 'ok' if wv_file.exists() else 'nofile'
                except Exception as e:
                    status = f'error: {type(e).__name__}: {e}'.replace('\n', ' ')
                dt = time.perf_counter() - t0
                if src_mtime is not None and src_wv.stat().st_mtime != src_mtime:
                    raise RuntimeError(f'{src_wv} was modified')
                times.append(f'{calib_key} {dt:.2f} {status}')
                print(f'{setup} {calib_key}: {dt:.1f} s {status}', flush=True)


if __name__ == '__main__':
    rebuild(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
