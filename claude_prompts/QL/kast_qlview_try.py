"""
Try the PypeIt QuickLook viewer on the Shane/Kast blue 600_4310_d55 data.

The script follows ``kast_qlview_checklist.md``:

1. Unless ``--calib`` is given, it prepares the calibrations outside the
   viewer.  It runs ``pypeit_ql shane_kast_blue --calibs_only`` on the
   600_4310_d55 calibration frames (every file except the science and
   standard frames b24, b27 and b28) into ``<workdir>/calibs``.  This is the
   same command as the dev-suite test ``unit_tests/test_qlview_kast.py``.
2. It writes ``<workdir>/quicklook.cfg``:
   - raw path: the dev-suite Kast blue data;
   - calibration root: the parent of the calibration set;
   - redux root: ``<workdir>/redux``.
3. It runs ``pypeit_qlview --config <workdir>/quicklook.cfg``.

Your own ``~/.pypeit/quicklook.cfg`` is not read or written, unless you press
"Save Default Config", which writes to the scratch config.

Usage::

    export PYPEIT_DEV=/path/to/PypeIt-development-suite
    python kast_qlview_try.py [--workdir DIR] [--calib DIR] [--no_launch]
"""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

SETUP = Path('RAW_DATA') / 'shane_kast_blue' / '600_4310_d55'
EXCLUDE = ['b24.fits.gz', 'b27.fits.gz', 'b28.fits.gz']


def calib_set(path):
    """
    Return the calibration-set directory (e.g. ``.../shane_kast_blue_A``) for
    a set or for its ``Calibrations`` directory.
    """
    path = Path(path).expanduser().absolute()
    if path.name == 'Calibrations':
        path = path.parent
    if not (path / 'Calibrations').is_dir():
        raise SystemExit(f'Not a calibration set (no Calibrations directory): {path}')
    return path


def build_calibrations(raw_dir, root):
    """
    Build the calibrations with ``pypeit_ql --calibs_only`` and return the
    calibration-set directory.
    """
    raw_files = sorted(
        f.name for f in raw_dir.iterdir() if '.fits' in f.name and f.name not in EXCLUDE
    )
    cmd = [
        str(Path(sys.executable).parent / 'pypeit_ql'), 'shane_kast_blue', '--raw_path',
        str(raw_dir), '--raw_files', *raw_files, '--calibs_only', '--redux_path', str(root)
    ]
    print('Preparing the calibrations (about 15 s):\n  ' + ' '.join(cmd))
    root.mkdir(parents=True, exist_ok=True)
    subprocess.run(cmd, cwd=root, check=True)
    return calib_set(root / 'shane_kast_blue_A')


def main():
    parser = argparse.ArgumentParser(
        description='Try the QuickLook viewer on Kast blue 600_4310_d55.'
    )
    parser.add_argument(
        '--workdir', type=str, default='kast_qlview_try',
        help='Scratch directory for the calibrations, the config and the reductions.'
    )
    parser.add_argument(
        '--calib', type=str, default=None,
        help='Existing calibration set (shane_kast_blue_A or its Calibrations directory); '
             'skips building the calibrations.'
    )
    parser.add_argument(
        '--fresh', action='store_true', default=False,
        help='Remove the work directory first.'
    )
    parser.add_argument(
        '--no_launch', action='store_true', default=False,
        help='Prepare everything and print the command, but do not start the viewer.'
    )
    args = parser.parse_args()

    if os.getenv('PYPEIT_DEV') is None:
        raise SystemExit('Set PYPEIT_DEV to the PypeIt development suite.')
    raw_dir = Path(os.environ['PYPEIT_DEV']).absolute() / SETUP
    if not raw_dir.is_dir():
        raise SystemExit(f'Missing raw data: {raw_dir}')

    workdir = Path(args.workdir).expanduser().absolute()
    if args.fresh and workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True, exist_ok=True)

    if args.calib is not None:
        cset = calib_set(args.calib)
    elif (workdir / 'calibs' / 'shane_kast_blue_A' / 'Calibrations').is_dir():
        cset = calib_set(workdir / 'calibs' / 'shane_kast_blue_A')
        print(f'Reusing the calibrations in {cset} (use --fresh to rebuild).')
    else:
        cset = build_calibrations(raw_dir, workdir / 'calibs')

    redux = workdir / 'redux'
    redux.mkdir(exist_ok=True)
    config = workdir / 'quicklook.cfg'
    config.write_text(
        '[DEFAULT]\n'
        f'raw_path = {raw_dir}\n'
        f'reduced_path = {cset.parent}\n'
        f'redux_path = {redux}\n'
    )

    cmd = [str(Path(sys.executable).parent / 'pypeit_qlview'), '--config', str(config)]
    print(f'\nRaw data:         {raw_dir}')
    print(f'Calibration set:  {cset}')
    print(f'Reductions go to: {redux}')
    print(f'Config:           {config}')
    print('\nViewer command:\n  ' + ' '.join(cmd))
    if args.no_launch:
        return
    subprocess.run(cmd, check=True)
    print('\nThe viewer is running in Ginga; follow kast_qlview_checklist.md.')


if __name__ == '__main__':
    main()
