"""
Real-data regression coverage for selective calibration-group reductions.
"""
from pathlib import Path
import os

import pytest

from pypeit.inputfiles import PypeItFile
from pypeit.scripts.run_pypeit import RunPypeIt


@pytest.mark.parametrize('calib_only', [True, False])
def test_mosfire_selected_calib_groups(tmp_path, monkeypatch, calib_only):
    dev_root = Path(os.environ['PYPEIT_DEV'])
    rawdir = dev_root / 'RAW_DATA' / 'keck_mosfire' / 'K_long'
    template = Path(__file__).resolve().parents[1] / 'pypeit_files' \
        / 'keck_mosfire_k_long.pypeit'
    pypeit_file = PypeItFile.from_file(str(template))
    pypeit_file.file_paths = [rawdir]
    # Keep every input row: selection must preserve shared flats and AB
    # backgrounds while excluding the standards in groups 42 and 43.
    for filename in pypeit_file.data['filename']:
        assert (rawdir / filename).is_file(), f'Missing MOSFIRE raw exposure: {filename}'
    input_file = tmp_path / 'mosfire.pypeit'
    pypeit_file.write(input_file)
    monkeypatch.chdir(tmp_path)
    args = [str(input_file), '-r', str(tmp_path), '--calib_groups', '10:12']
    if calib_only:
        args.append('-c')
    RunPypeIt.main(RunPypeIt.parse_args(args))

    calibration_files = sorted((tmp_path / 'Calibrations').glob('*.fits*'))
    assert len(calibration_files) > 0, 'Selected groups must produce calibration files.'
    for group in [10, 11]:
        assert (tmp_path / 'Calibrations' / f'WaveCalib_A_{group}_DET01.fits').is_file(), \
            f'Selected science group {group} must have a wavelength calibration.'
    assert not any('_A_42' in path.name or '_A_43' in path.name for path in calibration_files), \
        'Unselected standard groups must not produce calibrations.'

    science_files = sorted((tmp_path / 'Science').glob('spec*d_*.fits'))
    if calib_only:
        assert len(science_files) == 0, 'Calibration-only execution must not extract spectra.'
    else:
        for exposure in ['m191013_0010', 'm191013_0011']:
            for kind in ['spec1d', 'spec2d']:
                products = sorted((tmp_path / 'Science').glob(f'{kind}_*{exposure}*.fits'))
                assert len(products) == 1, \
                    f'The selected AB pair must produce one {kind} file for {exposure}.'
        assert len(science_files) == 4, \
            'Only the two selected science exposures should produce spec1d/spec2d files.'
        assert not any('m191013_0042' in path.name or 'm191013_0043' in path.name
                       for path in science_files), \
            'Unselected standards must not be reduced or required for science tracing.'
