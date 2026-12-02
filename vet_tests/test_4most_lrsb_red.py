"""
Check the science products from the seeded 4MOST commissioning reduction.
"""

import os
from pathlib import Path

from astropy.io import fits
import numpy as np
import pytest

from pypeit.calibframe import CalibFrame


def test_vista_4most_lrsb_red(redux_out):
    if os.environ.get('PYPEIT_4MOST_FIXTURE') != '1':
        pytest.skip('The 4MOST commissioning fixture is opt-in.')

    instrument = 'vista_4most_lrsb_red'
    setup = Path(redux_out) / instrument / 'OB5148227'
    science_dir = setup / 'Science'
    calib_dir = (setup / 'Calibrations').resolve()
    for name in ('Bias_A_0_DET01.fits', 'Arc_A_0_DET01.fits'):
        assert (calib_dir / name).is_file(), f"Expected a rebuilt {name}."
    _, slits_calib_dir = CalibFrame.parse_key_dir(str(calib_dir / 'Slits_A_0_DET01.fits.gz'))
    assert Path(slits_calib_dir) == calib_dir, "Expected Slits to point to staged calibrations."

    prefix = 'QMOST.2026-11-27T00:47:46.453-'
    spec1d_files = sorted(science_dir.glob(f'spec1d_{prefix}*.fits'))
    spec2d_files = sorted(science_dir.glob(f'spec2d_{prefix}*.fits'))
    assert len(spec1d_files) == 1, "Expected one spec1d product for the commissioning exposure."
    assert len(spec2d_files) == 1, "Expected one spec2d product for the commissioning exposure."
    spec1d, spec2d = spec1d_files[0], spec2d_files[0]

    with fits.open(spec1d) as hdus:
        assert hdus[0].header['PYP_SPEC'] == instrument, "Expected the 4MOST LRS-B adapter."
        assert hdus[0].header['PYPELINE'] == 'Fiber', "Expected a Fiber reduction."
        fibers = [hdu for hdu in hdus if hdu.header.get('DMODCLS') == 'SpecObj']
        ids = {hdu.header['MASKDEF_ID'] for hdu in fibers}
        assert len(fibers) == len(ids) == 811, "Expected 811 unique extracted fibers."
        assert 1052 not in ids, "Commissioning fiber 1052 was inactive."
        assert sum(hdu.header.get('MASKDEF_OBJNAME') == 'SKY' for hdu in fibers) == 80, (
            "Expected 80 extracted sky fibers."
        )

        bright_fibers = [hdu for hdu in fibers if hdu.header['MASKDEF_ID'] == 2025]
        assert len(bright_fibers) == 1, "Expected one spectrum for bright fiber 2025."
        bright = bright_fibers[0]
        spectrum = bright.data
        assert spectrum['OPT_WAVE'].shape == (6144,), "Expected 6144 wavelength samples."
        good = spectrum['OPT_MASK']
        wave = spectrum['OPT_WAVE'][good]
        assert np.all(np.diff(wave) > 0), "Expected increasing valid wavelengths."
        assert np.count_nonzero((wave >= 8440) & (wave < 8860)) > 300, (
            "Expected over 300 valid samples in the continuum window."
        )
        assert np.count_nonzero((wave >= 9240) & (wave < 9300)) >= 50, (
            "Expected at least 50 valid samples at 924–930 nm."
        )
        assert np.all(np.isfinite(spectrum['OPT_COUNTS'][good])), "Expected finite valid counts."
        ivar = spectrum['OPT_COUNTS_IVAR'][good]
        assert np.all(np.isfinite(ivar) & (ivar > 0)), "Expected finite positive inverse variance."

    with fits.open(spec2d) as hdus:
        assert hdus[0].header['PYP_SPEC'] == instrument, "Expected the 4MOST LRS-B adapter."
        sky = hdus['DET01-SKYMODEL']
        assert sky.shape == (6144, 6160), "Expected a sky model on the processed red CCD."
        row = sky.section[3072, :]
        assert np.any(np.isfinite(row) & (row != 0)), "Expected sky signal in the central row."
