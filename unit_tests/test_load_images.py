"""
Module to run loading images for different images served using the
RawImage class
"""
import os
from pathlib import Path

from IPython import embed

import numpy as np
import pytest

from pypeit.images.rawimage import RawImage
from pypeit.par import pypeitpar
from pypeit.spectrographs.util import load_spectrograph

par = pypeitpar.ProcessImagesPar()


def grab_img(specstr, rawfile, det=1):
    spec = load_spectrograph(specstr)
    rawImage = RawImage(rawfile, spec, det)
    return rawImage


def test_load_deimos():
    ifile = os.path.join(os.getenv('PYPEIT_DEV'), 'RAW_DATA', 'keck_deimos', '830G_L_8400',
                         'd0914_0014.fits.gz')
    try:
        # First amplifier
        data_img = grab_img('keck_deimos', ifile)
    except:
        pytest.fail('DEIMOS test data section failed.')

def test_load_lris():
    ifile = os.path.join(os.getenv('PYPEIT_DEV'), 'RAW_DATA', 'keck_lris_blue',
                         'long_400_3400_d560', 'LB.20160109.14149.fits.gz')
    try:
        # First amplifier
        data_img = grab_img('keck_lris_blue', ifile)
    except:
        pytest.fail('LRIS test data section failed.')

def test_load_nires():
    ifile = os.path.join(os.getenv('PYPEIT_DEV'), 'RAW_DATA', 'keck_nires', 'ABBA_wstandard',
                         's190519_0059.fits')
    try:
        # First amplifier
        data_img = grab_img('keck_nires', ifile)
    except:
        pytest.fail('NIRES test data section failed.')

def test_load_nirspec():
    ifile = os.path.join(os.getenv('PYPEIT_DEV'), 'RAW_DATA', 'keck_nirspec_low', 'LOW_NIRSPEC-1',
                         'NS.20160414.02604.fits.gz')
    try:
        # First amplifier
        data_img = grab_img('keck_nirspec_low', ifile)
    except:
        pytest.fail('NIRSPEC test data section failed.')

def test_load_kast():
    ifile = os.path.join(os.getenv('PYPEIT_DEV'), 'RAW_DATA', 'shane_kast_blue', '600_4310_d55',
                         'b1.fits.gz')
    try:
        # First amplifier
        data_img = grab_img('shane_kast_blue', ifile)
    except:
        pytest.fail('Shane Kast test data section failed.')


def test_load_vlt_xshooter_uvb():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA','vlt_xshooter',
                         'UVB_1x1','XSHOO.2010-04-28T05:34:32.723.fits.gz')
    try:
        data_img = grab_img('vlt_xshooter_uvb', ifile)
    except:
        pytest.fail('VLT XSHOOTER UVB test data section failed: {0}'.format(ifile))


def test_load_vlt_xshooter_vis():

    root = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA','vlt_xshooter')
    files = [ os.path.join(root, 'VIS_1x1','XSHOO.2010-04-28T05:34:37.853.fits.gz'),
              os.path.join(root, 'VIS_2x1','XSHOO.2016-08-02T08:45:46.510.fits.gz'),
              os.path.join(root, 'VIS_2x2','XSHOO.2016-10-08T00:51:04.703.fits.gz') ]

    for f in files:
        try:
            data_img = grab_img('vlt_xshooter_vis', f)
        except:
            pytest.fail('VLT XSHOOTER VIS test data section failed: {0}'.format(f))

def test_load_vlt_xshooter_nir():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA','vlt_xshooter',
                         'NIR','XSHOO.2016-08-02T08:45:49.494.fits.gz')
    try:
        data_img = grab_img('vlt_xshooter_nir', ifile)
    except:
        pytest.fail('VLT XSHOOTER NIR test data section failed: {0}'.format(ifile))

def test_load_gnirs():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA', 'gemini_gnirs_echelle',
                         '32_SB_SXD', 'cN20170331S0206.fits')
    try:
        data_img = grab_img('gemini_gnirs_echelle', ifile)
    except:
        pytest.fail('Gemini GNIRS test data section failed: {0}'.format(ifile))

def test_load_mage():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA','magellan_mage','1x1',
                         'mage0050.fits')
    try:
        data_img = grab_img('magellan_mage', ifile)
    except:
        pytest.fail('Magellan MAGE test data section failed: {0}'.format(ifile))

def test_load_gmos():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA','gemini_gmos','GS_HAM_R400_700',
                         'S20181005S0086.fits.gz')
    try:
        data_img = grab_img('gemini_gmos_south_ham', ifile)
    except:
        pytest.fail('Gemini GMOS test data section failed: {0}'.format(ifile))

def test_load_osiris():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA','gtc_osiris','R2500R',
                         '0002851159-20210217-OSIRIS-OsirisBias.fits')
    try:
        data_img = grab_img('gtc_osiris', ifile)
    except:
        pytest.fail('GTC OSIRIS test data section failed: {0}'.format(ifile))

def test_load_int_ids():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA', 'int_ids_eev10',
                         'INT_20201218', 'science.fits')
    try:
        data_img = grab_img('int_ids_eev10', ifile)
    except:
        pytest.fail('INT IDS test data section failed: {0}'.format(ifile))

def test_load_bok():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA','bok_bc','600',
                         'g0005.fits')
    try:
        data_img = grab_img('bok_bc', ifile)
    except:
        pytest.fail('Bok BC test data section failed: {0}'.format(ifile))

def test_load_efosc2():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA','ntt_efosc2','gr6',
                         'EFOSC.2020-02-12T02:03:38.359.fits')
    try:
        data_img = grab_img('ntt_efosc2', ifile)
    except:
        pytest.fail('NTT/EFOSC2 test data section failed: {0}'.format(ifile))

def test_load_goodman():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA','soar_goodman_red','M2',
                         '0320_FRB210320_host_05-04-2021.fits.fz')
    try:
        data_img = grab_img('soar_goodman_red', ifile)
    except:
        pytest.fail('Soar Goodman Red test data section failed: {0}'.format(ifile))

def test_load_deveny():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA','ldt_deveny','DV2',
                         '20230423.0004.fits')
    try:
        data_img = grab_img('ldt_deveny', ifile)
    except:
        pytest.fail('LDT DeVeny test data section failed: {0}'.format(ifile))

def test_load_fire():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 
                         'RAW_DATA', 'magellan_fire', 'FIRE',
                         'fire_0029.fits.gz')
    try:
        data_img = grab_img('magellan_fire', ifile)
    except:
        pytest.fail('Magellan/FIRE test data section failed: {0}'.format(ifile))

def test_load_modspec():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA','mdm_modspec',
                         'Echelle', 'MDM_Dome_Flat_1.fit')
    try:
        data_img = grab_img('mdm_modspec', ifile)
    except:
        pytest.fail('MDM Modspec test data section failed: {0}'.format(ifile))

def test_load_apf_levy():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA','apf_levy',
                         'W_decker', '20250128_16421.fits.gz')
    try:
        data_img = grab_img('apf_levy', ifile)
    except:
        pytest.fail('APF Levy test data section failed: {0}'.format(ifile))


def test_load_mmt_binospec():
    ifile = os.path.join(os.environ['PYPEIT_DEV'], 'RAW_DATA','mmt_binospec',
                         'Multislit_G270', 'BOSS1441_350.Science.6785.fits')
    try:
        data_img = grab_img('mmt_binospec', ifile)
    except:
        pytest.fail('MMT Binospec test data section failed: {0}'.format(ifile))



def test_load_vista_4most_lrsb_red():
    instrument = 'vista_4most_lrsb_red'
    raw_file = (Path(os.environ['PYPEIT_DEV']) / 'RAW_DATA' / instrument / 'OB5148227'
                / 'QMOST.2026-11-27T00:47:46.453.fits.fz')
    if not raw_file.is_file():
        pytest.skip('The optional 4MOST commissioning fixture has not been staged.')

    image = grab_img(instrument, str(raw_file))
    try:
        assert image.rawimage.shape == (1, 6288, 6272), "Expected one full red CCD image."
        assert image.exptime == pytest.approx(1258.33224), "Expected the science exposure time."
        assert image.detector[0].numamplifiers == 4, "Expected four red CCD amplifiers."
        np.testing.assert_array_equal(
            image.rawdatasec_img[0, [32, 32, 3176, 3176], [32, 3168, 3168, 32]],
            [1, 2, 3, 4], err_msg='Expected amplifiers in readout order.'
        )
        np.testing.assert_array_equal(
            np.bincount(image.rawdatasec_img.ravel())[1:], [3072 * 3080] * 4,
            err_msg='Expected the full science section for each amplifier.'
        )
        np.testing.assert_array_equal(
            np.bincount(image.oscansec_img.ravel())[1:], [24 * 3080] * 4,
            err_msg='Expected the overscan section for each amplifier.'
        )
    finally:
        image.hdu.close()
