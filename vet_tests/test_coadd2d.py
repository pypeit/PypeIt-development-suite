"""
Module to run tests on scripts
"""
from pathlib import Path
import os
import numpy as np
import pytest

from IPython import embed
from astropy.io import fits
from pypeit import coadd2d
from pypeit import inputfiles
from pypeit import outputfiles
from pypeit import spec2dobj
from pypeit import specobjs
from pypeit.spectrographs.util import load_spectrograph


def test_offsets_and_weights(redux_out):

    # echelle data
    spec_name = 'keck_nires'
    _redux_out = Path(redux_out).absolute() / spec_name / 'ABBA_nostandard'
    sci_dir = _redux_out / 'Science'

    cdir = os.getcwd()
    os.chdir(_redux_out)
    # load spectrograph
    spectrograph = load_spectrograph(spec_name)
    par = spectrograph.default_pypeit_par()
    # grab the spec2d files
    spec2d_files = [str(f) for f in sorted(sci_dir.glob('spec2d*.fits'))]

    # check the number of exposures
    assert len(spec2d_files) == 4, 'Wrong number of exposures'

    # init coadd2d with offsets='auto' and weights='auto'
    par['coadd2d']['offsets'] = 'auto'
    par['coadd2d']['weights'] = 'auto'
    coadd = coadd2d.CoAdd2D.get_instance(spec2d_files, spectrograph, par)

    # check the offsets
    assert coadd.offsets is None, 'Wrong offsets'
    # check the weights
    assert len(coadd.use_weights) == 5, 'The size of the weights should be equal to the number of orders'

    # init coadd2d with offsets=list and weights=list
    par['coadd2d']['offsets'] = [0.5, 0.5, 0.5, 0.5]
    par['coadd2d']['weights'] = [1., 1., 1., 1.]
    coadd = coadd2d.CoAdd2D.get_instance(spec2d_files, spectrograph, par)

    # check the offsets
    assert np.all(coadd.offsets == [0.5, 0.5, 0.5, 0.5]), 'Wrong offsets'
    assert isinstance(coadd.offsets, np.ndarray), 'Offsets should be a numpy array'
    # check the weights
    assert np.all(coadd.use_weights == [1.0, 1.0, 1.0, 1.0]), 'Wrong weights'
    assert isinstance(coadd.use_weights, list), 'Weights should be a list'

    # init coadd2d with offsets='header' and weights='uniform'
    par['coadd2d']['offsets'] = 'header'
    par['coadd2d']['weights'] = 'uniform'
    coadd = coadd2d.CoAdd2D.get_instance(spec2d_files, spectrograph, par)

    # check the offsets
    assert np.all(np.round(coadd.offsets) == [0., -67., 0., -67.]), 'Wrong offsets'
    assert isinstance(coadd.offsets, np.ndarray), 'Offsets should be a numpy array'
    # check the weights
    assert np.all(coadd.use_weights == [0.25, 0.25, 0.25, 0.25]), 'Wrong weights'
    assert isinstance(coadd.use_weights, list), 'Weights should be a list'

    # Go back
    os.chdir(cdir)

    # check multislit data
    spec_name = 'keck_mosfire'
    _redux_out = Path(redux_out).absolute() / spec_name / 'long2pos1_H'
    sci_dir = _redux_out / 'Science'

    os.chdir(_redux_out)
    # load spectrograph
    spectrograph = load_spectrograph(spec_name)
    par = spectrograph.default_pypeit_par()
    # grab the spec2d files
    spec2d_files = [str(f) for f in sorted(sci_dir.glob('spec2d*.fits'))]

    # check the number of exposures
    assert len(spec2d_files) == 2, 'Wrong number of exposures'

    # init coadd2d with offsets='maskdef_offsets' and weights='auto'
    par['coadd2d']['offsets'] = 'maskdef_offsets'
    par['coadd2d']['weights'] = 'auto'
    coadd = coadd2d.CoAdd2D.get_instance(spec2d_files, spectrograph, par)

    # check the offsets
    assert np.all(np.round(coadd.offsets) == [0., 78.]), 'Wrong offsets'
    # check the weights
    assert len(coadd.use_weights) == len(spec2d_files), 'Wrong size for the weights'

    # init coadd2d with offsets='auto' and weights=list
    par['coadd2d']['offsets'] = 'auto'
    par['coadd2d']['weights'] = [1., 1.]
    coadd = coadd2d.CoAdd2D.get_instance(spec2d_files, spectrograph, par)

    # check the offsets
    assert np.all(np.round(coadd.offsets) == [0., 77.]), 'Wrong offsets'
    # check the weights
    assert np.all(coadd.use_weights == [1.0, 1.0]), 'Wrong weights'
    assert isinstance(coadd.use_weights, list), 'weights should be a list'
    # Go back
    os.chdir(cdir)

def test_offsets_with_user_obj_ids(redux_out):

    # LDT/DeVeny DV1 data
    spec_name = 'ldt_deveny'
    _redux_out = Path(redux_out).absolute() / spec_name / 'DV1'
    sci_dir = _redux_out / 'Science'

    cdir = os.getcwd()
    os.chdir(_redux_out)
    # Load spectrograph
    spectrograph = load_spectrograph(spec_name)
    par = spectrograph.default_pypeit_par()
    # Grab the spec2d files
    spec2d_files = [str(f) for f in sorted(sci_dir.glob('spec2d*.fits'))]

    # check the number of exposures
    assert len(spec2d_files) == 3, 'Wrong number of exposures'

    # Init coadd2d with offsets='auto', weights='auto', and user_obj_ids
    par['coadd2d']['offsets'] = 'auto'
    par['coadd2d']['weights'] = 'auto'
    par['coadd2d']['user_obj_ids'] = [244, 243, 241]
    coadd = coadd2d.CoAdd2D.get_instance(spec2d_files, spectrograph, par)

    # Check the offsets
    assert np.allclose(coadd.offsets, [0.0, 1.29, 3.91], atol=0.1), 'Wrong offsets'

    # Check that, if no `user_obj_ids` are provided, other bright sources are detected
    par['coadd2d']['user_obj_ids'] = None
    coadd = coadd2d.CoAdd2D.get_instance(spec2d_files, spectrograph, par)
    assert not np.allclose(coadd.offsets, [0.0, 1.29, 3.91], atol=0.02), 'Found dim target'

def test_spat_spec_fract(redux_out):

    # check multislit with slitmask data - gmos data
    _redux_out = Path(redux_out).absolute() / 'gemini_gmos' / 'GS_HAM_B600_MOS'

    # TODO: I think this may be the only time that we had tried to grab the
    # parent of the `redux_out` directory, assuming it is the same as the
    # top-level directory dev-suite directory.
#    coadd2dfname = Path(redux_out).absolute().parent / 'coadd2d_files'/ 'gemini_gmos_gs_ham_b600_mos.coadd2d'
    # I changed it to the below instead, mimicking how the top-level directory
    # is defined in the unit tests.  We may want to define a `redux_in` or
    # `dev_root` fixture for this.
    coadd2dfname = (
        Path(os.getenv('PYPEIT_DEV')).absolute() / 'coadd2d_files'
        / 'gemini_gmos_gs_ham_b600_mos.coadd2d'
    )
    coadd_dir = _redux_out / 'Science_coadd'
    sci_dir = _redux_out / 'Science'

    coadd2dFile = inputfiles.Coadd2DFile.from_file(str(coadd2dfname))
    # update coadd2dFile files paths to point to the correct location
    coadd2dFile.file_paths = [Path(sci_dir).absolute()]
    spectrograph, par, _ = coadd2dFile.get_pypeitpar(pypeit_fits=True)

    # check the spatial and spectral fraction resampling parameters
    assert par['coadd2d']['spat_samp_fact'] == 1.2, 'Wrong spatial sampling factor'
    assert par['coadd2d']['spec_samp_fact'] == 1.2, 'Wrong spectral sampling factor'

    # check the boxcar parameters
    assert par['reduce']['extraction']['boxcar_radius'] == 1.5, 'Wrong boxcar radius in reduce parameters'
    assert par['reduce']['slitmask']['missing_objs_boxcar_rad'] == 1., 'Wrong boxcar radius for missing objects in slitmask reductions'

    # grab the spec1d files and objects
    # non coadded
    spec1d_file = sorted(sci_dir.glob('spec1d*.fits'))[0]
    sobj = specobjs.SpecObjs.from_fitsfile(spec1d_file)
    # coadded
    spec1d_coadd_file = sorted(coadd_dir.glob('spec1d*.fits'))[0]
    sobj_coadd = specobjs.SpecObjs.from_fitsfile(spec1d_coadd_file)

    # check that the boxcar radius (in arcsec) used for the coadd2d is the same as
    # the one in the parameters after applying the spatial sampling factor
    for s in sobj_coadd:
        if s.MASKDEF_EXTRACT:
            assert s.BOX_R_ASEC == par['reduce']['slitmask']['missing_objs_boxcar_rad'], \
                f'Wrong boxcar radius for missing objects in slitmask reductions for slit {s.SLITID}'
        else:
            assert s.BOX_R_ASEC == par['reduce']['extraction']['boxcar_radius'], \
                f'Wrong boxcar radius in reduce parameters for slit {s.SLITID}'

    # check that the platescale of the coadd2d data is equal to
    # the platescale of the non coadded data * the spatial sampling factor
    for s in sobj_coadd:
        assert np.isclose(s.DETECTOR.platescale, sobj[0].DETECTOR.platescale * par['coadd2d']['spat_samp_fact']), \
            f'Wrong platescale for slit {s.SLITID} in coadd2d mosaic container'
        for d in s.DETECTOR.detectors:
            assert d.platescale == s.DETECTOR.platescale, \
                f'Wrong platescale for slit {s.SLITID} in coadd2d single detector container'

    # check the spectral sampling factor by comparing the wavelength arrays of the coadded and non coadded data
    assert np.isclose(sobj.OPT_WAVE.shape[1]/sobj_coadd.OPT_WAVE.shape[1], par['coadd2d']['spec_samp_fact'], atol=0.01), \
        'Wrong spectral sampling factor applied to the coadd2d data'


def test_default_basename_single_spec2d(redux_out):
    # SOAR Goodman Blue M1 produces a single spec2d file.  This exercises
    # CoAdd2D.default_basename's extension stripping for a raw '.fits.fz'
    # file (see spectrographs/soar_goodman.py) in the single-file
    # (first == last) case.
    spec_name = 'soar_goodman_blue'
    _redux_out = Path(redux_out).absolute() / spec_name / 'M1'
    sci_dir = _redux_out / 'Science'

    spec2d_files = sorted(str(f) for f in sci_dir.glob('spec2d*.fits'))
    assert len(spec2d_files) == 1, 'Expected a single spec2d file for soar_goodman_blue/M1'

    basename = coadd2d.CoAdd2D.default_basename(spec2d_files)

    assert basename == ('0141_BB034315_m660205_10-02-2023-'
                        '0141_BB034315_m660205_10-02-2023-BB034315_m660205'), \
        'Wrong basename for soar_goodman_blue/M1'
    # The raw '.fits.fz' extension should be fully stripped, not left as '.fits'
    assert '.fits' not in basename and '.fz' not in basename, \
        'Raw extension not fully stripped from basename'


def test_default_basename_multi_spec2d(redux_out):
    # LDT DeVeny DV1 produces three spec2d files.  This exercises
    # CoAdd2D.default_basename's first/last file handling in the
    # multi-file (first != last) case.
    spec_name = 'ldt_deveny'
    _redux_out = Path(redux_out).absolute() / spec_name / 'DV1'
    sci_dir = _redux_out / 'Science'

    spec2d_files = sorted(str(f) for f in sci_dir.glob('spec2d*.fits'))
    assert len(spec2d_files) == 3, 'Expected three spec2d files for ldt_deveny/DV1'

    basename = coadd2d.CoAdd2D.default_basename(spec2d_files)

    assert basename == '20251027.0210-20251027.0212-2009HC', 'Wrong basename for ldt_deveny/DV1'


def test_jwst_nirspec_offsets_two_visits(redux_out):
    # JWST/NIRSpec MSA PRISM data of the bright source 178562 observed in two
    # different visits of PID 1287: in slit 258 in visit 001 and in slit 260 in
    # visit 003 (three nodded exposures per visit).  For JWST/NIRSpec, the dither
    # offset recorded in the spec2d headers is measured from the center of the
    # reduced slit, and the platescale is measured for each slit from its GWCS
    # (this requires the stdatamodels package), so that `offsets = header` can
    # align exposures taken in different visits, i.e., in different MSA slitlets.
    spec_name = 'jwst_nirspec'
    _redux_out = Path(redux_out).absolute() / spec_name / 'MSA_PRISM_2visits'
    sci_dir = _redux_out / 'Science'

    spec2d_files = [str(f) for f in sorted(sci_dir.glob('spec2d*.fits'))]
    assert len(spec2d_files) == 6, 'Wrong number of exposures'
    # The same source is in a different slit in the two visits
    assert [outputfiles.parse_basename_slit(f, ['.fits']) for f in spec2d_files] == ['258']*3 + ['260']*3, \
        'Wrong slits for the two visits'

    spectrograph = load_spectrograph(spec_name)
    par = spectrograph.default_pypeit_par()
    par['coadd2d']['offsets'] = 'header'
    par['coadd2d']['weights'] = 'uniform'
    head2d = fits.getheader(spec2d_files[0])

    cdir = os.getcwd()
    os.chdir(_redux_out)
    try:
        coadd = coadd2d.CoAdd2D.get_instance(spec2d_files, spectrograph, par, det=1,
                                             bkg_redux=head2d['SKYSUB'] == 'DIFF',
                                             find_negative=head2d['FINDOBJ'] == 'POS_NEG')
    finally:
        os.chdir(cdir)

    # Platescale of each slit from the GWCS, instead of the nominal 0.105 arcsec/pixel
    assert not np.any(np.isclose(coadd.pixscales, 0.105, atol=1e-4)), \
        'Nominal NIRSpec platescale found: is the stdatamodels package installed?'
    assert np.allclose(coadd.pixscales, [0.10407]*3 + [0.10408]*3, atol=5e-5), \
        'Wrong slit platescale'

    # Offsets from the header: the nodding pattern (about +/-0.53 arcsec) is
    # repeated in the two visits, with a small (0.006 arcsec) shift between them
    assert np.allclose(coadd.offsets, [0., -5.11, 5.11, -0.05, -5.16, 5.06], atol=0.05), \
        'Wrong offsets from the header'

    # The offsets from the header must match those computed from the measured
    # position of the source in each exposure (relative to the slit center).
    # The residuals are <0.4 pixels, while the offsets computed from YOFFSET
    # (i.e., relative to the MSA pointing of each visit) would be off by ~5
    # pixels in the second visit.
    positions = []
    for f in spec2d_files:
        spec2d = spec2dobj.Spec2DObj.from_file(f, 'DET01', chk_version=False)
        slit_cen = np.median(spec2d.slits.center[:, 0])
        sobjs = specobjs.SpecObjs.from_fitsfile(f.replace('spec2d', 'spec1d'), chk_version=False)
        positions.append(np.median(sobjs[np.argmax(sobjs.S2N)].TRACE_SPAT) - slit_cen)
    obj_offsets = coadd.offsets_from_positions(positions)
    assert np.allclose(coadd.offsets, obj_offsets, atol=0.5), \
        'Offsets from the header do not match the position of the source in the exposures'

    # Coadded data (produced by pypeit_coadd_2dspec with
    # coadd2d_files/jwst_nirspec_msa_prism_2visits.coadd2d)
    coadd_dir = _redux_out / 'Science_coadd'
    spec2d_coadd_file = sorted(coadd_dir.glob('spec2d*.fits'))
    spec1d_coadd_file = sorted(coadd_dir.glob('spec1d*.fits'))
    assert len(spec2d_coadd_file) == 1 and len(spec1d_coadd_file) == 1, \
        'Missing coadd2d output files'
    spec2d_coadd = spec2dobj.Spec2DObj.from_file(str(spec2d_coadd_file[0]), 'DET01', chk_version=False)
    sobjs_coadd = specobjs.SpecObjs.from_fitsfile(str(spec1d_coadd_file[0]), chk_version=False)
    sobj_coadd = sobjs_coadd[np.argmax(sobjs_coadd.S2N)]

    # The coadd is on the spatial grid of the first exposure
    assert np.isclose(spec2d_coadd.detector.platescale, coadd.pixscales[0], rtol=1e-4), \
        'Wrong platescale of the coadded data'
    # NOTE: The slit edges of the coadded pseudo-image are half a pixel to the
    # right of the pixels they enclose (see CoAdd2D.create_pseudo_image), so the
    # source position relative to the slit center is ~0.5 pixels lower in the
    # coadd than in the first exposure; hence the 1-pixel tolerance.
    coadd_pos = np.median(sobj_coadd.TRACE_SPAT) - np.median(spec2d_coadd.slits.center[:, 0])
    assert np.isclose(coadd_pos, positions[0], atol=1.), \
        'The source in the coadd is not at its position in the first exposure'

    # The source must be well aligned in the coadd: its spatial profile is not
    # much broader than in the individual exposures, and its S/N is higher
    sobjs_exp = [specobjs.SpecObjs.from_fitsfile(f.replace('spec2d', 'spec1d'), chk_version=False)
                 for f in spec2d_files]
    sobjs_exp = [s[np.argmax(s.S2N)] for s in sobjs_exp]
    fwhm_exp = np.median([np.median(s.FWHMFIT) for s in sobjs_exp])
    s2n_exp = np.median([s.S2N for s in sobjs_exp])
    assert np.median(sobj_coadd.FWHMFIT) < 1.5 * fwhm_exp, \
        'The spatial profile of the source in the coadd is too broad'
    assert sobj_coadd.S2N > 2 * s2n_exp, 'The S/N of the source in the coadd is too low'
