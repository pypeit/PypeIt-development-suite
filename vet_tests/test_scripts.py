"""
Module to run tests on scripts
"""
from pathlib import Path
import os
import numpy as np
import pytest
from astropy.io import fits

import matplotlib
from IPython import embed
matplotlib.use('agg')  # For Travis

from pypeit import dataPaths
from pypeit import wavecalib
from pypeit import coadd1d
from pypeit import inputfiles
from pypeit import calibrations
from pypeit.display import display
from pypeit.scripts import chk_flats
from pypeit.scripts import chk_edges
from pypeit.scripts import chk_wavecalib
from pypeit.scripts import collate_1d
from pypeit.scripts import compare_sky
from pypeit.scripts import identify
from pypeit.scripts import parse_slits
from pypeit.scripts import rectify_2dspec
from pypeit.scripts import run_to_calibstep
from pypeit.scripts import setup_coadd2d
from pypeit.scripts import show_1dspec
from pypeit.scripts import show_2dspec
from pypeit.scripts import view_fits
from pypeit.utils import jsonify
import json

from pypeit import PypeItError


def test_show_1dspec(redux_out):
    spec_file = os.path.join(redux_out,
                             'shane_kast_blue', '600_4310_d55',
                             'shane_kast_blue_A', 'Science',
                             'spec1d_b27-J1217p3905_KASTb_20150520T045733.560.fits')
    # Just list
    pargs = show_1dspec.Show1DSpec.parse_args([spec_file, '--list'])
    show_1dspec.Show1DSpec.main(pargs)


def test_show_2dspec(redux_out):
    droot = os.path.join(redux_out,
                             'shane_kast_blue', '600_4310_d55',
                             'shane_kast_blue_A') 
    spec2d_file = os.path.join(droot, 'Science',
                             'spec2d_b27-J1217p3905_KASTb_20150520T045733.560.fits')
    # Ginga needs to be open in RC mode
    display.connect_to_ginga(raise_err=True, allow_new=True)
    # Save
    cdir = os.getcwd()
    os.chdir(droot)
    # List
    pargs = show_2dspec.Show2DSpec.parse_args([spec2d_file, '--list'])
    show_2dspec.Show2DSpec.main(pargs)
    # Show
    pargs = show_2dspec.Show2DSpec.parse_args([spec2d_file])
    show_2dspec.Show2DSpec.main(pargs)
    # Go back
    os.chdir(cdir)


def test_chk_edges(redux_out):
    mstrace_root = os.path.join(redux_out,
                                'keck_lris_red', 
                                'multi_400_8500_d560', 
                                'Calibrations',
                                'Edges_A_0_DET01.fits.gz')
    # Ginga needs to be open in RC mode
    display.connect_to_ginga(raise_err=True, allow_new=True)
    #
    pargs = chk_edges.ChkEdges.parse_args([mstrace_root])
    chk_edges.ChkEdges.main(pargs)


def test_view_fits_list(redux_out):
    """ Test the list option
    """
    spec_file = os.path.join(redux_out,
                             'shane_kast_blue', '600_4310_d55',
                             'shane_kast_blue_A', 'Science',
                             'spec1d_b27-J1217p3905_KASTb_20150520T045733.560.fits')
    pargs = view_fits.ViewFits.parse_args(['shane_kast_blue', spec_file, '--list'])
    view_fits.ViewFits.main(pargs)


def test_view_fits_proc_fail(redux_out):
    """ Test that it fails when trying to proc an output pypeit image
    """
    droot = os.path.join(redux_out,
                             'shane_kast_blue', '600_4310_d55',
                             'shane_kast_blue_A') 
    spec_file = os.path.join(droot, 'Science',
                             'spec2d_b27-J1217p3905_KASTb_20150520T045733.560.fits')
    pargs = view_fits.ViewFits.parse_args(['shane_kast_blue', spec_file, '--proc'])
    with pytest.raises(PypeItError):
        view_fits.ViewFits.main(pargs)


def test_chk_flat(redux_out):
    droot = os.path.join(redux_out,
                             'shane_kast_blue', '600_4310_d55',
                             'shane_kast_blue_A') 
    mstrace_root = os.path.join(droot,
                                'Calibrations',
                                'Flat_A_0_DET01.fits')
    # Ginga needs to be open in RC mode
    display.connect_to_ginga(raise_err=True, allow_new=True)
    #
    pargs = chk_flats.ChkFlats.parse_args([mstrace_root])
    chk_flats.ChkFlats.main(pargs)


def test_chk_wavecalib(redux_out):
    droot = os.path.join(redux_out,
                             'shane_kast_blue', '600_4310_d55',
                             'shane_kast_blue_A') 
    ms_root = os.path.join(droot,
                           'Calibrations',
                           'WaveCalib_A_0_DET01.fits')
    #
    pargs = chk_wavecalib.ChkWaveCalib.parse_args([ms_root])
    chk_wavecalib.ChkWaveCalib.main(pargs)


def test_identify(redux_out):
    droot = os.path.join(redux_out, 'shane_kast_blue', '600_4310_d55', 'shane_kast_blue_A') 
    arc_file = os.path.join(droot, 'Calibrations',
                            'Arc_A_0_DET01.fits')
    slits_file = os.path.join(droot, 'Calibrations',
                              'Slits_A_0_DET01.fits.gz')
    # Just list
    pargs = identify.Identify.parse_args([arc_file, slits_file, '--test'])
    arcfitter, msarc = identify.Identify.main(pargs)

    # Load line list
    arcfitter.load_IDs(fname=str(dataPaths.tests.get_file_path('waveid_tests.ascii')))
    assert arcfitter._detns.size == 31, 'Bad load'

    # Fit
    arcfitter._fitdict['polyorder'] = 3
    arcfitter.fitsol_fit()
    assert arcfitter._fitdict['fitc'].size == 4, 'Bad fit'

    # Auto
    arcfitter.auto_id()
    assert np.sum(arcfitter._lineflg < 3) > 10, 'Bad auto ID'
    arcfitter.fitsol_fit()

    # Write
    final_fit = arcfitter.get_results()

    waveCalib = wavecalib.WaveCalib(nslits=1, wv_fits=np.atleast_1d(arcfitter._fitdict['WaveFit']),
                              arc_spectra=np.atleast_2d(arcfitter.specdata).T,
                              spat_ids=np.atleast_1d(int(arcfitter._spatid)),
                              PYP_SPEC='shane_kast_blue')
    # need to add strpar to waveCalib
    sv_par = arcfitter.par.data.copy()
    j_par = jsonify(sv_par)
    waveCalib.strpar = json.dumps(j_par)
    # copy internals
    waveCalib.copy_calib_internals(msarc)

    # If you touch the following line, you probably need to update the call in scripts/identify.py
    wvarxiv_fn = arcfitter.store_solution(final_fit, 1, rmstol=0.1, force_save=True, wvcalib=waveCalib)

    # Test we can read it
    tmp = wavecalib.WaveCalib.from_file('wvcalib.fits')

    # Clean up -- If these fail then the store solution failed
    os.remove('waveid.ascii')
    os.remove(wvarxiv_fn)
    os.remove('wvcalib.fits')


def test_compare_sky(redux_out):
    spec_file = os.path.join(redux_out,
                             'shane_kast_blue', '600_4310_d55',
                             'shane_kast_blue_A', 'Science',
                             'spec1d_b27-J1217p3905_KASTb_20150520T045733.560.fits')
    sky_file = 'sky_kastb_600.fits'

    # Running in `test` mode for boxcar extraction
    pargs = compare_sky.CompareSky.parse_args([spec_file, sky_file, '--test'])
    compare_sky.CompareSky.main(pargs)

    # Running in `test` mode for optimal extraction
    pargs = compare_sky.CompareSky.parse_args([spec_file, sky_file, '--test', '--optimal'])
    compare_sky.CompareSky.main(pargs)


def test_collate_1d(tmp_path, monkeypatch, redux_out):
    kastb_dir = os.path.join(
        redux_out, 'shane_kast_blue', '600_4310_d55', 'shane_kast_blue_A', 'Science'
    )
    deimos_dir = os.path.join(redux_out, 'keck_deimos','830G_M_8500', 'Science')

    # Build up arguments for testing command line parsing
    args = [
        '--dry_run', '--chk_version', '--ignore_flux', '--flux', '--outdir', '/outdir2',
        '--match', 'ra/dec', '--exclude_slit_trace_bm', 'BOXSLIT', '--exclude_serendip',
        '--wv_rms_thresh', '0.2', '--refframe', 'heliocentric'
    ]
    spec1d_file = os.path.join(kastb_dir, 'spec1d_b27*fits')
    spec1d_args = ['--spec1d_files', spec1d_file]
    tol_args = ['--tolerance', '0.03d']
    alt_spec1d = os.path.join(deimos_dir, 'spec1d_DE.20100913.22358*fits')
    expanded_spec1d = os.path.join(
        kastb_dir, 'spec1d_b27-J1217p3905_KASTb_20150520T045733.560.fits'
    )
    expanded_alt_spec1d = os.path.join(
        deimos_dir, 'spec1d_DE.20100913.22358-CFHQS1_DEIMOS_20100913T061231.334.fits'
    )
    spec1d_args = ['--spec1d_files', expanded_spec1d]

    # Create config files for testing config file parsing
    config_file_full = str(tmp_path / "test_collate1d_full.collate1d")

    with open(config_file_full, "w") as f:
        print("[rdx]", file=f)
        print("chk_version = False", file=f)
        print("[coadd1d]", file=f)
        print("ex_value = BOX", file=f)
        print("[collate1d]", file=f)
        print("dry_run = False", file=f)
        print("flux = False", file=f)
        print("outdir = /outdir", file=f)
        print("ignore_flux = False", file=f)
        print("tolerance = 4.0", file=f)
        print("match_using = 'pixel'", file=f)
        print("exclude_slit_trace_bm = BADSKYSUB,BADEXTRACT", file=f)
        print("exclude_serendip = False", file=f)
        print("wv_rms_thresh = 0.1", file=f)
        print("refframe = 'observed'", file=f)
        print("spec1d read", file=f)
        print("filename", file=f)
        print(alt_spec1d, file=f)
        print("spec1d end", file=f)

    config_file_spec1d = str(tmp_path / "test_collate1d_spec1d_only.collate1d")
    with open(config_file_spec1d, "w") as f:
        print("[collate1d]", file=f)
        print("spec1d read", file=f)
        print("filename", file=f)
        print(spec1d_file, file=f)
        print("spec1d end", file=f)

    config_file_coadd1d = str(tmp_path / "test_collate1d_spec1d_only.coadd1d")
    with open(config_file_coadd1d, "w") as f:
        print("[coadd1d]", file=f)
        print("ex_value = BOX", file=f)
        # Need a data block
        print(" ", file=f)
        print("coadd1d read", file=f)
        print("filename | obj_id", file=f)
        print(alt_spec1d + ' | DUMMY', file=f)
        print("coadd1d end", file=f)

    # Args only, nospec1d files should exit with an errror
    with pytest.raises(SystemExit):
        parsed_args = collate_1d.Collate1D.parse_args(args + tol_args)
        params, spectrograph, expanded_spec1d_files = collate_1d.build_parameters(parsed_args)

    # Everything passed via command line
    parsed_args = collate_1d.Collate1D.parse_args(args + tol_args + spec1d_args)
    params, spectrograph, expanded_spec1d_files = collate_1d.build_parameters(parsed_args)
    assert params['collate1d']['dry_run'] is True
    assert params['rdx']['chk_version'] is True
    assert params['collate1d']['outdir'] == '/outdir2'
    assert params['collate1d']['match_using'] == 'ra/dec'
    assert params['collate1d']['tolerance'] == '0.03d'
    assert params['collate1d']['exclude_slit_trace_bm'] == ['BOXSLIT']
    assert params['collate1d']['exclude_serendip'] is True
    assert params['collate1d']['wv_rms_thresh'] == 0.2
    assert params['coadd1d']['ex_value'] == 'OPT'
    assert params['collate1d']['refframe'] == 'heliocentric'
    assert spectrograph.name == 'shane_kast_blue'
    assert len(expanded_spec1d_files) == 1 and expanded_spec1d_files[0] == expanded_spec1d

    # Full config file, should work
    parsed_args = collate_1d.Collate1D.parse_args([config_file_full])
    params, spectrograph, expanded_spec1d_files = collate_1d.build_parameters(parsed_args)
    assert params['collate1d']['dry_run'] is False
    assert params['rdx']['chk_version'] is False
    assert params['collate1d']['outdir'] == '/outdir'
    assert params['collate1d']['ignore_flux'] == False
    assert params['collate1d']['flux'] == False
    assert params['collate1d']['tolerance'] == 4.0
    assert params['collate1d']['match_using'] == 'pixel'
    assert params['collate1d']['exclude_slit_trace_bm'] == ['BADSKYSUB','BADEXTRACT']
    assert params['collate1d']['exclude_serendip'] is False
    assert params['collate1d']['wv_rms_thresh'] == 0.1
    assert params['coadd1d']['ex_value'] == 'BOX'
    assert params['collate1d']['refframe'] == 'observed'
    assert spectrograph.name == 'keck_deimos'
    assert len(expanded_spec1d_files) == 1 and expanded_spec1d_files[0] == expanded_alt_spec1d

    # Test that a full command line overrides a config file
    parsed_args = collate_1d.Collate1D.parse_args(
        args + spec1d_args + tol_args + [config_file_full]
    )
    params, spectrograph, expanded_spec1d_files = collate_1d.build_parameters(parsed_args)
    assert params['collate1d']['dry_run'] is True
    assert params['collate1d']['outdir'] == '/outdir2'
    assert params['collate1d']['ignore_flux'] == True
    assert params['collate1d']['flux'] == True
    assert params['collate1d']['tolerance'] == '0.03d'
    assert params['collate1d']['match_using'] == 'ra/dec'
    assert params['collate1d']['exclude_slit_trace_bm'] == ['BOXSLIT']
    assert params['collate1d']['exclude_serendip'] is True
    assert params['collate1d']['wv_rms_thresh'] == 0.2
    assert params['collate1d']['refframe'] == 'heliocentric'
    assert spectrograph.name == 'shane_kast_blue'
    assert len(expanded_spec1d_files) == 1 and expanded_spec1d_files[0] == expanded_spec1d

    # Test that a config file with spec1d files. Test that default tolerance and
    # match_using is used.  Also test using an external coadd1d file with the
    # same name
    parsed_args = collate_1d.Collate1D.parse_args([config_file_spec1d])
    params, spectrograph, expanded_spec1d_files = collate_1d.build_parameters(parsed_args)
    assert params['collate1d']['tolerance'] == 1.0
    assert params['collate1d']['match_using'] == 'ra/dec'
    assert params['coadd1d']['ex_value'] == 'BOX'
    assert spectrograph.name == 'shane_kast_blue'
    assert len(expanded_spec1d_files) == 1 and expanded_spec1d_files[0] == expanded_spec1d

    # Mocks for testing main
    class MockCoadd:
        def run(*args, **kwargs):
            pass

        def save(self, file):
            if os.path.basename(file) == "J232856.20-030325.90_DEIMOS_20100913.fits":
                raise ValueError("test exception")

    def mock_get_instance(*args, **kwargs):
        return MockCoadd()

    def mock_get_subdir(*args, **kwargs):
        return "subdir"

    with monkeypatch.context() as m:
        monkeypatch.setattr(coadd1d.CoAdd1D, "get_instance", mock_get_instance)

        os.chdir(tmp_path)
        par_file = str(tmp_path / 'collate1d.par')
        
        # Test:
        # * main
        # * creation of collate1d.par
        # * parsing of pixel tolerance
        # * detection of spec2d files and excluding by slit bitmask
        # * copying of spec1d file when doing refframe correction and spec1d_output is set.
        archive_dir = tmp_path / 'archive'

        parsed_args = collate_1d.Collate1D.parse_args([
            '--par_outfile', par_file, '--match', 'pixel', '--tolerance', '3', '--spec1d_files',
            expanded_spec1d, '--spec1d_outdir', str(tmp_path), '--refframe', 'heliocentric',
            '--exclude_slit_trace_bm', 'BADSKYSUB,BADEXTRACT'
        ])
        assert collate_1d.Collate1D.main(parsed_args) == 0
        assert os.path.exists(par_file)
        assert os.path.exists(os.path.join(str(tmp_path), os.path.basename(expanded_spec1d)))

        # Remove par_file to avoid a warning
        os.unlink(par_file)
        
        # Test:
        # * default units of arcsec for tolerance when match is ra/dec
        # * that a spec2d file isn't needed if exclude_slit_flags is empty.
        # * test exception handling when one file fails
        # The 240 arsec tolerance is to ensure there's only two outputs, one of which the mock 
        # coadd object will fail
        parsed_args = collate_1d.Collate1D.parse_args([
            '--par_outfile', par_file, '--match', 'ra/dec', '--tolerance', '240',
            '--spec1d_files', expanded_alt_spec1d
        ])
        assert collate_1d.Collate1D.main(parsed_args) == 0

        # Remove par_file to avoid a warning
        os.unlink(par_file)

        # Test parsing of units in ra/dec tolerance
        parsed_args = collate_1d.Collate1D.parse_args([
            '--par_outfile', par_file, '--match', 'ra/dec', '--tolerance', '3d', '--spec1d_files',
            expanded_alt_spec1d
        ])
        assert collate_1d.Collate1D.main(parsed_args) == 0
        

def test_parse_slits(redux_out):
    kastb_dir = os.path.join(redux_out,
                             'shane_kast_blue', '600_4310_d55',
                             'shane_kast_blue_A')
    slits_file = os.path.join(kastb_dir, 'Calibrations',
                              'Slits_A_0_DET01.fits.gz')
    spec2d_file = os.path.join(kastb_dir, 'Science',
                              'spec2d_b27-J1217p3905_KASTb_20150520T045733.560.fits')

    # Slits
    pargs = parse_slits.ParseSlits.parse_args([slits_file])
    parse_slits.ParseSlits.main(pargs)

    # Spec2d
    pargs = parse_slits.ParseSlits.parse_args([spec2d_file])
    parse_slits.ParseSlits.main(pargs)


def test_setup_coadd2d(redux_out, monkeypatch):

    # Set the pypeit file
    _redux_out = Path(redux_out).absolute() / 'gemini_gnirs_echelle' / '32_SB_SXD'
    pypeit_file = _redux_out / 'gemini_gnirs_echelle_32_sb_sxd.pypeit'

    # move to the redux_out directory
    monkeypatch.chdir(_redux_out)

    # Run the setup
    setup_coadd2d.SetupCoAdd2D.main(
        setup_coadd2d.SetupCoAdd2D.parse_args(['-f', str(pypeit_file)])
    )

    # Check the number of files
    coadd_files = sorted(_redux_out.glob('gemini_gnirs_echelle_32_sb_sxd*.coadd2d'))
    assert len(coadd_files) == 2, 'Wrong number of coadd2d files'
    # Check the object names
    assert sorted([c.name.split('.')[0].split('_')[-1] for c in coadd_files]) \
                == ['HIP62745', 'pisco'], 'Object names changed'
    # Try to read one of the files
    coadd = inputfiles.Coadd2DFile.from_file(str(coadd_files[0]))
    # Check the spec2d files to be coadded
    assert len(coadd.filenames) == 2, 'Missing spec2d files'
    # Check the offsets
    assert coadd.config['coadd2d']['offsets'] == 'auto', 'Offsets changed'
    # Clean-up
    for f in coadd_files:
        f.unlink()

    # Run the setup, but change the offsets and weights
    setup_coadd2d.SetupCoAdd2D.main(setup_coadd2d.SetupCoAdd2D.parse_args([
        '-f', str(pypeit_file), '--offsets', 'maskdef_offsets', '--weights', 'uniform'
    ]))

    # Check the number of files
    coadd_files = sorted(_redux_out.glob('gemini_gnirs_echelle_32_sb_sxd*.coadd2d'))
    assert len(coadd_files) == 2, 'Wrong number of coadd2d files after changing offsets and weights'
    # Try to read one of the files
    coadd = inputfiles.Coadd2DFile.from_file(str(coadd_files[0]))

    # Check the offsets
    assert coadd.config['coadd2d']['offsets'] == 'maskdef_offsets', 'Offsets do not match input'
    assert coadd.config['coadd2d']['weights'] == 'uniform', 'Weights do not match input'
    # Clean-up
    for f in coadd_files:
        f.unlink()

    # Run the setup without the pypeit file and using the spec2d files
    # get Science directory
    sci_dir = _redux_out / 'Science'
    # Run the setup
    setup_coadd2d.SetupCoAdd2D.main(
        setup_coadd2d.SetupCoAdd2D.parse_args(['-d', str(sci_dir), '--spat_toler', '10'])
    )

    # Check the number of files
    coadd_files = sorted(Path().glob('gemini_gnirs_*.coadd2d'))
    assert len(coadd_files) == 2, 'Wrong number of coadd2d files'
    # Try to read one of the files
    coadd = inputfiles.Coadd2DFile.from_file(str(coadd_files[0]))

    # Check the offsets
    assert coadd.config['coadd2d']['spat_toler'] == '10', 'Wrong value for spat_tol'
    # Clean-up
    for f in coadd_files:
        f.unlink()

    # test another dataset and the only_slits and exclude_slits parameters

    # Set the pypeit file
    _redux_out = Path(redux_out).absolute() / 'keck_mosfire' / 'mask1_K_with_continuum'
    pypeit_file = _redux_out / 'keck_mosfire_mask1_k_with_continuum.pypeit'

    # move to the redux_out directory
    monkeypatch.chdir(_redux_out)

    # Run the setup
    setup_coadd2d.SetupCoAdd2D.main(setup_coadd2d.SetupCoAdd2D.parse_args([
        '-f', str(pypeit_file), '--only_slits', 'DET01:306', '--exclude_slits',
        'DET01:766,DET01:877'
    ]))

    # Check the number of files
    coadd_files = sorted(_redux_out.glob('keck_mosfire_mask1_k_with_continuum*.coadd2d'))
    assert len(coadd_files) == 1, 'There should be only one coadd2d file'
    # Try to read the file
    coadd = inputfiles.Coadd2DFile.from_file(str(coadd_files[0]))
    # get par
    _, par, _ = coadd.get_pypeitpar()
    # Check only_slits
    assert par['coadd2d']['only_slits'] == ['DET01:306'], 'Wrong value for only_slits'
    assert par['coadd2d']['exclude_slits'] == None, 'exclude_slits should be None'

    # re-run with only --exclude_slits
        # Run the setup
    setup_coadd2d.SetupCoAdd2D.main(setup_coadd2d.SetupCoAdd2D.parse_args([
        '-f', str(pypeit_file), '--exclude_slits', 'DET01:766,DET01:877'
    ]))

    # Check the number of files
    coadd_files = sorted(_redux_out.glob('keck_mosfire_mask1_k_with_continuum*.coadd2d'))
    assert len(coadd_files) == 1, 'Wrong number of coadd2d files after setting exclude_slits'
    coadd = inputfiles.Coadd2DFile.from_file(str(coadd_files[0]))
    # get par
    _, par, _ = coadd.get_pypeitpar()
    # Check exclude_slits
    assert par['coadd2d']['exclude_slits'] == ['DET01:766,DET01:877'], 'Wrong value for exclude_slits'

    # Clean-up
    for f in coadd_files:
        f.unlink()


def test_run_to_calibstep(redux_out):
    cdir = os.getcwd()

    # Set the pypeit file
    _redux_out = Path(redux_out).absolute() / 'shane_kast_blue' / '600_4310_d55' / 'shane_kast_blue_A'

    # move to the redux_out directory
    os.chdir(_redux_out)
    pypeit_file = _redux_out / 'shane_kast_blue_A.pypeit'

    #pytest.set_trace()
    # Run on all the steps
    for step in calibrations.MultiSlitCalibrations.default_steps():
        run_to_calibstep.RunToCalibStep.main(run_to_calibstep.RunToCalibStep.parse_args([
            str(pypeit_file), step, '--science_frame', 'b28.fits.gz'
        ]))

    # Go back
    os.chdir(cdir)


def test_rectify_2dspec(redux_out):
    """Test the rectify_2dspec script."""
    # Get the spec2d file path
    _redux_out = Path(redux_out).absolute() / 'keck_deimos' / '600ZD_tilted' / 'Science'
    spec2d_fname = 'spec2d_d0225_0054-16045h_DEIMOS_20190225T145727.158.fits'

    # Test basic execution
    pargs = rectify_2dspec.Rectify2DSpec.parse_args([str(_redux_out / spec2d_fname)])
    rectify_2dspec.Rectify2DSpec.main(pargs)

    # Check that the output file was created
    out_file = spec2d_fname.replace('spec2d', 'rectified_spec2d')
    assert (_redux_out / out_file).exists(), 'Rectified spec2d file was not created'

    # Verify the output file has the proper structure
    with fits.open(_redux_out / out_file) as hdul:
        assert len(hdul) > 1, 'Output file should have multiple HDUs'
        # Check that the detector extension exists
        assert 'MSC01' in [hdu.name for hdu in hdul], 'MSC01 extension missing'

        # Verify WCS headers are present
        det_hdu = hdul['MSC01']
        hdr = det_hdu.header
        assert 'CRPIX1' in hdr, 'Missing CRPIX1 in header'
        assert 'CRPIX2' in hdr, 'Missing CRPIX2 in header'
        assert 'CDELT1' in hdr, 'Missing CDELT1 in header'
        assert 'CDELT2' in hdr, 'Missing CDELT2 in header'
        assert 'CTYPE1' in hdr, 'Missing CTYPE1 in header'
        assert 'CTYPE2' in hdr, 'Missing CTYPE2 in header'
        assert hdr['CTYPE1'] == 'LAMBDA', 'Wrong CTYPE1 value'
        assert hdr['CTYPE2'] == 'LINEAR', 'Wrong CTYPE2 value'

        # get wavelength array
        # NOTE: The wavelength grid starts at floor(min(waveimg)) over all slit
        # pixels, and its spacing is the median dispersion of the extracted
        # objects, so the expected value depends on the tweaked slit edges.
        # It changed when the flat field of closely packed slits was fixed
        # (more right slit edges are tweaked), and again when CRPIX was fixed
        # (the first pixel is CRPIX = 1, not 0).
        pix_arr = np.arange(hdr['NAXIS1']) - (hdr['CRPIX1'] - 1)
        wave_arr = hdr['CRVAL1'] + pix_arr * hdr['CDELT1']
        assert np.isclose(wave_arr[0], hdr['WAVEMIN']), 'The first pixel should be at WAVEMIN'
        assert np.isclose(wave_arr[-1], hdr['WAVEMAX']), 'The last pixel should be at WAVEMAX'
        assert np.isclose(wave_arr[4612], 8158.93, rtol=1e-4), 'Wavelength array derivation seems wrong'

    # Clean up
    os.remove(_redux_out / out_file)

    # Test with the -- no_rot flag
    pargs = rectify_2dspec.Rectify2DSpec.parse_args([str(_redux_out / spec2d_fname), '--no_rot'])
    rectify_2dspec.Rectify2DSpec.main(pargs)

    # Verify the output with no rotation has wavelength on y-axis
    with fits.open(_redux_out / out_file) as hdul:
        det_hdu = hdul['MSC01']
        hdr = det_hdu.header
        assert 'CRPIX1' in hdr, 'Missing CRPIX1 in header'
        assert 'CRPIX2' in hdr, 'Missing CRPIX2 in header'
        assert 'CDELT1' in hdr, 'Missing CDELT1 in header'
        assert 'CDELT2' in hdr, 'Missing CDELT2 in header'
        assert 'CTYPE1' in hdr, 'Missing CTYPE1 in header'
        assert 'CTYPE2' in hdr, 'Missing CTYPE2 in header'
        assert hdr['CTYPE2'] == 'LAMBDA', 'CTYPE2 should be LAMBDA when not rotated'
        assert hdr['CTYPE1'] == 'LINEAR', 'CTYPE1 should be LINEAR when not rotated'

        # get wavelength array (see the NOTE above)
        pix_arr = np.arange(hdr['NAXIS2']) - (hdr['CRPIX2'] - 1)
        wave_arr = hdr['CRVAL2'] + pix_arr * hdr['CDELT2']
        assert np.isclose(wave_arr[0], hdr['WAVEMIN']), 'The first pixel should be at WAVEMIN'
        assert np.isclose(wave_arr[-1], hdr['WAVEMAX']), 'The last pixel should be at WAVEMAX'
        assert np.isclose(wave_arr[4612], 8158.93, rtol=1e-4), 'Wavelength array derivation seems wrong'

    # Clean up
    os.remove(_redux_out / out_file)


# TODO: Include tests for coadd2d, sensfunc


