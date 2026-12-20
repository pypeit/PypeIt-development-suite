# Develop the QuickLook GUI for Shane/Kast

## Goals

We wish to develop the necessary code to run the Shane/Kast spectrograph through the QuickLook GUI.

## Claude

See the file `AGENTS.md` in the Projects/PypeIt/PypeIt/ folder for guidance on 
how to code for PypeIt.

## Context

See the modules in `PypeIt/PypeIt/pypeit/display/qlview` for the current state of the QuickLook GUI.

See the `shane_kast.py` file in `PypeIt/PypeIt/pypeit/spectrographs/` for the Shane/Kast spectrograph class.

The test files for the `shane_kast_blue` spectrograph are in 
`PypeIt/PypeIt-development-suite/RAW_DATA/shane_kast_blue`

## Testing

If you need to test the code: 

- run on the "pypeit14" conda environment.

## Prompts

### Prep-Design

1. Begin by reading through the Context files. Then discuss with me the
development necessary to add the Shane/Kast spectrograph to the QuickLook GUI.
Use Opus 5.5.  Log your work

2.  I have answered the first round of questions in the Q&A/Design section.
Please review those answers.
We will want to include tests that exercise the GUI functionality. 
Ones that both I run to test as a user and ones for CI or to run in the
Development Suite tests.  Let's discuss those as well, as part of our Design.
Pose additional questions in the Q&A/Design section.
Use Opus 5.5.  Log your work

3. I have answered the next round of questions in the Q&A/Design section.
Read those answers and then write the design in the Design section below.
Then build a series of prompts in Prompts/Build for us to build out the new code
together.
If you have any additional questions, pose them in the Q&A/Design section.
Use Opus 5.5.  Log your work

4. I have answered the next round of questions in the Q&A/Design section.
Read those and modify the Design section and Build prompts as necessary.
If you have any additional questions, pose them in the Q&A/Design section.
Use Opus 5.5.  Log your work

5. I have changed my mind in that I don't want to modify the QL GUI to 
process calibrations.  We will operate under the expectation that these
were generated some other way.  Please:
   - Remove the new code that you built for calibrations when executing the current Build prompt #1 (just executed)
   - Modify the Design and Build prompts as necessary, to account for this change in scope

   If you have any additional questions, pose them in the Q&A/Design section.
   Use Opus 5.5.  Log your work

6. Do we need the qlview_raw_xx() code in specgtrograph.py and shane_kast.py any further?  If not, remove it.  Also, see my answers to Q16 and Q17 and revise the Design section and Build prompts accordingly.
If you have any additional questions, pose them in the Q&A/Design section.
Use Opus 5.5.  Log your work

7. I wish to add a "Show 2D" button to the reduction row.  It should 
load the spec2d file and display it in the same Ginga window with 
the same functionality as `pypeit_show_2dspec`. 
Discuss this with me in the Q&A/Design section.
I will then ask you add one or more Build prompts to implement this.
I also wish to add a `label_fontsize` setting.  Create a new 
prompt for that now in Prompts/Build. 
Last, create a new prompt in Prompts/Docs that will generate a new 
.rst document file for the Spec1D viewer.
Use Opus 5.5.  Log your work

8. I have answered the next round of questions in the Q&A/Design section
related to the "Show 2D" button.  Please build a prompt in Prompts/Build
that will implement this.
If you have any additional questions, pose them in the Q&A/Design section.
Use Opus 5.5.  Log your work

### Docs

Each step: follow `AGENTS.md` (American English, and the Documentation
section), build with `make htmlonly` (0 warnings), log the work, and stop for
my review.  Use Opus 5.5.  Log your work.

1. **Spec1D viewer document** (Design §9).  Write a new
   `doc/spec1d_viewer.rst` for the Spec1dView Ginga plugin.
   - Read `pypeit/display/spec1dview.py` (the docstring *and* the code; the
     code wins where they differ), `display.show_1dspec`, and
     `pypeit/scripts/show_1dspec.py`.
   - Cover:
     - what the plugin shows (the spec1d objects, OPT/BOX, flux, mask);
     - the two ways to open it: QLView "Show", and `pypeit_show_1dspec`
       with its options;
     - each control and what it changes;
     - the line lists and the redshift entry;
     - the mouse and keyboard interactions with the plot;
     - the link to "Show Traces" (the selected object highlighted on the
       raw image).
   - Reuse `figures/qlview_figures/qlview_spec1D_LRISR.png`.  If a new
     screenshot would help, make it from the Kast blue b27 spec1d (the user
     kit's reduction), or list it for me to take.
   - Add the page to the toctree in `doc/index.rst` next to "Quicklook
     Viewer".
   - Link it from:
     - the Spec1D steps in `doc/quicklook_viewer.rst`;
     - the `pypeit_show_1dspec` section of `doc/out_spec1D.rst`.
   - Add a release-notes entry (Documentation Updates).
   - Report anything in the plugin that looks broken or undocumented,
     rather than fixing it.

### Build

Each step: work in the `pypeit14` env, follow `AGENTS.md` (conventions,
release notes, docs), run the step's tests, log the work, and stop for my
review before the next step.  Steps marked (dev) touch only new files in the
dev suite.  Use Opus 5.5.  Log your work.

1. **Spectrograph hooks** (Design §1, §2).  *Done (Build #1).*  Add
   `Spectrograph.qlview_header_instrument` and `Spectrograph.qlview_frame_type`.
   Switch `_check_instrument_match` and `match_header_name` to the new hook.
   Implement the Kast hooks on the base class plus the blue/red labels and
   flags.  Add Kast to the CI tables in `test_qlview_spectrographs.py`, and
   add the hook and Img Type tests (§6.1).  Check by hand that Img Type
   matches `pypeit_setup` frame types for every Kast blue/red dev-suite file,
   and report any disagreements.  Add release notes and update the list of
   supported instruments in `doc/quicklook_viewer.rst`.

2. **Viewer usability** (§3).  Auto-select the only slit after rendering.
   Enable or disable the AB controls based on `dithpos`.  Add
   `QLView.status()`.  Add the stand-in-plugin tests in a new
   `pypeit/tests/test_qlview_workflow.py`.

3. **`--config` option and calibration docs** (§4, §2).  Factor config
   loading out of `start()` into `QLView.load_config(path)`, and make "Save
   Default Config" write to the active file.  Add `pypeit_qlview --config`
   and pass the path through `launch_qlview`.  Add tests, docs, and release
   notes.  Add the "Preparing Calibrations" subsection to
   `doc/quicklook_viewer.rst` (A17), with the Kast blue `pypeit_ql
   --calibs_only` example, checked by running the command as written.

4. **(dev) Real-data and end-to-end tests** (§6.2).  New
   `PypeIt-development-suite/unit_tests/test_qlview_kast.py`, containing:
   - hook-level checks on all Kast files;
   - the headless RC run on blue `600_4310_d55` only.  It uses calibrations
     built by a fixture with `pypeit_ql --calibs_only` (A16 a; overridable
     with `PYPEIT_QLVIEW_KAST_CALIB`) and goes from opening `b27` to a
     spec1d.

5. **(dev) User test kit** (§6.3).  A checklist and a launcher script in
   `claude_prompts/QL/`.  The launcher prepares the calibrations outside the
   viewer (§5) before starting it.  Run it with me.  Final pass:
   - `pytest pypeit/tests`;
   - `tox -e codestyle`;
   - `make htmlonly`;
   - check the release notes and breaking changes.

6. **`label_fontsize` setting** (Design §8).
   - Add `QLView.label_fontsize` (default 10 pt) and the `label_fontsize`
     config key:
     - read in `load_config`; an invalid value warns and keeps the current
       size;
     - written by "Save Default Config".
   - Add a "Label font size (pt)" field to the Settings dialog.
   - Pass the size to `slit_overlay` and use it for the RMS lines.  Use
     `label_fontsize - 2` (minimum 6) for the trace names.
   - Changing it in Settings resizes the labels already drawn.
   - Tests in `pypeit/tests/test_qlview_workflow.py`:
     - load, invalid, and save;
     - the overlay uses the size (stand-in canvas);
     - a Settings change resizes existing labels.
   - Update the config-key docs in `doc/quicklook_viewer.rst`, with a
     sentence on `QT_SCALE_FACTOR` for the panel fonts.
   - Add a release-notes entry (Functionality).
   - Run the qlview tests and `make htmlonly`, log, and stop for review.

7. **"Show 2D" button** (Design §7; A19–A24, and Q25–Q26 as answered, or
   the recommended answers if not).
   - `pypeit_show_2dspec`: add `--port` (default None, Ginga's default).
     Pass it to `display.connect_to_ginga` and to a new `port=None` keyword
     of `display.show_image`.  Change nothing else in the script.
   - `qlview.py`:
     - the completion poll records `spec2d_path` and `coadd_spec2d_path`;
     - the "Show 2D" and (CoAdd2D runs) "Show CoAdd2D 2D" buttons are
       enabled when their files exist;
     - their callback:
       1. deletes the existing `sciimg/skysub/sky_resid/resid-<det>`
          channels;
       2. runs `pypeit_show_2dspec <spec2d> --no_clear --det <det> --port
          <rc port>` with `subprocess.Popen`, its output going to a log in
          the run directory;
       3. polls its exit with a Ginga timer and reports a failure;
     - `status()` reports both paths.
   - Tests:
     - unit tests in `pypeit/tests/test_qlview_workflow.py` and a script
       test for `--port` (Design §7);
     - extend the dev-suite end-to-end test in `test_qlview_kast.py` with
       Show 2D (channels appear, QuickLook kept, a repeat press gives no
       duplicates).
   - Check it by hand in a headless Ginga on the Kast b27 reduction, saving
     an image of `sciimg-DET01`.
   - Docs:
     - `doc/quicklook_viewer.rst`: the buttons, and a "Viewing the 2D
       Reduction" subsection;
     - regenerate `doc/help/pypeit_show_2dspec.rst`
       (`python doc/scripts/write_script_help.py`);
     - release notes: Functionality, and Script Changes for `--port`.
   - Check breaking changes.  Run the qlview and display tests, the dev
     test, and `make htmlonly`.  Log, and stop for review.

8. **Show 1D** Please modify the label for showing the 1D spectrum
on the GUI from "Show" -> "Show 1D"
Use Opus 5.5.  Log your work

### Explore

1. I have successfully run the QL viewer on the Shane/Kast blue data.  
I have a few questions:
   - Is it possible to view the 2D reduced images, as one does with `pypeit_show_2dspec`?
   - Where can I find documents on viewing the 1D spectra?
   - The labels have a very small font size.  Is this adjustable/configurable?

Discuss these with me in the Q&A/Exploring section.
Use Opus 5.5.  Log your work

## Design

Agreed through Q&A/Design rounds 1–5 (Q1–Q17).  Revised in Prep-Design #5:
the viewer does **not** build calibrations (§5).  Updated in Prep-Design #6
(A16, A17).  Extended in Prep-Design #7 with §7 ("Show 2D"), §8
(`label_fontsize`) and §9 (the Spec1D viewer document).  §7 was settled in
Prep-Design #8 (A19–A24); Q25–Q26 are open, and Build #7 uses the
recommended answers until they are given.

### 1. Spectrograph hooks (`pypeit/spectrographs`)

- `Spectrograph.qlview_header_instrument(hdr)`: new.  Returns the value that
  identifies the instrument in a raw primary header; the default is
  `hdr.get('INSTRUME')`.  `ShaneKastSpectrograph` returns `VERSION`
  (`kastb`/`kastr`).
- `Spectrograph.qlview_frame_type(hdr)`: new, generic.  It builds a one-row
  metadata table from the primary-header cards in `self.meta`, read directly
  rather than with `get_meta_value`, which would log every missing card.  It then runs the class's own `check_frame_type` with the
  default `exprng` values, and returns the first match among bias, arc, flat,
  standard and science, or `'N/A'`.  This keeps the column consistent with
  PypeIt's typing.  The default parameters are built once per call; this
  costs 2.7 ms, so they are not cached.  In this project only Kast uses it (A15).  The Keck
  columns keep `KOAIMTYP`.
- Kast, on `ShaneKastSpectrograph`:
  - `qlview_raw_columns`: Frame No (`OBSNUM`, key `FRAMENO`), Object, Img
    Type, Grism/Grating, Dichroic (`BSPLIT_N`), Slit (`SLIT_N`), Exp Time.
  - Grism/Grating: blue uses `GRISM_N`; red uses `GRATNG_N` and also shows
    Tilt (`GRTILT_P`).
  - Reduced columns: the configuration keys with readable labels;
    `qlview_reduced_info` reads `GRISM_N`/`BSPLIT_N` (and the red cards).
  - `qlview_supported = True` and `qlview_label` "Kast Blue" / "Kast Red".
    `shane_kast_red_ret` stays unsupported.
  - The default `qlview_display_image` already works (2048×350 for blue).
- The raw-file hooks are the raw-tree columns, not calibration code, and
  stay (Prep-Design #6).  `qlview_raw_columns`/`qlview_raw_info` are called
  by `spectrograph_support.build_columns`/`get_header_info` for every listing;
  the base defaults (`[]`/`{}`) serve unsupported spectrographs.
  `qlview_frame_type` feeds only Kast's Img Type column (**[Q18]**).
- Viewer: `_check_instrument_match` and `match_header_name` call
  `qlview_header_instrument`.  The match still compares against
  `header_name`, case-insensitively.

### 2. Documentation and release notes

- `doc/quicklook_viewer.rst`:
  - supported instruments;
  - instrument identification, which now goes through the hook;
  - a new "Preparing Calibrations" subsection (A17).  The viewer needs an
    existing calibration set; the subsection shows how to make one with
    `pypeit_ql --calibs_only`, using Shane/Kast blue as the example, and
    mentions the `run_pypeit -c` alternative;
  - `--config`;
  - the new hooks in the developer section.
- `doc/releases/3.1.0dev.rst`: Kast support, `--config`, and the new hooks.
  No breaking changes are expected; re-check at step 5.

### 3. Viewer usability (generic)

- After "Render Slits", if exactly one slit exists, it is selected (same
  path as a user selection).
- The AB controls ("Detect AB Pair", the B-frame entry, and Clear) are
  enabled only when `'dithpos' in spectrograph.meta`.  This is re-evaluated in
  `_set_spectrograph`.
- `QLView.status()` returns a JSON-serializable dict: instrument, raw file,
  calibration set, slit keys, selected slit, and the reduction rows (id → status, spec1d path).  It is read-only and documented
  as a testing and remote-control aid.

### 4. Config file option

- `QLView.load_config(path)` holds the logic now in `start()`.  `start()`
  calls it with the default `~/.pypeit/quicklook.cfg`.  The active path is
  kept, and "Save Default Config" writes to it.
- `pypeit_qlview --config FILE` passes the file to
  `launch_qlview(config=...)`.  After `start_local_plugin`, the launcher
  calls `load_config` through the Ginga RC shell.  This works whether or not
  a Ginga process was already running.
- A missing file is an error from the script, before Ginga is touched.

### 5. Calibrations (prepared outside the viewer; Prep-Design #5)

The viewer does not build calibrations.  This reverses A4, and with it
A6, A7, A12 and A13.  It works, as now, with an existing calibration set
(`<spec>_<X>/` containing `Calibrations/`), selected in the calibration tree
or suggested by `recommend_calibrations`.  For Kast, such a set is made with
either of:

- `pypeit_ql shane_kast_blue --raw_path <raw> --raw_files <bias/arc/flat
  frames> --calibs_only --redux_path <root>`.  This was tested in
  Prep-Design #2: 600_4310_d55 → `<root>/shane_kast_blue_A/Calibrations`
  in 15 s.
- `pypeit_setup` + `run_pypeit -c` on the afternoon calibrations.

No viewer code is added for this: no `calib_builder.py`,
`submit_calibrations`, vetting dialog, or `build_calibrations` entry point.

### 6. Tests

1. *CI* (`pypeit/tests`, no data, `QT_QPA_PLATFORM=offscreen`):
   - In `test_qlview_spectrographs.py`: Kast blue/red rows in the
     parametrized tables; `qlview_header_instrument`; `match_header_name`
     (`KASTB` → blue, `kastr` never → `_red_ret`); Img Type parametrized
     over the lamp/exptime cases.
   - New `test_qlview_workflow.py` (stand-in-plugin pattern):
     - single-slit auto-select;
     - the AB-control toggle;
     - `status()`;
     - `load_config`/save to the active path.
2. *Dev suite* (A10 b): new `unit_tests/test_qlview_kast.py`, which skips
   without `PYPEIT_DEV`.  No other dev-suite file changes; the
   `build_ql_calibs` item C is dropped (A14).
   - Hook level: display shape for every Kast blue/red file; Img Type
     agrees with `PypeItSetup` frame types; header info has no exceptions.
   - End to end, headless: start Ginga (offscreen, private RC port, killed in
     teardown), start QLView, `load_config` with a temporary config, select
     `shane_kast_blue`, open `b27`, and select the prepared calibration set.
     The set comes from a module-scoped fixture (A16 a) that runs
     `pypeit_ql shane_kast_blue --calibs_only --redux_path <tmp root>` on the
     600_4310_d55 calibration frames (every file but the science frames
     `b24`, `b27`, `b28`; ~15 s).  An environment variable,
     `PYPEIT_QLVIEW_KAST_CALIB`, may point at an existing
     `shane_kast_blue_A/` set instead, to skip the build.  Then render slits (expect 1, selected), reduce, poll
     `status()` until the spec1d exists, and assert at least one object.  Blue only (A11); red gets the hook-level checks
     only.
3. *User kit* (`claude_prompts/QL/`): `kast_qlview_checklist.md`, with steps
   and expected results for 600_4310_d55.  `kast_qlview_try.py` prepares
   the calibrations in a scratch directory with the same `pypeit_ql
   --calibs_only` command as the test (A16 a), unless given an existing set
   with `--calib`.  It then writes a
   scratch config (raw path = dev-suite Kast blue; calibration root = the
   prepared set's parent; redux root in the scratch directory) and runs
   `pypeit_qlview --config`.

### 7. "Show 2D" button (Prep-Design #7; agreed in #8, A19–A24)

Goal: from a finished reduction row, display the run's spec2d in the same
Ginga window, with the same functionality as `pypeit_show_2dspec`.  Both the
button and a docs note are wanted (E1).

- **Buttons.**
  - "Show 2D" in each reduction row, between "Show Traces" and "Show".
  - For CoAdd2D runs, a second button, "Show CoAdd2D 2D", next to "Show
    CoAdd2D" (A20 a).
  - Each is disabled until its spec2d is found.
- **Finding the files.**  The completion poll (`_register_reduction_timer`)
  also globs, in the run directory:
  - `*/Science/spec2d*.fits` for `control['spec2d_path']`;
  - `*/science_coadd/spec2d*.fits` for `control['coadd_spec2d_path']`.

  Both are reported by `status()`.
- **Displaying (A19 a).**  Run the script; do not refactor or re-implement
  it.
  - The button runs `pypeit_show_2dspec <spec2d> --no_clear --det
    <det_label> --port <port>` with `subprocess.Popen`, without waiting.
  - There is no `--prefix` (A21) and no `--spat_id`: the whole detector is
    shown (A22).
  - `--det` is the reduction's detector or mosaic label (e.g. `DET01`,
    `MSC01`), as in the run's `--slitspatnum`.
- **Channels.**  The script makes `sciimg-<det>`, `skysub-<det>`,
  `sky_resid-<det>` and `resid-<det>`.  Each Show 2D (or CoAdd2D 2D)
  overwrites the last (A21).  The QuickLook and Spec1D channels are never
  touched (`--no_clear`).
  - Overlays: `show_slits` and `show_trace` add to the channel canvas and
    do not clear it.  With `--no_clear`, a second display into the same
    channels would draw the new slits and traces on top of the old ones.
  - So, before launching, the plugin deletes any existing channels with
    those four names (`fv.delete_channel`), and the script recreates them
    clean.  See Q25.
- **The viewer's RC port.**  The plugin asks the RC global plugin
  (`self.fv.gpmon.get_plugin('RC').port`, falling back to
  `grc.default_rc_port`).  The script then talks to this Ginga even when it
  is not on 9000 (e.g. the tests).
- **`pypeit_show_2dspec --port` (A24; the script's clearing is otherwise
  unchanged, A23).**
  - A new option `--port`, default None, meaning Ginga's default.
  - It is passed to `display.connect_to_ginga`, and to `display.show_image`
    through a new `port=None` keyword, which passes it on to
    `connect_to_ginga`.
  - No other behavior of the script or of `show_image` changes.  The option
    is additive, so not a breaking change.
- **Errors and feedback.**
  - The script's output goes to `<run_dir>/show_2dspec.log` (CoAdd2D:
    `show_2dspec_coadd2d.log`).
  - A Ginga timer polls the process.  On a non-zero exit it logs an error
    naming the log file, and sets the row's status text to "2D display
    failed".
  - A missing file is logged.
  - The button is disabled while the script runs, so repeated clicks do not
    start several displays.
- **Remote backend.**  The script runs locally on the spec2d path, as "Show"
  already does with the spec1d, so it needs the files on a local or shared
  filesystem.  See Q26.
- **Docs** (`doc/quicklook_viewer.rst`):
  - the buttons, in the Typical Workflow;
  - a "Viewing the 2D Reduction" subsection with the equivalent command
    `pypeit_show_2dspec <spec2d> --no_clear`, and the warning that without
    `--no_clear` the script deletes every channel, including QuickLook.
- **Tests.**
  - Unit, in `test_qlview_workflow.py` (a stand-in plugin, with
    `subprocess.Popen` and `fv` stand-ins):
    - the command (script, file, `--no_clear`, `--det`, `--port`, no
      `--prefix` or `--spat_id`);
    - only the four 2D channels are deleted first;
    - the buttons are enabled only once their spec2d exists;
    - `status()` reports both paths;
    - a non-zero exit is reported.
  - Unit, for the script: `--port` is parsed, and `show_image(port=...)`
    passes it to `connect_to_ginga` (monkeypatched).
  - Dev (`test_qlview_kast.py`, end to end):
    1. after the spec1d, call the Show 2D callback over RC;
    2. poll `get_channel_names()` until `sciimg-DET01` appears;
    3. assert QuickLook is still there;
    4. press again, and assert the channel set is unchanged (no duplicates).

### 8. `label_fontsize` setting (Prep-Design #7; E3, answer (1))

The text drawn on the image gets a configurable size.  Today the sizes are
hard-coded:
- 10 pt for the slit labels (`slit_overlay.py`);
- 10 pt for the wavelength-RMS lines (`qlview.py`, `show_wavelengths`
  path);
- 8 pt for the object-trace names (`_draw_trace_objects`).

The setting:
- `QLView.label_fontsize`, in points, defaults to 10.
- **Config key** `label_fontsize`:
  - read by `load_config` with `getfloat`;
  - a missing value keeps the current size;
  - a non-numeric or non-positive value logs a warning and keeps the current
    size;
  - written by "Save Default Config".
- **Settings dialog**: a "Label font size (pt)" field, with the same
  validation.
- **Applied to:**
  - the slit labels and RMS lines, at `label_fontsize`;
  - the trace names, at `label_fontsize - 2` (minimum 6), to keep today's
    ratio.
- **Effect.**  New labels use the new size.  Changing it in Settings also
  resizes the labels already drawn (the slit labels, RMS text and trace
  labels kept by the plugin), then redraws.
- Panel (Qt widget) fonts are out of scope; the docs mention
  `QT_SCALE_FACTOR`.

### 9. Spec1D viewer document (Prep-Design #7; E2)

A new standalone page, `doc/spec1d_viewer.rst`, documents the Spec1dView
Ginga plugin (`pypeit/display/spec1dview.py`).  It covers:
- how the plugin is opened: from QLView ("Show"), and by
  `pypeit_show_1dspec`, which uses the plugin on a `Spec1d` channel;
- every control: the extension/object selection, OPT/BOX extraction, the
  flux and mask toggles, the line lists, and the redshift;
- the plot interactions;
- the relation to "Show Traces".

It is linked from the index next to the Quicklook Viewer page, from
`doc/quicklook_viewer.rst`, and from `pypeit_show_1dspec` in
`doc/out_spec1D.rst`.

### Out of scope (first pass)

- `shane_kast_red_ret`.
- Building calibrations from the viewer, with any vetting UI (Prep-Design
  #5).
- `pypeit_test` framework integration.
- The generic Img Type for the Keck instruments.
- A red end-to-end test.

## Q&A

### Exploring

#### Round 1 (Explore #1)

**E1. Can I view the 2D reduced images, as with `pypeit_show_2dspec`?**

Not from inside the viewer.  QLView has no spec2d display: the reduction row
offers only "Show Traces" (object traces drawn on the *raw* image) and "Show"
(the spec1d in Spec1dView).  But every reduction writes a spec2d, e.g.

    kast_qlview_try/redux/DET01_175_<HHMMSS>/b27/Science/spec2d_b27-J1217p3905_KASTb_*.fits

and `pypeit_show_2dspec` can display it in the **same** Ginga window,
because both use the default RC port (9000).

**Caution:** by default `pypeit_show_2dspec` *deletes every Ginga
channel* before it draws (`display.show_image(clear=True)` →
`clear_all()`).  That closes the QuickLook channel and its QLView panel,
along with any Spec1D channels.  Use `--no_clear`:

    pypeit_show_2dspec <spec2d file> --no_clear

It adds channels named `sciimg-DET01`, `skysub-DET01`, `sky_resid-DET01` and
`resid-DET01`, with the slit edges and traces, next to QuickLook.  (Add
`--prefix b27_` to keep the channels of several frames apart.)

Options for making this easier — tell me which, if any, you want:
- (a) **Docs only.**  Add a short "Viewing the 2D reduction" note to
  `doc/quicklook_viewer.rst`, with the `--no_clear` command and the
  warning.
- (b) **A "Show 2D" button** in each reduction row.  It would run the same
  display code as `pypeit_show_2dspec --no_clear --prefix <reduction id>_`
  on the run's spec2d, in the same Ginga.  This is a moderate change; I would
  call the existing display functions rather than copy the script.
- (c) Both.
- Separately: should `pypeit_show_2dspec` leave the QuickLook channel
  alone, even without `--no_clear`?  This is a small change to a
  general-purpose script, so I am only raising it.

>A. Let's go with both.  I am going to prompt you to do so shortly.

**E2. Where is viewing the 1D spectra documented?**

- `doc/quicklook_viewer.rst`, "Typical Workflow", steps 9–10 (the
  "Show" button and the Spec1D viewer, with an LRIS figure), and the
  "Show Traces" note.  This is the only user-level description of Spec1dView.
- The plugin's own docstring in `pypeit/display/spec1dview.py`.  It
  describes the line lists, the OPT/BOX extraction choice, the flux and mask
  toggles, and the redshift entry.  It is also available in Ginga through the
  plugin's Help.  It is not included in the user docs.
- Outside the viewer, `pypeit_show_1dspec <spec1d> [--exten N | --obj NAME]
  [--extract BOX] [--flux]` displays the same file.  The script is
  documented in `doc/out_spec1D.rst` (section `pypeit_show_1dspec`).  `--list` prints the objects.

There is a gap here: the user docs say what the "Extension" drop-down does,
but not the rest of the Spec1dView controls.  I can add a short "The
Spec1D viewer" subsection to `doc/quicklook_viewer.rst`, drawn from the
plugin docstring, if you'd like.

>A. PypeIt needs a separate standalone document for the Spec1D viewer.  I am going to prompt you to do so shortly.

**E3. The labels have a very small font.  Is this adjustable?**

Which labels?  There are two kinds, and the answers differ:

1. **Text drawn on the image**: the slit names (yellow), the object names
   from "Show Traces" (orange), and the wavelength-RMS lines (cyan).  These
   are **hard-coded**: 10 pt in `slit_overlay.py` and for the RMS lines, and
   8 pt for the object names in `qlview.py`.  Nothing in the config or the
   Settings dialog changes them.  They also stay the same size on screen at
   every zoom.
2. **The panel itself** (the buttons, trees and status text).  These use the
   Qt default font.  QLView sets no size, and Ginga's `font_scaling_factor`
   setting only applies to its GTK widgets, not to Qt.  A Qt environment
   variable scales the whole window, e.g.

       QT_SCALE_FACTOR=1.25 pypeit_qlview --config ...

   I have not tried this on your display.

If you mean (1), I suggest a `label_fontsize` setting:
- a config key in `quicklook.cfg` (default 10, with the object names 2 pt
  smaller as now);
- an entry in the Settings dialog;
- applied to the slit labels, the RMS lines and the trace labels, and taking
  effect when the overlays are next drawn.

This is a small, generic change, with a unit test and a docs and
release-notes entry.  An alternative is to scale the labels with the zoom
(Ginga's `fontscale`).  It reads well when zoomed in, but the labels get tiny
when zoomed out, so I'd keep fixed points plus the setting.

>A. I did mean (1).  Let us add a `label_fontsize` setting.  
I'll add this to my new Design prompt

### Design

Proposed plan (from Prep-Design #1):

- A. `shane_kast.py` hooks on the `ShaneKastSpectrograph` base class:
  `qlview_supported` on blue ("Kast Blue") and red ("Kast Red").  Raw
  columns: Frame No (`OBSNUM`), Object, Img Type (derived from the lamp cards
  plus exptime, because `OBSTYPE` is always `OBJECT`), Grism/Grating
  (`GRISM_N`; red: `GRATNG_N` + `GRTILT_P`), Dichroic (`BSPLIT_N`), Slit
  (`SLIT_N`), Exp Time.  Reduced columns: the configuration keys with readable
  labels.  The default `qlview_display_image` already works.
- B. Viewer: add a `Spectrograph.qlview_header_instrument(hdr)` hook (default
  `INSTRUME`; Kast returns `VERSION`), used by `_check_instrument_match` and
  `match_header_name`.
- C. Dev suite: add Kast blue (`600_4310_d55`, maybe `452_3306_d57`) to
  `build_ql_calibs`.
- D. Docs (`doc/quicklook_viewer.rst`) and release notes
  (`doc/releases/3.1.0dev.rst`).
- E. Tests: covered by Prep-Design #2.

**Q1. Arms.**  Support `shane_kast_blue` and `shane_kast_red`, and exclude
`shane_kast_red_ret`.  It is the old Reticon detector and its headers also say
`kastr`, so the viewer could not tell it apart from `shane_kast_red`.  Should
red be in this first pass, or blue only?

A1: Yes, it is fine to include red.  And I agree to ignore the old Reticon detector.

**Q2. Instrument check.**  Kast headers have no `INSTRUME` card; the
instrument is in `VERSION`.  OK to add the `qlview_header_instrument(hdr)`
hook in B?  The alternative is to read each spectrograph's
`meta['instrument']` card generically; I prefer the explicit hook.

A2:  Let's try the explicit hook.

**Q3. Long-slit usability.**  (a) With only one slit, should the viewer
select it automatically after "Render Slits"?  (b) Should the "Detect AB
Pair" controls be greyed out for instruments that have no dither metadata?
Kast has none, so the button currently just finds no partner, which is
harmless.  I'd defer both unless you want them now.

A3:  (a) Yes, the viewer should select it automatically after "Render Slits".
(b) Sure, let us try to gray out the button if there is no dither metadata.

**Q4. Calibrations at Lick.**  Should the GUI expect observers to reduce the
afternoon calibrations themselves (with `run_pypeit` or `pypeit_ql`), as it
does now?  Or should it be able to start a calibration-only run?

A4:  Do not expect the observer to reduce the afternoon calibrations themselves.  Let us try to start a calibration-only run.
*Superseded by Prep-Design #5: the viewer does not build calibrations.*

**Q5. Branch.**  This is new development, so it should branch from
`develop`.  You're on `ql_shane_kast`; is that based on `develop`?

A5: Yes, I have branched off of `develop`

#### Round 2 (Prep-Design #2)

**What the answers mean for the plan**

- A1/A2: as proposed.  `shane_kast_red_ret` keeps `qlview_supported = False`,
  so `match_header_name('kastr')` resolves only to `shane_kast_red`.
- A3(a): after "Render Slits", if there is exactly one slit, select it in the
  slit list (as if clicked).  This is generic, not Kast-specific.
- A3(b): "Detect AB Pair" (and the B-frame entry) is enabled only when the
  spectrograph defines `dithpos` in its metadata
  (`'dithpos' in spec.meta`); updated whenever the instrument changes.  No
  new hook needed.
- A4 (the largest item): a generic **"Build Calibrations"** action.  I tested
  the underlying run on 600_4310_d55: `pypeit_ql shane_kast_blue --raw_path
  <raw> --raw_files <bias/arc/flat frames> --calibs_only --redux_path <root>`
  made a complete `<root>/shane_kast_blue_A/Calibrations` (Slits, Arc, Tilts,
  WaveCalib, Flat, Bias) in **15 s**.  Notes from reading `ql.py`:
  - Pass only calibration frames.  With science frames plus
    `--parent_calib_dir`, `pypeit_ql` tries to *match* existing calibrations
    and raises if there are none; science frames from more than one setup
    also raise.
  - Use `--redux_path <root>` (not `--parent_calib_dir`).  The new set is then
    named consistently with existing ones (`merge_setups`), e.g.
    `shane_kast_blue_B` if `_A` already exists for another configuration.
  - Existing calibrations are skipped unless `--overwrite_calibs` is given.
  - Proposed flow: the user has a raw file selected.  The viewer runs
    `PypeItSetup` on the raw directory (background thread) and selects the
    frames typed bias/arc/flat/trace/tilt whose configuration matches the
    selected file.  A confirmation dialog lists them (e.g. "3 bias, 2 arc,
    5 flat -> <root>").  The job runs as a row in the Reduction panel.  When
    done, the new set is selected in the calibration tree.
- Img Type column: derive it by running the spectrograph's own
  `check_frame_type` on a one-row metadata table, so the column always
  agrees with PypeIt's frame typing.  No separate rule set to drift.

**Test plan (three tiers)**

1. *CI unit tests* (`pypeit/tests`, no data, Qt offscreen, as now):
   - Add `shane_kast_blue`/`shane_kast_red` to the parametrized tables in
     `test_qlview_spectrographs.py` (columns, raw/reduced info from synthetic
     headers, header name, `DET` prefix).
   - `qlview_header_instrument`: default reads `INSTRUME`; Kast reads
     `VERSION`; `match_header_name('KASTB')` gives `shane_kast_blue`, and
     `kastr` never gives `shane_kast_red_ret`.
   - Img Type: parametrized over lamp/exptime combinations (bias, arc, flat,
     standard, science).
   - Workflow logic, with the existing stand-in-plugin pattern in a new file
     `test_qlview_workflow.py`: single slit auto-selected after render
     (small synthetic `SlitTraceSet`); AB controls disabled for Kast, enabled
     for MOSFIRE, toggled when switching; "Build Calibrations" builds the
     right `pypeit_ql` argument list and file selection (backend
     monkeypatched, `PypeItSetup` stubbed).
2. *Development-suite tests* (real data, automated):
   - Hook level: for every Kast blue and red dev-suite file,
     `qlview_display_image` returns `(nspec, nspat)` matching the reduced
     `Slits` shape.  The Img Type column must agree with `pypeit_setup`'s
     frame types.
   - End to end, headless: I checked that this works.  Ginga can be launched
     with `QT_QPA_PLATFORM=offscreen` on a private RC port, `QLView` started
     on a channel, and its methods called through
     `shell().call_local_plugin_method(...)`.  The scripted sequence: select
     `shane_kast_blue` -> open `b27` -> Build Calibrations into a temp root ->
     wait -> render slits (expect 1, auto-selected) -> reduce -> wait for
     spec1d -> assert at least one object.  Caveat from the probe: RC calls
     return only serializable values and do not pass exceptions back to the
     client (they come back as `#UNDEFINED`).  The driver therefore needs a
     small query method on the plugin (see Q8) and/or checks on the files
     written.
   - Add Kast blue to `build_ql_calibs`.
3. *User (manual) test*: a short checklist with expected results for the
   600_4310_d55 data, covering:
   - starting from an empty calibration root;
   - instrument auto-switch when opening a `kastr` file;
   - column values;
   - Build Calibrations;
   - render and auto-select;
   - greyed-out AB controls;
   - reduce and Show spec1d;
   - wavelength image.

   Optionally a helper that sets up a scratch working area and launches the
   viewer pointed at it (see Q9).

**Q6. Build Calibrations scope.**  Should the action be generic, offered for
every supported instrument, or Kast-only for now?  I recommend generic: it
only drives `pypeit_ql`.  The same flow serves DEIMOS etc., where it is
slower but still useful.  Also: should the confirmation dialog let the user
untick frames, or only confirm or cancel?  I recommend only confirm or cancel
for the first pass.

A6:  Yes, make it generic.  I think, however, we are going to struggle with
mis-typed or bad files.  Therefore, we will need to have a way for the user
to vet the choices.  Either by GUI or by editing a simple (e.g. PypeIt) file.
*Superseded by Prep-Design #5: the viewer does not build calibrations.*

**Q7. Where the new calibration set goes.**  I propose the directory the
calibration tree is currently browsing (the "calibration root"), falling back
to the redux path if none is set.  If a matching set already exists there,
should the viewer (a) just select it, (b) ask whether to rebuild with
`--overwrite_calibs`, or (c) always rebuild?  I recommend (b).

A7:  Yes, go with (b).
*Superseded by Prep-Design #5: the viewer does not build calibrations.*

**Q8. Testability hook.**  The headless end-to-end test needs to read the
viewer's state.  May I add a small, JSON-serializable
`QLView.status()` method for this?  It would report the instrument, raw file,
selected calibration set, slit keys, selected slit, and the reduction-row
statuses.  It is read-only and documented as a testing and remote-control
aid.

A8:  Yes, that is fine.

**Q9. User test setup and config file.**  `pypeit_qlview` always reads and
writes `~/.pypeit/quicklook.cfg`, so a scripted user test would overwrite
your settings.  Should I add a `--config <file>` option to `pypeit_qlview`?
This is a new user-facing option, not a breaking change.  It would let a
dev-suite helper launch the viewer pre-pointed at the Kast raw data and a
scratch calibration root.  Or would you rather run the manual checklist
with your own config?

A9: Yes, add that option.

**Q10. Dev-suite integration.**  How should the headless end-to-end test be
registered?
- (a) As a new test type in the `pypeit_test` framework.  This means a
  `_qlview` dict in `test_setups.py` and a `PypeItQLViewTest` in
  `pypeit_tests.py`, so `pypeit_test qlview -i shane_kast_blue` works and
  it appears in reports.
- (b) As a standalone pytest file in the dev suite (e.g. under
  `unit_tests/`) that skips without `PYPEIT_DEV`.

I recommend (a), because it scales to DEIMOS/MOSFIRE/LRIS later.  Which
setups should it cover: Kast blue `600_4310_d55` only, or also a red setup
(`600_7500_d57`)?

A10:  Let's go with (b) for now.  I don't wish to modify other files if I can avoid it.

#### Round 3 (Prep-Design #3)

Answers A6–A10 are folded into the Design section.  Remaining questions:

**Q11. Red end to end.**  The part of Q10 about setups is still open.
Should the headless end-to-end test also run a red setup
(`600_7500_d57`), or blue `600_4310_d55` only?  Red would still get the
hook-level real-data checks either way.  I recommend blue only for the end
to end, to keep run time down.

A11: That's fine.  Let's go with blue only for the end to end.

**Q12. Vetting UI (A6).**  `pypeit_ql` re-types frames even when given a
PypeIt file, so I propose running the calibrations directly from the written
`<spec>_calib_<X>.pypeit` file (as `run_pypeit -c` does).  The file is the
single source of truth.  For the first pass, the dialog shows a **read-only**
table with "Open in Editor" / "Reload" / "Run" / "Cancel".  A later step would
make it **editable in place**, with per-frame include boxes and a frame-type
selector, writing back to the file.  Is "read-only table + edit the file"
enough for now, or do you want in-GUI editing in step 5?  Also: the
headless test needs to skip the dialog.  OK to have a
`build_calibrations(confirm=False)` entry point for that?

A12:  Read only + edit the file is enough for now.
And, yes, the headless should skip the dialog; use the entry point
*Superseded by Prep-Design #5: the viewer does not build calibrations.*

**Q13. Remote backend.**  The HTTP server is currently removed, and
`RemoteReductionBackend` only knows how to submit `pypeit_ql` arguments.  OK
to disable Build Calibrations when the remote backend is selected, with a
tooltip, until the server returns?

A13: Ok
*Superseded by Prep-Design #5: the viewer does not build calibrations.*

**Q14. `build_ql_calibs`.**  Given A10 and the new in-GUI Build
Calibrations, I've dropped the plan to add Kast to the dev suite's
`build_ql_calibs`; the end-to-end test builds its own calibrations.  Agree?

A14: Agreed

**Q15. Img Type for other instruments.**  The generic
`qlview_frame_type(hdr)` could also replace the `KOAIMTYP`-based Img Type
for the Keck instruments.  I'd use it only for Kast in this project and
leave the Keck columns unchanged.  Agree?

A15: Agree, for now.

#### Round 4 (Prep-Design #4)

A11–A15 all accept the recommendations; they are folded into the Design
section and Build steps 5–6.  No new questions.

#### Round 5 (Prep-Design #5)

Calibration building is removed from the scope (Design §5).  A4, A6, A7, A12
and A13 are superseded.  Two questions follow from this:

**Q16. Calibrations for the tests.**  The dev-suite end-to-end test and the
user kit now need an existing Kast blue `600_4310_d55` calibration set.
Where should it come from?
- (a) Made by the test itself, in a scratch directory, by running
  `pypeit_ql shane_kast_blue --calibs_only` on the calibration frames
  (15 s).  This mirrors what an observer does, and is self-contained.
- (b) Reused from the dev suite's own `reduce` run
  (`REDUX_OUT/shane_kast_blue/600_4310_d55/shane_kast_blue_A`), with the
  test skipped if that is absent.  It's faster, but depends on another test
  having run with the same PypeIt version (datamodel checks).

I recommend (a), with an option to point at an existing set instead.

A16: Let's go with (a).

**Q17. Documenting calibration preparation.**  Should
`doc/quicklook_viewer.rst` gain a short "Preparing calibrations" subsection?
It would say that the viewer requires an existing calibration set, and give
the `pypeit_ql --calibs_only` command (with Kast as the example).  Or is the
current wording enough?  I recommend the short subsection.

A17: Yes, we should add subsection on this and use Shane/Kast as an example.

#### Round 6 (Prep-Design #6)

A16 (a) and A17 are folded into Design §2, §6.2 and §6.3, and Build steps 3
and 4.  On the prompt's question about the `qlview_raw_*` code: it is still
needed, so nothing was removed.
- These hooks are the raw file-browser columns, not calibration code.
- `qlview_raw_columns()`/`qlview_raw_info()` are called by
  `spectrograph_support.build_columns`/`get_header_info` every time the raw
  tree is listed.
- The base-class defaults (`[]`/`{}`) are what all unsupported
  spectrographs fall back on.
- Without the Kast overrides, the Kast raw tree would show only Name and
  Last Changed.

**Q18. Img Type column for Kast.**  `qlview_frame_type` (the generic base
method, ~50 lines) is used only for Kast's Img Type column.  Kast's
`OBSTYPE` is `OBJECT` for every frame, so this column is the only way to tell
science frames from arcs/flats/biases in the browser.  It agreed with
PypeIt's typing for all 95 dev-suite files.  Keep it (my recommendation)?
Or drop the column, and the method, now that the viewer no longer builds
calibrations?  Without it you would pick frames by Object name and exposure
time.

A18:  Ok, let's keep this.

#### Round 7 (Prep-Design #7: "Show 2D")

My reading of your E1 answer ("Let's go with both"): (c), the button **and**
the docs note.  The design is in §7; please answer:

**Q19. How to display.**  Three ways:
- (a) **Run `pypeit_show_2dspec`** in a subprocess (recommended).
  - Pros:
    - identical to the script by construction, with no copy of its code;
    - a crash cannot take down the viewer;
    - the GUI never blocks.
  - Costs:
    - about 3–5 s of Python start-up before the images appear;
    - a new `--port` option for `pypeit_show_2dspec`, needed when Ginga is
      not on the default port 9000 (e.g. the tests).
- (b) **Refactor** the body of `ShowSpec2D.main` (about 300 lines) into a
  function in `pypeit/display`.  The script and the viewer would both call
  it; the viewer would call it on a background thread, talking RC to its own
  Ginga.
  - It is faster to appear and reusable.
  - But it is a large refactor of a widely used script, and a failure runs
    inside the viewer process.
- (c) **Draw natively** in the plugin with Ginga's API.
  - It is the fastest and most integrated option.
  - But it re-implements the script (the four images, cuts, slits, traces
    and masks), which goes against "the same functionality".

>A. Let's go with (a).

**Q20. CoAdd2D runs.**  With "CoAdd2D" checked, a run also writes a coadded
spec2d (`science_coadd/spec2d*.fits`).  Should there be:
- (a) a second button, "Show CoAdd2D 2D", next to "Show CoAdd2D"
  (recommended, mirroring the 1D buttons);
- (b) a single "Show 2D" that shows the coadded spec2d when it exists?

>A. Let's go with (a).

**Q21. Channel names.**  The script prefixes each channel name.  Options:
- (a) `<raw stem>_S<slit>_`, e.g. `b27_S175_sciimg-DET01` (recommended:
  short, and different frames and slits do not collide);
- (b) the reduction ID, e.g. `DET01_175_155209_sciimg-DET01`.  It is unique
  per run but long, and the time stamp means nothing to a user.
- (c) no prefix (`sciimg-DET01`).  Every Show 2D then overwrites the last.

>A. Let's go without a prefix.  It is ok to over-write the last

**Q22. Restrict to the slit?**  Pass `--spat_id <slit>`, so that only the
reduced slit's edges and traces are drawn (recommended)?  Or show the whole
detector as the script does by default?  The reduction only processes that
slit, so the others would have empty models either way.

>A. Show the whole detector.

**Q23. `pypeit_show_2dspec` and the QuickLook channel.**  Separately from
the button, should the script leave the QuickLook and `Spec1D_*` channels
alone when it clears, even without `--no_clear`?  This would be a small
change to `display.clear_all`/the script (a `keep` list of channel names).
Without it, a user who runs the script by hand still loses the viewer's
panel.  The docs note will warn about that either way.

>A. No, do not modify the script

**Q24. `--port` for `pypeit_show_2dspec`.**  If Q19 (a): is a new
`--port` option (default: Ginga's default 9000) acceptable?  It is
additive.

>A. Yes, that is acceptable.

#### Round 8 (Prep-Design #8)

**Q25. Overlays when overwriting the 2D channels.**  With no prefix (A21),
a second Show 2D reuses the same channels.  `pypeit_show_2dspec --no_clear`
replaces the image, but `show_slits`/`show_trace` add to the channel's
canvas without clearing it.  The previous frame's slit edges and traces
would therefore stay drawn under the new ones.  Options:
- (a) The button first deletes the existing `sciimg-`, `skysub-`,
  `sky_resid-` and `resid-<det>` channels, and the script recreates them
  clean (recommended).  This changes only the viewer, not the script (A23).
  It also removes such channels if you had opened them by hand with
  `pypeit_show_2dspec`; they are the same channels, which A21 allows to be
  overwritten.
- (b) Leave it.  Overlays from earlier displays pile up until the channels
  are closed by hand.

>A. First delete, then recreate them

**Q26. Remote backend.**  Show 2D runs `pypeit_show_2dspec` on the local
machine, on the spec2d path.  With the (experimental) remote backend, that
path is on the server.  "Show" (spec1d) already has the same limitation.
Options:
- (a) Keep the buttons as they are, document that the remote backend needs a
  shared filesystem, and let a missing file be reported as such
  (recommended; consistent with "Show").
- (b) Disable the 2D buttons under the remote backend.

>A. Go with your recommendation.

## Logs

### 2026-12-12 — Prep-Design #1 (Opus 5.5)

Read: `pypeit/display/qlview/*` (qlview.py, spectrograph_support.py,
calib_utils.py, backends.py, wavelength_image.py, slit_overlay.py),
`Spectrograph.qlview_*` hooks (spectrograph.py ~L2593), DEIMOS/LRIS/MOSFIRE
implementations, `shane_kast.py`, `pypeit/tests/test_qlview_spectrographs.py`,
dev-suite `build_ql_calibs`, `test_scripts/test_setups.py`.  No code changed.

Findings:
- Viewer is driven by `qlview_*` hooks; enabling an instrument = set
  `qlview_supported`/`qlview_label` + column hooks.  Kast already has
  `ql_supported = True` for `pypeit_ql`, which the GUI calls for reductions.
- Default `qlview_display_image` works on Kast blue as is: b1.fits.gz ->
  (2048, 350) in 0.43 s.
- Kast raw headers have **no INSTRUME**; the instrument is in `VERSION`
  (`kastb`/`kastr`).  `_check_instrument_match` and `match_header_name`
  read INSTRUME only, so mismatch detection/auto-switch silently do nothing.
- `OBSTYPE` is always `OBJECT` (even arcs/flats); image type must be derived
  from lamps (`LAMPSTA1-5` dome, `LAMPSTAA-K` arcs) + exptime.
- Frame number is `OBSNUM`.  Config keys: blue `dispname`(GRISM_N),
  `dichroic`(BSPLIT_N); red adds `dispangle`(GRTILT_P), grating GRATNG_N.
- Single detector -> `DET01` slit labels; one long slit; no maskdef; no
  `dithpos` meta, so AB detection returns None gracefully.
- `shane_kast_red_ret` shares `header_name='kastr'` with `shane_kast_red`.
- Dev suite has Kast blue (3 setups) and red (5 setups) raw data; no Kast
  entry in `build_ql_calibs`; no Kast reductions in local REDUX_OUT.

Proposed plan and open questions: see the discussion in the session; to be
recorded under "Design" once agreed.

### 2026-12-12 — Prep-Design #2 (Opus 5.5)

Reviewed A1–A5; wrote "Round 2" (consequences, three-tier test plan, Q6–Q10)
under Q&A/Design.  No PypeIt code changed.  Read `scripts/ql.py` (parser +
`main`), `scripts/qlview.py`, `display.launch_qlview`, the qtbot/stand-in
tests in `test_qlview_spectrographs.py`, dev-suite `PypeItQuickLookTest` and
the `_quick_look` Kast entries.

Experiments (scratch: `/private/tmp/claude-501/s/215167005948/scratchpad/`):
- Calibration-only run: `pypeit_ql shane_kast_blue --raw_path
  RAW_DATA/shane_kast_blue/600_4310_d55 --raw_files <all but b24 b27 b28>
  --calibs_only --parent_calib_dir . --redux_path . --skip_display` ->
  `shane_kast_blue_A/{shane_kast_blue_calib_A.pypeit, Calibrations/}` with
  Bias, Arc, Tiltimg, Tilts, WaveCalib, Edges, Slits, Flat (DET01).  15 s wall.
- `ql.py` caveat: with science frames and `--parent_calib_dir`,
  `match_to_calibs` raises if no calibrations exist.  So the GUI must pass
  only calibration frames and use `--redux_path`.
- Headless GUI probe (`probe_rc.py`): `ginga --rcport=9917 --modules=RC,...`
  with `QT_QPA_PLATFORM=offscreen` starts; `shell().start_local_plugin(
  'QuickLook','QLView')` and `call_local_plugin_method(..., 'open_raw_file',
  [b27])` work.  The return is `#UNDEFINED` for None, and exceptions do not
  reach the client, so assertions need a state-query method (Q8).
- A first in-process `ReferenceViewer` attempt was dropped: Ginga's main loop
  blocks, so the RC route is the practical end-to-end path.
### 2026-12-13 — Prep-Design #3 (Opus 5.5)

Read A6–A10.  Wrote the Design section (§1–§6 + out of scope), seven Build
prompts under Prompts/Build, and Round 3 questions Q11–Q15.  No code changed.

Checks behind the design:
- `ql.get_files` only takes file *names* from a PypeIt-format `--raw_files`
  file; `pypeit_ql` then re-types every frame.  So user vetting (A6) cannot go
  through `pypeit_ql`.  The plan runs the written
  `shane_kast_blue_calib_A.pypeit` with `calib_only` (`run_pypeit -c`
  equivalent).  This is the file `pypeit_ql` itself wrote in the
  Prep-Design #2 experiment; its typing of 600_4310_d55 was correct
  (1 arc,tilt; 10 bias; 12 pixelflat,illumflat,trace).
- Config: `QLView.start()` reads `CONFIG_FILE` directly, and
  `launch_qlview` drives a separate Ginga process over RC.  Hence
  `--config` → `load_config(path)` called through the RC shell, not an
  environment variable.
- Dev-suite `unit_tests/` holds plain pytest files keyed on `PYPEIT_DEV`
  (e.g. `test_biasframe.py` uses the Kast blue data), so a new
  `test_qlview_kast.py` there needs no other file changes (A10 b).

### 2026-12-13 — Prep-Design #4 (Opus 5.5)

Read A11–A15; all accepted the recommendations.  Design changes:
- Resolved every **[Q#]** marker.
- Added §5.7, the `QLView.build_calibrations(confirm=True, overwrite=False)`
  entry point, with the `confirm=False` behavior.
- Spelled out the remote-backend disable and its tooltip.
- Made the end-to-end test blue only.
- Recorded `build_ql_calibs` as dropped.
- Extended "Out of scope": in-dialog editing, the Keck generic Img Type, and
  a red end-to-end test.

Build steps 5 and 6 were updated to match.  No new questions; no code
changed.

### 2026-12-13 — Build #1: Spectrograph hooks (Opus 5.5)

Code (PypeIt repo, branch `ql_shane_kast`, not committed):
- `spectrograph.py`: new `Spectrograph.qlview_header_instrument(hdr)`
  (classmethod, default `INSTRUME`).  New `Spectrograph.qlview_frame_type(hdr)`
  builds a one-row table from the primary-header cards in `self.meta`, cast
  with the meta data model; compound metadata are tried and skipped on error.
  It runs `check_frame_type` with the default `exprng` in the order
  bias/dark/arc/pixelflat/standard/science → 'Bias'/'Dark'/'Arc'/'Flat'/
  'Standard'/'Science', else 'N/A'.  Cards are read directly instead of with
  `get_meta_value`, which logs a "Bad Header key" warning for every missing
  card.  `default_pypeit_par()` costs 2.7 ms, so it is not cached.
- `shane_kast.py`: hooks on `ShaneKastSpectrograph` (`VERSION`; columns Frame
  No/Object/Img Type/Grism/Dichroic/Slit/Exp Time; reduced Grism/Dichroic).
  The red arm overrides them to show Grating + Tilt (`GRTILT_P`).
  `qlview_supported`/`qlview_label` are set on blue ("Kast Blue") and red
  ("Kast Red") only; `shane_kast_red_ret` is unchanged.
- `display/qlview/spectrograph_support.py`: new public
  `header_matches(spec, hdr)`.  `match_header_name` now takes the **header**,
  not an `INSTRUME` string (internal API).
- `display/qlview/qlview.py`: `_check_instrument_match` uses the hooks.
  Behavior change: a file with no `INSTRUME` (e.g. Kast while DEIMOS is
  active) is now recognized and the viewer offers the switch.  A header that
  identifies no instrument still opens without a question.
- Docs: `doc/quicklook_viewer.rst` (supported instruments, header check,
  two new hooks).  `doc/releases/3.1.0dev.rst` (Instrument-specific,
  Testing, Under-the-hood).  No breaking changes: user inputs, parameters,
  datamodels and scripts are unchanged.

Tests:
- `pypeit/tests/test_qlview_spectrographs.py`: Kast blue/red added to the
  `NAMES`/`EXPECTED` tables (+6 header keys).  New tests:
  - `test_match_header_name` is now parametrized over headers;
  - `test_label`, `test_kast_red_reticon_not_supported`,
    `test_qlview_header_instrument`;
  - `test_kast_image_type` (7 cases × 2 arms), `test_kast_frame_type_bad_exptime`;
  - `test_check_instrument_match` (8 cases, stand-in plugin plus a
    `QMessageBox` stand-in).

  189 passed.
- By-hand check (`claude_prompts/QL/check_kast_types.py <RAW_DATA>`): Img
  Type versus `PypeItSetup` frame types, plus `match_header_name`, for all 95
  Kast files in 8 blue/red setups.  **0 disagreements**; 3–12 ms per file.
  One non-raw file in `shane_kast_red/300_7500_Ne`
  (`shane_kast_red_300_7500_ArICdIHeIHgINeI.fits`) is commented out by
  `PypeItSetup` and was skipped.  The `600_7500_d55_ret` files match
  `shane_kast_red` (both are `kastr`), as expected.
- Full unit suite: `pytest pypeit/tests` → 1197 passed (3 min 10 s, serial;
  no `pytest-xdist` in `pypeit14`).

### 2026-12-13 — Prep-Design #5 (Opus 5.5)

Scope change: the viewer will not build calibrations.
- Code: nothing to remove.  Build #1 added no calibration-building code; it
  was all planned for the old Build steps 4–5, which had not started.
  `qlview_frame_type` uses `par['calibrations'][...]['exprng']` only to type
  frames for the Img Type column, and stays.  Re-checked the diff
  (`git diff | grep -i calib`).
- Design:
  - §5 is replaced by "Calibrations (prepared outside the viewer)", with the
    `pypeit_ql --calibs_only` / `run_pypeit -c` recipes.
  - The Build Calibrations parts are removed from §2 docs and release notes,
    §3 `status()`, and §6.1 tests.
  - §6.2 end-to-end and §6.3 user kit now start from a prepared set
    (**[Q16]**).
  - Out of scope: building calibrations in the viewer.
  - §1 now describes the `qlview_frame_type` implementation as built (cards
    read directly; no caching, 2.7 ms).
- Build: the old steps 4–5 (calibration core and GUI) are deleted, and the
  rest renumbered: 1 (done), 2 usability, 3 `--config`, 4 dev tests, 5 user
  kit and final pass.
- Q&A: A4/A6/A7/A12/A13 marked superseded; Round 5 asks Q16 (calibration
  source for the tests) and Q17 (a "Preparing calibrations" doc subsection).
- The scratch set from Prep-Design #2
  (`/private/tmp/claude-501/s/215167005948/scratchpad/kast_cal/`) is left as
  is; it is not part of either repo.

### 2026-12-13 — Prep-Design #6 (Opus 5.5)

- Prompt question, whether the `qlview_raw_xx()` code is still needed: yes,
  and nothing was removed.  `grep` shows the viewer calls
  `qlview_raw_columns` (`spectrograph_support.build_columns`) and
  `qlview_raw_info` (`get_header_info`) for every raw-tree listing.  They
  define the browser columns and are unrelated to calibration building.
  `qlview_frame_type` is called only by Kast's `qlview_raw_info` (Img Type);
  kept pending Q18.
- A16 (a): Design §6.2/§6.3 and Build step 4 now build the Kast blue
  600_4310_d55 set with `pypeit_ql --calibs_only` (all frames but b24, b27,
  b28; ~15 s).  The test fixture is overridable with
  `PYPEIT_QLVIEW_KAST_CALIB`, and the user launcher with `--calib`.
- A17: Design §2 and Build step 3 now include a "Preparing Calibrations"
  subsection in `doc/quicklook_viewer.rst`, using Kast blue as the example;
  the command is to be checked by running it as written.
- New question Q18 (keep or drop the Kast Img Type column and
  `qlview_frame_type`).  No PypeIt code changed.

### 2026-12-13 — Build #2: Viewer usability (Opus 5.5)

Starting point: Build #1 committed by the user as `539d430e3 build 1`.

Code (PypeIt repo, not committed):
- `display/qlview/ui.py`: the "Detect AB Pair" button is kept as
  `plugin.detect_ab_btn`.  Its tooltip is now set by the plugin.
- `display/qlview/qlview.py`:
  - `_can_detect_ab_pair()` (`'dithpos' in spectrograph.meta`) and
    `_update_ab_controls()` are called from `_set_spectrograph` (a no-op
    before the GUI exists; `self.detect_ab_btn = None` in `__init__`) and
    from `build_gui`.  A disabled button's tooltip says to enter the B frame
    by hand.  `detect_ab_pair_cb` also returns early without dither
    metadata, for RC calls.
  - **Deviation from Design §3:** only "Detect AB Pair" is disabled.  The
    B-frame entry and Clear stay enabled.  Only MOSFIRE defines `dithpos`,
    and the docs tell DEIMOS/LRIS users to enter B frames by hand;
    disabling the entry would remove that.  This matches A3(b) ("gray out
    the button").
  - `render_slits_cb`: resets `state.active_slit_key` (a stale key from the
    previous overlay).  With exactly one slit, it calls
    `slit_list_box.set_index(0)` + `slit_list_box_cb` directly, because
    Ginga's `ComboBox` fires "activated" only on user interaction (Qt
    `activated` signal).
  - Reduction rows store `slit_key` and `raw_path`.
  - New `status()`: instrument, raw_file (only if it is a file; while
    browsing, `state.raw_filepath` is `<dir>/*`), b_frame,
    detect_ab_enabled, calib_set, redux_path, slits, selected_slit,
    reductions{id: status, text, slit, raw_file, spec1d_path, coadd_path}.
- Docs: `doc/quicklook_viewer.rst` (AB availability, single-slit selection,
  the LRIS note, `status()` in the developer section with the
  `#UNDEFINED` caveat).  `doc/releases/3.1.0dev.rst` (Functionality,
  Testing).

Tests:
- New `pypeit/tests/test_qlview_workflow.py` (6 tests, stand-in plugins).
  It uses a real Ginga `ComboBox`/`VBox` where behavior depends on them:
  - AB button versus spectrograph switching (DEIMOS/MOSFIRE/Kast);
  - `detect_ab_pair_cb` without dither metadata (no thread; the entry is
    kept);
  - a single slit is selected and highlighted;
  - with several slits none is selected and a stale selection is cleared;
  - the initial `status()`;
  - `status()` with a calibration set, slits and two reductions, checked to
    be JSON-serializable.

  The qlview tests give 195 passed.
- Headless smoke test in a real Ginga over RC (`claude_prompts/QL/
  smoke_qlview_rc.py <Calibrations dir>`, using the Prep-Design #2 scratch
  set).  MOSFIRE → detect_ab_enabled True.  For Kast blue, b27 opened,
  calibration set selected and slits rendered → `slits: ["S175"],
  selected_slit: "S175"`, detect_ab_enabled False.
- Note for Build #4: over RC, None comes back as the string `"#UNDEFINED"`
  (Ginga's XML-RPC encoding), so the client must map it.
- Full unit suite: `pytest pypeit/tests` → 1203 passed (3 min 4 s).

### 2026-12-13 — Build #3: `--config` option and calibration docs (Opus 5.5)

Starting point: Build #2 committed by the user (`0ea0c4b01 Build 2`).

Code (PypeIt repo, not committed):
- `display/qlview/qlview.py`:
  - `self.config_file` (the active file, default `CONFIG_FILE`) is set in
    `__init__`.
  - New `load_config(path=None)`, factored out of `start()`.  An explicit
    path must exist (`PypeItError` otherwise) and becomes the active file.
    It then reads the file, applies paths/filters/timeout, and browses both
    trees.  `start()` calls `load_config()`.
  - `create_config_cb` ("Save Default Config") writes `self.config_file`.
  - `PypeItError` imported.
- **Bug fix found while testing:** `configparser.ConfigParser()` with its
  default interpolation rejects `%Y`.  So a config file with the
  *documented* template keys (`raw_path_template = /data/%Y/%m/%d/spec`)
  made `start()` fail with `InterpolationSyntaxError`; reproduced with a
  hand-written file.  Reader and writer now use `interpolation=None`
  (writer: paths with `%`).  Caveat: a user who escaped `%%Y` to work around
  this would now get a literal `%%`.  This is unlikely, since the docs never
  said to escape.
- `scripts/qlview.py`: `--config FILE`.  `main` checks the file exists
  (`PypeItError` before Ginga is touched) and calls
  `launch_qlview(config=Path)`.
- `display/display.py`: `launch_qlview(config=None)`.  After
  `start_local_plugin`, it calls `load_config` through the RC shell.
- Docs (`doc/quicklook_viewer.rst`):
  - new "Preparing Calibrations" section (`qlview-calibrations`), placed
    before Typical Workflow, with the Kast blue example (A17) and notes;
  - a link to it from the "Pick your calibrations" step;
  - `--config` in Launching and in the Configuration File section ("Save"
    writes the active file);
  - the developer Configuration Keys section.
- Release notes: Documentation Updates, Script Changes, Testing, Bug Fixes.
- Breaking changes: none.  `--config` is a new optional argument, and the
  config keys are unchanged.

Checks:
- Calibration command, run **as written in the docs** in a scratch copy of
  600_4310_d55 (symlinks):

      cd <raw>; pypeit_ql shane_kast_blue --raw_path . --raw_files b*.fits.gz --calibs_only --redux_path <root>

  rc 0, 14 s, a complete `shane_kast_blue_A/Calibrations`.  The science and
  standard frames (b24, b27, b28) are listed in the calib `.pypeit` but not
  processed.  Nothing was written into the raw directory.
- **Existing `pypeit_ql` problems found (not fixed, outside this step):**
  1. *(Corrected in Build #4: wrong, not a bug.)* `--raw_path` defaults to
     the literal string `'current working directory'`.
     `ScriptBase.parse_args` (via `_fill_parser_cwd`) replaces it with
     `Path.cwd()` for command-line use; only direct
     `get_parser().parse_args()` callers see the literal.  The claim came
     from reading `get_files` without testing.
  2. Without `--raw_files`, only names ending in `.fits` are taken, so
     `.fits.gz` (Kast) gives "No files to read!".
- Headless RC check (`claude_prompts/QL/smoke_qlview_config.py <cfg>`):
  `start_local_plugin` immediately followed by `load_config` (the
  `launch_qlview` order) applies the file.  The redux path and
  `reduction_timeout = 123.0` came from it.  A missing file's error is not
  returned over RC (`#UNDEFINED`); that is why the script pre-checks.

Tests: `test_qlview_workflow.py` +10 tests:
- `test_load_config`, `test_load_config_template` (a hand-written `%Y`
  file; fails without the fix), `test_load_config_missing` (cwd defaults;
  explicit missing → error, active file unchanged),
  `test_save_writes_active_config` (incl. a `%` path);
- `test_qlview_script_config` (parser, pass-through, no launch for a
  missing file);
- `test_launch_qlview_config` ×2 (call order on a stand-in shell).

`test_save_default_config` was updated for the active file.  The qlview
tests give 202 passed.
- Docs: `make htmlonly` → 0 warnings; the new section and its links (`quicklook`, `pypeit_setup`, `run-pypeit`, `#qlview-calibrations`) resolve in `quicklook_viewer.html`.
- Full unit suite: `pytest pypeit/tests` → 1210 passed (3 min).

### 2026-12-13 — Build #4 (Opus 5.5)

**`pypeit_ql` fixes (requested with this step).**
- Problem 1 (the `--raw_path` default) was **not a bug**; see the
  correction in the Build #3 log.  I checked it from the command line, with
  no `--raw_path`.  No code was changed.
- Problem 2 is fixed.
  - `ql.get_files(raw_files, raw_path, extension='.fits')` now passes
    `extension` to `grab_rawfiles`.
  - `main` passes the spectrograph's `allowed_extensions` (`.fits` if None).
  - Kast `.fits.gz` directories now work without `--raw_files`: 25 files and
    8 calibration frames, rc 0.
  - New `test_get_files` in `pypeit/tests/test_ql.py` covers an extension
    list, the default `.fits`, and listed files.
  - There is a release-notes Bug Fixes entry.
- Docs: the "Preparing Calibrations" example is simplified to
  `pypeit_ql shane_kast_blue --raw_path <dir> --calibs_only --redux_path <root>`.
  The `--raw_path` caveat is removed.

**Dev-suite test: `unit_tests/test_qlview_kast.py`** (a new file; no other
dev-suite file changed).
- It skips everything when `PYPEIT_DEV` is not set (checked: 30 skipped).
- Hook-level tests run on 7 setups: blue 452/600/830 and red
  1200_5000_d57, 300_7500_Ne, 600_5000_d46 and 600_7500_d57.
  `600_7500_d55_ret` (Reticon) is excluded.
  - A module fixture types each setup with `PypeItSetup`, skipping rows
    commented out with `#`.
  - `test_header_match`: `match_header_name` and `header_matches` identify
    every file.
  - `test_raw_info`: every column key is present, and Img Type equals the
    PypeIt type (label of the first of bias/dark/arc/pixelflat/standard/
    science).
  - `test_reduced_info`: every reduced-column key is present.
  - `test_display_image`: one frame per frame type gives a finite 2D image,
    and all frames give the same shape.
- `test_display_image_matches_slits`: the b27 display image has the shape
  `(nspec, nspat)` of the reduced `Slits`, so the overlays register.
- `test_kast_blue_end_to_end` (blue 600_4310_d55 only):
  - Fixture `kast_calibrations` runs `pypeit_ql --calibs_only` on all frames
    except b24, b27 and b28.  `PYPEIT_QLVIEW_KAST_CALIB=<.../Calibrations>`
    reuses an existing set.
  - Fixture `qlview` starts `ginga --rcport=<free port>` offscreen, waits
    until RC answers, starts QLView, and terminates Ginga at teardown.  The
    Ginga log goes to `tmp_path`.
  - The test steps:
    1. Write a private config and `load_config` it (the user's
       `~/.pypeit/quicklook.cfg` is not used).
    2. Call `_set_spectrograph`, `open_raw_file(b27)` and `_on_cal_found`.
    3. Assert the instrument, redux path, raw file and calibration set, and
       that AB is disabled.
    4. `render_slits_cb`: one slit, selected.
    5. `reduce_slit_cb`, then poll `status()` (with `#UNDEFINED` mapped to
       None) until the reduction is done and has a spec1d.
    6. Assert `done`, the slit, that the file exists, and that `SpecObjs`
       has at least 1 object.
- Result: **30 passed in 29 s**.
  - The calibrations fixture takes 14 s; the end-to-end test 6 s.
  - With prebuilt calibrations the file runs in about 15 s.
- Found while writing it: `grc.RemoteClient` has **no `ping`**.  The
  earlier smoke scripts' wait loop always failed and simply ran out after
  30 s.  The test (and both smoke scripts, now fixed) probe with
  `shell.get_current_workspace()`, as `display.connect_to_ginga` does.

**Checks.**
- `pytest pypeit/tests`: 1211 passed.
- `make htmlonly`: 0 warnings.

Stopped for review before Build #5.

### 2026-12-13 — Build #5: User test kit and final pass (Opus 5.5)

**Kit** (new files in `claude_prompts/QL/`).
- `kast_qlview_try.py`, the launcher.
  - It requires `PYPEIT_DEV`.
  - It builds the calibrations into `<workdir>/calibs` with the same
    `pypeit_ql --calibs_only` command as the dev test.  The default workdir
    is `./kast_qlview_try`.
  - It reuses the calibrations on the next run; `--fresh` rebuilds them, and
    `--calib <set or Calibrations>` uses an existing set.
  - It writes `<workdir>/quicklook.cfg` (raw path, calibration root, and
    `<workdir>/redux`).
  - It runs `pypeit_qlview --config`; `--no_launch` only prints the command.
- `kast_qlview_checklist.md` has five sections:
  0. Launch.
  1. Columns, Img Type and AB greyed out.
  2. Header check (DEIMOS → Kast Blue, and the optional Kast Red).
  3. Open b27, then "Calibrations matched", then render (S175 auto-selected).
  4. Reduce: the row, the Spec1D channel, the run directory, and a repeat
     reduction.
  5. The config file: save to the scratch file, relaunch, and a missing
     file.
- The expected values were checked against the data, and three of my first
  guesses were corrected:
  - Img Type by frame: b1 Arc (0.5″ slit), b3–b13 Flat, b14–b23 Bias, b24
    Standard, b27/b28 Science.
  - The wavelength range is about 3430–5520 Å.
  - The run directory is `DET01_175_<HHMMSS>/`, with
    `b27/Science/spec1d_b27-J1217p3905_*.fits`.
- Launcher runs (with `--no_launch`):
  - fresh build: 14 s and a complete Calibrations directory;
  - reuse;
  - `--calib .../Calibrations`;
  - a bad `--calib`: a clear message and rc 1.
- **Not done here: the interactive GUI walk-through ("run it with me").**
  It needs your display.  Run
  `python $PYPEIT_DEV/claude_prompts/QL/kast_qlview_try.py` and follow the
  checklist.  Note anything unexpected under "Notes".

**`test_qlview_kast.py` tweak.**
- `PYPEIT_QLVIEW_KAST_CALIB` now accepts the set (`shane_kast_blue_A`, as in
  Design §6.2) or its `Calibrations` directory.
- The test was rerun with the launcher's set: 2 passed (the slit-shape and
  end-to-end tests).

**Final pass.**
- `pytest pypeit/tests`: 1211 passed (3.5 min).
- `tox -e codestyle`: OK.
- `make htmlonly`: rc 0, and `sphinx_warnings.out` is empty.
- Dev-suite files compile (`py_compile`).
- Release notes reviewed.
  - The entries are Documentation, Functionality, Instrument (Kast), Script
    (`--config`), Testing, Under-the-hood, and two Bug Fixes.
  - The blank lines between my Bug Fixes bullets were removed, to match the
    file.
- **Breaking changes: none.**
  - No script or option was removed or renamed.
  - There are no input-file or datamodel changes.
  - `spectrograph_support.match_header_name` now takes a header instead of a
    string; that is an undocumented API, so not breaking under
    `doc/installing.rst`.
  - `pypeit_ql` without `--raw_files` now also picks up `.fits.gz` (and the
    spectrograph's other allowed extensions).  That is a behavior change,
    listed as a bug fix.

Stopped for review.  The remaining item is the interactive walk-through
with the checklist.

### 2026-12-13 — Explore #1 (Opus 5.5)

Answered E1–E3 in Q&A/Exploring, Round 1.  No code was changed.

- **E1 (2D reductions).**
  - QLView has no spec2d display.
  - `pypeit_show_2dspec <spec2d> --no_clear` works in the same Ginga (both
    use RC port 9000).
  - Found: without `--no_clear`, the script deletes every channel,
    including QuickLook (`show_image(clear=True)` → `clear_all()`).
  - Offered a docs note, a "Show 2D" button, or both.
- **E2 (1D docs).**
  - The only user-level description is in `quicklook_viewer.rst` (the
    Typical Workflow steps); the plugin docstring in `spec1dview.py`
    covers the rest of the controls.
  - Pointed to `pypeit_show_1dspec`, and offered a "Spec1D viewer"
    subsection.
- **E3 (fonts).**
  - The text on the image is hard-coded: 10 pt for slit names and RMS lines,
    8 pt for trace names.
  - Ginga's `font_scaling_factor` applies only to GTK widgets;
    `QT_SCALE_FACTOR` scales the Qt panel (untested here).
  - Asked which labels were meant, and proposed a `label_fontsize`
    config/Settings option.

### 2026-12-13 — Prep-Design #7 (Opus 5.5)

Read the Explore #1 answers.
- E1 "both" was read as (c), the button plus the docs note.
- E2: a standalone Spec1D viewer document.
- E3: (1), the labels on the image.

No code was changed.

- **Design**:
  - The header notes the new sections.
  - §7 "Show 2D" (proposed).
  - §8 `label_fontsize`.
  - §9 the Spec1D viewer document.
- **Prompts**: new Build #6 (`label_fontsize`) and Docs #1
  (`doc/spec1d_viewer.rst`).  The Show 2D Build prompts wait for the
  answers to Q19–Q24, as asked.
- **Q&A/Design Round 7**:
  - Q19: the display approach.  I recommend (a), running
    `pypeit_show_2dspec` in a subprocess.
  - Q20: CoAdd2D.
  - Q21: channel prefix.
  - Q22: `--spat_id`.
  - Q23: protecting the QuickLook channel from the script's clear.
  - Q24: a new `--port` option.
- Facts checked for the design:
  - `pypeit_show_2dspec` deletes all channels unless `--no_clear`
    (`show_image` → `clear_all`).
  - Ginga sets `grc.default_rc_port` from `--rcport` inside its own process,
    so the plugin can find its port.
  - `connect_to_ginga` takes `port`, but the script does not expose it.
  - `det_label` gives `DET01`/`MSC01`, matching the spec2d detector names.
  - `pypeit_show_1dspec` uses Spec1dView on a `Spec1d` channel.
  - The quicklook page is in the `doc/index.rst` toctree.

### 2026-12-13 — Docs #1: Spec1D viewer document (Opus 5.5)

**New page `doc/spec1d_viewer.rst`** ("Spec1D Viewer").  It was written from
the code of `spec1dview.py`, `pypeit_modes.py` (the `spec1d` mode),
`display.show_1dspec` and `scripts/show_1dspec.py`; where the plugin's
docstring disagreed with the code, the code was followed.  Sections:
- Overview: what it does, and the LRIS figure, reused.
- Opening the viewer, three ways:
  - QLView "Show" / "Show CoAdd2D", which open a `Spec1D_<reduction>`
    channel with starting state OPT, counts, unmasked;
  - `pypeit_show_1dspec`, which opens a `Spec1d` channel.  Each option is
    explained, and the different masked default is noted;
  - Ginga's "Operation" button → PypeIt → Spec1dView.  This path is from the
    Ginga source, not tried in the GUI.
- Controls:
  - File group: 1D file, Extensions, Extension, Extraction, Fluxed, Masked,
    Plot Error.  For each: what it does, and when it is disabled.
  - Lines group: Z and the 8 built-in line lists.
  - The smoothing toolbar: the FWHM steps of 1, then +0.5 px.
  - Result, Close and Help.
- Interacting with the plot:
  - entering and leaving the mode, and `h` for help;
  - the most useful zoom and pan keys, with a link to the full list in
    `out_spec1D.rst`;
  - the smoothing keys `s`/`a`/`A`;
  - a step-by-step line fit (`[`, `]`, `\`, `f`, `c`).
- Object traces in the quicklook viewer: the cyan/orange highlight follows
  the selected extension.

**Links.**
- `doc/index.rst` toctree: "Spec1D Viewer", after "Quicklook Viewer".
- `quicklook_viewer.rst` Spec1D step → the new page.  A
  `.. _qlview-workflow:` label was added to Typical Workflow, for the link
  back.
- The `pypeit_show_1dspec` section of `out_spec1D.rst` → the new page.
- Release notes: a Documentation Updates entry.

**Build.**  `make htmlonly` rc 0 and `sphinx_warnings.out` empty.  The
page's links resolve, and the index, quicklook and out_spec1D pages link to
it.

**Screenshot (for you to take).**  The LRIS figure is reused.  A Kast figure
would help the "Fitting a line" section: the user-kit b27 spec1d, with
Line lists = `Galaxy` at the object's z and one fitted line.  Ginga cannot
draw the plugin offscreen in a useful way, so I didn't make one.

**Issues found in the plugin (reported, not fixed).**
1. **Key `'` (single quote, "set X range to region") does nothing.**  It is
   in the `Spec1DMode` docstring and in `out_spec1D.rst`, and
   `kp_cut_x_range` exists, but there is no binding in `self.actions`.
   The new page leaves it out.
2. **The smoothing keys `s`, `a` and `A` work but are undocumented** in the
   mode docstring and in `out_spec1D.rst`.  They are now documented on the
   new page.
3. **The plugin docstring, which "Help" shows, is out of date.**
   - It lists "Update z", "Enter" and "Clear" buttons that do not exist.
   - It does not mention smoothing, the "Plot Error" checkbox, or line
     fitting.
4. `pypeit_show_1dspec`:
   - `-m/--unmasked` says "Only show the unmasked data.  (default: True)".
     That is the reverse of what the flag does: it turns zeroing off.
   - Its masked default (True) differs from the plugin and QLView default
     (False).
5. `pypeit_show_1dspec --obj <unknown name>` fails with an `IndexError`
   (`np.where(...)[0][0]`), not the intended `PypeItError`.
6. "Masked = True" sets bad pixels to zero rather than hiding them, so they
   plot as dips to zero.  This is documented on the page as is.
7. `out_spec1D.rst` says `pypeit_show_1dspec` can show "1D coadds", but the
   script's help says it does not work with `coadd_1dspec` output.  The new
   page follows the script.
8. The line-list menu order comes from an unsorted `glob` in
   `utils.get_line_list_names` (AGENTS: always sort listings).
9. Minor code issues:
   - `clear_markers` is defined twice;
   - the fit path's tag is `'mark_{name}_fit'`, without the `f` prefix;
   - a non-numeric Z raises an uncaught `ValueError`;
   - smoothing convolves σ directly (there is a TODO in the code).

Stopped for review.

### 2026-12-13 — Build #6: `label_fontsize` setting (Opus 5.5)

**Code.**
- `slit_overlay.py`:
  - `SlitOverlay.build(..., fontsize=10.)` sets the slit-label size.
  - New `set_fontsize(fontsize, canvas)` resizes every slit label, including
    hidden ones, and redraws.
- `qlview.py`:
  - New attributes: `label_fontsize = 10.`, and `_rms_labels`, which keeps
    the RMS `Text` objects.  `_rms_labels` is reset wherever the slit canvas
    is cleared (render, and a configuration change on opening a raw file).
  - New `set_label_fontsize(value, source=None) -> bool`:
    - it accepts a number or a string;
    - a non-numeric, non-finite or ≤ 0 value logs "Invalid label font size
      …" (naming the config file when there is one), keeps the current size,
      and returns False;
    - otherwise it resizes the slit labels, the RMS lines and the trace
      names of every reduction, and redraws.
  - New `_trace_fontsize(size)`: `max(6, size - 2)`.
  - `load_config` reads `label_fontsize` if present (missing → unchanged);
    "Save Default Config" writes it.
  - Settings dialog: a new "Display" group with "Label Font Size (pt):",
    applied on OK via `set_label_fontsize`.  The label is title case, to
    match the dialog's other fields.
  - New labels use the size: `overlay.build`, the RMS text and the trace
    names.  The RMS line spacing scales with `label_fontsize / 10`, so
    larger text does not overlap.
  - The docstrings of `load_config` and `create_config_cb` were updated.

**Tests** (`pypeit/tests/test_qlview_workflow.py`, 11 new):
- `test_load_config_label_fontsize`: read, and missing → kept.
- `test_load_config_label_fontsize_invalid`, ×5 (`big`, `0`, `-3`, `nan`,
  empty): the size is kept, and the warning names the file.
- `test_save_label_fontsize`.
- `test_slit_overlay_fontsize`: the real `SlitOverlay` with a stand-in
  slit set and canvas; build size, then `set_fontsize` including hidden
  labels.
- `test_trace_fontsize`: the 2 pt offset, and the minimum of 6.
- `test_set_label_fontsize_resizes_labels`: slit, RMS and trace labels are
  resized, the trace canvas is redrawn, and an invalid value changes
  nothing.

The existing stand-ins were updated for the new attribute and argument.
`test_save_default_config` now also checks that `label_fontsize` is saved.

The modal Settings dialog itself is not unit-tested: it is a blocking
`exec_()`.  The logic it calls is `set_label_fontsize`, which is tested.

**Checks.**
- The qlview tests: 212 passed.
- Real headless Ginga (scratch `smoke_fontsize.py`, Kast b27 with the
  user-kit calibrations):
  - `label_fontsize = 16` in the config is applied;
  - `set_label_fontsize(22)` → True, and `'x'` → False with 22 kept;
  - images saved at 10 and 22 pt show the slit label (yellow) and the RMS
    line (cyan) resized in place.
- Observation: at 22 pt the vertical slit label runs past the top edge of the
  image at fit-zoom.  It is anchored at 85% of the rows and grows upward.
  The docs say large sizes can run off the image.
- `make htmlonly`: rc 0, with 0 warnings.

**Docs and release notes.**
- `quicklook_viewer.rst`:
  - Configuration File: the key is described and added to the example.
  - Settings Dialog: a new "Label Font Size (pt)" entry, and the saved
    settings list updated.
  - A paragraph on `QT_SCALE_FACTOR` for the panel fonts.
- Release notes: a Functionality entry.
- The `qlview_settings_dialog.png` figure no longer shows the new Display
  group.  It needs a new screenshot (for you to take).

Stopped for review.

### 2026-12-13 — Prep-Design #8 (Opus 5.5)

Read A19–A24:
- (a) run the script;
- (a) a separate CoAdd2D button;
- no prefix, and overwriting is OK;
- the whole detector;
- do not change the script's clearing;
- `--port` is OK.

No code was changed.

- **Design §7 rewritten** to the agreed design.  It covers the buttons, the
  spec2d discovery, the exact command, the channels, the RC port, the
  `--port` plumbing, errors, the remote backend, docs and tests.
- **Build prompt #7** ("Show 2D").  It uses the answers to Q25–Q26, or the
  recommended ones if those are not answered first.
- **Q&A Round 8**:
  - Q25: overlays pile up when the unprefixed channels are reused.
    Recommended: the button deletes the four 2D channels before running the
    script.
  - Q26: the remote backend.  Recommended: keep the buttons and document the
    shared-filesystem need, as for "Show".
- Facts checked:
  - `show_image` calls `connect_to_ginga()` with no port, and the default
    port is bound at import.  So `--port` must be passed through
    `show_image`, not only set on `connect_to_ginga` in the script.
  - `show_slits` and `show_trace` only clear the canvas when `clear=True`,
    which the script does not pass.  That is the basis of Q25.
  - The RC global plugin stores its port as `.port`.
  - `make html` regenerates the script help with
    `doc/scripts/write_script_help.py`; `htmlonly` does not.

### 2026-12-13 — Build #7: "Show 2D" button (Opus 5.5)

A25: delete the channels first.  A26: the recommendation (keep the buttons,
document the shared-filesystem need).

**`pypeit/display/display.py`.**
- `connect_to_ginga(port=None)`:
  - None now means Ginga's default, read *when called*.  Before, the
    default was bound at import.
  - Callers that pass a port are unaffected.
- New `port=None` keyword:
  - `show_image` passes it to `connect_to_ginga`, and to `clear_all` when
    `clear=True`, so `--port` without `--no_clear` cannot clear a different
    Ginga.
  - `clear_all` passes it to `connect_to_ginga`.

**`pypeit/scripts/show_2dspec.py`.**  The new `--port` option (default
None) is passed to the initial `connect_to_ginga` and to all five
`show_image` calls (MASK, sciimg, skysub, sky_resid, resid).  Nothing else
changed (A23).

**`pypeit/display/qlview/qlview.py`.**
- Row:
  - "Show 2D" sits between "Show Traces" and "Show".
  - CoAdd2D runs also get "Show CoAdd2D 2D", before "Show CoAdd2D".
  - Both have tooltips and start disabled.
  - `_make_reduction_row` takes `det_label` and `run_dir`, passed by
    `reduce_slit_cb`.
  - The control dict gains `btn_2d`, `btn_coadd2d_2d`, `spec2d_path`,
    `coadd_spec2d_path`, `det_label` and `run_dir`.
- Poll:
  - when the spec1d is found, it globs `*/Science/spec2d*.fits*` and enables
    "Show 2D";
  - in CoAdd2D phase 2, it globs `*/science_coadd/spec2d*.fits*`.
- `show_spec2d_cb(w, *, redux_id, coadd=False)`:
  - It is ignored while the display is already running, and logs an error
    if the file is missing.
  - It deletes the existing `spec2d_channel_names(det)` channels,
    case-insensitively against `fv.get_channel_names()`.
  - It runs `pypeit_show_2dspec <spec2d> --no_clear --det <det> --port
    <port> --log_file None` with `Popen`:
    - the script is taken from the environment's `bin`, falling back to
      `shutil.which`;
    - the working directory is the run directory;
    - output goes to `show_2dspec[_coadd2d].log`;
    - the button is disabled while it runs.
  - A 1 s timer (`_check_spec2d_display`) re-enables the button when the
    script exits.  A non-zero exit logs an error naming the log, and sets
    the row text to "2D display failed".
- `_rc_port()` reads `fv.gpmon.get_plugin('RC').port`, falling back to
  `grc.default_rc_port`.
- The new static method `spec2d_channel_names(det_label)` gives the four
  channel names.
- `status()` reports `spec2d_path` and `coadd_spec2d_path`.
- `stop()` cancels the display timers and closes the logs.  Running scripts
  finish on their own.

**Tests.**
- `pypeit/tests/test_qlview_workflow.py`, 8 new tests, and the status test
  updated:
  - `test_show_2d_enabled_with_spec2d`: both phases, the buttons and the
    status paths;
  - `test_show_2d_command`:
    - only `sciimg-DET01` and `resid-DET01` are deleted; QuickLook, Spec1D
      and `sciimg-DET02` are kept;
    - the exact command (no `--prefix` or `--spat_id`), the working
      directory and the log;
    - the button is disabled, and a second press while running is ignored;
  - `test_show_2d_exit` ×2: exit 0 leaves the status text alone; exit 1
    sets "2D display failed"; the button is re-enabled in both;
  - `test_show_2d_coadd` and `test_show_2d_missing_file`;
  - `test_show_2dspec_port`: the parser, and `show_image` → the port;
  - `test_connect_to_ginga_default_port`: the default is read at call time.
- Dev `test_qlview_kast.py` end to end, extended:
  1. "Show 2D" makes the four channels, and QuickLook is kept;
  2. a repeat press is retried until accepted (it deletes the channels at
     once), and then gives the same channel set;
  3. `show_2dspec.log` is written.
  - The RC caller now passes keyword arguments.
- Results:
  - qlview, display and script tests: 222 passed;
  - full `pytest pypeit/tests`: 1229 passed;
  - dev `test_qlview_kast.py`: 30 passed (36 s, with the calibrations
    built).

**Manual check** (headless Ginga, scratch `smoke_show2d.py`): b27 reduced →
`spec2d_path` set.
- "Show 2D" took 4.1 s, and a second press 3.0 s.
- The channels afterwards were `Image`, `QuickLook`, `resid-DET01`,
  `sciimg-DET01`, `sky_resid-DET01` and `skysub-DET01`, with no duplicates.
- The saved `sciimg-DET01` image shows the slit edges, `S175`, and a single
  trace `SPAT0176-SLIT0175-DET01`.  The overlays were not doubled after the
  second press.
- A run against a bad port exits 1 with the traceback in the log.
  - Found: the script then *starts its own Ginga* on that port (it calls
    `connect_to_ginga(allow_new=True)`).
  - From the viewer the port is always the viewer's own, so this does not
    arise there.
  - I stopped the stray test Ginga I had started this way.

**Docs.**
- `quicklook_viewer.rst`:
  - the workflow steps mention the buttons;
  - new "Viewing the 2D Reduction" subsection (`qlview-show2d`):
    - what is shown and the channel names;
    - the command the viewer runs, the log, and the replacement behavior;
    - the manual `--no_clear` command, with a warning about clearing;
    - the remote backend's shared-filesystem need;
  - the developer data flow has a "2D display" step.
- `doc/help/pypeit_show_2dspec.rst` regenerated, showing `--port`.  The
  generator also rewrote `run_pypeit.rst`, but only the local version
  string, so I restored it.
- Release notes: a Functionality entry ("Show 2D"), and a Script Changes
  entry (`--port`).
- `make htmlonly`: rc 0.  The only warning is an intersphinx timeout reaching
  docs.scipy.org (the network), not from these changes.
- The figure `qlview_reducing_buttons.png` predates the button; its caption
  says so.

**Breaking changes: none.**
- `--port` and the `port` keywords are additive.
- `connect_to_ginga`'s default is the same port, now read at call time.

Stopped for review.

### 2026-12-13 — Build #8: "Show" → "Show 1D" (Opus 5.5)

- `qlview.py`: the reduction-row button that opens the spec1d in the Spec1D
  viewer is now labeled "Show 1D".  The module notes and the docstrings of
  `_check_reduction_complete`, `_make_reduction_row` and `show_spec1d_cb`
  were updated.  The internal names (`btn_show`, `control["button"]`) are
  unchanged.
- Docs:
  - `quicklook_viewer.rst`: the workflow steps, two figure captions, the
    remote-backend note, and the developer data flow;
  - `spec1d_viewer.rst`: "Opening the Viewer".
- Release notes: the rename is added to the "Show 2D" Functionality entry.
- No test referred to the label.
- Checks: qlview tests 220 passed; `make htmlonly` rc 0, with only the
  network intersphinx warning.
- Not changed, for you to decide:
  - "Show CoAdd2D" keeps its label; "Show CoAdd2D 1D" would parallel "Show
    CoAdd2D 2D".
  - The screenshots `qlview_reducing_buttons.png` and
    `qlview_reduced_buttons.png` still show "Show".
