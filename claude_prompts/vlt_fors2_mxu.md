# Develop the VLT/FORS2 spectrograph with MXU mode

## Goals

We wish to develop the VLT/FORS2 spectrograph with MXU mode for PypeIt.  

## Context

The users manual for VLT/FORS2 is available at:

`PypeIt/PypeIt-development-suite/pypeitdev/vlt_fors2/VLT-MAN-ESO-13100-1543_P116.pdf`

and `https://www.eso.org/sci/facilities/paranal/instruments/fors/doc/VLT-MAN-ESO-13100-1543_P116.pdf`

## Claude

### Skills

Consider using the skills in PypeIt-development-suite/.claude/skills/

## Coding

See the files `AGENTS.md` and `CLAUDE.md` in 
`Projects/PypeIt/PypeIt` for a discussion of best coding practices
for PypeIt development.

## Testing

If you need to test the code: 

- use the files in PypeIt-development-suite/RAW_DATA/vlt_fors2/MXU/
- run on the "pypeit14" conda environment.

## Prompts

### Prep

1. Begin by examining the files in PypeIt-development-suite/RAW_DATA/vlt_fors2/MXU/ and consider what changes will need to be made to the `VLTFORSSpectrograph` spectrograph class to handle the MXU mode (found in `PypeIt/pypeit/spectrographs/vlt_fors.py`).  In particular, whether we will need to make a new child of the `VLTFORSSpectrograph` class to handle the MXU mode.  Discuss this with me
in the `Q&A/Prep` section.  
Use Opus 5.5. Log your work

2. I have read your response and have answered the first round of questions.
Read my responses and see if you have any additional questions.
If so, put them in the `Q&A/Prep` section.
Use Opus 5.5. Log your work

3. I have read and answered the second round of questions.
Read my responses and see if you have any additional questions.
If so, put them in the `Q&A/Prep` section.
Use Opus 5.5. Log your work

4. I have read and answered the third round of questions.
Now generate a series of prompt commands under `Prompts/Development` to 
develop the code to handle the MXU mode.  
I will then proceed to execute them in order.
Use Opus 5.5. Log your work

### Development

The design decisions are recorded in Q&A/Prep (answers 1–14).  General rules
for every prompt below:

- Follow `PypeIt/AGENTS.md`.
- Work on the current branch and do not run any git operations; the developer
  does those.
- Run in the `pypeit14` env with `PYPEIT_DEV` exported to the Mac path.
- Write scratch reductions under
  `PypeIt-development-suite/REDUX_OUT/vlt_fors2_mxu_dev/`.
- At the end of each prompt:
  - Record results and any questions in a new `Q&A/Development` subsection
    for that prompt.
  - Add a Logs entry.
  - Stop for review.

1. **Metadata and parameters.**  In `pypeit/spectrographs/vlt_fors.py`:
   - Add `self.meta['mode']` from `HIERARCH ESO INS MODE`.
   - In `compound_meta('decker')`, add an `MXU` branch that returns
     `HIERARCH ESO INS MASK ID` verbatim.  Replace the nested bare
     `try/except KeyError` chain in the `LSS`/`MOS` branch with explicit
     `in header` checks, keeping the same precedence.
   - In `config_specific_par`, replace the `'lSlit' in decker or 'LSS' in
     decker` test with a test on `mode == 'LSS'`.  First check that this
     selects the same frames for every existing FORS2 dev-suite setup.  Where
     it does not, report it rather than silently changing behavior.
   - Update the class `comment` to mention MXU.

   Do not add `mode` to `configuration_keys`.  Verify as follows:
   - Run `pypeit_setup -c all` on `RAW_DATA/vlt_fors2/MXU`.
   - Run it again on each existing `RAW_DATA/vlt_fors2/*` setup.
   - Diff each existing setup's configuration and frame typing against its
     `.pypeit` file in `pypeit_files/`.

   Use Opus 5.5.  Log your work.

1b. I have answered the questions from prompt 1.  I wish to discuss further
the "breaking change" question.  Please clarify further in the Q&A/Development section.
Use Opus 5.5.  Log your work.

2. **Baseline reduction without design matching.**  Reduce the MXU data with
   `run_pypeit` and `slitedges.use_maskdesign = False` set explicitly in the
   `.pypeit` file.  Use the `diagnose-reduction` skill to assess the results:
   - Edge tracing: are all 9 CHIP2 slits found (120, 121, 109, 122, 123, 108,
     107, 111, 126)?  Pay attention to 107 and 108, which have truncated
     spectra.
   - Flats and tilts.
   - The 300V `full_template` wavelength solution, given the per-slit `XPOS`
     shifts.
   - Object finding and extraction.

   If a parameter change is needed, put it in `config_specific_par` under
   `mode == 'MXU'`.  Report whether deferred question 13 (per-slit spectral
   extent from `XPOS`) now needs doing.  Use Opus 5.5.  Log your work.

3. **`get_slitmask` from the header.**  Implement
   `VLTFORS2Spectrograph.get_slitmask(filename, det=1)`.  It builds a
   `SlitMask` from the `HIERARCH ESO INS MOSn {RA, DEC, XPOS, YPOS, WID, LEN,
   POSANG, SHAPE}` cards, with these rules:
   - Slit IDs are the integers `n`.
   - Apertures with `LEN ≤ 1"` are alignment (`align=True`); all others are
     science.
   - `onsky` holds the slit RA, Dec, `LEN`, `WID` and PA.
   - `objects` has one entry per science slit:
     - RA/Dec at the slit center.
     - Top/bottom distances `LEN/2`.
     - Name `f'{mask_id}_{n}'`, where `mask_id` is `INS MASK ID` without the
       leading `+`.
   - `mask_radec` is the mean slit position or the pointing; choose and
     document which.
   - Derive `posx_pa` from `INS MASK POSANG`.  Prep found the sky rotation of
     the mask to be −(90° + POSANG).  Check the sign of `posx_pa` against
     PypeIt's definition (the PA of +x spatial in the PypeIt orientation) and
     against the DEIMOS/GMOS implementations.
   - Exclude non-`STRAIGHT` slits with a warning.
   - Only `INS MODE = MXU` is supported; raise a `PypeItError` otherwise.

   Add a unit test in `pypeit/tests/`.  It uses a header-only FITS file made
   from `science.fits` (primary header, no data) and saved under
   `pypeit/data/tests/`.  It checks the 26 slits, the 6 alignment apertures,
   the object names, and the round trip between `XPOS`/`YPOS` and slit RA/Dec
   (1.894"/mm, 0.2" tolerance).  Use Opus 5.5.  Log your work.

4. **`get_maskdef_slitedges` and MXU defaults.**  Implement
   `VLTFORS2Spectrograph.get_maskdef_slitedges(...)`, following the
   GMOS/MOSFIRE interface.
   - Predict the edges in raw rows as
     `(CRPIX2 − 1) − (YPOS ± LEN·cos(POSANG)/2 / s) · s_pix`.  Here `s` is
     1.894"/mm (528 µm/arcsec, manual §2.3.1) and `s_pix` is
     `1 / (platescale × binspat)`.  Convert to PypeIt's spatial orientation for
     this detector (`specaxis=1`, no flip) and confirm the left/right
     (bottom/top) convention against `EdgeTraceSet.maskdesign_matching`.
   - Slits predicted off the detector must be handled the way the existing
     implementations do (check how `omodel_bspat == -1` is used).
   - Return `sortindx` and the `SlitMask`.
   - In `config_specific_par`, for `mode == 'MXU'`, set
     `calibrations.slitedges.use_maskdesign = True` and
     `reduce.slitmask.assign_obj = True`.  Leave `extract_missing_objs` and
     `obj_toler` at their defaults.

   Extend the unit test so that the predicted CHIP2 slit centers from
   the header-only file match the flat-field measurements in Prep to within a
   few pixels.  Use Opus 5.5.  Log your work.

5. **Reduction with design matching.**  Rerun the MXU reduction with the new
   defaults and check:
   - The `maskdef_designtab` and the slit-to-`maskdef_id` assignment (the 9
     CHIP2 slits).
   - The cross-correlation rms and offset.
   - The `spec1d` object names (`922212_1xx` or `SERENDIP`) and their RA/Dec.
   - That traces, wavelengths and extractions match the baseline from
     prompt 2.

   If edge tracing struggles, revisit question 13 with the developer before
   implementing `maskdef_spec_minmax`.  Use Opus 5.5.  Log your work.

6. **Dev-suite setup.**  Use the `add-devsuite-setup` skill.
   - Add the `MXU` setup for `vlt_fors2`: a `.pypeit` file in
     `pypeit_files/` and an entry in `test_scripts/setups.py`.
   - Run the `vlt_fors2` setups with the `run-dev-suite` skill (`reduce`, plus
     any other test types the existing FORS2 setups use) to check for
     regressions from prompts 1–4.

   Use Opus 5.5.  Log your work.

7. **Documentation and release notes.**
   - Create `doc/spectrographs/vlt_fors2.rst` and add it to the spectrographs
     toctree.  It covers:
     - the supported modes (LSS, MOS, MXU), and that each chip is a separate
       file, so CHIP1 and CHIP2 are reduced independently;
     - `decker = INS MASK ID` for MXU, and the new `mode` column;
     - design matching from the `INS MOSn` header cards;
     - the reference slits and the `LEN ≤ 1"` alignment rule;
     - object naming `<maskid>_<slit>`: the expected position is the slit
       center, and targets more than `obj_toler` from it are labeled
       `SERENDIP`;
     - that curved and circular slits are not matched;
     - that `extract_missing_objs` is off by default.
   - Add VLT/FORS2 (MXU) to the `slitmask_info_instruments` list in
     `doc/calibrations/slit_tracing.rst`.
   - Use the `update-changelog` skill to add entries to
     `doc/releases/3.1.0dev.rst`, including a **Breaking Changes** entry for
     the new `mode` metadata column.
   - Rebuild with the `build-docs` skill (`make htmlonly`) and fix any
     warnings in the new pages.

   Use Opus 5.5.  Log your work.

8. **Final checks.**
   - Run `pytest pypeit/tests` for the affected tests and `tox -e codestyle`.
   - Run `/code-review` on the diff and fix confirmed issues.
   - Confirm that `vlt_fors.py` changes follow `AGENTS.md`: keyword arguments,
     explicit conditions, NumPy docstrings, ≤99-character lines.
   - Summarize the change set for a pull request into `develop`.  List the
     breaking change and the new test data file.

   Use Opus 5.5.  Log your work.

## Q&A

### Prep

**Prompt 1 — Claude (Opus 5.5), 2026-12-06**

#### What the MXU files contain

Three frames: `science.fits`, `arc.fits`, `flat.fits`.  Each has one HDU,
`EXTNAME=CHIP2`.  There is no CHIP1 file.

| | science | arc | flat |
|---|---|---|---|
| `OBJECT` | MXU1 | WAVE,LAMP | FLAT,LAMP |
| `DPR CATG/TYPE/TECH` | SCIENCE/SKY/MXU | CALIB/WAVE,LAMP/MXU | CALIB/FLAT,LAMP/MXU |
| `INS MODE` | MXU | MXU | MXU |
| `INS GRIS1 NAME/WLEN` | GRIS_300V / 584.9 | same | same |
| `INS MASK NAME/ID` | M007auto_pos / +922212 | same | same |
| binning, readout | 2x2, 100Kps/2ports/high_gain | same | same |
| shape | (1034, 2048) | same | same |

- The detector format matches the existing dev-suite LSS/MOS data: same MIT
  chips, same readout mode, same binned shape, `PRSCY=OVSCY=5`.  The current
  CHIP2 `DetectorContainer` should work unchanged.  One aside: the header gives
  `CONAD=0.74` e-/ADU and we hard-code `gain=0.70`.  This is consistent, so
  there is nothing to fix.
- The frame-typing cards (`DPR CATG`, `OBJECT`) take the same values that
  `check_frame_type` already handles, so frame typing should work unchanged.
- The `300V` grating already has a full-template arxiv (`vlt_fors2_300V.fits`).
- The cards used for LSS/MOS are all absent: `INS SLIT NAME`, `INS MOS CHECKSUM`,
  `SEQ SPEC TARG` and `INS SLIT POSANG`.
- **The headers carry the full slit-mask design.**  Each aperture `n` from
  101 to 126 has these cards: `ESO INS MOSn {RA, DEC, XPOS, YPOS, WID, LEN,
  WIDTH, POSANG, SHAPE}`.  `WID`/`LEN` are in arcsec, and `XPOS`/`YPOS`/`WIDTH`
  are in mm in the focal plane (about 1.9"/mm).
  - Apertures 101–106 are 0.5"x0.5" holes.  They share one `YPOS` (12.8 mm)
    and are evenly spaced in `XPOS`, so they look like reference holes.
  - Apertures 107–126 are 20 science slits, 1.2" wide and 7.5–14" long, all
    `STRAIGHT` with `POSANG=0`.
  - `XPOS` spans ±74 mm.  Slits are therefore offset in the dispersion
    direction, and their wavelength coverage will differ.
- A quick profile of the flat (spatial axis is axis 0, `specaxis=1`) shows
  roughly 8–10 illuminated slits on CHIP2, between rows 316 and 1018.  This is
  consistent with CHIP2 seeing the ~10 slits that have `YPOS<0`.  I have not
  confirmed it carefully.

#### How the current code fails

`pypeit_setup -s vlt_fors2 -r .../MXU -c all` fails immediately:

```
File ".../vlt_fors.py", line 147, in compound_meta
PypeItError: PypeIt does not currently support VLT/FORS2 'MXU' data reduction.
```

`compound_meta('decker')` only handles `INS MODE` values `LSS`, `MOS` and
`IMG`.

#### Do we need a new child class?  My recommendation: **no**

The changes needed are small and local, and they fit naturally inside
`VLTFORS2Spectrograph`:

1. **`compound_meta('decker')`**: add an `MXU` branch.  Candidates for its
   value:
   - `INS MASK NAME`, here `M007auto_pos`.  This is human-readable, but it looks
     auto-generated and may not be unique across programs.
   - `INS MASK ID`, here `+922212`.  This is probably unique, but opaque.
   - A combination of the two.

   Unrelated to MXU, the `MOS` branch has bare `try/except KeyError` chains
   that I would tidy at the same time.
2. **`config_specific_par`**: branch on mode, not on substrings of the decker
   name.  The current test is `'lSlit' in decker or 'LSS' in decker`, and an
   MXU mask name could contain anything.  There is already a core metadata key,
   `mode` ("Observing mode", `core/meta.py:229`), so I would add
   `self.meta['mode'] = dict(ext=0, card='HIERARCH ESO INS MODE')`.  MXU-specific
   slit-edge parameters then go under `mode == 'MXU'`, e.g. a minimum slit
   length to reject the 0.5" holes, and perhaps `sync_predict`/`minimum_slit_gap`
   tuned for short, closely packed slits.
3. **Wavelength calibration**: no change is expected, since 300V
   `full_template` cross-correlates each slit.  However, the ±74 mm `XPOS`
   spread may put some slits' coverage partly outside the template, so this
   needs checking on the data.
4. **Optional, later: slit-mask design matching.**  The header contains
   everything needed to implement `get_slitmask` / `get_maskdef_slitedges`.
   That would give slit IDs, object RA/DEC and names in `spec1d`, plus help
   with missed or extra edges.  We would not need an external mask file,
   unlike DEIMOS or LRIS.

Why not a subclass:

- PypeIt's precedent is one class per instrument (or detector/arm), with modes
  handled inside it.  DEIMOS, LRIS, GMOS and MOSFIRE all support longslit plus
  slit-mask design matching in a single class.
- A new class would need its own `name` (e.g. `vlt_fors2_mxu`).  Users would
  then have to choose the spectrograph by observing mode, even though
  detectors, gratings, templates and frame typing are identical.  Mixed nights
  (an MXU science frame plus an LSS standard) would also become awkward.
- Whether a frame is MXU is already known per frame from `INS MODE`, so the
  spectrograph class does not need to encode it.

A subclass would only be worth it if MXU needed a different pypeline or
detector model, and it needs neither.

#### Questions for you

1. Do you agree with keeping MXU in `VLTFORS2Spectrograph`?
>A. Yes, keeping MXU in `VLTFORS2Spectrograph` is the best option.
2. What should `decker` be for MXU: `INS MASK NAME`, `INS MASK ID`, or both
   combined?
>A. INS MASK ID
3. Should I add `mode` as a metadata key, and convert the LSS check in
   `config_specific_par` to use it?  This changes the `.pypeit` table columns
   and could count as a breaking change, so it would be noted in the release
   notes.
>A. Yes, add `mode` as a metadata key, and convert the LSS check in `config_specific_par` to use it.
4. Is slit-mask design matching (`get_slitmask` / `get_maskdef_slitedges`
   from the `ESO INS MOSn` cards) in scope now, or a later step?  The same
   cards appear to exist for MOS (`INS MOSn POS`), but in a different form.
>A. It is in scope
5. The data are CHIP2 only.  Is that intentional for the dev-suite setup, or
   will CHIP1 frames be added?
>A. We will only have CHIP2 frames for the dev-suite setup, but do not prohibit
one from using CHIP1 frames.

**Prompt 2 — Claude (Opus 5.5), 2026-12-06**

Thanks.  Here is the plan I take from your answers:

- MXU stays in `VLTFORS2Spectrograph`.
- `decker` is `INS MASK ID` for MXU.
- `mode` is added from `INS MODE`.  The LSS check in `config_specific_par`
  will use it, and the change goes in the release notes as breaking.
- Slit-mask design matching is in scope.
- The dev-suite setup is CHIP2 only.  Nothing in the code will assume CHIP2.

Before writing code, I read how design matching works in PypeIt (GMOS, MOSFIRE,
and `EdgeTraceSet.maskdesign_matching`).  It needs two things from the
spectrograph:

- `get_slitmask`, which builds a `SlitMask`: slit IDs, align/science flags,
  slit on-sky center/length/width/PA, and an `objects` table with object name,
  RA/Dec, and distances from the object to the top and bottom of the slit.
- `get_maskdef_slitedges`, which predicts slit edges in spatial pixels.  These
  predictions are then cross-correlated against the traced edges, fitting an
  offset and a scale.  A simple mm→pixel mapping is therefore good enough; I
  plan to derive it from `YPOS` and `LEN`.

That leads to these additional questions:

6. **Objects in the slits.**  The `ESO INS MOSn` cards give one RA/Dec per
   slit, which I believe is the slit center, but no object names or offsets
   within the slit.  Do you have the FIMS design output for this mask (the
   `.fims` file or its catalog)?  If not, is it acceptable to do the following?
   - Assume each target sits at the RA/Dec given for its slit, with the
     top/bottom distances set to `LEN/2`.
   - Name objects after their slit (e.g. `MOS107`) or after their coordinates.

   This choice also affects `extract_missing_objs` (forced extraction at the
   expected object position).  That only works well if the object positions
   are right.

>A. We cannot assume the RA/Dec is the center of the slit.  You might be able to confirm
by checking the User manual, which I linked to in the (new) Context section.
Let us not enable `extract_missing_objs`.  I think we will keep the slit mask design
matching to be minimal. 

7. **Reference holes (101–106).**  These are the 0.5"x0.5" apertures.  I plan
   to flag them as `align=True`, not science, which drops them from
   extraction.  For this mask they appear to fall on CHIP1, which I will
   confirm.  Do you know of another convention for identifying FORS2 MXU
   reference/alignment apertures (e.g. by size)?  Or is "LEN ≤ 1 arcsec ⇒
   alignment" acceptable?
>A. Check the manual, but I think "LEN ≤ 1 arcsec ⇒ alignment" is acceptable.

8. **Default on for MXU?**  Should `config_specific_par` turn these on by
   default when `mode == 'MXU'`, as DEIMOS does?
   - `slitedges.use_maskdesign`
   - `reduce.slitmask.assign_obj`
   - `reduce.slitmask.extract_missing_objs`

   I would turn on `use_maskdesign` and `assign_obj` by default.  I would
   leave `extract_missing_objs` off unless the answer to question 6 gives real
   object positions.
>A.  Agreed. Turn on `use_maskdesign` and `assign_obj` by default but not `extract_missing_objs`.

9. **MOS mode.**  FORS2 MOS (movable slitlets) data carry `INS MOSn POS` only:
   no RA/Dec, and fixed slitlet lengths.  Should design matching cover MOS as
   well, or MXU only for now?  I suggest MXU only, leaving a hook for MOS.
>A. Only MXU for now

10. **Testing.**  For the dev suite, I would add an `MXU` setup to
    `test_setups.py` and generate the `.pypeit` file with `pypeit_setup`.  For
    unit tests, I would add a small test of the header→`SlitMask` parsing.  It
    would use a header-only FITS file in `pypeit/data/tests/` (no image data,
    so it stays small).  Is that acceptable?
>A. This is a good plan

**Prompt 3 — Claude (Opus 5.5), 2026-12-06**

Thanks.  Here is the updated plan:

- Design matching is minimal and covers MXU only.
- `use_maskdesign` and `assign_obj` are on by default for MXU;
  `extract_missing_objs` stays off.
- Apertures with `LEN ≤ 1"` are flagged as alignment.
- Testing follows the plan in question 10.

I read the manual (P116) and checked the headers and the flat against it.
Findings:

- **The 0.5" holes are ESO's pre-defined reference slits.**  Section 2.4.7
  says: "The alignment of the mask on the sky is done with user defined
  reference stars and with pre-defined reference slits on the bottom of the
  upper CCD."  Apertures 101–106 are these slits, so "`LEN ≤ 1"` ⇒ alignment"
  holds.  No user reference-star boxes appear among the `INS MOSn` cards for
  this mask.
- **The header RA/Dec are the slit centers.**  I fitted the 26
  (`XPOS`, `YPOS`) pairs to the tangent-plane offsets of their `RA`/`DEC` with
  a rotation, scale and shift.  The fit gives:
  - scale 1.900"/mm.  The manual gives 528 µm/arcsec, i.e. 1.894"/mm.
  - rotation −135.0°, i.e. −(90° + `INS MASK POSANG` = 45.04°).
  - rms 0.12".  The header RA is rounded to 1e-4 deg (≈0.36"), so the fit is
    at the rounding limit.

  The header coordinates are therefore the sky positions of the slit centers.
  As you said, they do not tell us where the target sits within the slit; the
  manual does not cover this either.
- **The mapping from mask to pixels needs only the header.**  The spatial
  direction is `YPOS`, and the dispersion direction is `XPOS`.  On CHIP2
  (2x2 binning):

  `row ≈ (CRPIX2 − 1) − YPOS × 1.90 / (0.126 × binspat)`

  This uses `CRPIX2 = 1157.7`.  It predicts the slit centers in the flat to
  about 1 pixel.  `CRPIX2` is per-chip, so the same formula should hold for
  CHIP1 without hard-coded offsets.  Field distortion is ≤0.3% at the field
  corner, and the offset+scale cross-correlation absorbs it.
- **Correction to my Prompt 1 notes.**  CHIP2 holds the slits with
  **`YPOS > 0`**, not `YPOS < 0`.  Nine slits fall on CHIP2, from top to bottom
  in the image: 120, 121, 109, 122, 123, 108, 107, 111, 126.  Their measured
  lengths match `LEN`.
  - Slit 125 (`YPOS = 7.3`) falls just off the chip.
  - The reference slits (`YPOS = 12.8`) fall on CHIP1, as the manual says.
- **Spectral truncation.**  Slits 108 and 107 (`XPOS` = 31 and 65 mm) show no
  flat-field light in columns 300–700.  Their spectra are shifted along the
  dispersion axis, so part of the detector width is empty for them.

Additional questions:

11. **Object table without target positions.**  Given minimal matching, I
    propose the following:
    - The expected object for each science slit sits at the slit-center RA/Dec,
      with top/bottom distances of `LEN/2`.
    - Its name is the slit ID, e.g. `MXU107`.  Alternatively, it could include
      the mask ID, e.g. `922212_107`.  Which do you prefer?

    With `assign_obj`, a detected object farther than
    `reduce.slitmask.obj_toler` (default 1") from the slit center is labeled
    `SERENDIP`.  It still gets RA/Dec computed from its position in the slit.
    For targets that were deliberately placed off-center, should I raise
    `obj_toler` for MXU (e.g. to 2–3")?  Or keep the default and accept
    `SERENDIP` labels?
>A. I prefer the name to include the mask ID, e.g. `922212_107`.
Keep the default and accept `SERENDIP` labels.
Let's be sure the docs for `vlt_fors2` describe this.

12. **Non-rectangular or tilted slits.**  MXU allows tilted (`POSANG ≠ 0`),
    circular and curved slits (`SHAPE`).  This mask has only
    `STRAIGHT`/`POSANG = 0`.  For minimal support, I propose:
    - `STRAIGHT` slits use their `POSANG`, with projected length
      `LEN × cos(POSANG)`.
    - Any other `SHAPE` is excluded from design matching with a warning, and
      its edges are still traced normally.

    Is that acceptable?

>A. Yes, that is acceptable.

13. **Spectral extent per slit.**  PypeIt has a `maskdef_spec_minmax` hook,
    implemented for GMOS.  It restricts each slit's spectral range using the
    design.  From `XPOS`, the dispersion and the grism range, I could predict
    each slit's spectral extent, which helps trace slits whose spectra are
    truncated, like 107 and 108.  Is this in scope for "minimal", or should I
    defer it unless the edge tracing actually struggles on these data?

>A. Defer until we see whether edge tracing struggles on these data.

14. **Small choices I will make unless you object:**
    - `decker` is the header string as is (`+922212`).
    - `mode` is a metadata key but not a configuration key.  The decker
      already separates MXU from LSS/MOS.
    - Bias frames (`INS MODE = IMG`) keep `decker = None`.
>A. That all looks good.

### Development

**Prompt 1 — Claude (Opus 5.5), 2026-12-06: metadata and parameters**

Changes in `pypeit/spectrographs/vlt_fors.py`; this is the only file changed:

- `VLTFORSSpectrograph.init_meta`: added
  `self.meta['mode'] = dict(ext=0, card='HIERARCH ESO INS MODE')`.
- `compound_meta('decker')`:
  - The new `MXU` branch returns `HIERARCH ESO INS MASK ID` verbatim
    (`+922212`).
  - In the `LSS`/`MOS` branch, the nested `try/except KeyError` is replaced
    by a loop over `INS SLIT NAME`, `SEQ SPEC TARG` and `INS MOS CHECKSUM`,
    in that order of precedence, using explicit `in header` checks.  If none
    is present, it still raises a `KeyError`, so `get_meta_value` handles the
    missing decker as before (a warning, or an error if required).
- **New `pypeit_file_keys` override** (`default + ['mode']`).  This was not
  in the plan, so here is why it is needed.  By default `mode` would
  appear neither in the `.pypeit` table nor in output headers, because it is
  neither core metadata nor a configuration key.  `pypeit_sensfunc` and
  `pypeit_setup_coadd2d` call `config_specific_par` with spec1d/spec2d files,
  and for PypeIt products `get_meta_value` reads `MODE` straight from the
  header.  With the override, `mode` is a `.pypeit` column, as agreed in
  answer 3, and is written to the output headers.
- `config_specific_par`:
  - Reads `mode`.  If it gets a `KeyError` (an *older* PypeIt output file
    without `MODE`), `mode` is set to `None` and the mode-specific settings
    are skipped.  Those settings affect only calibrations, which are not used
    in that context.
  - The long-slit test is now mode-gated; see the next point.
- Class `comment`: "Supports LSS, MOS, and MXU modes."

**`mode == 'LSS'` alone would change behavior, so I did not use it.**  I
compared the old test (`'lSlit' in decker or 'LSS' in decker`) with
`mode == 'LSS'` on every non-bias frame in `RAW_DATA/vlt_fors2/*`.  They
disagree on three frames, all with `INS MODE = MOS` and `decker =
LSS_1.0_arcsec`.  These are standards and an arc taken with the MOS slitlets
aligned as a long slit:

- `300I/FORS2.2018-12-04T00:49:39.578.fits` (STD).  The dev-suite `.pypeit`
  file overrides its decker to `lSlit1_0arcsec`.
- `600Z/FORS2.2020-11-11T08:28:07.308.fits` (STD).  The dev-suite `.pypeit`
  file **reduces this frame as the standard**.
- `600Z/FORS2.2020-11-11T10:32:30.751.fits` (arc).

The implemented test keeps the current behavior and can no longer trigger for
MXU mask IDs:

```python
mode == 'LSS' or (
    mode == 'MOS' and decker is not None and ('lSlit' in decker or 'LSS' in decker)
)
```

#### Verification

All in `pypeit14`:

- `sync_predict` is identical to the old logic on all 69 non-bias,
  non-acquisition raw frames, read from headers.  It is also identical on
  every science/standard row of the six dev-suite `.pypeit` files.  Those
  files have no `mode` column, so the code falls back to the header.
- A mock "old" PypeIt product header (no `MODE`) runs through
  `config_specific_par` without error.
- `pypeit_setup -c all` on `RAW_DATA/vlt_fors2/MXU` gives one setup (A):
  `decker: '+922212'`, `CHIP2`, `GRIS_300V`, 584.9.  The frames are typed
  `arc,tilt`, `pixelflat,illumflat,trace` and `science`, and the table has
  the new `mode` column (`MXU`).  Output is in
  `REDUX_OUT/vlt_fors2_mxu_dev/setup_check/`.
- I ran `pypeit_setup -c all` on all six existing setups and compared each
  file's decker and frame type with `pypeit_files/vlt_fors2_*.pypeit`.  Every
  difference comes from a hand edit in those files or predates this work:
  - `300i`: the hand-edited STD decker (`lSlit1_0arcsec` vs the automatic
    `LSS_1.0_arcsec`).  The automatic value was the same before this change.
  - `600z`: the science frame is hand-typed `science,arc,tilt`; automatic
    typing gives `science`.
  - `1200r`: the 2004 calibration frames have no `OBJECT` card, so automatic
    typing leaves them `None`; the dev-suite file types them by hand.  Frame
    typing was not touched.
- `pytest pypeit/tests/test_spectrographs.py pypeit/tests/test_metadata.py`:
  22 passed.  `vlt_fors.py` compiles, and no added line exceeds 99 characters.
  The other long lines in the file are pre-existing.  `flake8` is not
  installed in `pypeit14`, so I did not run `tox -e codestyle`.

#### Questions

1. Do you accept the mode-gated long-slit test above, which keeps MOS
   long-slit standards on `sync_predict = 'nearest'`?  Or do you want plain
   `mode == 'LSS'`?  That would change `sync_predict` to the default for the
   600Z standard star in the dev suite.
>A. Yes, the mode-gated long-slit test is acceptable.

2. Do you accept the `pypeit_file_keys` override, which makes `mode` a
   `.pypeit` column and an output-header card?  This is the breaking change
   for the release notes in prompt 7.
>A. Please clarify what you mean by a "breaking change" before I accept this.

**Prompt 1b — Claude (Opus 5.5), 2026-12-06: is the `mode` column a breaking change?**

Short answer: **no.**  Calling it "breaking" (in Prep Q3 and in Prompt 1
question 2) was imprecise on my part.  Checked against the project's
definition (`doc/installing.rst`, "Breaking changes"), it is a user-visible
change: it gets a normal release-note entry, not one under "Breaking Changes".

What the change does:

- `pypeit_setup` writes a new `mode` column (`LSS`, `MOS`, `MXU`, `IMG`) in the
  `.pypeit` data table for `vlt_fors2`.
- spec1d/spec2d headers gain a `MODE` card.  `subheader_for_spec` writes every
  key in `pypeit_file_keys()`.
- The setup/configuration grouping is unchanged, because `mode` is not a
  configuration key.

The definition's three criteria:

| Criterion (`installing.rst`) | Does the `mode` column meet it? | Evidence |
|---|---|---|
| An existing input file fails or must be edited | No | I loaded `pypeit_files/vlt_fors2_600z.pypeit`, which has no `mode` column, through `PypeItMetaData(..., usrdata=..., strict=True)`, as `run_pypeit` does.  It loads, and `mode` is filled from the raw headers (`LSS`/`MOS`/`IMG`).  `config_specific_par` on these rows also falls back to the header (verified in Prompt 1). |
| Output files from a previous version become unreadable | No | No datamodel changes.  `MODE` is an extra header card, not a datamodel element.  The only code that reads `MODE` from a PypeIt product is `config_specific_par`, called by `pypeit_sensfunc` and `pypeit_setup_coadd2d`.  For older products without the card, it catches the `KeyError` and skips the mode-dependent (calibration-only) settings; I tested this with a mock product header in Prompt 1. |
| A script, or one of its options, is renamed or removed | No | No script changes. |

The reverse direction is not covered by the definition: a `.pypeit` file
written by the new version, run with an *older* PypeIt.  It also works:
`PypeItMetaData.merge` adds any user column it does not recognize to the
table.  I tested this with an unknown column in a FORS2 `.pypeit` file.

One behavior difference for users: a regenerated `vlt_fors2` `.pypeit` file
has an extra column.  Anyone diffing their new file against an old one will
see it, which is why it still belongs in the release notes.

Proposed release-note wording for prompt 7, under the instrument/feature
section, not under Breaking Changes:

> VLT/FORS2: added support for MXU (mask) spectroscopy, including slit-mask
> design matching from the `INS MOSn` header cards.  For MXU data, the
> `decker` is now the mask ID (`INS MASK ID`).  The observing mode
> (`INS MODE`) is now available as the `mode` metadata key and is written to
> `vlt_fors2` PypeIt files and to output headers.

#### Question

3. With that clarification, do you accept the `pypeit_file_keys` override,
   with the change listed as non-breaking in the release notes?

>A. Yes, I accept the `pypeit_file_keys` override, with the change listed as non-breaking in the release notes.

**Prompt 2 — Claude (Opus 5.5), 2026-12-06: baseline reduction without design matching**

Run directory: `REDUX_OUT/vlt_fors2_mxu_dev/baseline/`.  The `.pypeit` file
was generated by `pypeit_setup` and given two edits:
- `[calibrations][[slitedges]] use_maskdesign = False`, as the prompt asks.
- `[baseprocess] use_biasimage = False`.  The MXU directory has no bias frames
  and the FORS2 default processing requires them, so the first run stopped in
  `check_for_calibs`.  This is a property of the data set, not of MXU, so I
  put it in the `.pypeit` file rather than in `config_specific_par`.  Overscan
  subtraction still runs.  The dev-suite `.pypeit` file (prompt 6) will need
  the same setting, unless you add biases to `RAW_DATA/vlt_fors2/MXU`.

`run_pypeit` completed in 1m18s.

| Step | Result |
|---|---|
| Edge tracing | **All 9 CHIP2 slits found**: spat_id 336, 396, 446, 522, 560, 665, 718, 850, 998 = slits 120, 121, 109, 122, 123, 108, 107, 111, 126.  The centers are within ~4 px of the header prediction from Prep.  Widths (29.6–47.2 px) track `LEN` (8"–12" ≈ 32–48 px).  The edges drift ~3.5 px across the spectral axis.  The truncated slits 107/108 (spat_id 718/665) trace over the full spectral range with no flags. |
| Flats | The normalized pixel flat has median 1.000 in every slit, with a 1–99% range of 0.87–1.13.  There are only the expected `illumflat → pixelflat` fallback warnings. |
| Tilts | 2D Legendre RMS 0.017–0.033 px in all 9 slits. |
| Wavelengths (300V `full_template`) | All 9 slits solved, with RMS 0.13–0.30 px and 16–28 lines; no slit was flagged.  `Wave_cen` runs monotonically with `XPOS` at about 24.6 Å/mm (≈7.3 px/mm, consistent with 7.54 px/mm from Prep), so the per-slit solutions are mutually consistent.  The truncated slits have lower line coverage (107: 62%, 108: 72%, vs 82–88% for the rest).  Their `minWave` values of 1615/2136 Å are blue-end extrapolations over unilluminated pixels and harmless.  Slit 336 (120) has RMS 0.299 px, close to its threshold `rms_thresh_frac_fwhm × FWHM` = 0.07 × 4.4 = 0.31 px. |
| Sky subtraction | Clean: the median χ in the slit interior is ≈ 0, with ±1 only in the outermost pixel column. |
| Object finding / extraction | **No objects found in any slit**, so no spec1d was written.  The same happens with `snr_thresh = 5` (test run in `baseline_snr/`).  The collapsed spatial S/N profile (4000–9000 Å) has no interior peak above ~6.  A 5×5-pixel search for compact emission finds nothing real; the strongest feature (slit 850) sits in the last 2–3 columns at the slit edge and is an edge effect. |

**Question 13 (per-slit spectral extent from `XPOS`): not needed.**  Edge
tracing has no trouble with the truncated slits.

**No `config_specific_par` change is needed** for MXU at this stage.

Findings that affect prompts 3–6:

- **The science frame is one exposure of a dither sequence.**  `TPL NAME` is
  "Mxu observation with offsets along slit", with `TPL EXPNO = 3` of
  `TPL NEXP = 3`.  `DPR TYPE = SKY` is ESO's label for this frame, not a sky
  offset.  The telescope pointing (`RA`/`DEC`) differs from the template
  target (`TEL TARG ALPHA/DELTA`) by ~1.6".  About 1.5" of that lies along the
  slit axis (PA ≈ 45°/225°) and ~0.3" across it.
- **The targets are too faint to detect in this single 870 s exposure**
  (moon FLI 0.8 at 30°).  This matters for prompt 5: `assign_obj` cannot be
  exercised on these data, because there is nothing to assign.
- **The header names the targets.**  There are `ESO INS TARGn NAME` cards for
  every aperture (also in `flat.fits` and `arc.fits`):
  - 101–106 are `refslit`.
  - 107–126 are catalog IDs: `1524`, `2005`, …, plus `Rid467` and `Rid494`.

  No within-slit position is given.

#### Questions

4. **Object names.**  You chose `<maskid>_<slit>` (e.g. `922212_107`), before
   we knew the target names are in the header.  Options:
   - (a) keep `922212_107`;
   - (b) use the target name, e.g. `1524`;
   - (c) combine them, e.g. `922212_107_1524`.

   `SlitMask.objects` has a single name field.  I suggest (c): it is unique
   across masks and still carries the catalog ID.
>A. Yes, use (c)

5. **Alignment slits.**  Should I flag an aperture as alignment when
   `TARGn NAME == 'refslit'`, keeping `LEN ≤ 1"` as a fallback in case the
   name cards are absent?  Or use only the `LEN` rule as agreed?
>A. Flag as alignment when `TARGn NAME == 'refslit'` and use `LEN ≤ 1"` as a fallback.

6. **Dither offsets and `assign_obj`.**  With the default `obj_toler` (1"), a
   target in a ~1.5"-offset exposure will be labeled `SERENDIP` even if it
   was centered in the slit by design.  Options:
   - (a) accept this; it will be documented with the other `SERENDIP` caveat;
   - (b) compute the along-slit offset from (`RA`, `DEC`) − (`TEL TARG ALPHA`,
     `TEL TARG DELTA`) and shift the expected positions (`objects`
     top/bottom distances) per exposure;
   - (c) defer.

   Keeping it minimal, I lean toward (a) or (c), but (b) is ~20 lines.

>A. Use (a)

7. **Test data for prompt 5.**  The targets are too faint to detect in this
   frame, so the matched reduction can verify slit IDs and `maskdef_designtab`
   but not object naming.  Options:
   - (a) add the other two exposures of this OB (`TPL EXPNO` 1, 2), although
     single frames may still be too faint;
   - (b) provide a different MXU frame with brighter targets;
   - (c) verify object naming with a `manual` extraction in the test
     `.pypeit` file;
   - (d) rely on the unit test only.

   I suggest (c) for the dev suite, plus the unit test.  Which do you prefer?

>A. Go with (c)

**Prompt 3 — Claude (Opus 5.5), 2026-12-06: `get_slitmask` from the header**

This prompt follows answers 4–7: object names `<maskid>_<slit>_<target>`,
alignment slits identified by `refslit` with `LEN ≤ 1"` as a fallback,
dither offsets accepted (they will be documented), and a manual extraction
for the dev suite.  Prompt 1 was already committed ("first step").

Changes:

- `pypeit/spectrographs/vlt_fors.py`:
  - New imports: `re` and `SlitMask`.
  - New class attribute `VLTFORS2Spectrograph.focal_plane_scale = 528.`, in
    µm/arcsec (manual §2.3.1), with a docstring.  It will also be used by
    `get_maskdef_slitedges` in prompt 4.
  - New method `VLTFORS2Spectrograph.get_slitmask(filename, det=1)`:
    - Only `INS MODE = MXU` is supported; otherwise it raises `PypeItError`.
    - The apertures are found from the `ESO INS MOSn RA` cards.  Non-`STRAIGHT`
      apertures are skipped with a warning.
    - Alignment: `INS TARGn NAME == 'refslit'`; if the name card is absent,
      `LEN ≤ 1"`.
    - `corners` are in focal-plane mm, with x = −`YPOS` (increasing with
      spatial pixel) and y = `XPOS`.  Each slit spans ±`LEN`·cos(`POSANG`)/2
      in x (arcsec → mm via `focal_plane_scale`) and ±`WIDTH`/2 in y.
      `get_maskdef_slitedges` can use these directly.
    - `onsky` holds the slit RA, Dec, `LEN`, `WID` and PA, where PA =
      `posx_pa` + `POSANG`.
    - `objects` holds one entry per science slit, at the slit center
      (top/bottom distances `LEN/2`), named `922212_107_1524` (or
      `922212_107` without a target name).  Magnitude is 0 with band
      `'None'`, following the MMIRS precedent for a design without
      magnitudes.
    - `mask_radec` is the mean slit position.  The flat and arc carry no
      telescope pointing (`RA`/`DEC` are absent).
- `pypeit/tests/test_vlt_fors2_mxu.py` (new): 6 tests, all passing.  They
  cover:
  - the slits: 26 apertures, alignment 101–106, 20 science slits, lengths,
    and x = −`YPOS`;
  - the objects: names, centering, RA;
  - the orientation (detailed below);
  - a calibration frame with a null mask PA;
  - the fallbacks: no target names, and a `CURVED` slit;
  - a non-MXU frame, which raises.
- `pypeit/data/tests/vlt_fors2_mxu_science_header.fits` (new, 45 KB).  It is
  the primary header of `RAW_DATA/vlt_fors2/MXU/science.fits` with no data.
  Astropy normalized ~90 non-standard ESO float cards (lowercase `e`
  exponents) to FITS-standard notation when writing; the values are
  unchanged.

**Two deviations from the prompt; please review:**

1. **`posx_pa` is not taken from `INS MASK POSANG`.**  In the daytime
   calibrations (`flat.fits`, `arc.fits`) that card is **9999** (null), and
   the flat is the file passed to the slit-mask code during edge tracing.
   Instead, `get_slitmask` fits the slit RA/Dec as a rotation and scale of
   (`XPOS`, `YPOS`), the same fit as in Prep, and sets `posx_pa` from it.
   Every frame carries the slit cards, so this works for all of them.
   Results:
   - flat, arc and science all give `posx_pa` = 315.005°;
   - `INS MASK POSANG` − 90 = 315.042° (science only);
   - the PA of increasing raw row (= PypeIt spatial pixel) from the science
     WCS (`CD1_2`, `CD2_2`) is 314.9°.

   Where `INS MASK POSANG` is valid, a warning is issued if the fit disagrees
   with it by more than 1°.  A second warning flags a poor fit (rms > 1").
   This agrees with PypeIt's convention: `SlitTraceSet.assign_maskinfo` places
   `SERENDIP` objects with `directional_offset_by(SLITPA, offset)`, where
   `offset` is positive toward increasing spatial pixel.
2. **The round-trip tolerance is 1", not 0.2".**  With the manual's scale
   (1.894"/mm), the positions reproduce the slit coordinates to 0.51" rms and
   0.90" maximum.  The header coordinates imply 1.900"/mm, a 0.3% difference
   that builds up over the ~±200" field.  A sign or orientation error would
   give offsets of ~100", so a 1" tolerance still tests what matters.  The
   same 0.3% means the predicted edges in prompt 4 may be off by ~2 px over
   the chip, which the offset+scale cross-correlation absorbs.

**Unverified:** for tilted slits, the sign of `POSANG` in the slit PA is
unverified, because this mask has only `POSANG = 0`.  The docstring says so.

**Verification:**
- `pytest pypeit/tests/test_vlt_fors2_mxu.py pypeit/tests/test_spectrographs.py
  pypeit/tests/test_metadata.py`: 28 passed.
- `get_slitmask` was run on the raw `flat.fits`, `arc.fits` and
  `science.fits`.
- No added line exceeds 99 characters.

**Prompt 4 — Claude (Opus 5.5), 2026-12-06: `get_maskdef_slitedges` and MXU defaults**

Prompt 3 raised no new questions; it was committed as "task 3".

Changes:

- `pypeit/spectrographs/vlt_fors.py`:
  - New method `VLTFORS2Spectrograph.get_maskdef_slitedges(filename, det,
    debug, binning, trc_path)`, with the GMOS/MOSFIRE/LRIS interface:
    - It reads the design with `get_slitmask` from the trace file passed by
      `EdgeTraceSet.maskdesign_matching`.  That is the flat, whose header
      carries the design.
    - Spatial slit center:
      `(CRPIX2 − 1 − r0) + x · 10³/(528 · platescale · binspat)`.
      - `x = −YPOS` comes from the `SlitMask` corners (prompt 3).
      - `r0` is the first raw row of the data section, taken from
        `get_rawimage`, so trimming is accounted for.  It is 5 for these 2x2
        data: PypeIt spatial pixel = raw row − 5.
      - The edges are ± `LEN`·cos(`POSANG`)/2 in pixels.
      - This holds because FORS2 has `specaxis = 1` and `spatflip = False`,
        so the PypeIt spatial axis is the raw row axis without a flip.
    - Left/right convention: the left edges (lower spatial pixel) are
      returned first.  `maskdesign_matching` matches them to the traced left
      edges (`omodel_bspat`) and does not treat the model as "switched".
    - Off-detector slits follow LRIS: if the predicted center is off the
      detector, both edges are `-1`, which `slit_match` masks and the
      missing-trace logic ignores.  A slit straddling the detector edge has
      its outer edge clipped to 0 or `nspat − 1`.
      - Alignment (reference) slits are also set to `-1`.  At 0.5" (~2 px)
        they cannot be traced, and an expected-but-missing slit would make
        `maskdesign_matching` insert artificial traces for it.
    - `sortindx` is the argsort of the focal-plane x, i.e. left to right in
      the PypeIt frame.
    - It logs how many slits are expected on the chip.  With `debug`, it
      prints the predicted edges.
  - `config_specific_par`: for `mode == 'MXU'`, it sets
    `calibrations.slitedges.use_maskdesign = True` and
    `reduce.slitmask.assign_obj = True`.  `extract_missing_objs` and
    `obj_toler` stay at their defaults (False, 1").
- `pypeit/tests/test_vlt_fors2_mxu.py`: new `test_maskdef_slitedges`.  The
  edge prediction reads the image dimensions, so the test writes a blank
  1034×2048 image with the stored header to `tmp_path`; nothing new is added
  to the repo.  It checks:
  - the nine CHIP2 slits are predicted, in spatial order;
  - the alignment slits are `-1`;
  - right > left;
  - the centers are within 3 px of the traced slits;
  - the lengths equal `LEN` / 0.252"/px (1%).

**Accuracy against the data.**  Predicted centers on CHIP2 (PypeIt spatial
pixels), left to right, compared with the `spat_id` traced in the prompt-2
baseline:

| Slit | 120 | 121 | 109 | 122 | 123 | 108 | 107 | 111 | 126 |
|---|---|---|---|---|---|---|---|---|---|
| Predicted | 337.8 | 398.2 | 448.0 | 523.7 | 561.5 | 666.1 | 718.0 | 850.6 | 998.7 |
| Traced (`spat_id`) | 336 | 396 | 446 | 522 | 560 | 665 | 718 | 850 | 998 |

The agreement is ≤2.2 px, and the offset decreases smoothly toward the
optical axis, as the 0.3% scale difference from prompt 3 predicts.  The
predicted widths (31.7–47.6 px) match `LEN`.  Slit 125 (center at ~1096 px)
is correctly predicted off-chip.  The unit test compares with the traced
`spat_id` rather than the rough Prep profile measurements: the traced values
come from the actual edge tracing and are more precise.

**Verification:**
- `pytest pypeit/tests/test_vlt_fors2_mxu.py pypeit/tests/test_spectrographs.py
  pypeit/tests/test_metadata.py`: 29 passed.
- `config_specific_par('flat.fits')` gives `use_maskdesign=True`,
  `assign_obj=True` and `extract_missing_objs=False`.
- No added line exceeds 99 characters.
- I did not run a full reduction with matching; that is prompt 5.

**Prompt 5 — Claude (Opus 5.5), 2026-12-06: reduction with design matching**

Prompt 4 raised no questions, and no new answers were found in
Q&A/Development.  No code was changed in this prompt.

Runs, under `REDUX_OUT/vlt_fors2_mxu_dev/`:

- `matched/`: the baseline `.pypeit` file without the `use_maskdesign =
  False` override, so the new MXU defaults apply (`use_maskdesign = True`,
  `assign_obj = True`).  Per answer 7(c), it adds two manual apertures to the
  science frame (`manual = 1:718.0:1000:3.0;1:865.0:1000:3.0`):
  - at the center of slit 107 (`spat_id` 718), to test the named-object
    branch;
  - 15 px (3.8") off the center of slit 111 (`spat_id` 850), to test the
    `SERENDIP` branch.
- `matched_noman/`: the same run without the manual apertures.  It isolates
  the effect of the design matching alone.

Both runs completed without errors (1.5 min each).

**Design table and slit assignment.**  Matching found all nine CHIP2 slits.
The traced edges and `spat_id` are unchanged, and no traces were added or
removed.

| `spat_id` | 336 | 396 | 446 | 522 | 560 | 665 | 718 | 850 | 998 |
|---|---|---|---|---|---|---|---|---|---|
| `maskdef_id` | 120 | 121 | 109 | 122 | 123 | 108 | 107 | 111 | 126 |

This is the identification from Prep.  The `MASKDEF_DESIGNTAB` contains:

- the slit RA/Dec;
- `SLITPA` = 315.005° for every slit, i.e. `posx_pa`, since `POSANG` = 0;
- the object names, from `922212_120_2689` to `922212_126_Rid494`;
- the object RA/Dec, which equal the slit centers;
- `OBJ_TOPDIST`/`OBJ_BOTDIST` = `LEN`/2;
- `ALIGN` = 0.

**Cross-correlation.**  The fit maps the predicted onto the traced edges:

- offset −4.09 px and scale 1.00304 (`MASKOFFL`, `MASKSCLL`);
- rms 0.19 px for the left edges and 0.28 px for the right edges, from the
  log.

The scale is the 0.3% difference between the nominal focal-plane scale and
the header coordinates found in prompt 3.  Together, the offset and scale
remove the ≤2.2 px prediction error from prompt 4.

**Object names and coordinates** (`spec1d`):

| Object | `maskdef_id` | Name | RA, Dec | Offset from slit center |
|---|---|---|---|---|
| `SPAT0718-SLIT0718-DET01` | 107 | `922212_107_1524` | 157.64720, 5.30505 | 0.09" (assigned at the design position) |
| `SPAT0865-SLIT0850-DET01` | 111 | `SERENDIP` | 157.67543, 5.34779 | 3.89" at PA 315.0° |

- The named object gets the design RA/Dec.
- The `SERENDIP` object is placed 3.89" from the slit-111 center, along
  `SLITPA`.  This is the direction of increasing spatial pixel, as it should
  be: 865 > 850.  Its PA (315.0°) also matches the PA of increasing row from
  the science WCS (314.9°, prompt 3), so the sign of the offset is
  consistent with the sky.

**Slitmask offset.**  It is 0.  No object is detected above the 50σ
threshold, so `get_maskdef_offset` warns that it "cannot be estimated" and
assumes 0.  This is the expected behavior for these faint targets.

- For dithered data with bright objects, the offset would be measured from
  the detections.
- Otherwise, a user can set `slitmask_offset`.

This is consistent with answer 6 (a) and will go in the docs (prompt 7).

**Comparison with the baseline (prompt 2).**

- Calibrations: `Edges` and `Slits` give identical edges.  The arc, tilts,
  flat and wavelength solutions are bit-identical, with the same per-slit rms
  of 0.13–0.30 px.
- `matched_noman` against `baseline`: `SKYMODEL`, `WAVEIMG`, `BPMMASK` and
  `OBJMODEL` are bit-identical.  The design matching changes nothing in the
  2D products.
- `matched` against `baseline`: the manual apertures change:
  - the sky in slits 718 and 850, where the apertures are masked from the
    sky fit;
  - slightly, some pixels in other slits: ≤0.5–3% of pixels, mostly at the
    blue end;
  - the per-slit global spectral flexure, by ≤0.03 px (for example −0.688 →
    −0.719 px in slit 718), and therefore the `WAVEIMG`, by ≤0.1 Å.

  This is ordinary PypeIt behavior when objects are added, not an effect of
  this work.
- Extraction: there is nothing to compare with, since the baseline has no
  objects.  Both manual extractions ran (boxcar and optimal); their S/N is
  ~0, as expected for apertures on blank sky.

**Question 13** (`maskdef_spec_minmax`): no action needed.  Tracing did not
struggle: all nine slits, including the truncated 107 and 108, were found and
matched with a 0.2–0.3 px rms.

**Side findings (not changed):**

1. **An existing bug in `EdgeTraceSet`.**  In `pypeit/edgetrace.py`, the
   call to `_fill_design_table` in `get_slits` (line ~5734) passes
   `self.cc_params_b` twice:

   ```python
   self._fill_design_table(_maskdef_id, self.cc_params_b, self.cc_params_b, ...)
   ```

   So `MASKOFFR`, `MASKSCLR` and `MASKRMSR` always hold the left-edge
   values.  Here the table says `MASKRMSR` = 0.189, while the log reports
   0.280 px for the right edges.  This affects every instrument that uses
   design matching.  Only `MASKRMSL` is used downstream, in `assign_maskinfo`,
   so reductions are not affected; only the stored metadata is wrong.  The fix
   is to pass `self.cc_params_t` as the third argument.
2. **`None` in the `manual` column fails.**  A `.pypeit` file whose `manual`
   column has `None` in the science row fails in
   `ManualExtractionObj.by_fitstbl_input` (`int('None')`).  An empty value
   works.  This is existing behavior, minor, and unrelated to FORS2; I only
   note it because the dev-suite file in prompt 6 will carry a `manual`
   column.

#### Questions

1. Should I fix the `cc_params_b`/`cc_params_t` bug (side finding 1) in this
   branch, with a release-notes entry under bug fixes, or leave it for a
   separate PR?  It is a one-word change, but it lies outside
   `vlt_fors.py`.
>A. Yes, fix this bug
2. For the dev-suite `.pypeit` file (prompt 6), I propose the same two manual
   apertures as in `matched/`.  They exercise both the named-object and the
   `SERENDIP` branches.  Do you agree?  Alternatively, keep only the slit-107
   aperture.
>A. Yes, I agree

**Prompt 6 — Claude (Opus 5.5), 2026-12-06: dev-suite setup**

New answers in Q&A/Development (prompt 5): fix the `cc_params_t` bug, and use
both manual apertures in the dev-suite file.

Changes:

- **Bug fix, `pypeit/edgetrace.py`** (`EdgeTraceSet.get_slits`, line 5734).
  The call to `_fill_design_table` now passes `self.cc_params_b,
  self.cc_params_t` instead of `self.cc_params_b` twice.  On the MXU data the
  design-table metadata are now:

  | | offset | scale | rms |
  |---|---|---|---|
  | Left edges | −4.086 px (`MASKOFFL`) | 1.0030 (`MASKSCLL`) | 0.189 px (`MASKRMSL`) |
  | Right edges | −2.741 px (`MASKOFFR`) | 1.0027 (`MASKSCLR`) | 0.280 px (`MASKRMSR`) |

  The right-edge rms now matches the value reported in the log.
  - Nothing in PypeIt or the dev-suite tests reads the right-edge keys,
    except `coadd2d`, which sets them to 0.
  - The release-notes entry (bug fixes) will be added with the others in
    prompt 7.
- **`PypeIt-development-suite/pypeit_files/vlt_fors2_mxu.pypeit`** (new).
  This is the `matched/` file from prompt 5, with:
  - a header comment explaining the hand edits;
  - `use_biasimage = False`;
  - the two manual apertures on the science row
    (`1:718.0:1000:3.0;1:865.0:1000:3.0`);
  - empty `manual` values on the arc and flat rows, to avoid the `None`
    issue from prompt 5;
  - a placeholder `path`, which the harness rewrites at run time.
- **`PypeIt-development-suite/test_scripts/setups.py`**: added `'MXU'` to
  `all_setups['vlt_fors2']`.  The raw data already follow the
  `RAW_DATA/vlt_fors2/MXU` convention, so `_raw_data_dirs` is unchanged.
  - The existing FORS2 setups use only the `reduce` test type: they have no
    afterburn, QL or vet entries in `test_setups.py`.  So no other list
    needs the MXU setup.
  - There is no FORS2 load-image unit test, so none was added.

**Verification:**

- `./pypeit_test list` shows `vlt_fors2: 300I 600Z 300I_MOS 1200B 1200R 1400V
  MXU`.
- `./pypeit_test reduce -i vlt_fors2 -t 3`: **7/7 PASSED** in 6 min 42 s.
  The report is `REDUX_OUT/vlt_fors2_mxu_dev/devsuite_reduce_report.txt`.
  The six existing setups show no regressions from prompts 1–4 or from the
  `edgetrace.py` fix.
- The `REDUX_OUT/vlt_fors2/MXU` products match prompt 5:
  - the nine slits have `maskdef_id` 120, 121, 109, 122, 123, 108, 107, 111
    and 126;
  - the `spec1d` objects are `922212_107_1524` (157.64720, 5.30505) and
    `SERENDIP` (157.67543, 5.34779).
- PypeIt unit tests: `test_vlt_fors2_mxu.py`, `test_spectrographs.py` and
  `test_metadata.py`, 29 passed.
- Dev-suite unit tests: `unit_tests/test_spectrographs.py`, 22 passed, and
  `unit_tests/test_setups.py -k fors2`, 1 passed.

No new questions.

**Prompt 7 — Claude (Opus 5.5), 2026-12-06: documentation and release notes**

There were no new answers in Q&A/Development since prompt 6.

**One deviation from the prompt.**  The prompt asks for a **Breaking
Changes** entry for the `mode` column.  Your answer to Development question 3
(prompt 1b) was to list it as non-breaking.  I followed the answer: the
entry is under "Instrument-specific Updates", with the wording proposed in
1b.  I added one sentence noting that PypeIt files without `mode` remain
valid.  "Breaking Changes" still reads `placeholder`.

Changes (all in `PypeIt/doc/`):

- `spectrographs/vlt_fors2.rst` (new; label `vlt_fors2`).  It covers:
  - **Observing modes:** LSS, MOS and MXU, distinguished by `INS MODE`.
    CHIP1 and CHIP2 are separate files; the chip is a configuration key, so
    the chips are separate setups and are reduced independently.
  - **Metadata:** the `mode` column, which is not a configuration key; the
    `decker` for LSS/MOS (the existing card precedence) and for MXU
    (`INS MASK ID`); and that older PypeIt files remain valid.
  - **MXU slit-mask design:**
    - the `use_maskdesign` and `assign_obj` defaults;
    - the `INS MOSn` and `INS TARGn NAME` cards;
    - the 528 µm/arcsec scale, with the offset and scale absorbed by the
      cross-correlation;
    - why the mask PA is fitted from the slit coordinates, not taken from
      `INS MASK POSANG`;
    - that only `STRAIGHT` slits are matched, and tilted slits are untested.
  - **Reference slits:** `refslit`, with `LEN ≤ 1"` as the fallback; they
    are not expected on the detector.
  - **Object names and coordinates:**
    - `<maskid>_<slit>_<target>`, or `<maskid>_<slit>` without a target
      name;
    - the expected position and RA/Dec are the slit center;
    - `obj_toler` and the `SERENDIP` label;
    - the dither caveat: the offset is measured from objects above
      `snr_thrshd`, otherwise it is zero; users can set `slitmask_offset` or
      `bright_maskdef_id`.
  - **Undetected targets:** `extract_missing_objs` is off by default, and a
    manual extraction is suggested instead.
- `spectrographs/spectrographs.rst`: added `vlt_fors2` to the toctree, after
  `subaru_focas`.
- `calibrations/slit_tracing.rst`: added `vlt_fors2 (MXU only)` to
  `slitmask_info_instruments`.
- `include/spectrographs_table.rst`: regenerated with
  `doc/scripts/build_spectbl_rst.py`.  The FORS2 row still said "Supports LSS
  and MOS mode only"; it now gives the new class comment.  No other row
  changed.  `make htmlonly` does not regenerate this table, but `make html`
  does.
- `releases/3.1.0dev.rst`, using the `update-changelog` skill:
  - Documentation Updates: the new page.  The link is the `:ref:` label,
    because a relative `:doc:` path would break when the file is included
    into `whatsnew.rst`.
  - Instrument-specific Updates: FORS2 MXU support, the `decker`, the
    defaults, and the `mode` column (non-breaking).
  - Testing: the new unit tests and the header-only test file
    `pypeit/data/tests/vlt_fors2_mxu_science_header.fits`, and the dev-suite
    `MXU` setup.
  - Bug Fixes: the right-edge `MASKOFFR`/`MASKSCLR`/`MASKRMSR` fix from
    prompt 6.
  - `CHANGES.rst` was not touched; AGENTS.md says it is deprecated.

**Verification:** `make htmlonly` (`build-docs` skill) ran a full build of
459 sources with a fresh environment: **0 warnings, 0 errors**.  The links on
the new page all resolve:

- `pypeit_file`, `pypeit_setup`;
- `slitmask_ids_report`, `radec_object_report`;
- `slitmaskpar`, `manual`.

The new page is linked from `whatsnew` and `slit_tracing`.

No new questions.


## Logs

- **2026-12-06 (Prep, prompt 1; Opus 5.5).**
  - Read `vlt_fors.py`.
  - Dumped the key headers of the three MXU frames and compared them with the
    existing dev-suite FORS2 data (LSS/MOS/IMG, CHIP1/CHIP2).  The detector
    format is identical.
  - Inventoried the MXU slit-design cards (`ESO INS MOS101`–`126`).
  - Measured a rough slit profile in `flat.fits`.
  - Ran `pypeit_setup -s vlt_fors2 -c all` on the MXU directory in a scratch
    folder.  It fails in `compound_meta('decker')` on `INS MODE=MXU`.
  - Checked precedent: `get_slitmask`/`get_maskdef_slitedges` are implemented
    in single-class spectrographs (DEIMOS, LRIS, GMOS, MOSFIRE).
  - No code was changed.
- **2026-12-06 (Prep, prompt 2; Opus 5.5).**
  - Read the developer's answers to questions 1–5 and recorded the resulting
    plan.
  - Reviewed the design-matching interface: `get_slitmask` and
    `get_maskdef_slitedges` in `gemini_gmos.py` and `keck_mosfire.py`, and
    `EdgeTraceSet.maskdesign_matching` in `edgetrace.py`.  Predicted edges are
    cross-correlated with the traced edges (offset + scale), so a simple
    `YPOS`/`LEN` → pixel mapping should suffice.
  - Added follow-up questions 6–10 under Q&A/Prep: object information,
    reference holes, default parameters, MOS scope, and testing.
  - No code was changed.
- **2026-12-06 (Prep, prompt 3; Opus 5.5).**
  - Read the developer's answers to questions 6–10.
  - Extracted the FORS2 User Manual (P116) to text with `pdftotext`, in the
    session scratchpad.  Read §2.3.1 (scales and field), §2.4.5–2.4.7
    (MOS/MXU), §2.7.1 (detector geometry) and §4.2 (distortion).  The manual
    confirms that apertures 101–106 are the pre-defined reference slits.
  - Fitted the slit `RA`/`DEC` against `XPOS`/`YPOS` with a similarity
    transform: 1.900"/mm, −135.0° rotation, 0.12" rms.  The header coordinates
    are the slit centers.
  - Measured the slit bands in `flat.fits` in three column ranges and
    identified the nine CHIP2 slits.  `row ≈ CRPIX2 − 1 − 7.54 × YPOS` (2x2)
    reproduces them, and their lengths match `LEN`.  Corrected the Prompt 1
    claim: CHIP2 has `YPOS > 0`.
  - Added questions 11–14 under Q&A/Prep: object naming and `obj_toler`,
    tilted or curved slits, per-slit spectral extent, and small defaults.
  - No code was changed.
- **2026-12-06 (Prep, prompt 4; Opus 5.5).**
  - Read the developer's answers to questions 11–14:
    - Object names are `<maskid>_<slit>`.
    - `obj_toler` stays at its default, and `SERENDIP` labels are accepted;
      the docs must describe this.
    - Straight or tilted slits are matched, and other shapes are skipped.
    - `maskdef_spec_minmax` is deferred.
    - The small defaults are approved.
  - Checked the call path: `EdgeTraceSet.maskdesign_matching` passes the
    trace (flat) file to `get_maskdef_slitedges`, and the flat carries the
    `INS MOSn` cards.
  - Checked the docs: there is no `doc/spectrographs/vlt_fors2.rst` yet, the
    `slitmask_info_instruments` anchor is in `calibrations/slit_tracing.rst`,
    and the release notes are `doc/releases/3.1.0dev.rst`.
  - Checked the dev suite: FORS2 setups are in `test_scripts/setups.py`, with
    `.pypeit` files in `pypeit_files/`.
  - Wrote 8 development prompts under Prompts/Development:
    1. metadata and parameters
    2. baseline reduction
    3. `get_slitmask`
    4. `get_maskdef_slitedges` and defaults
    5. matched reduction
    6. dev-suite setup
    7. docs and release notes
    8. final checks
  - No code was changed.- **2026-12-06 (Development, prompt 1; Opus 5.5).**
  - Edited `pypeit/spectrographs/vlt_fors.py`:
    - added the `mode` metadata key;
    - added the MXU decker (`INS MASK ID`) and tidied the LSS/MOS decker
      lookup;
    - added a `pypeit_file_keys` override that appends `mode`;
    - made the long-slit test in `config_specific_par` mode-gated, with a
      `KeyError` fallback for older PypeIt products;
    - updated the class `comment`.
  - Compared the old and new long-slit tests on all FORS2 dev-suite frames.
    `mode == 'LSS'` alone differs on three MOS-mode `LSS_1.0_arcsec` frames,
    so I used a behavior-preserving test.  Verified it on raw headers (69
    frames) and on `.pypeit` rows.
  - Ran `pypeit_setup -c all` on MXU and the six existing setups (in
    `REDUX_OUT/vlt_fors2_mxu_dev/setup_check/`) and diffed them against
    `pypeit_files/`.  There are no regressions; the remaining differences are
    hand edits or predate this work.
  - Ran `pytest` on `test_spectrographs.py` and `test_metadata.py`: 22 passed.
    `flake8` is not installed, so `tox -e codestyle` was not run.
  - Added the results and two questions under Q&A/Development.
  - No git operations.
- **2026-12-06 (Development, prompt 1b; Opus 5.5).**
  - Read the developer's answers: the mode-gated long-slit test is accepted,
    and the "breaking change" claim needed clarifying.
  - Checked the `mode` column against the "Breaking changes" definition in
    `doc/installing.rst`.
  - Tested that a dev-suite `.pypeit` file without `mode`
    (`vlt_fors2_600z.pypeit`) loads through `PypeItMetaData`, with `mode`
    filled from the headers.
  - Read `PypeItMetaData.merge` and tested that an unknown `.pypeit` column is
    accepted.
  - Conclusion: this is not a breaking change, only a release-note entry.
    Corrected my earlier wording, proposed the release-note text, and asked
    question 3 under Q&A/Development.
  - No code was changed.  No git operations.
- **2026-12-06 (Development, prompt 2; Opus 5.5).**
  - Read the developer's answer to question 3: the `pypeit_file_keys`
    override is accepted as non-breaking.
  - Built `REDUX_OUT/vlt_fors2_mxu_dev/baseline/vlt_fors2_mxu.pypeit` from the
    `pypeit_setup` output, with `use_maskdesign = False`.  The first run failed
    for lack of bias frames, so I added `use_biasimage = False` to the
    `.pypeit` file and reran.
  - Assessed the reduction with the `diagnose-reduction` skill, using the log
    and `pypeit_parse_slits`, `pypeit_chk_wavecalib`, and the
    Slits/Flat/spec2d files.  Results:
    - 9/9 slits traced;
    - wavelengths solved in all slits (RMS ≤ 0.30 px), consistent with `XPOS`;
    - tilts RMS ≤ 0.033 px;
    - flats and sky subtraction clean;
    - no objects detected, also with `snr_thresh = 5` (`baseline_snr/`).
  - Found the `ESO INS TARGn NAME` cards (target names; `refslit` for
    101–106) and that the frame is exposure 3/3 of an along-slit dither
    sequence with a ~1.5" offset.
  - Concluded that question 13 is not needed and that no
    `config_specific_par` change is needed.
  - Added questions 4–7 under Q&A/Development.
  - No code was changed.  No git operations.
- **2026-12-06 (Development, prompt 3; Opus 5.5).**
  - Read the developer's answers to questions 4–7: names
    `<maskid>_<slit>_<target>`, `refslit` with the `LEN` fallback, accept the
    dither offsets, and a manual extraction for the dev suite.
  - Read `SlitMask`, the GMOS/MOSFIRE/MMIRS `get_slitmask` implementations,
    and how `SLITPA`/`posx_pa` are used in `SlitTraceSet.assign_maskinfo` and
    `EdgeTraceSet`.
  - Implemented `VLTFORS2Spectrograph.get_slitmask` and added the
    `focal_plane_scale` class attribute.
  - Found that the calibration frames have `INS MASK POSANG = 9999`, so
    `posx_pa` is now fitted from the slit RA/Dec against `XPOS`/`YPOS`.  It
    agrees with POSANG − 90 (0.04°) and with the WCS (0.1°).
  - Created `pypeit/data/tests/vlt_fors2_mxu_science_header.fits` (header
    only, 45 KB) and `pypeit/tests/test_vlt_fors2_mxu.py` (6 tests).
    Loosened the round-trip tolerance to 1" because of the 0.3% scale
    difference.
  - Ran 28 tests, all passing.
  - No git operations.
- **2026-12-06 (Development, prompt 4; Opus 5.5).**
  - Confirmed that prompt 3 raised no new questions (committed as
    "task 3").
  - Read `EdgeTraceSet.maskdesign_matching`, `slit_match`, and the LRIS
    `get_maskdef_slitedges` (the `-1` convention and `sortindx`).
  - Found that PypeIt's spatial pixel is the raw row − 5 for these data, from
    the `get_rawimage` data section.
  - Implemented `VLTFORS2Spectrograph.get_maskdef_slitedges`, using `CRPIX2`
    and `YPOS`/`LEN`.  Alignment and off-chip slits are set to `-1`.
  - Added the MXU defaults (`use_maskdesign`, `assign_obj`) to
    `config_specific_par`.
  - Predicted centers on the dev-suite flat agree with the traced slits to
    ≤2.2 px.
  - Added `test_maskdef_slitedges`, which writes a blank image to
    `tmp_path`.  29 tests pass.
  - No git operations.
- **2026-12-06 (Development, prompt 5; Opus 5.5).**
  - Checked Q&A/Development for new answers: none since prompt 3.
  - Ran the MXU reduction with the new defaults and two manual apertures, in
    `REDUX_OUT/vlt_fors2_mxu_dev/matched/`.  Ran it again without the
    apertures, in `matched_noman/`.
  - Design matching assigned all nine CHIP2 slits (120, 121, 109, 122, 123,
    108, 107, 111, 126), with offset −4.09 px, scale 1.003, and rms 0.19 px
    (left) and 0.28 px (right).
  - The manual apertures were named `922212_107_1524` (at the design RA/Dec)
    and `SERENDIP`, 3.89" along PA 315° from the slit-111 center.
  - Compared with the prompt-2 baseline:
    - Calibrations are identical.
    - Without manual apertures, the spec2d products are bit-identical.
    - With them, the small sky and flexure changes are those expected from
      adding objects.
  - Question 13 is not needed.
  - Found an existing bug: `get_slits` passes `cc_params_b` for both edges
    to `_fill_design_table`, so `MASKOFFR`, `MASKSCLR` and `MASKRMSR` are
    wrong.  Raised it as a question; not fixed.
  - No code was changed.  No git operations.
- **2026-12-06 (Development, prompt 6; Opus 5.5).**
  - Read the developer's answers to the prompt-5 questions: fix the bug, and
    keep both manual apertures.
  - Fixed `EdgeTraceSet.get_slits` so that `_fill_design_table` receives
    `cc_params_t` for the right edges (`pypeit/edgetrace.py`).
  - Added `pypeit_files/vlt_fors2_mxu.pypeit` and the `MXU` entry in
    `test_scripts/setups.py`, using the `add-devsuite-setup` skill.
  - Ran `./pypeit_test reduce -i vlt_fors2 -t 3` with the `run-dev-suite`
    skill: 7/7 passed.
  - Checked the MXU products and the corrected right-edge metadata.
  - Ran the PypeIt and dev-suite unit tests for FORS2: all passed.
  - No git operations.
- **2026-12-06 (Development, prompt 7; Opus 5.5).**
  - Checked Q&A/Development: no new answers.
  - Wrote `doc/spectrographs/vlt_fors2.rst`, and added it to the
    spectrographs toctree and to `slitmask_info_instruments` in
    `calibrations/slit_tracing.rst`.
  - Regenerated `doc/include/spectrographs_table.rst`; only the FORS2 comment
    changed.
  - Filled four sections of `doc/releases/3.1.0dev.rst` (documentation,
    instrument-specific, testing, bug fixes), using the `update-changelog`
    skill.  The `mode` column is listed as non-breaking, per answer 3, and
    not under Breaking Changes as the prompt said.
  - Ran `make htmlonly` with the `build-docs` skill: 0 warnings.  Checked
    that the new page's links resolve.
  - No git operations.
