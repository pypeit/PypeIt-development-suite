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
2. Do you accept the `pypeit_file_keys` override, which makes `mode` a
   `.pypeit` column and an output-header card?  This is the breaking change
   for the release notes in prompt 7.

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
