# QuickLook viewer: Shane/Kast hands-on checklist

Data: `RAW_DATA/shane_kast_blue/600_4310_d55` (science frame `b27`), plus a
look at Kast red.  Environment: `pypeit14`, with `PYPEIT_DEV` exported.

## 0. Launch

```
cd /some/scratch/dir
python $PYPEIT_DEV/claude_prompts/QL/kast_qlview_try.py
```

This does the following:
- It prepares the calibrations outside the viewer, with
  `pypeit_ql shane_kast_blue --calibs_only` on every file except b24, b27
  and b28.  This takes about 15 s.  The calibrations go into
  `kast_qlview_try/calibs/shane_kast_blue_A`.
- It writes `kast_qlview_try/quicklook.cfg`.
- It starts `pypeit_qlview --config kast_qlview_try/quicklook.cfg`.

Useful options:
- `--calib <set>` uses an existing set and skips the build.
- `--fresh` rebuilds everything.
- `--no_launch` only prints the command.

When you run it again, it reuses the calibrations.

- [ ] The script prints the raw, calibration, redux and config paths, and
      Ginga opens on the **QuickLook** channel with the QLView panel.
- [ ] The **Raw Data** tree shows the 600_4310_d55 files.  The
      **Reduced Calibrations** tree shows `shane_kast_blue_A`.  The
      reduction path is `kast_qlview_try/redux`.

## 1. Instrument and raw-file columns

- [ ] Select **Instrument: Kast Blue**.  The raw tree shows Frame No,
      Object, Img Type, Grism, Dichroic, Slit and Exp Time.
- [ ] Img Type reads:
  - Arc for b1;
  - Flat for b3 to b13 (dome flats);
  - Bias for b14 to b23;
  - Standard for b24 (Feige 66);
  - Science for b27 and b28 (J1217p3905, 1200 s).
- [ ] Grism `600/4310` and Dichroic `d55` everywhere.  Slit is
      `2.0 arcsec`, except for the arc b1, which is `0.5 arcsec`.
- [ ] **Detect AB Pair** is greyed out.  Its tooltip says Kast Blue headers
      do not record a dither position.  The B-frame entry and **Clear**
      still work.

## 2. Header check

- [ ] Switch the instrument to another one (e.g. Keck DEIMOS), then open
      `b27`.  An **Instrument Mismatch** dialog offers to switch to Kast
      Blue.  Accept it, and the instrument becomes Kast Blue.
- [ ] (Optional) Browse to `RAW_DATA/shane_kast_red/600_7500_d57` with Kast
      Blue selected and open a file.  The dialog offers **Kast Red**.  Its
      columns show Grating and Tilt in place of Grism.

## 3. Open, calibrate, render

- [ ] Open `b27` (double-click).  The image is displayed with the
      spectral direction vertical.
- [ ] The calibration status reads "Calibrations matched", and
      `shane_kast_blue_A` is highlighted in the Reduced Calibrations tree.
- [ ] Press **Render Slits**.  One slit (`S175`) is drawn on the image and
      is **already selected** in the slit list; no click is needed.
- [ ] **Display Slits** / **Show Labels** toggle the outline and label.
- [ ] (Optional) **Show Wavelengths**: hovering over the slit reports
      wavelengths of about 3430–5520 Å.

## 4. Reduce

- [ ] Press **Reduce Slit**.  A row appears under Reduction Control as
      running.
- [ ] Within about a minute the row reads "Reduced S175".  A
      `Spec1D_...` channel opens with the extracted spectrum, and the trace
      is overlaid on the 2D image.
- [ ] The run directory `kast_qlview_try/redux/DET01_175_<HHMMSS>/` holds the
      log `DET01_175.log`.  `b27/Science/` holds `spec1d_b27-J1217p3905_*.fits`
      and the spec2d.
- [ ] Press **Reduce Slit** again.  A second, separate row and run
      directory appear.  **Clear Finished** removes the finished rows.

## 5. Config file

- [ ] Change a setting (e.g. a file filter in **Settings**), then press
      **Save Default Config**.  `kast_qlview_try/quicklook.cfg` is updated.
      `~/.pypeit/quicklook.cfg` is untouched (check its date).
- [ ] Close Ginga.  Run `pypeit_qlview --config kast_qlview_try/quicklook.cfg`
      directly, and the saved paths and settings come back.
- [ ] `pypeit_qlview --config no_such.cfg` stops at once with "Config file
      not found", and Ginga does not start.

## Notes

Record anything unexpected here, with the step number:

-
