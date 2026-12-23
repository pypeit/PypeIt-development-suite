# The four "worse under R" wavelength calibrations: are they consequential?

*2026-12-04, "Revert to CurveFit?" item 7.  Companion to
[`Speed_Up_Arcfit_Report.md`](Speed_Up_Arcfit_Report.md) §5.1.*

## Bottom line

**No reduced data product is worse because of R in any of the four cases.**

| case | what changes under R | which solution is right | effect on reduced data |
|---|---|---|---|
| `apf_levy/bin2` order 114 | 1D fit rejects the blue-end lines; off by up to 11 px there | develop's 1D fit | **none**: the 2D echelle fit, which the reduction uses, agrees to 0.016 px in every order |
| `apf_levy/bin2` order 81 | same, up to 14 px | develop's 1D fit | **none** (same 2D fit) |
| `gtc_osiris/R1000RMOS` DET01 slit 6 (spat 315) | a different wrong solution | **neither** (nor the old develop) | **none**: the slit is flagged `BADSKYSUB` in every run and nothing is extracted |
| `gemini_gmos/GS_HAM_B480_550` slit 0 (spat 44) | a different wrong solution | **neither**: there are no arc lines in this slit | the same under both codes: the slit is accepted and a junk object is extracted |

One case outside the four does change reduced data.  **UVES `860` order 81 is
masked under R, so it is not extracted (one of the 32 orders extracted
under develop).**  Under develop it is
kept only because a marginal 6-line match lets it pass, and its 1D fit is then
wrong by up to 165 px.  The order is still extracted under develop, using the
correct 2D echelle fit.

**Update (item 8, report §5.2).**  Both follow-ups below were adopted:
- `match_to_arxiv` no longer applies the floor to the archived arc.  This
  recovers UVES order 81 (§4), and changes no other echelle order.
- The `apf_levy/bin2` test file sets `min_frac_med_width = 0.3`.  Orders 114
  and 81 then have develop's solution (§1).

The four cases point to two weaknesses, neither of them new:
- On undersampled data (FWHM ≈ 1.5 px), the floor removes some **real** lines.
- Multislit `full_template` keeps solutions that fail its own RMS threshold
  (report §7).

**Data and method.**  Both codes rebuild the wavelength calibration from the
same stored arcs and slits (report §5.1), so every difference comes from the
floor:
- develop = acdf11f82 (`REDUX_OUT_PR/wcal_develop`);
- R = `speed_up_arcfit` 4818f1836 (`REDUX_OUT_PR/wcal_R`);
- "old develop" = 90c41e1a9, the Q21 baseline (`REDUX_OUT_PR/develop`).

Figures are made by `scripts/arcfit/arcfit_worse_figs.py`.

## 1. `apf_levy/bin2`, orders 114 and 81

![APF orders 114 and 81](figures/arcfit/worse_apf.png)

*Top row: the arcs, with dotted lines at the detections the floor removes.
Middle row: residuals of the 1D fits (x = rejected).  Bottom row: each code's
1D solution minus its own 2D echelle fit, and the 2D fits of R minus develop
(black).*

**What happens.**
- These are undersampled ThAr orders: FWHM 1.47 px, median Gaussian σ
  0.60 px, so the floor sits at σ = 0.30 px.
- The floor removes 7 detections in order 114 and 6 in order 81.  Some are
  **real lines**: 4065.48, 4082.74 and 4093.14 Å (order 114) and 5729.30 Å
  (order 81) are in develop's final fits, with residuals under 0.1 px.  Their
  fitted σ is 0.15–0.24 px because the line is narrower than the sampling,
  not because they are spikes.
- Losing a line near the blue end changes the iterative clipping.  R's fit
  then converges to a polynomial that rejects the blue-end lines (residuals
  +2 to +9 px).  The RMS rises from 0.050 to 0.099 px (order 114) and from
  0.049 to 0.214 px (order 81).  The 1D solution is off by up to 11 and
  14 px at the blue edge.
- Both RMS values stay below the threshold (0.2 × FWHM = 0.30 px), so
  neither order is flagged.

**Consequence: none for the reduction.**  APF uses `ech_2dfit = True`, so
wavelengths come from the 2D fit across all 55 orders.
- The 2D fits of the two codes agree to **0.016 px at most in every order**,
  and to 0.008 px in orders 114 and 81.
- The bad blue-end lines are only a handful of the ~2 300 lines the 2D fit
  uses, and it ignores them.

The only visible effect is the 1D RMS in `pypeit_chk_wavecalib` and the QA.
It would matter only with `ech_2dfit = False`, which no APF configuration
uses.

**Note for the floor.**  This is the clearest example of the floor removing
real lines.  The full-suite numbers (report §3) show that APF/Levy and the
other echelles lose the most lines.  If that becomes a concern, the
undersampled spectrographs could set `min_frac_med_width` lower (e.g. 0.3)
in their default parameters.

*Update (item 8):* with `min_frac_med_width = 0.3` in the test file, the
floor removes 110 detections instead of 279.  Orders 114 and 81 have
develop's lines and RMS again (56 lines / 0.050 px and 35 / 0.049 px), and
their 1D solutions are within 0.4 px of the 2D fit.  No order's RMS rises by
more than 0.02 px against develop.

## 2. `gtc_osiris/R1000RMOS`, DET01 slit 6 (spat 315)

![OSIRIS slit 315](figures/arcfit/worse_osiris.png)

*Left: the arc of slit 315 (black) and four neighboring slits (gray), with
the lines each code used.  Right: the three solutions for slit 315 and the
neighbors' solutions.*

**What happens.**  The arc in this slit is not like its neighbors': every line
is broad and split into several peaks.  The slit is narrow (16 px), and the
arc looks smeared along the spectral direction, perhaps a defect in the mask
slit or in its edge trace.
- `full_template` gives three different solutions for it:
  - develop: RMS 1.68 px, 27 lines;
  - R: 2.10 px, 19 lines, not even close to linear;
  - old develop: 0.53 px, 12 lines.
- **None of them is right.**  The neighbors all have a dispersion of
  2.63–2.65 Å/px; develop, R and old develop have median dispersions of
  2.85, 3.65 and 2.75 Å/px.
- Cross-correlating the observed night sky against the Paranal sky
  spectrum gives a correlation of 0.39–0.53 for the neighbors at zero lag.
  For all three solutions of slit 315 it is between −0.03 and 0.05.
- Both develop's and R's RMS exceed the slit's own threshold
  (0.15 × 7.8 px = 1.18 px).  Multislit `full_template` keeps the solution
  anyway, because it has no RMS safeguard (report §7).

**Consequence: none.**  The slit is flagged `BADSKYSUB` in the old develop
and the R reductions, and no object is extracted from it in either.  Only the
2D wavelength image of this slit is affected, and it is wrong under every
code.

## 3. `gemini_gmos/GS_HAM_B480_550`, slit 0 (spat 44)

![GMOS slit 44](figures/arcfit/worse_gmos.png)

*Left: the arc of slit 44 (black) and the three pieces of the long slit
(gray), with the "lines" each code used.  Right: the solutions.*

**What happens.**  Slit 44 is a 57-px sliver at the edge of the mosaic.  The
other three slits are 640–680 px pieces of the long slit.
- **Its "arc" contains no arc lines at all:** a smooth scattered-light ramp,
  the chip gaps and a few one-pixel spikes (hot pixels, chip-gap edges).
- Both codes "identify" 5–6 of these features and fit them:
  - develop: 6 features, RMS 0.03 px;
  - R: 5 features, RMS 0.00 px, an exact fit through 5 points, which turns
    over at the red end.
- Both are meaningless.  They are 130–170 Å away from the long-slit
  solution, and R's is not even monotonic.
- The old develop correctly failed this slit (`BADWVCALIB`).  Current
  develop and R both accept it.  Something in develop between 90c41e1a9 and
  acdf11f82 changed this, independently of the PR; most likely the revert of
  #2228, which changes the FWHM used for line detection.

**Consequence: the same under both codes.**  In the R reduction an object is
extracted in this slit (`SPAT0030-SLIT0044`), with a wavelength scale that has
no meaning.  Under current develop the slit would also be accepted and the
same object extracted, with a different meaningless wavelength scale.  The
science target (`SPAT1486-SLIT1787`) is unaffected: its solution is the same
under both codes.

**Worth a follow-up, independent of this PR:**
- A wavelength solution with as many fitted lines as free parameters (here 5
  lines) should be rejected, not reported with an RMS of 0.00 px.
- A slit whose arc has no line detected above `sigdetect` should not reach
  `full_template` at all.

## 4. Not one of the four, but consequential: UVES `860`, B_1 order 81

![UVES order 81](figures/arcfit/worse_uves.png)

*Left: the arc of order 81 and the lines of develop's 1D fit.  Right: develop's
1D fits minus its 2D fit for orders 80–82 (blue), and the 2D fits of R minus
develop (vermilion, flat at zero).*

**What happens.**
- Both codes fail order 81 on the first pass (RMS over threshold), so
  `redo_echelle_orders` tries again with `match_to_arxiv`, guided by the
  2D fit.
- Under develop, that match finds **6** lines.  That is enough (`nreid_min` =
  1), and the refit gives 38 lines and RMS 0.255 px.  Even so, the 1D
  solution is wrong below pixel ~1200, by up to 165 px against the 2D fit
  (right panel).
- Under R the match finds **0** lines, and the order is masked
  `BADWVCALIB`.  The floor removes none of the lines in the order-81 arc
  itself (86 detections either way).  In `match_to_arxiv` the floor also
  applies to the *archive* spectrum's lines, and I have not traced which
  change empties the match.  Develop's 6 matches are already marginal.

**Consequence: one order lost.**  The Q21 R reduction extracts 31 orders
(81 missing); the old-develop reduction extracts 32.  The 2D fits of the two codes agree to 0.18 px in orders
80–82, so the wavelength scale for order 81 exists under R.  The order is
lost only because its 1D refit failed.  Under develop it is extracted with
the 2D-fit wavelengths, which are correct, even though its 1D fit is not.

**Possible fixes, smallest first:**
- (a) Keep the floor out of the archive spectrum in `match_to_arxiv`.  The
  archive is a clean template, so that is the same logic as for the
  synthetic cross-correlation arc (report §1).
- (b) In `redo_echelle_orders`, keep an order whose reidentification fails
  if the 2D fit covers it.  This changes behavior for develop too and
  belongs in a separate PR.
- (c) Accept the loss.

*Update (item 8): (a) was adopted and tested on the 50 echelle setups.*
- Order 81 is fit again (35 lines, RMS 0.71 px), so it is extracted, as
  under develop.  No other order changes.
- Its 1D solution is wrong, as develop's is: R2's turns over near
  pixel 2 000, and develop's is off by 165 px.  This does not matter, because the reduction
  uses the 2D fit, which agrees with develop's to 0.09 px at order 81.
- With order 81's lines added, the 2D fit is somewhat better in the poorly
  constrained reddest orders (report §5.2).

## Reproduce

```
PYTHONPATH=/mnt/tank/Astronomy/PypeIt/worktrees/wc_R \
    python pypeitdev/speed_up/scripts/arcfit/arcfit_worse_figs.py
```

This reads `REDUX_OUT_PR/{wcal_develop,wcal_R,develop}` and writes
`Reports/figures/arcfit/worse_{apf,osiris,gmos,uves}.png`.  The numbers
quoted above (2D-fit differences, sky cross-correlations, floor removals,
the `match_to_arxiv` counts) come from the checks logged in C.md
("Revert to CurveFit?" item 7).
