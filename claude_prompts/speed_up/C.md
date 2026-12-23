# Speed up PypeIt -- PR C (Arc-fit vectorization)

## Goals

Implement **workstream C** of the locked speed-up plan: replace the per-line
`scipy.optimize.curve_fit` Gaussian fit in `pypeit/core/arc.py:fit_arcspec`
(reached via `pypeit/core/fitting.py:fit_gauss`) with a **vectorized weighted
analytic log-parabola fit across all detected arc lines at once**, polished with
a few batched Gauss–Newton iterations and backed by a per-line `curve_fit`
fallback for the lines the analytic fit cannot handle. This removes ~1.11 million
`curve_fit` calls and 93 million `gauss_3deg` evaluations from a Keck/DEIMOS
reduction (`fit_gauss` cum **840 s**), speeding up both wavelength calibration and
tilt tracing. Self-contained: one function, one module.

## Claude

### Skills

Consider using the skills in `PypeIt-development-suite/.claude/skills/` — in
particular `run-dev-suite` (the RMS vetting), `wavelength-calibration`,
`build-docs`, and `update-changelog`.

## Context

Authoritative documents (read the coding doc section first; it is the
implementation contract):

- **`PypeIt-development-suite/pypeitdev/speed_up/Reports/speed_up_coding.md` §3**
  — "PR C — Vectorized arc-line Gaussian fitting". Sub-anchors §C.1 (what is
  being replaced), §C.2 (the math, with the full derivation), §C.3 (the
  implementation sketch, including `_gauss_newton_refine` and
  `_fit_arcspec_curvefit`), §C.4 (the edge-case table), §C.5 (tests), §C.6
  (dev-suite vetting), §C.7 (validation/re-profiling), §C.8 (docs). §0.2 is a
  grounded code map; §7 is the risks/revert table.
- **`Reports/speed_up_design.md` v0.5 (locked)** — §0 locked decisions, §4 Tier 1
  "Vectorize arc-line Gaussian fitting", §8 roadmap.
- **Profile reports** — `Reports/keck_deimos_600zd_m_6500_profile_report.md`
  (`fit_gauss` cum **840 s** over **1.11 M** `curve_fit` calls; `gauss_3deg` self
  **332 s** over **93 M** calls; `curve_fit` cum 648 s; `leastsq` cum 586 s) and
  `Reports/shane_kast_blue_A_profile_report.md` (small — ~1–3 s).
- **Profiling scripts** — `pypeitdev/speed_up/scripts/profile_kast_blue.py`,
  `profile_deimos.py`, `analyze_profile.py`.
- **PR A/B results** — `Reports/speed_up_results.md`, and the Logs in
  `claude_prompts/speed_up/A.md` and `B.md`.

Repository and branch:

- Code repo: `/mnt/tank/Astronomy/PypeIt/PypeIt` (same as
  `/home/xavier/Projects/PypeIt/PypeIt`).
- **Branch stack (as actually built; updated 2026-10-20 after PR B):**
    - A: `speed_up_qa` → merged to **`develop`** (#2198).
    - B: lives on **`speed_up_B`**, not `speed_up_detpar`.  That branch was
      never created (B.md Q1(a)).  PR **#2209** (`speed_up_B` → `develop`) is
      open and under review by Tim Pickering.  `develop` has been merged into
      it up to `72e448f75`.
    - **C: `speed_up_arcfit`, branched from `speed_up_B` at `72e448f75`.**
      **PR C targets `speed_up_B`**, and is retargeted to `develop` once #2209
      merges.  The `speed_up` integration branch has been superseded: the PRs
      go straight to `develop`.
    - A stray local branch `speed_up_C` also points at `72e448f75` (see Q1).
- PR B is complete on `speed_up_B`.  All B prompts and PR prompts 1–7 are done;
  only Tim's re-review is outstanding.  Things PR B changed that matter here:
    - `run_pypeit --ncpu N` reduces detectors in worker processes
      (`pypeit/parallel.py`).  The start method is `forkserver` on Linux and
      `spawn` elsewhere, and `PYPEIT_MP_START` overrides it.  cProfile does not
      see inside the workers, so **profile at `--ncpu 1`**.
    - Products are bit-identical across `ncpu` only on Linux, and only for data
      that already reproduce run to run.  Multi-slit is not reproducible even
      serially (#2208, `EDGE_CEN` off by 1 ULP).  So dev-suite comparisons
      before and after C on multi-slit setups carry that noise floor as well as
      C's own changes.
    - #2211 (`[rdx] fit2d_chunk`, lower memory) is merged into `speed_up_B`.
    - Latest DEIMOS 600ZD numbers (`speed_up_results.md`, "After the B port"):
      `--ncpu 4` forkserver gives a **3 391 s** wall and 36.5 GB peak PSS.
      Serial baseline: 12 390 s.

Key facts about the code being changed:

- `fit_arcspec(xarray, yarray, pixt, fitp)` loops over every detected peak and
  calls `fitting.fit_gauss` → `curve_fit(gauss_3deg, …)` with **no** `sigma`, so
  the objective is unweighted least squares in **linear** space.
- The windows are tiny: `nfitpix = round(1.25*fwhm)`, so for the typical
  `fwhm=4` the window is **7 pixels**.
- `yarray` is the **continuum-subtracted** arc, so wing pixels routinely go
  **≤ 0** — a naive log-space fit cannot use them. This is the central accuracy
  risk and the reason for the Gauss–Newton polish.
- `centerr` is returned as `fitcov[1,1]`, i.e. the **variance** of the centre
  (despite the name).  It reaches `all_ecent` in
  `wvutils.arc_lines_from_spec`, and from there `HolyGrail._det_weak/_det_stro`
  and `get_use_tcent`.  **It is never used numerically.**  Every caller
  discards it (`use_tcent, _ = …`), or assigns it to a variable that is never
  read (`autoid.py:2232-2233, 2985`).  So `centerr` only has to keep its
  shape, its sign and the −999 sentinel; its accuracy does not matter.  Legacy
  `centerr` is also `inf` whenever `curve_fit` cannot estimate a covariance
  (31 of 4 259 lines on the Paranal sky).
- `fit_gauss` has exactly one other, cold caller
  (`pypeit/multislit_flexure.py`) — leave it untouched.
- Downstream filters in `detect_lines` are unchanged and still apply:
  `twid > 0`, `twid < fwhm_max/2.35`, `tcent > 0`,
  `tampl_true < nonlinear_counts`, `abs(tcent-pixt) < 0.75*fwhm`.
- **`detect_lines`, and therefore `fit_arcspec`, has callers outside
  wavelength calibration**, so PR C also moves:
    - object finding (`findobj_skymask.py:2167`: `fit_frac_fwhm=1.5`,
      `max_frac_fwhm=10`, on a smoothed S/N profile);
    - edge/trace peak finding (`trace.py:1466`, on Sobel-collapsed profiles);
    - the spatial-flexure cross-correlation peak (`flexure.py:90`, which checks
      `pix_max[0] == -999.0`);
    - sky-line matching (`flexure.py:283,289`);
    - tilt tracing (`tracewave.py:63`).

  `test_extraction.py`, `test_skysub.py` and the slit-edge checks in the vet
  suite are therefore relevant too, not only the wavelength and tilt RMS.
- **Grounded on the Paranal sky spectrum** (`test_detect_lines`: 4 259 peaks,
  `fit_interval = 3`), scratch probe only:
    - legacy `curve_fit` raises `RuntimeError` on **248** lines;
    - **56** lines converge to a **negative σ**.  `gauss_3deg` only uses σ²,
      so the sign is arbitrary, but `twid > 0` rejects those lines.  49 of the
      56 would pass every other filter;
    - 144 lines end up with a centre more than `fit_interval` from `pixt`;
    - 35% of the windows contain a pixel ≤ 0.
- **The sketch's analytic seed, on the same sky lines**, gives a median |Δc|
  of 0.053 px against legacy and a 99th percentile of 2.1 px.  With
  `GN_ITER = 0` it falls back on **13.2%** of lines, not the "<1%" of §C.7:
    - 157 lines have fewer than 4 positive pixels;
    - 287 have `a2 >= 0`;
    - 119 have `|u0| > fit_interval`.

  Arc lamps are cleaner than night sky, so measure it on DEIMOS in Task 2.
- **The sketch's `np.linalg.solve` calls fail on NumPy ≥ 2** (the
  `pypeit14b` env runs numpy 2.5).  A stacked right-hand side of shape `(n,3)`
  is now read as a matrix: "mismatch in its core dimension".  Use
  `np.linalg.solve(A, b[..., None])[..., 0]`, both in `fit_arcspec` and in
  `_gauss_newton_refine`.
- **The sketch's fallback mask disagrees with the §C.4 table.**  `usable`
  includes `ngood >= ARCFIT_MIN_GOODPIX`, and the fallback is
  `usable & ~ok`.  So a line with fewer than 4 positive pixels gets **no fit at
  all** (−999).  §C.4 says it "falls back to `curve_fit`, matching the old
  behaviour".  The fix is to keep two masks:
    - `attempt = (nwin > 0) & (nwin >= fit_interval)`: the old `continue`
      guards;
    - `analytic = attempt & (ngood >= ARCFIT_MIN_GOODPIX)`: the solve;
    - fallback on `attempt & ~ok`.

  See Q2.
- The legacy loop computes `pmin = pixt[p] - fit_interval` with no `int()`.
  The sketch's `_fit_arcspec_curvefit` adds `int(...)`, which is harmless for
  the integer `pixt` from `detect_peaks`.  The move is otherwise verbatim.

Locked decisions relevant to PR C (a fresh session needs no other context):

- **Noise-level output changes are acceptable**, vetted by the dev-suite
  wavelength/tilt RMS checks. (This is the one workstream that is *not* required
  to be bitwise identical — the identical-output requirement in PR B is about
  `ncpu=1` vs `ncpu>1`, which this PR does not affect.)
- **Q3 (accepted):** ship with **`ARCFIT_GN_ITER = 3`** — the analytic weighted
  log-parabola provides the seed, then 2–3 batched, damped Gauss–Newton
  iterations refine against the *exact* `curve_fit` objective (linear space, all
  in-bounds pixels **including the negative wings**), which tracks `curve_fit`
  to ~1e-6 instead of only to the log-space approximation. Still fully
  vectorized; still no `scipy` call. **Report both variants' RMS** (`GN_ITER=0`
  and `GN_ITER=3`) in the PR description.
- **Weighting:** the log-space fit must be weighted by `w_i = y_i` (Guo
  weighting), i.e. minimise `Σ y_i² (ln y_i − p(u_i))²`. An unweighted log fit is
  badly biased toward the faint wings and will not match `curve_fit`.
- **Conditioning:** fit in the window-centred coordinate `u = x − x[pixt]`, not
  absolute pixel `x`. A 7-pixel absolute-`x` Vandermonde at `x ≈ 3000` has a
  condition number ~1e14.
- **Keep the legacy loop verbatim** as `_fit_arcspec_curvefit` — it is both the
  per-line fallback and the reference implementation for the tests.
- **Kill switch:** a module-level `USE_VECTORIZED_ARCFIT = True` in
  `pypeit/core/arc.py` restores the exact previous behaviour when set to `False`.
- **Out of scope:** the B-spline kernel (`pypeit/core/bspline/`) — another branch.
  Do not touch it. Also do not touch `moment1d` (a v2 candidate) or
  `pypeit/multislit_flexure.py`.

## Running

If you need to run Python or PypeIt, use the **`pypeit14b` conda environment**
(Python 3.14, numpy 2.5; editable install of this repo).  The `pypeit` env is
broken: `import astropy` fails with `numpy has no attribute 'in1d'`.  This was
re-confirmed 2026-10-20, and B.md Q8 settled on `pypeit14b` too.  The shell's
default environment shadows it, so use the absolute env binaries:

```bash
/home/xavier/miniconda3/envs/pypeit14b/bin/python
/home/xavier/miniconda3/envs/pypeit14b/bin/run_pypeit
/home/xavier/miniconda3/envs/pypeit14b/bin/pytest
```

Dev-suite runs: use B's safe recipe, adopted after the 2026-10-13 workstation
crash.  Run one suite at a time, at `-t 1`, each inside
`systemd-run --user --scope -p MemoryMax=80G -p MemorySwapMax=0`.  If a
setup is re-reduced into an existing `REDUX_OUT` directory, **remove its
`Science/` first**.  `-m` rebuilds the calibrations but merges new objects into
the old spec1d (B.md QP7, left unfixed in the harness).

## Prompts

1. Read this doc.  Perform the 1st task under Tasks.
2. Read this doc.  Perform the 2nd task under Tasks.
3. Read this doc.  Perform the 3rd task under Tasks.
4. Read this doc.  Perform the 4th task under Tasks.
5. Read this doc.  Perform the 5th task under Tasks.
6. Read this doc.  Perform the 6th task under Tasks.
7. Read this doc.  Perform the 7th task under Tasks.
8. Read this doc.  Perform the 8th task under Tasks.
9. Read this doc.  Perform the 9th task under Tasks.
10. Read this doc.  Perform the 10th task under Tasks.
11. Read this doc.  Perform the 11th task under Tasks.

12. Read this doc.  Perform the 1st task under PR

## Tasks

1. **Prepare.** Create the branch and ground yourself; write no production code
   yet.
    - Confirm PR B is complete on `speed_up_B`. Then create and check out
      **`speed_up_arcfit`** from **`speed_up_B`** (`speed_up_detpar` was
      never created); report the HEAD commit.
    - Update this prompt doc as need to be account for all of the changes in PR B.
    - Read `Reports/speed_up_coding.md` **§0**, **§3** and **§7** in full, and
      work through the derivation in §C.2 until you can re-derive
      amplitude/centre/sigma from the three parabola coefficients and the centre
      variance from the Jacobian propagation.
    - Read the code: `pypeit/core/arc.py` (`detect_lines`, especially the
      continuum subtraction, the `fit_arcspec` call and the `good` mask; then
      `fit_arcspec` itself) and `pypeit/core/fitting.py` (`fit_gauss`,
      `gauss_3deg`, `guess_gauss`).
    - Enumerate the consumers of the `fit_arcspec` outputs so you know what must
      not change shape or sentinel convention:
      `git grep -n "detect_lines(\|centerr\|ecent" -- pypeit/`.
    - Verify the line numbers in coding-doc §0.2/§3 still hold after PRs A and B;
      note any drift.
    - Ask questions in the Q&A section below. Log your work in the Logs section.

2. **Implement the vectorized log-parabola core + the legacy fallback.**
   Coding-doc **§C.3**, first half.
    - Add the module constants `USE_VECTORIZED_ARCFIT`, `ARCFIT_GN_ITER` and
      `ARCFIT_MIN_GOODPIX` to `pypeit/core/arc.py`.
    - Move the original per-line loop verbatim into
      `_fit_arcspec_curvefit(xarray, yarray, pixt, fit_interval, sz_a, which,
      ampl, cent, widt, centerr)`, filling the output arrays in place for the
      indices in `which`.
    - Rewrite `fit_arcspec` with the batched path: window index array
      `idx = pixt[:,None] + off[None,:]` with an `inb` in-bounds mask (windows
      truncated at the spectrum edges, exactly as the old loop did), the pixel
      mask `gpm = inb & isfinite(y) & (y > 0)`, the `usable` guard reproducing
      the old `continue` conditions (`nwin > 0`, `nwin >= fit_interval`) plus
      `ngood >= ARCFIT_MIN_GOODPIX`, the moment arrays `S[0..4]` / `T[0..2]` with
      weights `w² = y²`, the stacked `(nline,3,3)` `np.linalg.solve`, and the
      back-substitution to `amp`/`u0`/`sig` with the `a2 < 0`,
      `abs(u0) <= fit_interval` and finiteness guards.
    - Wire the fallback: lines that are `usable` but not `ok` go through
      `_fit_arcspec_curvefit`; warn if more than 25% of lines fall back.
    - Preserve the `-999.0` sentinels, the return signature
      `(ampl, cent, widt, centerr)`, and the docstring (updated to describe the
      new method).
    - Set `ARCFIT_GN_ITER = 0` for now so this task can be validated on its own.
    - Ask questions in Q&A. Log your work in the Logs section.

3. **Add the Gauss–Newton polish and the centre variance.** Coding-doc **§C.3**,
   second half, and the `centerr` derivation in **§C.2**.
    - Implement `_gauss_newton_refine(u, y, gpm, amp, u0, sig, ok, niter, lam)`:
      batched Jacobian over the three parameters, Levenberg-damped 3×3 normal
      equations solved with `np.linalg.solve` on the good subset, `niter`
      iterations. It must use **all in-bounds pixels including the negative
      wings** (mask `inb`, not `gpm`) — that is the whole point, and it is what
      makes the result track `curve_fit`.
    - Implement `_center_variance(A, coef, u, w2, lny, ngood, ok)`:
      `Cov = s²·inv(A)` with `s² = Σ w²δ²/(ngood−3)`, then propagate through
      `∂c/∂a1 = −1/(2a2)` and `∂c/∂a2 = a1/(2a2²)`.
    - Set **`ARCFIT_GN_ITER = 3`** (the accepted Q3 default).
    - Walk the §C.4 edge-case table and confirm each case is handled: negative /
      zero flux, NaN pixels, peaks at the array edges, too few positive pixels,
      upward parabola (`a2 >= 0`), singular normal matrix, amplitude overflow in
      `exp()`, saturated/flat-topped lines, centre outside the fit window, and
      `sz_p == 0`.
    - Ask questions in Q&A. Log your work in the Logs section.

4. **Tests.** Coding-doc **§C.5**.
    - Extend `pypeit/tests/test_arc.py` with the `_synthetic_arc` fixture helper
      (fixed seed — determinism is a repo rule) and:
      `test_fit_arcspec_recovers_truth`,
      `test_fit_arcspec_matches_curve_fit` (toggles `USE_VECTORIZED_ARCFIT` to
      compare against the retained legacy implementation; centroids within
      0.02 px, widths within 2%), `test_fit_arcspec_edge_cases` (peaks at index 0
      and N−1, an all-negative window; no NaN may reach the caller), and
      `test_fit_arcspec_no_curve_fit_on_clean_data` (monkeypatch
      `fitting.fit_gauss` to raise; the vectorized path must not call it on clean
      data).
    - Keep the existing `test_detect_lines` assertion (`len(arx_w) > 3275`) — it
      is a real-data regression on the new code. If the count changes, stop and
      investigate before proceeding.
    - Run `pytest pypeit/tests` in the `pypeit14b` env; must be green.
    - Also record a quick micro-benchmark (vectorized vs legacy on ~2 000 lines)
      for the PR description.
    - Ask questions in Q&A. Log your work in the Logs section.

5. **Dev-suite RMS vetting (both GN variants) + docs and changelog.**
   Coding-doc **§C.6** and **§C.8**.
    - Run the reductions and the vet tests:

      ```bash
      cd $PYPEIT_DEV
      ./pypeit_test reduce -i shane_kast_blue shane_kast_red keck_deimos keck_lris_blue
      pytest vet_tests/test_wavelengths.py vet_tests/test_wavetilts.py \
             vet_tests/test_extraction.py vet_tests/test_skysub.py \
             --redux_out $PYPEIT_DEV/REDUX_OUT
      ```

    - Per **Q3**, do this for **both** `ARCFIT_GN_ITER = 0` and
      `ARCFIT_GN_ITER = 3`, and tabulate the per-setup wavelength RMS
      (`test_shane_kast_red`, `test_deimos`, `test_keck_lris_blue`, …) and the
      tilt RMS (`test_wavetilts.py::test_run`) for both, alongside the pre-change
      baseline. Acceptance: **no setup's RMS degrades beyond its existing
      tolerance, and no setup loses arc lines.** Ship `GN_ITER = 3`.
    - Docs/changelog: add the §C.8 bullet to `doc/releases/2.1.0dev.rst` under
      **Under-the-hood Improvements** (use the `update-changelog` skill). No new
      user-facing parameter, so `doc/pypeit_par.rst` is unchanged; regenerate
      `doc/api` and check `doc/sphinx_warnings.out` is empty.
    - Ask questions in Q&A. Log your work in the Logs section.

6. **Validate, re-profile and summarize.** Coding-doc **§C.7** and the
   cross-cutting checklist in **§4** of the coding doc.
    - Re-profile both setups at **`--ncpu 1`** (so cProfile sees everything —
      with `ncpu>1` the child processes are invisible to the in-process
      profiler).
    - Confirm in the `.pstats.txt` tables that `fitting.py:fit_gauss` (baseline
      cum **840 s**, 1.11 M calls), `gauss_3deg` (self **332 s**, 93 M calls) and
      scipy's `leastsq` (**586 s**) have dropped to noise, and that the residual
      `curve_fit` calls are the fallback only — typically **<1% of lines**.
    - **Expected (§C.7): ~700–800 s off DEIMOS (~6% of the original wall);
      ~1–3 s off Kast.**
    - Sanity-check the products: `spec1d` `WAVE_RMS` values and the QA arc-fit
      PNGs for a couple of slits.
    - Append the numbers and the RMS table to `Reports/speed_up_results.md` (new
      "after-C" section), note the total A+B+C improvement versus the original
      12 390 s / 119 s baselines, and summarize in the Logs section below.
    - Report the A+B+C total both serially (C's gain is a serial-time gain)
      and at `--ncpu 4` against B's 3 391 s.
    - Finally, note the remaining pre-merge steps.  #2209 still needs Tim's
      re-review and merge, after which PR C is retargeted to `develop`.  The
      DEIMOS `--ncpu 4` run was already done in B, but the multi-slit products
      are not reproducible run to run (#2208), so there is no identical-output
      check left to do for C.  One full dev-suite pass (`./pypeit_test all`,
      using the safe recipe under Running) at the tip of `speed_up_arcfit`
      before merging.  Ask any remaining questions in Q&A.

7. **Write the final report, `Speed_Up_Arcfit_Report.md`** (added per Q6; the
   last item before the Pull Request).  Create it in
   `PypeIt-development-suite/pypeitdev/speed_up/Reports/`.  It is the
   standalone record of workstream C, for readers who have not followed these
   logs.  It should cover:
    - what was replaced and why, with the profile numbers;
    - the method: the weighted log-parabola, the Gauss–Newton polish, the
      moment-seeded rescue (if adopted), and the `curve_fit` fallback;
    - how faithful the new fit is to legacy `curve_fit`, on the Paranal sky and
      on DEIMOS arcs;
    - the line-count changes, with the reasons: negative σ (Q3) and the
      saturated lines (Q6);
    - **worked examples, with figures, of the saturated, flat-topped DEIMOS
      lines that the new fit rejects**: the window pixels, the legacy and new
      fits overplotted, and why the legacy fit is an artefact.  Also an example
      of a negative-σ line;
    - the fallback rate and where the remaining time goes;
    - the dev-suite RMS table for both `GN_ITER` variants;
    - the re-profiling numbers, and the A+B+C totals;
    - the kill switch, and the remaining risks.
    - A discussion of how including saturated lines can improve the fit (by more IDs)

   Use the `dataviz` skill for the figures, and keep the plotting scripts
   under `pypeitdev/speed_up/scripts/` so the figures can be regenerated.
   Ask questions in Q&A.  Log your work in the Logs section.

8. **Slide deck** Please create a slide deck for the PR description.  It should be named `Speed_Up_Arcfit_Slide_Deck.pptx` in `PypeIt-development-suite/pypeitdev/speed_up/Slides/`.  It should cover:
    - what was replaced and why, with the profile numbers;
    - the method: the weighted log-parabola, the Gauss–Newton polish, the
      moment-seeded rescue (if adopted), and the `curve_fit` fallback;
    - how faithful the new fit is to legacy `curve_fit`, on the Paranal sky and
      on DEIMOS arcs;
    - the line-count changes, with the reasons: negative σ (Q3) and the
      saturated lines (Q6);
    - the fallback rate and where the remaining time goes;
    - the dev-suite RMS table for both `GN_ITER` variants;
    - the re-profiling numbers, and the A+B+C totals;
    - the kill switch, and the remaining risks.
    - A discussion of how including saturated lines can improve the fit (by more IDs)

Libreoffice is installed on the workstation. 
Be sure to use fonts no smaller than 20pt.
Make sure each slide has a one sentence summary of its contents.
Use Opus 5.5. Log your work.

9. **Additional figures for the Report.**  I have read the report and the slides.  
I would like additional figures to be inluded in the Report to further examine
some of the changes.  These are: 
    - A figure showing the degradation of the "830G_L_8100: RMS 0.051 → 0.27 px" solution; ideally like the usual `Arc_1dfit` PNG
    - A figure showing the "blue-end misidentification on 600ZD MSC01 slit 2".  Also like the usual `Arc_1dfit` PNG
    - A figure showing the sigma values for several instruments+configurations.  Maybe plot as a function of wavelength; highlight those that were kept by option B but would have been rejected by option A.

After making the figures, add them and a discussion to the Report.
Do not edit the Slides yet.
Use Opus 5.5. Log your work.


10. **Reject on sigma.** I wish to consider adding a constraint on the sigma values, in particular to reject
very narrow lines.  In general, we expect no line to be more narrow than FWHM=2 pixels, so sigma should be greater
than 0.85 pixels.  Read your report on this point and also check whether PypeIt already has a a constraint on sigma
in the code.  Examining the figure you just made on sigma, I belive the cut used to "hand off" B lines to A will successfully remove bad lines.  That is, we should stick with B and do no hand off for such features.
Discuss this with me in the "Q&A/Reject on sigma" section below.
Use Opus 5.5. Log your work.

11. **Implement the Rule.** Read my answers in Q&A/Reject on sigma.  Implement the new
rule in the code and remove the hand-off to A.
Add new vet tests for this rule.
Use Opus 5.5. Log your work.

12. **OOM issues.** When running the devsuite to perform the "Extra tests" step in the PR section below,
I am encountering OOM issues.  These are described in some detail in the Logs section of the 
`/home/xavier/bin/claude_prompts/profx_issues.md` file.  Please read that file, examine our 
modifications to PypeIt for speed-up and suggest a solution to the OOM issues.
Put your findings, suggestions and questions in the "Q&A/OOM" section below.
You are welcome to do some isolated testing to help you understand the issues.
I am not yet convinced that it is a PypeIt issue as I was running other tasks at the same time.
Use Opus 5.5. Log your work.

## PR

1. **Extra tests.**  Ok, before I issue a PR, I wish to understand how much the current wavelength
solutions change when we run on the `develop` branch vs. the `speed_up_arcfit` branch.  The primary
metrics to focus on are:
    - IDs_Wave_cov(%) :: as provided by the `pypeit_chk_wavecalib` script
    - The number of lines Nlin used in the final solution
    - The RMS of the wavelength solution
    - The measured_FWHM of the arc lines

   To do this, run the full DevSuite on the `develop` branch and the `speed_up_arcfit` branch.
Then compare the results in a new report named `Speed_Up_Arcfit_DevSuite_Comparison.md` in `PypeIt-development-suite/pypeitdev/speed_up/Reports/`.
It should cover:
    - The metrics mentioned above for the `develop` branch and the `speed_up_arcfit` branch
    - A discussion of the changes in the metrics
    - A discussion of the changes in the wavelength solutions
    - A discussion of the changes in the arc line measurements
    - A discussion of the changes in the arc line fits
    - A discussion of the changes in the arc line fits

Include figures throuhgout the report.
Use Opus 5.5. Log your work.

2. **Report me**  Prompt 1 has been executed and you have identified a number of potential problems.
Please read my answer to Q17 and then proceed.
Use Opus 5.5. Log your work.

3. **Fixes**  Please read my answer to Q18 which indicates which fixes to make to the
code and the DevSuite to address the issues you identified in the previous prompts.
Proceed with those fixes and report back.
If you have any new questions, ask them in the "Q&A/Fixes" section below.
Use Opus 5.5. Log your work.

4. **Updating the main Report**
We are now close to submitting the PR.  However, our reoprt `Speed_Up_Arcfit_Report.md` has fallen
out of date.  Please update it to reflect the changes since the last update.
This includes the fact that option B now becomes the default and the hand-off to A is no longer used
unless demanded by the user.
I also wish for you to add a summary of the `Speed_Up_Arcfit_DevSuite_Comparison.md` report 
to the main Report.  It can be rather high level and otherwise include reference/links to 
the various items in the `Speed_Up_Arcfit_DevSuite_Comparison.md` report.
If you have any new questions, ask them in the "Q&A" section below.
Use Opus 5.5. Log your work.

5. **Speed query**
The executive summary of the report now notes that the speed-up is 8.9% when using option B
and that most of this is due to the flexure cache.  Why have the changes to arc line fitting
not resulted in a significant speed-up?
Please answer this question in the "Q&A/Speed" section below
and pose any questions of your own if you have any.
Use Opus 5.5. Log your work.

6. **Docs.** 
Now that we are ready to issue a PR, please make a final pass on the PypeIt docs to
ensure they are up to date and correct with the changes related to this PR.
If you have any new questions, ask them in the "Q&A" section below.
Use Opus 5.5. Log your work.

7. **Issue PR** Ok, I am going to issue PRs for this speedup, one per repository. 
Please put drafts for the PRs in the "PR Conversation" section below describing what 
was done and pointing at the main related reports.  I will then post them with the actual
PRs on GitHub.
Use Opus 5.5. Log your work.



## Revert to CurveFit?

1. It appears that adding code to perform the vectorized line fitting has not resulted in a significant speed-up.
Nearly all of it was from the flexure cache.  However, by adopting the new method, we did find issues with
the previous arc fitting that should be addressed.  In particular, we were including spurious saturated
features and lines with FWHM that were far too narrow.
I wish to explore whether we can revert to using `curve_fit` for the line fitting, maintain most
of the speed up we have acheived and address the issues we found with the previous arc fitting.
Let us discuss this in the "Q&A/Revert?" section below.
Also, see my answer to Q19 and react accordingly.
Use Opus 5.5. Log your work.

2. Ok, we will revert.  Please read my answers in the "Q&A/Revert?" section below and 
then proceed accordingly.
If any issues aries or you have any questions, ask them in the "Q&A/Revert?" section below.
Use Opus 5.5. Log your work.

3. Ok, that is better.  An additional changes before we run the tests (and I will answer Q21):
Make `ARCFIT_MIN_FRAC_MED_WIDTH` and `ARCFIT_MIN_NLINES_MED_WIDTH` and their default values
into `pypeit.par.pypeitpar.py` as new user parameters.
Use Opus 5.5. Log your work.

4. I have merged in `origin/develop`.  Please check that the tests are ok.
I will then answer Q21 and ask you to run the tests.
Use Opus 5.5. Log your work.

5. Ok, proceed with the testing as per Q21.  Then udpate the Report accordingly.
If any issues or questions arise, put them in the "Q&A/Revert?" section below.
Use Opus 5.5. Log your work.

6. I have answered Q22.  Write the script to rebuild the wavelength calibrations from the stored arcs and silts with both codes and then run it and report back.
Use Opus 5.5. Log your work.

7. Thanks for the summary of the full run.  Can you scrutinize the 4 cases that are "worse" 
and write a separate brief report on them?  Call it `ypeIt-development-suite/pypeitdev/speed_up/Reports/Speed_Up_Arcfit_DevSuite_Comparison_Worse.md`.  Include figures.
I wish to understand if any of these are really consequential.
Also, I have answered Q23.
Use Opus 5.5. Log your work.

8. Given your Report, let us make these additinal changes to the code:
   - Set `min_frac_med_width=0.3` for the apf_levy spectrograph for bin2.  Let's just do that by editing its PypeIt test file
   - Keep the floor out of the archive spectrum in `match_to_arxiv`.  Make that one line change and re-run the echelle spectrographs.  Just re-run the wavelengths, not the full reduction.  Then update the Report(s) accordingly
Use Opus 5.5. Log your work.


## PR Conversation

*Drafts ("PR" item 7, Dec 4).  Branches: PypeIt `speed_up_arcfit` →
`develop`; dev suite `dev_speed_up_C` → `develop`.  The report links assume
the dev-suite branch keeps its name; see Q25 before posting.*

### PypeIt

**Title:** Faster spectral flexure; reject sub-resolution arc "lines"

This PR comes from a profiling study of a serial Keck/DEIMOS reduction.  It
makes two changes to the line detection and fitting, and two
instrument-specific fixes found while validating them on the full dev suite.

**1. Spectral flexure: measure the archived sky FWHM only once**
- `flexure.get_archive_spectrum` measured the FWHM of the *same* archived sky
  spectrum for every slit and science frame.  In a serial DEIMOS 600ZD run
  that was 170 calls and ~800 s.
- It is now measured once per sky file and process
  (`flexure._archive_sky_fwhm`, `functools.lru_cache`).  The results are
  bit-identical.
- Estimated saving: **~7.6%** of that reduction.

**2. A median-width floor in `arc.detect_lines`**
- New behavior: detected lines whose Gaussian σ is less than
  `min_frac_med_width` (default 0.5) times the median σ of the lines in the
  same spectrum are rejected.  The cut is skipped for spectra with fewer than
  `min_nlines_med_width` (5) lines.
- Arc lines share the instrumental profile.  Much narrower features (hot
  pixels, cosmic rays, noise spikes) were kept until now whenever
  `curve_fit` converged on them, and a few entered final wavelength fits.
- Both settings are new user parameters, `[calibrations][wavelengths]
  min_frac_med_width` and `min_nlines_med_width`.  They are passed to the
  line detection of the wavelength calibration and the tilts; 0 disables the
  cut.
- The cut is **off** for:
  - peaks that are not arc lines: slit edges, object profiles and
    cross-correlation peaks;
  - the synthetic arc that `full_template`/`reidentify` cross-correlate;
  - the archived arc that `match_to_arxiv` matches against when it
    re-identifies failed echelle orders.

**3. `fit_arcspec` hardening.**  Fit windows with non-finite pixels are
skipped instead of raising.  Fits with non-finite parameters return the −999
sentinel instead of NaN, which slipped past `flexure.py`'s `== -999` check.

**4. Instrument fixes**
- **MMT/MMIRS:** the `J_zJ`, `HK_zJ` and `K3000_Kspec` `reid_arxiv` templates
  held three identical copies of the spectrum.  That gave an exact tie in the
  `full_template` cross-correlation, and one `J_zJ` slit went from RMS 23 px
  to 0.11 px once fixed.
- **Gemini/GNIRS 32/mm SXD:** the order-8 tilts now use `spec_order = 2`.
  The 4th-order fit could curl by tens of pixels at the blue end.

**What it changes in the results**

Wavelength calibrations were rebuilt from identical stored arcs and slits
with `develop` and with this branch, over the 141 affected dev-suite setups
(2 483 slits/orders):
- 2.3% fewer lines are detected; final-fit lines change by −0.6%.
- Median RMS goes from 0.147 to 0.145 px.
- 12 identifications change: about 5 better, 4 worse and 3 mixed.  All are
  fragile `full_template` slits or undersampled APF orders.
- None of the "worse" cases changes a reduced data product (details in the
  "worse" report below).
- Undersampled data can lose real lines to the floor.  There,
  `min_frac_med_width = 0.3` restores the develop solutions; it is set in the
  dev suite's `apf_levy_bin2` test file and described in a new docs section.

**Not breaking** (per `doc/installing.rst`): new parameters and changed
results only; no datamodel, input-format or script change.

**Testing**
- `pytest pypeit/tests`: all pass except `test_display.py::test_plugin`, which
  fails only in a stale editable install.  New tests:
  - `test_arc.py`: `fit_arcspec` recovery and edge cases; the floor rejects
    spikes but no arc line; the floor parameters;
  - `test_flexure.py`: the sky-FWHM cache.
- Dev suite: the 143 affected setups ran on this branch, and all 211 tests
  passed.  The vet tests show no failure caused by this PR.
- Companion dev-suite PR: [link], with the new `vet_tests/test_arcfit.py`.

**Docs:**
- `doc/releases/3.1.0dev.rst`;
- `doc/pypeit_par.rst` (the 2 new parameters);
- `doc/calibrations/wave_calib.rst`, new "Minimum line width" section.

**Reports** (dev suite):
- [Main report](https://github.com/pypeit/PypeIt-development-suite/blob/dev_speed_up_C/pypeitdev/speed_up/Reports/Speed_Up_Arcfit_Report.md): the changes, speed, the
  floor, the validation (§5, §5.1, §5.2);
- [Dev-suite comparison](https://github.com/pypeit/PypeIt-development-suite/blob/dev_speed_up_C/pypeitdev/speed_up/Reports/Speed_Up_Arcfit_DevSuite_Comparison.md):
  metrics and figures from the first full-suite comparison;
- ["Worse" cases](https://github.com/pypeit/PypeIt-development-suite/blob/dev_speed_up_C/pypeitdev/speed_up/Reports/Speed_Up_Arcfit_DevSuite_Comparison_Worse.md): the four
  identifications that got worse, and why none is consequential.

**Follow-ups, not in this PR:**
- an RMS/monotonicity safeguard for multislit `full_template` (report §7);
- a 2D saturation/bleed mask for arcs
  ([issue draft](https://github.com/pypeit/PypeIt-development-suite/blob/dev_speed_up_C/pypeitdev/speed_up/Reports/Issue_arc_saturation_bleed.md));
- rejecting wavelength fits with as many lines as free parameters (the
  "worse" report, §3);
- `redo_echelle_orders` writes QA even when QA is off.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

### PypeIt-development-suite

**Title:** Dev-suite support and reports for the arc-line speed-up (PypeIt PR [link])

Companion to PypeIt PR [link], and to be merged with it, because
`vet_tests/test_arcfit.py` reads the new `min_frac_med_width` parameter.

**Tests**
- **New `vet_tests/test_arcfit.py`:**
  - no line in a final wavelength fit is far below the median-width floor
    (read from each reduction's `.par` file);
  - Keck/DEIMOS `830G_L_8100` keeps RMS < 0.1 px and no duplicate
    identification.  Sub-resolution spikes degraded this setup when they
    were let through.
- **`unit_tests/test_maskdesign_matching.py::test_add_missing_slits`** finds
  the traces to remove and recover by their position, not their index.  The
  index of a given edge depends on how many spurious edges are detected.
- **`pypeit_files/apf_levy_bin2.pypeit`:** `min_frac_med_width = 0.3`.
  The APF ThAr lines are undersampled (FWHM ≈ 1.5 px), and at 0.5 the floor
  removed real lines, worsening two 1D order fits.

**Reports and scripts** (`pypeitdev/speed_up/`)
- `Reports/`:
  - [`Speed_Up_Arcfit_Report.md`](https://github.com/pypeit/PypeIt-development-suite/blob/dev_speed_up_C/pypeitdev/speed_up/Reports/Speed_Up_Arcfit_Report.md), the main
    report;
  - [`Speed_Up_Arcfit_DevSuite_Comparison.md`](https://github.com/pypeit/PypeIt-development-suite/blob/dev_speed_up_C/pypeitdev/speed_up/Reports/Speed_Up_Arcfit_DevSuite_Comparison.md);
  - [`Speed_Up_Arcfit_DevSuite_Comparison_Worse.md`](https://github.com/pypeit/PypeIt-development-suite/blob/dev_speed_up_C/pypeitdev/speed_up/Reports/Speed_Up_Arcfit_DevSuite_Comparison_Worse.md);
  - [`Issue_arc_saturation_bleed.md`](https://github.com/pypeit/PypeIt-development-suite/blob/dev_speed_up_C/pypeitdev/speed_up/Reports/Issue_arc_saturation_bleed.md),
    an issue draft;
  - their figures.
- `scripts/arcfit/`: everything needed to reproduce the reports.  This
  includes the wavelength-calibration-only rebuild
  (`arcfit_wavecal_rebuild.{py,sh}`), which re-runs only `WaveCalib` from
  a reduction's stored arcs and slits with any PypeIt on `PYTHONPATH`.  It
  is useful for A/B tests of wavelength-calibration changes (~17 min for the
  141 setups).  The scripts of the vectorized-fit study, which was evaluated
  and not adopted (report Appendix D), are kept for the record.
- `claude_prompts/speed_up/C.md`: the work log and Q&A of this study.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

## Q&A

### PR

**Q25 — Two dev-suite items to fix before posting the PRs ("PR" item 7).**
1. **`vet_tests/test_wavelengths.py::test_gmos` tolerance is stale.**  Its
   GS_HAM_R150_869 RMS limit was raised from 0.25 to 0.30 px, with a comment
   blaming "the fast arc-line fit (PR C)".  That fit is not in the PR.  Under
   the shipped code the RMS is **0.194 px** (develop: 0.234 px; `revertR` and
   `wcal_R`).  Recommendation: restore 0.25 and drop the comment; the draft
   above does not mention it.
2. **15 report figures are not in git.**  The dev suite's `.gitignore` has
   `*.png`; the earlier figures were added with `git add -f`.  Missing
   (2.2 MB):
   - `figures/arcfit/worse_{apf,gmos,osiris,uves}.png`;
   - `figures/pr_compare_bxa/{dlambda,fwhm,nlin_cov,rms,rms_vs_dlambda,tcent}.png`;
   - `figures/q17/q17_{gnirs_fwhm,gnirs_tilts,ldss3,maskdesign,mmirs}.png`.

   Without them the linked reports show broken images.  Recommendation:
   `git add -f pypeitdev/speed_up/Reports/figures/{arcfit/worse_*,pr_compare_bxa/*,q17/*}.png`.

Also: the PypeIt draft has `[link]` placeholders for the cross-references
between the two PRs.

>A. I have done these

### Docs

**Status after "PR" item 6 (Dec 4): final docs pass.**  No questions.
Checked against `speed_up_arcfit` c8e3e1361 (diff from develop acdf11f82):
- **New user doc:** `doc/calibrations/wave_calib.rst`, "Items to Modify" →
  new section "Minimum line width" (label `wvcalib-min-width`).  It explains
  the floor, the two parameters, and when to lower it (undersampled lines,
  FWHM ≲ 2 binned px, e.g. `min_frac_med_width = 0.3`).  Previously no user
  page mentioned the floor.
- **Release notes** (`doc/releases/3.1.0dev.rst`):
  - new "Documentation Updates" entry for that section;
  - the Functionality bullet now links to it;
  - corrected "nearly all outside the final wavelength fits" to "most of them
    outside": 681 of the 5 163 removed lines were in final fits (report §3).
  - No breaking change by the `doc/installing.rst` definition: new
    parameters and changed results only; no datamodel, input-format or
    script change.  "Breaking Changes" stays a placeholder.
- **Parameter tables:** `doc/scripts/build_par_rst.py` re-run;
  `doc/pypeit_par.rst` unchanged (already current, incl. both new
  parameters).
- **Docstrings** of every changed function (`arc.detect_lines`,
  `fit_arcspec`, `flexure._archive_sky_fwhm`/`get_archive_spectrum`,
  `wvutils.med_width_kwargs`/`arc_lines_from_spec`/`get_xcorr_arc`,
  `autoid.match_to_arxiv` etc., `tracewave.tilts_find_lines`) match the
  code; no leftover reference to the vectorized fit (`fast_line_fit`,
  `ARCFIT_*`, `arcfit_options`) anywhere in the code or `doc/`.
- **Instrument pages:** `spectrographs/mmt_mmirs.rst` and
  `gemini_gnirs.rst` do not describe the templates' copies or the tilt
  order; nothing to change.
- **Build:** `make htmlonly` with `-aE` (all API pages re-read): 0 warnings
  in `sphinx_warnings.out`; both new cross-references resolve.
- Left as is: `WavelengthSolutionPar.validate` raises `ValueError`, the
  convention of `pypeitpar.py` (60 uses).  Uncommitted: `wave_calib.rst`,
  `3.1.0dev.rst`.

### Revert?

**Can we go back to `curve_fit`, keep most of the speed-up, and keep the
fixes? (answer to "Revert to CurveFit?" item 1, Nov 24).**  Short answer:
**yes for the speed and for the narrow features; the saturated plateau edges
have no clean `curve_fit`-side cut, so a revert would keep them as develop
does.**  Measured with `scripts/arcfit/arcfit_revert_survey.py`,
`arcfit_revert_summary.py`, `arcfit_revert_jump.py` and
`arcfit_revert_resid.py` on the 370 arc spectra of the legacy dev-suite
WaveCalib files (pipeline fwhm per slit, as in Task 10).

**1. Speed: a revert keeps ~85% of the saving.**  The cache removes the
repeated sky-FWHM measurement whichever fitter runs (Q&A "Speed", point 3).
Without that measurement, legacy line fitting in the DEIMOS 600ZD run is
~180 s of `detect_lines` (wavecalib, tilts, flexure, cross-correlation)
against ~75 s under B + cache.  Estimated serial DEIMOS: legacy fit + cache
≈ 10 420 − 801 + ~5 ≈ **9 625 s (−7.6%)**, against 9 495 s (−8.9%) for
B + cache.  The ~130 s difference (1.4% of the run) is comparable to the
run-to-run noise (A + cache measured 9 462 s, *faster* than B + cache).  In
isolation `detect_lines` on all 370 spectra takes 36.9 s with `curve_fit`
and 5.9 s with B (6×), but that is 0.4–1.4% of a reduction.

**2. Narrow features: the σ floor works on `curve_fit` output too.**  The
floor (`σ > 0.5 × median σ`) is a cut in `detect_lines`, independent of the
fitter.  Line lists, all 370 spectra:

| variant | lines accepted |
|---|---:|
| legacy `curve_fit` (L) | 33 368 |
| legacy `curve_fit` + floor (LF) | 33 027 |
| option B (PR default, includes the floor) | 32 987 |

- LF and B share 32 981 lines; their centroids agree to 2.7e-7 px median,
  1.7e-4 px at the 99th percentile.
- **46 lines are in LF but not B.  They are exactly the saturated plateau
  edges of report §5.1** (45 with raw peak > 30 000 counts; 45 in DEIMOS 600ZD_M_6500, 1 in 1200G_M_5500).
- 6 lines are in B but not LF.
- **None of these 52 lines is used in any final wavelength fit.**

So `curve_fit` + floor reproduces B's line lists except for the plateau
edges.  The negative-σ lines of report §4 are not an issue for a revert:
`curve_fit` + the existing `twid > 0` cut reject them as develop does, and
most are spikes the floor would remove anyway.

**3. Saturated plateau edges: no clean cut found.**  B drops them only
because its Gauss–Newton polish does not converge on a step or flat top; it
is a side effect, not a designed cut.  With `curve_fit` they converge to a
plausible σ, so they need an explicit test.  I tried three shape measures on
the `curve_fit` window.  Each catches the 46 only by also removing real
lines:

| cut (applied to LF) | of the 46 removed | lines used in final fits removed | B-accepted lines removed |
|---|---:|---:|---:|
| flat top: 3rd-highest / max > 0.98 | 38 | 4 314 | 5 943 |
| vertical edge: max adjacent-pixel jump > 2.5 × that of a Gaussian of the pipeline fwhm | 46 | 954 | 2 145 |
| poor fit: RMS residual / amplitude > 0.15 | 46 | 157 | 1 355 |
| raw > 30 000 and residual > 0.15 | 45 | 141 | 369 |
| raw > 30 000, flat top > 0.995 and jump > 0.8 | 33 | 35 | 107 |

Wide-slit DEIMOS arc lines are themselves flat-topped (fwhm 7–11 px), and
bright blends fit a single Gaussian poorly, so these windows look like the
plateau edges.  The plateaus sit at ~39 900 counts, below `nonlinear_counts`,
because they are charge bleeding from line cores that reach 79 503 counts
(report §5.1), so the existing `nonlinear_counts` cut does not catch them
either.  The principled fix is upstream: mask spectral pixels whose 2D arc
values reach saturation and grow that mask along the bleed direction before
extracting the arc spectrum.  That is a separate change with its own
validation.

Keeping them costs little: none of the 46 is used in a final fit, and
develop keeps them.  Removing them (B) is also what flipped several
DEIMOS 600ZD `full_template` identifications (report §4, §6), which is why
Bxa restored them in the synthetic arcs.

**4. What a revert ("R") would look like.**
- `fit_arcspec` returns to develop's per-line `curve_fit` loop, keeping the
  hardening: windows with non-finite pixels are skipped, and non-finite
  results become −999 rather than NaN (report §2.4).
- Keep the σ floor in `detect_lines`, on by default for arc lines, i.e.
  wavecalib and tilts.  Non-arc callers keep `min_frac_med_width=0`, and so
  does `get_xcorr_arc`: its synthetic arcs then match develop's exactly, the
  role Bxa plays now.
- Keep the archive-sky FWHM cache in `flexure.py`.  It carries the speed-up.
- Keep the Q18 fixes (MMIRS templates, GNIRS order-8 tilts) and the
  `fit_arcspec`/`detect_lines` tests that do not depend on the vectorized
  path.
- Remove: the vectorized cascade (~600 added lines in `core/arc.py`), its tests,
  `USE_VECTORIZED_ARCFIT`, `ARCFIT_MATCH_CURVEFIT`, `arcfit_options`, the GN
  and rescue constants, `[calibrations][wavelengths] fast_line_fit`, and the
  `arcfit_options` wrappers in `wavecalib.py`, `wavetilts.py` and
  `get_xcorr_arc`.
- **Net:** ~1 000 fewer lines of code and tests, one fitting path, no new
  user parameter.  The line lists differ from develop only by the floor
  (341 lines over 370 spectra in 13 DEIMOS setups, 6 of them in final fits;
  Task 10 counted 325 with its slightly different cuts).
  They differ from the current PR (B) by the 52 lines above.
- **Cost:** ~1.4% of a serial DEIMOS run, and a new round of validation.
  The reductions will not be bit-identical to either the PR run or develop.
  Because the line lists are closer to develop than B's are, I expect the
  600ZD identification flips of §14 to go back to develop's behaviour.

**5. Q19 (a) is done** (report §0 and the §9 caveat now give the order-
dependent attribution and the 0.5% / 8.2% figures).  (b) is deferred and
noted in §0.

**Q20 — Revert?**
- (a) Go with R as described in point 4 (`curve_fit` + floor + cache; drop
  the vectorized fit and `fast_line_fit`)?  Or keep the vectorized fit (B)
  for its extra ~1.4%?
- (b) Saturated plateau edges under R: keep them, as develop does, and open a
  follow-up issue for 2D saturation/bleed masking?  Or adopt one of the
  imperfect cuts in point 3?
- (c) Validation of R: re-run the dev-suite setups whose line lists differ
  from develop (the 13 DEIMOS setups with floor-removed lines),
  the Q18 setups (MMIRS, GNIRS 32_SB_SXD) and the vet tests?  Or the
  full dev suite again (~3 days)?
- (d) The report and slide deck describe the vectorized fit at length.
  Under R, should I rewrite the report around "floor + cache, vectorized fit
  evaluated and not adopted" and keep the method sections as an appendix?

My defaults: (a) R; (b) keep them and open an issue; (c) targeted re-run
plus vet tests; (d) yes, rewrite with the method sections moved to an
appendix.

>A. (a) R; (b) keep them and draft an Issue that I can post on GitHub; (c) Just run the dev-suite setups whose line lists differ for now; (d) Yes, re-write the report and move the vectorized fit to the Appendix.

**Status after "Revert to CurveFit?" item 2 (Nov 24).**
- (a) R is implemented in the PypeIt working tree (uncommitted):
  - `fit_arcspec` is develop's loop plus the hardening;
  - the floor is unconditional (default 0.5);
  - `get_xcorr_arc` uses `min_frac_med_width=0`;
  - `fast_line_fit`, `arcfit_options`, the module switches and the
    vectorized code are gone;
  - `wavecalib.py`, `wavetilts.py`, `pypeitpar.py` and `doc/pypeit_par.rst`
    are back to develop;
  - `arc.py` is +53/−10 lines against develop.
  - `pytest pypeit/tests`: 924 passed.
- (b) Issue draft: `pypeitdev/speed_up/Reports/Issue_arc_saturation_bleed.md`.
- (c) The 13 DEIMOS setups are running in `REDUX_OUT_PR/revertR` (worktree
  `worktrees/revert`, ~10 h; DEIMOS and arcfit vet tests at the end).
- (d) The report is rewritten (§0–§8 for R; the vectorized study is
  Appendix D).  §5 waits for the run.

**Q21 — Which setups to run? My "13 DEIMOS setups" in Q20 was too narrow.**
That count came from the October sample, which has only Kast blue/red,
DEIMOS and LRIS blue (370 spectra).  I have now re-run the floor check on
every WaveCalib file of the full develop dev-suite run
(`arcfit_revert_floor_suite.py`, `REDUX_OUT_PR/revert_floor_suite.txt`):
- 321 files, 3 021 slits/orders, 254 101 lines;
- the floor removes 5 163 lines (2.0%), 681 of them in final fits;
- **143 of 249 setups have a different line list**, 76 of them with
  final-fit lines removed.
- The largest effects are on echelle data: HIRES (up to 497 lines per
  setup), APF, UVES, FIRE, SINFONI.  GMOS, KCWI, MOSFIRE, X-shooter,
  Binospec and LDSS3 are also affected.

Under R, the setups the floor does not touch should reproduce develop
exactly: same fit, same lines, and the cache is bit-identical.  The vectorized
run's comparison (companion report) is not a substitute for the others: it
also contains the vectorized fit's own effects, e.g. ~1 050 gained lines.
Estimated serial times, from the Bxa run's `perf.csv`:

| option | setups | time |
|---|---:|---:|
| (a) the other 130 setups with any line removed, then vet tests on a tree merging these runs with develop's outputs for the untouched setups | 130 (+13 running) | ~33 h after the DEIMOS run |
| (b) only the 74 non-DEIMOS setups whose final-fit lines change | 74 (+13) | ~24 h |
| (c) the full suite again (repeats DEIMOS) | 248 | ~52 h |
| (d) stop at the 13 DEIMOS setups | 13 | — |

My default: (a).  It is what "the setups whose line lists differ" means
suite-wide, and it costs ~9 h less than (c).  I will not start anything
beyond the DEIMOS run until you answer.

>A. Yes, let us do (a).  All those that had a line modification.

**Status after "Revert to CurveFit?" item 3 (Nov 24).**
- The DEIMOS run was stopped after 17 min, since the code was changing.
  Nothing runs now.
- `ARCFIT_MIN_FRAC_MED_WIDTH`/`ARCFIT_MIN_NLINES_MED_WIDTH` are now
  `[calibrations][wavelengths] min_frac_med_width` (0.5, validated ≥ 0) and
  `min_nlines_med_width` (5, ≥ 1).
- The module constants are gone; `detect_lines` and `arc_lines_from_spec`
  default to 0.5/5.
- The values are passed explicitly: `wvutils.med_width_kwargs(par)` feeds
  them through `autoid` (`reidentify`, `match_to_arxiv`, `map_fwhm`,
  `measure_fwhm`, `full_template`, `echelle_wvcalib`, `ArchiveReid`,
  `HolyGrail`), `BuildWaveCalib`, `tracewave.tilts_find_lines` (from
  `BuildWaveTilts.wavepar`) and `pypeit_identify`.
- **Not covered by the parameters:** spectral flexure's FWHM measurements
  (`measure_fwhm` of the archived and object sky).  They use the
  `detect_lines` default (0.5/5), because `FlexurePar` has no line-detection
  settings.  I can add the two parameters to `FlexurePar` too if you want
  them there.
- The `revert` worktree is refreshed and ready for whatever Q21 decides.

Q21 is still open.

>A. I have now answered it above.

**Status after "Revert to CurveFit?" item 4 (Nov 24).**  The merge of
`origin/develop` (3c861ba2a, the current remote head) is fine.
- `pytest pypeit/tests`: **1 114 passed, 1 failed**.  The failure,
  `test_display.py::test_plugin` ("Missing plugins: ['QLView']"), is the
  `pypeit14b` environment, not the code.  Develop registers a new `QLView`
  ginga plugin in `pyproject.toml`, and the editable install's
  `pypeit.egg-info` predates it.  `pip install -e .` in the checkout refreshes
  it; I did not change the environment.
- Develop has since reverted the `test_wvcalib.py` mock that needed
  `**kwargs` (`8b26e1804`), so that fix is no longer needed.
- Two doc fixes from the merge (uncommitted):
  - Develop released 2.1.0dev as 3.0.0, and git's rename detection put the
    PR's release notes into `3.0.0.rst`.  I moved them into `3.1.0dev.rst`
    (replacing the placeholders of the four sections) and restored
    `3.0.0.rst` to develop's version.
  - `doc/pypeit_par.rst` was stale after the merge.  Regenerating it changes
    only column widths.
  - `make htmlonly` builds, with no warnings from these files.
- `vet_tests/test_arcfit.py` passes on `REDUX_OUT_C/Bfloor` with the merged
  code (2 passed).
- The dev-suite run should now use the main checkout (HEAD `38dd4614a` + the
  doc fixes), not the `revert` worktree, which is on older develop.

Your Q21 answer is noted: run all 143 setups that had a line modification
(~42.7 h serial).  I will start it when you ask.

**Status after "Revert to CurveFit?" item 5 started (Nov 24, 13:41).**
- The Q21 run is going: systemd unit `arcfit-revertR-suite`, script
  `pypeitdev/speed_up/scripts/arcfit/arcfit_revert_suite.sh`, output
  `REDUX_OUT_PR/revertR`.
  - It runs `reduce afterburn ql` on the 141 regular setups.
  - The other two of the 143 (`QL_CALIB/keck_{mosfire,nires}_A`) are
    QuickLook products of `keck_mosfire/{J_multi,Y_long}` and
    `keck_nires/ABpat_wstandard`, so the `ql` type covers them.
- Code: the `revert` worktree, now checked out (detached) at
  `speed_up_arcfit` 38dd4614a, so edits in the main checkout cannot change
  the run.  The uncommitted main-checkout changes are docs only.
- Afterwards it builds `REDUX_OUT_PR/revertR_merged` (develop's outputs for
  the untouched setups) and runs the vet tests and `test_maskdesign_matching`.
- **Caveat for the comparison.**  The develop baseline (`REDUX_OUT_PR/develop`)
  is develop 90c41e1a9.  The run includes develop up to 3c861ba2a, which adds
  the QuickLook viewer, sensfunc changes, variable-width `moment1d` and others
  (34 non-test files).  None touches the wavelength calibration, so the arc
  comparison is clean, but extraction or flux differences in the re-run
  setups may come from develop, not from the PR.  The report will say so.

**Status after "Revert to CurveFit?" item 5 (Nov 26).**  The Q21 run is
done and report §5 (and the §0 "Validation" bullet) are written.
- Reductions: **211/211 tests passed** (141 setups + the namesake
  `lbt_mods2r/red_grating_longslit`, which `-s` also matched; unused).
- Vet tests on the merged tree: 105 passed, 9 failed.  None is caused by R:
  - `test_specutils.py` (4): pre-existing, as in the develop and Q18 runs;
  - `test_show_2dspec`: ginga does not start headless (as in Q18);
  - 4 tests (`gnirs_orders`, `fire_orders`, `spat_flexure_science`,
    `redoslits_kastr`) could not read develop-90c41e1a9 outputs of setups
    that were not re-run, because develop has since bumped `Spec2DObj` and
    `FlatImages`.  I re-ran those five setups (20 min,
    `REDUX_OUT_PR/revertR_extra`): **all 4 pass**.
  - `test_keck_hires`, which failed under the vectorized fit, passes.
- Speed: 43.7 h for the tests that also ran one at a time under B + cache
  (42.7 h), i.e. +2%, as expected.
- Wavelength calibrations against develop, 2 502 slits/orders:
  - median RMS 0.149 → 0.146 px;
  - 102 solutions move by > 0.5 px;
  - 29 identification changes: about 14 better under R (including two
    broken develop solutions fixed: DEIMOS 600ZD MSC02 slit 20, RMS
    21 → 0.37 px; GMOS GN_E2V slit 19, 1.08 → 0.36 px), 8 worse (worst:
    OSIRIS R1000RMOS slit 6, 0.53 → 2.10 px; `apf_levy/bin2` order 41,
    0.05 → 0.21 px; `arc_tspec`, 0.09 → 0.46 px), 7 mixed.

**Q22 — The develop baseline is confounded by a develop change.**  The
develop run (90c41e1a9) passed the user's `sigdetect`/`fwhm` to
`autoid.map_fwhm` (#2228); develop reverted that in 8b26e1804 (#2241), so
our merged code measures the FWHM map with the defaults (`sigdetect = 10`,
`fwhm = 5`).  The measured FWHM differs by > 10% on 11% of the slits, and
recomputing it from the stored X-Shooter `VIS_1x1` arc shows that the
revert, not the floor, causes nearly all of the change there (report §5).
So the line-list and identification differences above combine the floor
with develop's revert.  Options:
- (a) Re-run current develop (3c861ba2a) on the same 141 setups, ~44 h, and
  compare R against it.  This is the clean attribution, with no new code.
- (b) Rebuild only the wavelength calibrations from the stored arcs and slits
  with both codes (new driver script; a few hours).  Isolates the wavecal
  effect, not the tilts or extraction.
- (c) Accept as is: the validation (all tests pass) stands, and §5 reports
  the line-level differences as an upper bound on the floor's effect.

My recommendation: (a).  The machine is free, it reuses the existing
tooling, and it also gives a develop baseline at the PR's merge base for the
PR description.

>A. I have updated `develop` on this machine and also merged it into this branch.
Let's just rebuild the wavelength calibrations from the stored arcs and silts with both codes,
ie. focus on wavecal effects.

**Status after "Revert to CurveFit?" item 6 (Dec 4).**  Done; report §5.1
(and the §0 "Validation" bullet) updated.
- New `scripts/arcfit/arcfit_wavecal_rebuild.{py,sh}`.  They reload the arc
  image and slits stored by the Q21 run and rebuild only the WaveCalib, with
  current develop (acdf11f82, `worktrees/wc_develop`) and with R
  (4818f1836, `worktrees/wc_R`).  167 calibrations in 141 setups, ~17 min
  per code, none failed.
- Check: the R rebuild reproduces the stored Q21 WaveCalib files exactly,
  except Binospec IFU (58 slits).  For that spectrograph, the fiber-flat step
  re-saves the slits after the wavelength calibration, so the stored Slits
  file is not the one the original WaveCalib used.  Both codes still get the
  same input there.
- **Develop vs R, on identical inputs:**
  - 12 identification changes out of 2 483 slits/orders: ~5 better under R,
    4 worse, 3 mixed.  The worst are `apf_levy/bin2` order 41 (0.05 → 0.21 px)
    and GMOS `GS_HAM_B480_550` slit 0 (coverage 90 → 49%).
  - UVES `860` order 11 is lost under R.
  - Median RMS 0.147 → 0.145 px; lines detected −2.3%; wavelength calibration
    +1.5% in time.
  - FWHM changes by more than 10% on only 1.5% of slits.
- **20 of the 29 flips of item 5 were develop's revert of #2228,** not R.
  They include the "fixed" DEIMOS 600ZD MSC02 slit 20 and 900ZD slit 9:
  current develop already gets these right.  Report §5 now says so in §5.1.

**Q23 — A pre-existing QA bug in echelle wavelength calibration.**
`BuildWaveCalib.redo_echelle_orders` (`pypeit/wavecalib.py`, the
`autoid.arc_fit_qa(final_fit, ...)` call) writes its QA plot even when QA is
off (`skip_QA=True`).  It writes to `PNGs/` in the current directory, and
fails with `FileNotFoundError` if that directory does not exist.  The
pipeline never hits this, because it always writes QA, but any caller with
QA off does.  The rebuild hit it on 22 echelle calibrations; the driver now
works around it.  Options:
- (a) Fix it in this PR: pass `skip_QA` into `redo_echelle_orders` and guard
  the call, about 3 lines plus a release-note entry.
- (b) Leave it for a separate bug-fix PR from `release`.
- (c) Ignore it.

My recommendation: (b).  It is unrelated to the arc fitting, and a bug fix
belongs on `release`.

>A. Agreed, we will leave it for later

**Status after "Revert to CurveFit?" item 7 (Dec 4).**  The brief report is
`Reports/Speed_Up_Arcfit_DevSuite_Comparison_Worse.md` (4 figures,
`figures/arcfit/worse_*.png`).  Q23 noted: the QA bug is left for later.
**None of the four "worse" cases changes a reduced data product because of R:**
- `apf_levy/bin2` orders 114 and 81: R's 1D fits are off at the blue end by
  up to 11–14 px.  The 2D echelle fit, which the reduction uses, is the same
  to 0.016 px in every order.  But the floor did remove 4 *real* ThAr lines
  here, because the data are undersampled (FWHM 1.5 px).
- OSIRIS slit 315: the arc is smeared.  Develop, R and the old develop give
  three different wrong solutions (sky cross-correlation ≈ 0 for all of
  them, against 0.4–0.5 for the neighbors).  The slit is `BADSKYSUB` in every
  run, so nothing is extracted.
- GMOS `GS_HAM_B480_550` slit 44: an edge sliver with no arc lines.  Develop
  (6 hot pixels/chip-gap edges) and R (5, exact fit) both report a junk
  solution, and a junk object is extracted under both.  The old develop
  correctly failed it.  This is independent of the PR.

The one consequential case is outside the four: UVES `860` order 81 is
masked under R, so it is not extracted (Q24).

**Q24 — UVES `860` order 81 is lost under R.**  Both codes fail it on the
first pass.
- In `redo_echelle_orders`, `match_to_arxiv` finds 6 lines under develop
  (barely enough; the refit is then wrong by up to 165 px in 1D).  Under R it
  finds 0, so the order is masked.
- The 2D fits agree to 0.18 px there, so the wavelength scale exists under
  R; only the 1D refit fails.
- The floor removes nothing from the order's own arc.  But `match_to_arxiv`
  also applies it to the archive spectrum, which is a clean template, like
  the synthetic cross-correlation arc we already exempted.

Options:
- (a) Exempt the archive spectrum in `match_to_arxiv` from the floor
  (one line), then re-run the echelle setups' wavelength rebuild to check
  that order 81 comes back and nothing else changes (~20 min).
- (b) Make `redo_echelle_orders` keep an order the 2D fit covers when the
  refit fails.  That is a behavior change for develop too, so a separate PR.
- (c) Accept the loss.

My recommendation: (a), because it is consistent with the existing exemption
for the synthetic arc.  Whether it actually recovers order 81 still needs the
test.

**Status after "Revert to CurveFit?" item 8 (Dec 4).**  Both changes made
(report §5.2; "worse" report updated):
- PypeIt (`speed_up_arcfit`, uncommitted): `autoid.match_to_arxiv` detects
  the archived arc's lines with `min_frac_med_width=0.` (comment and
  docstring); release note (Under-the-hood) extended.  `pytest pypeit/tests`:
  1 120 passed, 1 failed (`test_plugin`, the environment).
- Dev suite: `pypeit_files/apf_levy_bin2.pypeit` sets
  `[calibrations][wavelengths] min_frac_med_width = 0.3`.
- Echelle re-run (wavelengths only; 50 setups, 52 calibrations, 1 386
  orders; ~11 min; none failed):
  - R → R2 changes exactly one order: **UVES `860` order 81 is fit again**
    (35 lines, RMS 0.71 px) and so is extracted again.  Its 1D fit is junk
    (it turns over), as develop's was (off by 165 px); the 2D fit, which the
    reduction uses, agrees with develop's to 0.09 px there.  The extra lines
    improve the setup's 2D fit in the reddest orders, which are poorly
    constrained under every code (pre-existing).
  - APF bin2 at 0.3: orders 114 and 81 are back to develop's solution; the
    floor removes 110 detections instead of 279; no order's RMS is worse than
    develop's by more than 0.02 px.
- Note: only the test file has 0.3.  APF users still get 0.5 unless
  `apf_levy` gets that default in its spectrograph class (a one-line change
  in `default_pypeit_par`), if you want it.


### Speed

**Why the arc-line fitting change gives only ~9% (answer to "PR" task 5,
Nov 18).**  Numbers are from the serial DEIMOS 600ZD_M_6500 cProfiles of
Oct 26 (`Reports/keck_deimos_600zd_m_6500_C_{legacy,B,B_cache,A_cache}.prof`),
attributed by caller with `pstats`.

**1. The line fit was only ~8% of the run, so no fit could save more.**
Legacy spent 851 s in `fit_arcspec` (all callers) out of 10 420 s, i.e. 8.2%.
B cuts that to 44 s, a 19× faster fit that recovers 807 of the 851 s (95% of
the maximum).  Even a free fit would leave ~9 570 s.

**2. Most of those 851 s were not arc lines at all.**  `detect_lines` time by
caller, legacy:

| caller | calls | cum (s) |
|---|---:|---:|
| `autoid.measure_fwhm`, from spectral flexure's `get_archive_spectrum` (the Paranal **sky** spectrum, re-measured per slit) | 170 | **801** |
| `autoid.map_fwhm` (wavecalib) | 860 | 62 |
| `flexure.spec_flex_shift` | 340 | 34 |
| `wvutils.get_xcorr_arc` | 516 | 34 |
| `wvutils.arc_lines_from_spec` | 516 | 27 |
| `wvutils.xcorr_shift` | 258 | 13 |
| `tracewave.tilts_find_lines` (tilts) | 92 | 9 |

The "840 s `fit_gauss`" hotspot of the June profile was ~80% one repeated
sky-spectrum measurement.  The arc-line fitting proper (wavecalib + tilts)
was only ~150 s, about 1.5% of the run.

**3. The fit change and the cache attack the same ~800 s, so the credit
depends on the order.**  Legacy → B alone: 10 420 → 9 554 s (−866 s, −8.3%);
the cache then adds only −59 s (B + cache 9 495 s).  Legacy → A alone: −326 s;
the cache then adds −632 s.  The report's "the largest saving came from the
cache" reads the A path; on the B path, which is now the default, the line
fit delivers almost all of it.  Either way, once one of the two is in, the
other adds little, and the total is capped by point 1.

**4. Where the 9 495 s go now (B + cache).**  Line fitting (`fit_arcspec`)
is 44 s, 0.5%.  The run is dominated by B-spline fitting and filtering:

| step | cum (s) | dominated by |
|---|---:|---|
| flat field (`get_flats`) | 2 395 | `flatfield.fit` 1 902; illumination profile `gaussian_filter1d` ~760 |
| extraction (`extract_exposure`) | 1 782 | `skysub.local_skysub_extract` 1 536 (B-spline) |
| tilts (`wavetilts.run`) | 1 727 | `trace_tilts` 730 (88 642 `robust_fit` calls, 452 s), 2D `fit_tilts` 585 |
| object finding + global sky (`findobj_on_exposure`) | 1 332 | `global_skysub` 980 |
| image processing (`buildimage_fromlist`) | 1 069 | |
| wavelength calibration (`build_wv_calib`) | 694 | `full_template` 401, of which `differential_evolution` in `xcorr_shift_stretch` 354; `map_fwhm` 132 (31 in `detect_lines`) |

`iterative_bspline_fit` (2 438 calls) is 1 599 s and
`bspline._assemble_normal_equations` alone 592 s self-time.  Those, not
the line fits, are where further speed lies.

**In short:** the arc-line fit is now ~19× faster and essentially free (0.5%
of the run), but it never was a large part of a DEIMOS reduction.  Its
apparent size came from flexure re-measuring the same sky spectrum 170 times,
which either B or the cache removes.

**Q19 — Two follow-ups.**
- (a) §0 of `Speed_Up_Arcfit_Report.md` still says the cache was "the
  largest single saving" (A-path accounting).  May I reword it as in point 3
  above (B alone −8.3%; fit and cache overlap; line fitting now 0.5% of the
  run)?
- (b) Should the next speed-up workstream target the items in point 4
  (B-spline normal equations, `robust_fit` in tilt tracing, the
  `differential_evolution` in `full_template`)?  This would be a separate
  PR, after this one.

My default: (a) yes, in this PR; (b) noted for later, nothing now.

>A. Yes, let's do (a) and defer (b) for later.

### Fixes

### OOM

### PR comparison (develop vs `speed_up_arcfit`)

Interim numbers.  23 setups are still being re-run after the oomd kill.
Slits are paired by spat_id or order.  Of 2 547 slits, **60 slits in 29
setups move by more than 1 px**.  Their RMS improves for 26 of them and
worsens for 25.  Every other slit agrees to within 1 px.  The large moves
are all in `full_template` setups or in echelle orders that are already
poor.

Real regressions, i.e. a good develop solution that is wrong in the PR:

| Setup and slit | develop | PR |
|---|---|---|
| KOSMOS `UT221221_slitmask_galaxies` C_2, slit 1 | RMS 0.159 px, 53 lines | RMS 0.578 px, 31 lines; 320 px off at the blue end |
| FOCAS `300B_None`, slit 1 | 45 lines | 26 lines; about 300 px off, strong red ThAr lines lost |
| GMOS `GS_HAM_MULTI_R400_700`, slit 18 | RMS 0.26 px | RMS 0.96 px; 1 675 px off |

These still need the control runs before they count as real; the controls
check whether slit 18 is the same slit in both runs.

The PR also fixes bad develop solutions:

| Setup and slit | develop RMS (px) | PR RMS (px) |
|---|---|---|
| DEIMOS `1200G_M_7750` slit 3 | 0.42 | 0.037 |
| DEIMOS `900ZD` slit 9 | 0.48 | 0.068 |
| GMOS `GN_HAM_B480` slit 0 | 1.06 | 0.27 |
| DEIMOS `600ZD` MSC02 slit 20 | 21 | 3.8 |
| OSIRIS `R1000RMOS` DET02 slit 2 | 1.78 | 1.17 |

**Cause, traced on KOSMOS and FOCAS.**  The cause is
`wvutils.get_xcorr_arc`, which builds the synthetic arc that `full_template`
cross-correlates against the template.  The σ floor is not involved.
- In develop (A), lines whose `curve_fit` fails come back as −999 and are
  left out of the synthetic arc.
- B returns a centroid for almost every peak.  An extra 5–11 blended or weak
  lines therefore enter the synthetic arc, including one strong line moved by
  16 px.  This changes the shift and stretch.
- Forcing A only inside `get_xcorr_arc` restores develop exactly.

I re-ran `full_template` on 13 affected setups, from the stored arc spectra
(scratch harness `ftall.py`), under four variants:
- **B:** the PR.
- **Bconv:** B, but non-converged fits fail (−999) instead of going to
  `curve_fit`.
- **Bgood:** B, but the synthetic arc uses only lines that pass the
  `detect_lines` cuts.
- **Agood:** develop-style A with the same `get_xcorr_arc` change as Bgood.

Results:
- **Bconv** restores KOSMOS and FOCAS exactly.  It fixes 4 of the 5 moved
  600ZD MSC01 slits and keeps the 830G, 830G_LVM and 900ZD gains.  It loses
  the 1200G slit 3 fix, moves 5 of 23 OSIRIS R1000R slits instead of 1, and
  MOSFIRE `J_multi` is still chaotic.
- **Bgood** fixes neither KOSMOS nor FOCAS.
- Under every variant except A itself, all 10 MOSFIRE `J_multi` slits move by
  tens to hundreds of px.

None of the variants is a clean win.  The real problem is that
`full_template` depends chaotically on which lines enter its cross-correlation
(report §10).  Any change to the line fitter reshuffles the winners and
losers.

**Q16 — What to do about the `full_template` reshuffle?**
- (a) Ship B as is.  Document that about 2% of slits change by more than
  1 px, roughly as many improving as worsening, with `fast_line_fit = False`
  as the way back to the old behaviour.  Make `full_template` robust in a
  follow-up PR.
- (b) Switch to Bconv: non-converged fits fail rather than being handed to
  `curve_fit`.  This is still fast and fixes the three regressions above, but
  it trades away other gains and is equally untested suite-wide.  It would
  need another full run, about 20 h.
- (c) **"Bxa":** B everywhere except inside `get_xcorr_arc`, which runs
  `detect_lines` under A (`arc.arcfit_options(match_curvefit=True)`).  The
  cross-correlation then sees the same synthetic arc as develop.  The cost is
  small: A is vectorized too and hands only a few lines per call to
  `curve_fit`.

  I tested Bxa on the same 13 setups (moved slits are those > 1 px from
  develop):

  | Setup | B | Bxa |
  |---|---|---|
  | KOSMOS slit 1 | 325 px, RMS 0.578 | **identical to develop** |
  | FOCAS slit 1 | 210 px | **identical** |
  | GMOS `GS_HAM_MULTI` slits 18 / 37 | 1 682 / 220 px | **0.0 / 0.0 px** |
  | DEIMOS 600ZD MSC01 4/6/7/10, MSC02 2 | 32–98 px | **≤ 0.6 px** |
  | OSIRIS R1000B slit 12 | 86 px | 0.7 px |
  | MOSFIRE `J_multi` | 9 of 10 move | 3 of 10 move, and **slit 2 fails** (develop: RMS 0.57, 16 lines) |
  | DEIMOS 830G_L_8100 / 830G_LVM | 0.034 / 0.053 | **kept** (0.034 / 0.053) |
  | DEIMOS 1200G slit 3, 900ZD slit 9, OSIRIS R1000R slit 2 | fixed | back to develop (bad) |

  Bxa keeps the gains that come from better line measurements (830G).  It
  gives back the gains that were cross-correlation luck (1200G slit 3, 900ZD
  slit 9), together with the regressions, which were also luck.

**My default is now (c), Bxa.** It confines the PR's changes to line
measurement, which is what the PR is about.  The remaining diff against
develop becomes explainable, and the `full_template` lottery is left for a
follow-up.  The MOSFIRE slit 2 failure needs a look, and a full-suite run
(about 20 h) would confirm it.  If you choose (c), I will implement it, add a
unit test, and re-run the suite.

>A: Yes, let us go with (c) "Bxa"

**Bxa full-suite results (Nov 16).**  Run in `REDUX_OUT_PR/arcfitBxa`;
metrics in `REDUX_OUT_PR/cmp_bxa/pr_metrics.csv`.  Slits are paired by
spat_id or order.

| | develop | Bxa |
|---|---|---|
| Reduction tests | 332/334 | 332/334 (the same 2 GNIRS failures) |
| Vet tests | 109 passed / 6 failed | 108 passed / 7 failed |
| Final-fit lines (Nlin, sum) | 149 525 | 148 465 (−0.7%) |
| Median RMS (px) | 0.133 | 0.131 |
| Median IDs_Wave_cov | 93.6% | 93.5% |
| Median measured FWHM (px) | 3.82 | 3.86 |

- Of 2 970 slits, 2 138 agree with develop to < 0.01 px and 2 556 to < 0.1 px.
- **37 slits in 24 setups move by more than 1 px**, against 60 slits under B.
  RMS improves for 20 of them and worsens for 17.
- All the B regressions are gone: KOSMOS C_2 slit 1, FOCAS 300B slit 1 and
  GMOS GS_HAM_MULTI slit 18.  The 830G gains are kept.
- **Controls.**  develop2 moves 0 of 75 slits relative to develop.  arcfitA
  (the PR's code with A forced) moves 1: GN_E2V_MULTI slit 19, by 137 px.
  On these three setups, run-to-run noise is nil.

**New regressions under Bxa:**
- **MMIRS `nep_as1_MOS` slit 18:** RMS 0.13 → **23.1**, moved by 2 290 px.
  Under B it was 0.11, unchanged from develop.  Bxa's synthetic arc
  cross-correlates worse here, the reverse of KOSMOS.
- **LDSS3 `VPH-RED_mos` A_1 slit 21:** IDs_Wave_cov 102% → **1.7%**, 2 615 px
  off, with a lower RMS (10 lines fitted into the wrong place).  This slit
  was not compared under B.
- **UVES red 860 B_1 slit 11:** cov 85% → 27%, 19 fewer lines.  It also
  failed under B.
- **GNIRS `32_SB_SXD` order 8:** the solution turns over at the blue end.
  14 non-monotonic pixels near 8 433 Å make the vet test
  `test_specutils::test_load_spec1d` fail, which passes on develop.
- **`test_gmos`:** GS_HAM_R150_869 RMS is 0.234 → 0.272 against a tolerance
  of 0.25, with a shift of only 0.1 px.  This is the line-measurement change
  (identical under B).
- **Dev-suite unit test `test_maskdesign_matching::test_add_missing_slits`**
  ("wrong DEIMOS left trace position") fails under both B and Bxa, and passes
  on develop.  Not yet traced; probably the `trace.py` peak-fit change.

**Gains under Bxa:**
- GMOS GN_HAM_B480 slit 0: RMS 1.07 → 0.25.
- Hamilton_e2v order 78: 0.70 → 0.24.
- HIRES HS1700 order 53: 0.30 → 0.035.
- LDSS3 slit 21: RMS lower, but see above; it is wrong.

**Q17 — How to treat the remaining Bxa regressions before the report and
PR?**  They look like the same `full_template` / `reidentify` chaos as Q16,
seen in the other direction: MMIRS slit 18 was fine under B and breaks under
Bxa.  The exceptions are GNIRS order 8, the R150_869 RMS and the maskdesign
unit test, which are independent of Q16.
- (a) Write the comparison report now, documenting the regressions
  alongside the gains.  Loosen nothing; leave the vet failures visible for
  review.
- (b) First trace MMIRS slit 18, LDSS3 slit 21, GNIRS order 8 and
  `test_add_missing_slits` with the stored-arc harness (about half a day),
  then write the report.
- (c) As (b), and also fix what can be fixed in this PR, e.g. the
  `trace.py` change if it is the cause of the maskdesign failure.  Then
  re-run the affected setups only.

**My default: (b).**  The maskdesign failure and GNIRS order 8 may be real
bugs and are cheap to trace.  The two full_template flips need a sentence
of cause in the report either way.

>A. Agreed, let's do (b).  See if you can deterimine the root cause. 
Either way, be sure to include figures in the report that show the problem and,
as relevant, the proposed solution. 

**Q17 traces, done (Nov 18).**  The details and figures are in
`Reports/Speed_Up_Arcfit_DevSuite_Comparison.md` §5.  All four regressions
have a root cause outside PR C's line fit: PR C changes which lines are kept,
and that exposes a weakness that was already in develop.
- **`test_add_missing_slits`.**
  - A narrow Sobel spike next to a deep trough is rejected on develop only
    because `curve_fit` returns σ = −0.66, which fails `twid > 0`.  B keeps
    it, which adds one intermediate edge and shifts the test's hard-coded
    indices.
  - The final DEIMOS slits are identical.
  - Finding the edges by position makes the test pass on both branches.
- **GNIRS order 8.**
  - The tilts break, not the wavelength fit.  The order's FWHM is evaluated
    at row 511, which is off the order: 3.73 px on develop (held down by 7
    spikes that A keeps) and 4.16 px on PR C (the spikes are floored).
  - Tilt tracing has a cliff at 4.03 px.  Above it the bluest tilt line is
    rejected, and the 4th-order fit curls by 62 px.  Develop sits 0.3 px from
    the cliff.
  - With `spec_order = 2` for order 8, the tilt error is ≤ 1.3 px for any
    FWHM from 3.5 to 4.5 px.
- **MMIRS slit 18.**
  - `mmt_mmirs_J_zJ.fits` is three bit-identical copies of one spectrum
    (`HK_zJ` and `K3000_Kspec` too).  The global cross-correlation therefore
    has two exactly tied peaks, broken by noise at 1e-5.
  - With one-copy templates, slit 18 is fixed on PR C, and develop is
    unchanged on all 31 MMIRS slits.
- **LDSS3 slit 21.**  It is a 27-px box slit.  **Develop's solution is wrong
  too**: it is not monotonic and starts about 1 100 Å too red.  Its 102%
  coverage hides this.  No PR C fix.
- **Multislit `full_template` has no RMS or monotonicity check.**  Adding
  them would flag 54 develop slits and 47 PR C slits out of about 1 390.
  That belongs in a follow-up.

**Q18 — What to fix in this PR?**
- (a) Fix the three that are cheap and verified, then re-run MMIRS (6
  setups), GNIRS 32_SB_SXD and the vet tests:
  - one-copy MMIRS templates (a data change in `reid_arxiv`; it needs the
    cache/upload path you use for template files);
  - GNIRS 32_SB_SXD tilts `spec_order = 2, 4, 4, 4, 4, 4` in the
    spectrograph's config;
  - the dev-suite test `test_add_missing_slits` finding edges by position.

  Also relax the `test_gmos` R150_869 tolerance from 0.25 to 0.30 px, or
  leave it failing and documented.
- (b) As (a), and also add the `full_template` RMS and monotonicity
  safeguard in this PR.
- (c) Fix nothing in PR C.  Document the issues and open follow-up issues.

**My default: (a).**  The three fixes are small and tested.  The MMIRS and
maskdesign fixes leave develop's results unchanged.  The safeguard (b)
changes 54 develop slits, so it deserves its own PR.

>A. Yes, go with (a).


Measured on the 370 arc spectra stored in the 38 legacy dev-suite WaveCalib
files, re-running `detect_lines` with the fwhm the pipeline used and fitting
every line under A and B (`scripts/arcfit/arcfit_sigma_floor.py`, summary
`arcfit_sigma_floor_summary.py`; per-line table
`REDUX_OUT_C/arcfit_sigma_floor.npz`).  Legacy (= A) accepts 33 368 lines,
17 559 of which are in the final wavelength fits; B adds 83 and loses 56.

**What the code constrains today.**
- `detect_lines` keeps a line only if `twid > 0` and
  `twid < max_frac_fwhm × fwhm / 2.35` (`max_frac_fwhm` = 3 by default, 2 in
  `tilts_find_lines` and `wvutils.arc_lines_from_spec`, 10 in
  `findobj_skymask`), plus the centre cuts.  **There is no lower bound on σ
  anywhere in PypeIt** other than σ > 0.
- The fitted width is otherwise barely used: `get_xcorr_arc` builds the
  cross-correlation arc with `fwhm/2.35` for every line (the line's own σ is
  commented out), `measure_fwhm`/`map_fwhm` take a sigma-clipped mean of the
  widths of the most significant lines.  So a narrow feature enters the
  identification with the *nominal* width and full weight.
- PR C's rule 3 (`ARCFIT_MIN_WIDTH = 0.35` × window half-width) is a
  **hand-off, not a cut**: the line goes to `curve_fit`, and legacy's verdict
  stands.  Over the suite, 539 B-accepted lines fall below it: the 83 spikes
  B adds, and **456 features of the same width (median 0.33 σ_expected) that
  `curve_fit` happens to converge on and legacy keeps**, 73 of them in final
  fits.  The two fits agree on these to 0.000 px in σ; the only difference is
  whether `curve_fit` raised `RuntimeError`.  So legacy already keeps the
  population a floor would remove, at random.

**What each candidate floor removes** (all remove all 83 B-only spikes;
"legacy" = legacy-accepted lines also removed; "fit" = of those, lines in a
final wavelength fit):

| floor | legacy lines removed | in final fits | where the final-fit lines are |
|---|---:|---:|---|
| **σ > 0.85 px** (FWHM > 2 px) | 341 (1.0%) | **84** | **Kast red: 82** (300_7500_Ne 20 of 122, 600_5000_d46 10 of 32, 600_7500_d55_ret **38 of 41**, 600_7500_d57 14 of 53); DEIMOS 2 |
| σ > 0.5 × fwhm_par/2.355 | 381 | 18 | Kast red 600_7500_d57 11 (runs with `fwhm_fromlines = False`, `fwhm = 4`); DEIMOS 7 |
| rule 3 as a cut (σ > 0.35 × half-window) | 473 | **73** | **Kast red 600_7500_d57 43 of 53, 1200_5000_d57 20 of 31** (both `fwhm_fromlines = False`); DEIMOS 10 |
| **σ > 0.5 × median σ of the accepted lines in the same spectrum** | 325 | **6** | DEIMOS only (600ZD MSC01 3, MSC02 2, 1200G_M_5500 1); nothing on Kast or LRIS |
| same, 0.4 × median | 244 | 2 | DEIMOS; misses one spike (1200G_M_7750, σ 0.63) |

Why the absolute floor fails: the Kast red setups are unbinned with measured
FWHM **1.71–2.53 px** (600_7500_d55_ret 1.71, 600_5000_d46 2.14,
600_7500_d57 2.15, 300_7500_Ne 2.15–2.26, 1200_5000_d57 2.53), so the
expected σ is 0.73–1.07 px and 28% of all Kast red lines have σ < 0.85.  The
premise "no line is narrower than FWHM = 2 px" does not hold for them.  Why
the rule-3 threshold fails as a cut: it scales with the fwhm the *caller*
passes, and two Kast red setups pass `fwhm = 4` for 2.2-px lines
(`fwhm_fromlines = False`), so the threshold (1.05 px) sits above almost all
their real lines (σ ≈ 0.9; report §5.5, Figure 5).  Under A that is harmless,
because `curve_fit` accepts them; as a cut it would delete 63 of their 84
final-fit lines.  The self-calibrated floor has neither problem.

**Where B's identification changes actually come from.**  The sigma floor
addresses only one of B's two differences from legacy:
- the **83 spikes** (σ ≈ 0.33 σ_expected, all DEIMOS, all removed by any
  floor).  They are behind `830G_L_8100` (report §5.3): with a floor, B would
  reproduce legacy there;
- the **56 plateau edges** B loses through non-convergence (rules 1–2).  They
  are behind `600ZD` MSC01 slit 2 (report §5.4: the blue-end tcent lists are
  identical; the one lost line is a 38 000-count edge at the red end), MSC01
  slit 11, and MSC03 slits 0/14/15.  **A floor does nothing for these.**  "B
  plus a floor" therefore keeps the 600ZD misidentifications of Q8; "A minus
  rule 3 plus a floor" does not.

Cost is not the deciding factor: rule 3 is cheap (its 83 failures cost
~800 evaluations each, ~0.1 s over the suite); rules 1–2 carry the hand-off
cost (432 `RuntimeError`s, 1.75 of 1.83 s on the DEIMOS arcs), and after the
archive-FWHM cache A and B differ by ~13 s on serial DEIMOS 600ZD.

**Q13 — Floor the fitted σ, and which floor?**  Yes to a floor in principle:
it makes the treatment of sub-resolution features deterministic (today legacy
keeps 456 of them because `curve_fit` happened to converge and drops 83
because it did not).  But not the absolute 0.85 px (deletes 38 of 41 final
lines on Kast red 600_7500_d55_ret), and not the rule-3 threshold as a cut
(deletes 63 Kast red final-fit lines).  **My default: σ < 0.5 × median σ of
the lines in the same spectrum that pass the other cuts**, implemented in
`detect_lines` as a new `min_frac_med_width`-style argument next to
`max_frac_fwhm`, applied to every line regardless of which fit produced it.
Over the suite it removes the 83 spikes plus 325 same-width legacy features
(1%), of which 6 are in final fits, all DEIMOS; nothing changes on Kast or
LRIS.  It would need a vet run.  Agree with the rule, or do you prefer a
floor tied to the `fwhm` argument (only safe once the `fwhm_fromlines = False`
setups are fixed)?

>A: Yes, I agree with the proposed rule, sigma < 0.5 x median sigma

**Q14 — B without hand-off, or A without rule 3?**  I read your note as "B
plus the floor".  The evidence says the floor fixes the spike cases
(`830G_L_8100`, the 1200G changes) but not the plateau-edge cases (`600ZD`
MSC01 slit 2 and the other four 600ZD slits), because those come from rules
1–2, not from narrow lines.  **My default: keep the non-convergence hand-off
(rules 1–2) and drop rule 3 in favour of the floor** — i.e. A with the floor,
which removes the `curve_fit` lottery on narrow features while keeping the
plateau edges that anchor `full_template`.  If you want B outright, the
600ZD flips of Q8 come with it (unless the plateau edges are handled another
way, e.g. the plateau model of report §6, which is outside PR C).

>A: I want B without hand-off.  Those plateau-edge cases are junk and only
improve the 600ZD solution because it too is already problematic.

**Q15 — In PR C, or a follow-up?**  Either way the floor changes line lists
relative to `develop` (−1% of lines, 6 final-fit lines on DEIMOS), so it needs
its own vet run and release note.  **My default: a separate, small PR after
C** (`detect_lines` gains one argument and one cut; `ARCFIT_MIN_WIDTH`/rule 3
are removed from `fit_arcspec` at the same time), so that PR C stays
output-identical to legacy and the behaviour change is reviewed on its own.
If you prefer it inside PR C, I will implement it, re-run the vet suite
(~2.5 h) and update the report and release notes.

>A: I wish to implement it in this PR.  I wish to maintain legacy by allowing
the user to choose between A and B.  I wish to make B the default.

### Original

Claude poses questions here (as `**Qn — title.** body` followed by a `>A:` line);
the user answers inline beneath each `>A:`.

**Q1 — Stray `speed_up_C` branch.**  `speed_up_arcfit` already existed when
Task 1 started, at the `speed_up_B` tip `72e448f75`, so I only checked it out.
A second local branch, `speed_up_C`, points at the same commit and has no
upstream.  My default is to **leave it alone**.  Tell me if you want it
deleted (`git branch -d speed_up_C`).
>A: Leave it alone

**Q2 — Fix the sketch's fallback mask?**  As written in §C.3, a line with fewer
than `ARCFIT_MIN_GOODPIX = 4` positive pixels is neither fit analytically nor
sent to `curve_fit`, so it silently gets −999.  That contradicts §C.4 ("falls
back to `curve_fit`, matching the old behaviour").  On the Paranal sky that is
157 of 4 259 lines.  My default is two masks:
- `attempt`: the old `continue` guards;
- `analytic = attempt & (ngood >= 4)`;
- fallback on `attempt & ~ok`.

The old code attempted every line that the vectorized code attempts, so no
line loses its fit.
>A: Use your default

**Q3 — Lines where legacy `curve_fit` converged to a negative σ.**  The model
uses only σ², so the sign `curve_fit` lands on depends on the optimizer path.
Legacy then throws those lines away through `twid > 0`: 56 of 4 259 on the
Paranal sky, 49 of which pass every other filter.  The new fit always returns
σ > 0, so most of these lines will now be **kept**.  `len(arx_w)` in
`test_detect_lines` will probably *rise*, and wavelength/tilt line lists gain
about 1% more lines.  I cannot reproduce the legacy rejection, since it is an
optimizer artefact, and I do not think we should.  My default is to accept the
gain.  I would read Task 4's "if the count changes, stop and investigate" as
"stop if it **drops**, or rises by more than these ~50 lines", and record the
new count.  Agree?
>A: I agree

**Q4 — The fallback rate is 13%, not <1%.**  With the analytic seed alone,
13.2% of sky lines fall back to `curve_fit`:
- `a2 >= 0`: 287 lines;
- `|u0| > fit_interval`: 119 lines;
- fewer than 4 positive pixels: 157 lines.

Arc lamps should be cleaner, but if DEIMOS arcs look anything like this, C
delivers roughly 85% of the 840 s, not ~95%.  Options for the
`a2 >= 0` / out-of-window lines:
- (a) **keep the `curve_fit` fallback for all of them.**  Exact legacy
  behaviour for the hard lines; costs speed.
- (b) seed Gauss–Newton for them from a vectorized `guess_gauss`-style moment
  estimate instead of falling back.  No scipy at all, but these become new
  fits rather than legacy fits.
- (c) mark them failed (−999).  Most would fail the `abs(tcent-pixt) <
  0.75*fwhm` filter anyway, but not all.

My default is **(a) now**, then measure the fallback rate on a DEIMOS arc in
Task 2 and revisit (b) in Task 3 only if it is well above a few percent.
>A: I agree, use your default

**Q5 — `centerr` from the Gauss–Newton Jacobian rather than the log-parabola?**
`centerr` is never used numerically (see Key facts), so this is about fidelity,
not results.  Once Gauss–Newton has run, the closest match to legacy is
`curve_fit`'s own definition: `pcov = s²·inv(JᵀJ)` with linear-space residuals,
`s² = Σr²/(n−3)` over the in-bounds pixels, at the converged parameters.  It is
nearly free, because `JᵀJ` is already built in the last iteration.  My default:
- `GN_ITER > 0`: take `centerr` from the Jacobian;
- `GN_ITER = 0`: use §C.2's `_center_variance` propagation.

Both are implemented and tested against legacy `fitcov[1,1]`.
>A: I agree, use your default

**Q6 — Saturated lines on DEIMOS: the analytic fit drops 129 of them.**
On the 92 DEIMOS 600ZD arc spectra (`GN_ITER = 0`), the good-line count falls
from **7 887 to 7 763**, and 67 slits lose lines.  This breaks the "no setup
loses arc lines" acceptance criterion.
- **All 129 lost lines fail the width cut** (`twid < fwhm_max/2.35`).
- **They are saturated.**  99% have raw peaks above 30k counts (median 39k,
  against 8.6k for all lines), and their windows are flat-topped
  (3rd-highest/max = 0.999).  A plateau makes the log-parabola nearly flat,
  so σ blows up (example: σ = 16.2 against `curve_fit`'s 2.17).
- **`nonlinear_counts` does not remove them**, contrary to §C.4.  The cut is
  0.95×65 535 ≈ 62k, but the extracted arc plateaus near 39k.
- **Saturated lines also dominate the fallback cost.**  They are 376 of the
  678 `curve_fit` fallbacks and 54% of the fallback time.  Each fallback line
  averages ~540 `gauss_3deg` evaluations, against ~36 for a typical line.
  The fallback is now ~99% of `fit_arcspec`'s run time, so the speedup is
  only **2.1×**.

Task 3's Gauss–Newton polish minimises the same linear-space objective as
`curve_fit`, so it may pull these widths back.  That is the first thing I
will measure.  If it does not:
- (a) send lines whose analytic σ exceeds `fwhm_max/2.35`-ish (or plateau-shaped
  windows) to the `curve_fit` fallback.  Exact legacy behaviour, but it keeps
  the slow path for exactly the slowest lines;
- (b) accept the loss: legacy's narrow σ on a plateau is itself an artefact,
  and dropping saturated lines arguably improves the centroids;
- (c) start Gauss–Newton for plateau lines from a moment-based seed (Q4(b)).

**My default: measure GN first, then (c) if GN alone does not recover them,
falling back to (a).**  I would only choose (b) with your agreement, because
it changes which lines the HolyGrail/reidentify sees.
>A:  It appears these lines are not useful.  Let's adopt (b) for now and be sure
to inculde examples in the final report that we create on this effort.
That report should be named `Speed_Up_Arcfit_Report.md` in 
`PypeIt/PypeIt-development-suite/pypeitdev/speed_up/Reports`.  Please add 
a new prompt to create this report as the last item before the Pull Request.

**Q7 — Raise `ARCFIT_GN_ITER` from 3 to 10?**  The locked Q3 decision is 3,
and that is what is set.  Gauss–Newton now stops each line once it converges,
so the setting is a *cap*, and raising it is cheap.  On DEIMOS 600ZD arcs
(92 spectra, 10 170 lines; rescue at 20):

| `GN_ITER` | `fit_arcspec` | speedup | lines lost vs legacy | median / p99 \|Δc\| vs `curve_fit` | lines with \|Δc\| > 0.02 px |
|---|---|---|---|---|---|
| 3 | 0.29 s | 16.1× | 122 | 1.4e-6 / 0.14 px | 174 |
| 10 | 0.35 s | 13.3× | 51 | 1.4e-7 / 4.4e-4 px | 17 |

On the Paranal sky, `GN = 10` takes the p99 from 0.87 to 0.33 px.  The lost
lines are the saturated plateaus (Q6(b)), whose flat valley converges slowly;
10 iterations recover more than half of them.  Against 840 s of `fit_gauss`
on DEIMOS, the extra 0.06 s per 92 spectra is negligible.
**I recommend 10**, and I would report both in Task 5's RMS table as planned
(`GN = 0` vs the shipped value).  It also makes
`test_fit_arcspec_matches_curve_fit` (0.02 px) far more comfortable.
>A: Ok, increase it to 10

**Q8 — Fidelity or speed?  The dev suite shows that shipped `gn10` changes
some DEIMOS wavelength *identifications*.**  Every vet test that ran gives the
same outcome for legacy and `gn10`, and every vetted RMS is within its
tolerance (table in the Task 5 log).  Underneath, though:
- on 28 of 38 WaveCalib files the solutions agree to ~1e-6 px;
- on a handful of DEIMOS slits the **line identification flips**, and the
  solution moves by tens of pixels inside the range both variants' lines
  cover.  `600ZD_M_6500` MSC01 slit 2: the blue end is misidentified, with
  4359.56 Å put on the line legacy calls 4377.35 Å, ~30 px off, while the RMS
  only moves 0.588 → 0.617.  Similar flips occur on MSC01 slit 11 and MSC03
  slits 0, 14 and 15;
- `830G_L_8100`'s single slit goes from RMS 0.051 to 0.27 px;
- one case improves: `1200G_M_7750` max RMS 0.42 → 0.13.

The triggers are **discrete changes in which lines are detected**, not
centroid noise (shared lines agree to ~1e-6 px).  Over all 370 arc spectra of
the run (33 354 legacy lines):
- **83 lines gained**, all sub-resolution spikes (σ < 0.5 of the expected
  width, median 0.33).  Legacy `curve_fit` happened to *fail* on these;
- **56 lines lost**, the saturated plateaus.  Q6(b) assumed they were not
  useful, but **they anchor the pattern match**: losing one or two is the
  only difference on the misidentified 600ZD slits.  So Q6's premise looks
  wrong;
- a few lines where both fits converge to different minima (17 DEIMOS lines
  > 0.02 px).

Options, each measured on the 92 DEIMOS 600ZD arcs and the Paranal sky
(`fit_arcspec` time against legacy):
- **(A) Defer to `curve_fit` whenever the vectorized fit is not confident**:
  a line that has not converged within the iteration cap, or a fit narrower
  than 0.35× the window half-width.  The prototype is saved as
  `scripts/arcfit/prototype_defer_to_curvefit.patch`.
    - Result: **identical line lists on all 370 spectra** (0 gained, 0 lost,
      shared centroids within 1e-3 px).  This is legacy behaviour by
      construction.
    - Cost: **only 2.0× on DEIMOS arcs and 1.4× on the sky**.  About 500
      DEIMOS lines (5%) go to `curve_fit`, and 432 of those end in
      `RuntimeError` (legacy's −999) after `curve_fit`'s full 800
      evaluations, which is 1.75 of the 1.83 s.
    - The expensive lines cannot be predicted or capped: some lines that
      legacy accepts need over 700 evaluations.  The patch also needs a test
      tweak, because a noise-free test line with a negative pedestal hits the
      convergence cap.
- **(B) Ship `gn10` as run: 13×.**  The vet tolerances pass, but the
  per-slit identification flips above remain.
- **(C) A hybrid: the width rule, plus deferring only non-converged
  *flat-topped* windows.**
    - DEIMOS: 2.7×, nearly exact (2 lines lost);
    - sky: 4.1×, but 113 shared lines move by more than 0.02 px and 20 are
      lost.

**My recommendation is (A).**  Wrong wavelength identifications are a worse
outcome than a smaller speedup.  (A) still removes about half of the
`fit_gauss` cost, and it keeps the whole cascade, tests and kill switch.  If
you agree, I will apply the patch with the test fix and re-run only the
shipped variant through the dev suite (~2.5 h; the legacy baseline in
`REDUX_OUT_C/legacy` is reused).  If you prefer (B), Task 5 is complete as it
stands.
>A:  Yes, let us ship A but allow B as an option.  The report and docs should 
discuss this at length.

**Q9 — Expose option (B) as a user parameter?**  Per Q8, (B) is available
through the module constant `pypeit.core.arc.ARCFIT_MATCH_CURVEFIT = False`.
That is reachable from Python (and from the dev-suite hook), but **not from a
`.pypeit` file**.  Making it a real option would mean:
- a new `[rdx]` parameter, e.g. `arcfit_match_curvefit = True`, applied in
  `PypeIt.__init__` the way #2211 applies `fit2d_chunk`;
- adding it to the `cfg` that `parallel._worker_init` re-applies in
  `forkserver`/`spawn` workers;
- `doc/pypeit_par.rst` regenerated, plus a test.

`detect_lines` has many callers (wavelength calibration, tilts, object
finding, flexure), so a single global switch is the natural granularity.
**My default is to leave it as a module constant**, documented in the
release notes and the API docs, because (B) is an expert/speed option whose
caveat (identification flips) users should not stumble into.  Say if you want
the parameter.
>A: Yes, I want a new user parameter. It should be an item in `WavelengthSolutionPar`

**Q10 — Cache the archive-sky FWHM in spectral flexure?**  The DEIMOS (A)
profile (`--ncpu 1`, 10 094 s) shows that **571 s of the 655 s spent in
`detect_lines`** comes from a single caller: `autoid.measure_fwhm`, called
**170 times** by `flexure.get_archive_spectrum` (`flexure.py:944`).  Each call
measures the FWHM of the **same archived sky spectrum** (`sky_file`), once per
slit, at 3.4 s each.  The code's own comment at that line says it is meant to
"avoid the performance hit from calling it on the archive sky spectrum
multiple times", but it does not.  This is also most of the residual
`curve_fit` load under (A): 319 k calls, 494 s.  Blended sky lines often fail
to converge and are handed off.
- **Fix:** memoize the archive FWHM per `sky_file`, e.g. a small
  `functools.lru_cache` helper around `load_sky_spectrum` + `measure_fwhm`.
  The output is **bit-identical**, since it is the same deterministic
  computation on the same file.  It should remove ~560 s from (A), more from
  legacy, and make (A) versus (B) nearly moot for DEIMOS.
- **Scope:** it is outside the original PR C plan, but one function and
  directly motivated by PR C's profiling.  One caveat for Q9: because this
  cost sits in *flexure*, the wavelength-only `fast_line_fit` parameter would
  not have touched it.

**My recommendation: add the cache in PR C**, with a unit test that a second
call does not re-measure, and record its gain separately from the arc-fit
gain.  It would go in after the current batch, which must not have
`pypeit/` changed under it, and would need one extra DEIMOS profile (~3 h).
>A: Yes, let's do this

**Q11 — Pre-existing misidentification candidates in the DEIMOS 600ZD
`full_template` path (outside PR C).**  Tracing the one WaveCalib file where
the shipped (A) code differs from legacy (log entry of 2026-10-26, second
part) showed that the difference is not in the line fitting at all: the
accepted lines and their centres are the same to ~1e-5 px, but
`xcorr_shift` → `detect_lines(corr, nfind=1)` → `differential_evolution` in
`xcorr_shift_stretch` amplifies a 1.6e-8 change in the cross-correlation
into a 30 px change in the blue end of slit 11 (spat_id 1063).  (A) lands
on the correct branch, legacy on a wrong one, and the zero-lag correlation
objective prefers the wrong one.  Slit 9 (spat_id 902) of the same mosaic
shows the same tell-tale dispersion turnover in *both* runs, so it may be
misidentified today.  My default: **leave the pipeline alone in PR C**,
mention the fragility in the report and release notes as a known limitation,
and open a GitHub issue on `pypeit/PypeIt` (with the slit-11 numbers and the
slit-9 suspicion) once you have had a look.  Say if you want the issue filed
now, or want me to dig into slit 9 first.
>A:  Leave the pipeline alone in PR C.  Mention the fragility in the report and release notes as a known limitation.  But do not file an Issue on GitHub.

**Q12 — The "saturated lines" are mostly plateau edges; reword anything?**
Task 7 looked at the DEIMOS 600ZD features that option B rejects and legacy
keeps.  With the pipeline's own inputs (per-slit `wv_fits[i].spec` and
measured fwhm ≈ 7.2 px, 86 spectra) there are 46 of them:
- 45 have raw peaks above 30k;
- 39 of those 45 sit on a vertical edge (an adjacent-pixel jump of 88–98% of
  the peak);
- 6 sit on a flat top.

In the 2D arc frame these are ~60-pixel regions at ~39 900 counts, around
cores that are hard-saturated at 79 503 counts.  That is consistent with
charge bleeding along the CCD columns.  Legacy's fit puts a narrow Gaussian
2–4 px inside the edge.  Its centroid is therefore an edge marker, not a line
wavelength.  None of the 46 is in any final wavelength fit; nearest
`pixel_fit` ≥ 7.2 px away.

The report says this plainly, and it corrects the "centroid is nevertheless
usable" premise of the Task 7 brief: usable as a pattern anchor, not as a
line position.  The release note calls them "saturated, flat-topped lines",
which is still accurate enough.  **My default: leave the release note as it
is**, and keep the plateau-model idea (report §6, item 5) as a possible
follow-up outside PR C.  Say if you want the wording changed or a follow-up
recorded.
>A:

## Logging

The "Logs" section will record Claude's work.  Please use the following format:

### <Date> (Short summary of the work)

<Detailed description of the work and what you learned>

...

## Logs

### 2026-10-20 (Task 1 — Prepare: branch, grounding, drift audit, scratch probe of the legacy fit)

**Branch.**  PR B is complete on **`speed_up_B`**: all tasks and PR prompts
1–7 are logged done in B.md.  #2209 (`speed_up_B` → `develop`) is open and
awaits Tim's re-review.  `speed_up_detpar` never existed (B.md Q1(a)), so C
branches from `speed_up_B`.  `speed_up_arcfit` already existed at the
`speed_up_B` tip and I checked it out:

- **HEAD = `72e448f75`** ("Merge branch 'develop' into speed_up_B").  It is
  identical to `speed_up_B` and `origin/speed_up_B`, with a clean tree and no
  upstream yet.
- A stray `speed_up_C` points at the same commit (Q1).

**Prompt doc updated** for what PR B changed:
- the branch stack: A merged to `develop`; B on `speed_up_B`/#2209; C
  targets `speed_up_B`, then `develop`; `speed_up` superseded;
- B's `--ncpu`/`forkserver` facts, with the reminder to profile at `--ncpu 1`;
- the scoped reproducibility (#2208 noise floor on multi-slit);
- #2211;
- the latest DEIMOS numbers;
- **env `pypeit` → `pypeit14b`**: re-confirmed broken today
  (`numpy has no attribute 'in1d'` on `import astropy`);
- B's safe dev-suite recipe and the stale-`Science/` caveat;
- Task 6's pre-merge steps.

**Coding doc read:** §0, §3 (C.1–C.8), §4–§8.  I re-derived the back
substitution.  With `ln y = a0 + a1 u + a2 u²` and
`ln g = ln A − (u−u0)²/(2σ²)`, matching the coefficients gives:
- `a2 = −1/(2σ²)`, so `σ = √(−1/(2a2))`, which needs `a2 < 0`;
- `a1 = u0/σ² = −2 a2 u0`, so `u0 = −a1/(2a2)`;
- `a0 = ln A − u0²/(2σ²) = ln A + a2 u0²`, so
  `A = exp(a0 − a2 u0²) = exp(a0 − a1²/(4a2))`.

(The sketch writes `a0 = ln A + a2 u0²` and `exp(a0 − a1²/(4a2))`; those are
consistent, since `a2 u0² = a1²/(4a2)`.)  Variance:
- `c = x0 − a1/(2a2)`, so `J = (0, −1/(2a2), a1/(2a2²))`;
- `var(c) = J Cov(a) Jᵀ`, with `Cov(a) = s² A⁻¹` for the weighted normal
  matrix `A = XᵀW²X` and `s² = Σw²δ²/(n_good−3)`.

The Guo weight follows from `y − g ≈ g δ ≈ y δ`.

**Code read:** `detect_lines` (continuum subtraction
`arc = (censpec − cont_now)*~bpm`, the peak finding, the `fit_arcspec` call,
the `good` mask), `fit_arcspec`, `fit_gauss`/`gauss_3deg`/`guess_gauss`.
Points not in the doc:
- `curve_fit` warns `OptimizeWarning` and returns `inf` covariance on
  degenerate windows;
- a NaN in the window would raise an uncaught `ValueError` from `curve_fit`
  (`check_finite`).  There are no NaNs in practice, because the arc is
  multiplied by `~bpm`.

**Consumers** (`git grep "detect_lines(\|centerr\|ecent"`):
- wavelength calibration: `wvutils.py:347/502/625`, `autoid.py:930/961`;
- tilts: `tracewave.py:63`;
- **object finding** (`findobj_skymask.py:2167`), **trace peaks**
  (`trace.py:1466`), **spatial flexure** (`flexure.py:90`, uses the −999
  sentinel) and sky matching (`flexure.py:283/289`);
- `wavemodel.py:697`.

`ecent`/`centerr` is never used numerically (every use is `_` or a dead
variable), so the doc's "HolyGrail pattern weights" is wrong.  Shape and
sentinel are what must be preserved.  Recorded in Key facts.

**Line-number drift** (coding doc §0.2/§3 at `e9ed85c1a` → now):

| symbol | doc | now |
|---|---|---|
| `arc.py` `detect_lines` | 857–1074 | 869–1087 |
| continuum-subtracted `arc =` | 1002 | 1014 |
| `nfitpix` | 1026 | 1039 |
| `fit_arcspec` call | 1028 | 1041 |
| `good` mask | 1042–1044 | 1055–1057 |
| `fit_arcspec` | 1077–1143 | 1090–1156 |
| per-line loop | 1121–1142 | 1134–1155 |
| `fitting.py` `fit_gauss` | 874 | 962 |
| `gauss_3deg` / `gauss_4deg` / `guess_gauss` | 921 / 936 / 952 | 1009 / 1024 / 1040 |
| `multislit_flexure.py:77,84`, `wvutils.py:353` | | unchanged |
| `autoid.py` HolyGrail `_det_*` | 2116–2136 | 2106–2126 |

The +88 in `fitting.py` is the chunked 2D-fit work (#2211).  Code content is
unchanged apart from the shifts.

**Scratch probe** (no production code; scripts in the session scratchpad).
I ran legacy `fit_arcspec` on the `test_detect_lines` Paranal sky spectrum:
4 259 peaks, `fitp = 5`, `fit_interval = 3`, `detect_lines` 3.5 s, 3 748 good
lines.
- 248 `RuntimeError`s, 56 negative-σ fits (Q3), 144 centres outside the
  window, 31 `inf` `centerr`s.
- 35% of the windows have a pixel ≤ 0.

A prototype of the analytic seed (scratch only) found two problems with the
sketch:
1. **`np.linalg.solve(A, b)` with `b` of shape `(n,3)` raises under NumPy 2.**
   It needs `b[..., None]`.
2. **The `usable`/fallback masks drop lines with fewer than 4 positive pixels
   altogether** (Q2).

With those fixed, the seed agrees with legacy to a median |Δc| of 0.053 px,
but falls back on 13.2% of lines (Q4).  So `GN_ITER = 0` will not meet the
0.02 px `matches_curve_fit` tolerance on real sky data.  That is expected, and
it is the case for Q3's accepted `GN_ITER = 3`.

**Heads-up for Task 4.**  §C.5's `test_fit_arcspec_edge_cases` puts all-negative
windows at `pixt = 0, 2` and asserts `np.all(np.isfinite(...))`.  Those lines go
to the `curve_fit` fallback, where `guess_gauss` divides 0/0 (`ypos ≡ 0`).  The
result is a NaN `p0`, which either raises an uncaught `ValueError` or leaks
NaN.  Legacy has the same weakness.  The test (or a finiteness guard on the
fallback output) has to account for it.

Questions Q1–Q5 posed.  None blocks Task 2, and each has a stated default.

### 2026-10-22 (Task 2 — vectorized log-parabola core and the legacy fallback, `GN_ITER = 0`)

**Q&A applied.**  Q1: `speed_up_C` left alone.  Q2: two masks.  Q3: the line
gain is accepted.  Q4(a): the `curve_fit` fallback is kept for every line the
analytic fit rejects.  Q5: noted for Task 3.

**Code (`pypeit/core/arc.py`, uncommitted on `speed_up_arcfit`):**
- **Module constants** after the imports: `USE_VECTORIZED_ARCFIT = True`,
  `ARCFIT_GN_ITER = 0` (for now) and `ARCFIT_MIN_GOODPIX = 4`, each with a
  docstring.
- **`_fit_arcspec_curvefit(xarray, yarray, pixt, fit_interval, sz_a, which,
  ampl, cent, widt, centerr)`**: the legacy loop, moved verbatim (including the
  JFH comment), with `range(sz_p)` replaced by `which`.  I did *not* add the
  sketch's `int()`.  It has a Numpy docstring.
- **`fit_arcspec`, rewritten.**  It returns early for `sz_p == 0`, and when
  `USE_VECTORIZED_ARCFIT` is False it calls `_fit_arcspec_curvefit` for every
  line.  Otherwise:
    - windows `idx = pixt[:,None] + off`, with an `inb` mask, clipped
      indices, and `u = x − x[pixt]` (0 outside the window);
    - `gpm = inb & isfinite(y) & (y > 0)`;
    - `attempt = (nwin > 0) & (nwin >= fit_interval)` and
      `analytic = attempt & (ngood >= 4)` (Q2);
    - moments `S_k = Σ w² u^k`, `T_k = Σ w² u^k ln y`, from one
      `(nline, nwin, 5)` power array;
    - `A` assembled by fancy indexing of `S` (Hankel), and a stacked
      `np.linalg.solve(A, T[..., None])[..., 0]` (NumPy-2 shape);
    - back-substitution to `amp`/`u0`/`sig`, with `ok` requiring `a2 < 0`,
      all values finite, and `|u0| <= umax`.  `umax` is the largest |u| in the
      window, which equals `fit_interval` in pixel units and stays correct if
      `xarray` is ever normalised, as the docstring allows;
    - the fallback on `attempt & ~ok`, with a warning above 25%.

  The `-999` sentinels and the return signature are unchanged.  The docstring
  describes the new method, and `centerr` is now documented as a *variance*.
  The unused legacy array `b` was dropped.
- **Two deviations from the sketch.**
  1. The singular-matrix guard is scaled by the product of `A`'s diagonal,
     not by `S0³`.  `S0³` has the wrong dimensions once `u` is not O(1).
  2. **`_center_variance` is already implemented** (the §C.2 propagation).
     Task 3 lists it, but the `GN_ITER = 0` path cannot fill `centerr`
     without it.  A non-finite variance (e.g. `ngood = 3` after the guards)
     also sends the line to the fallback, so no NaN reaches the caller.

**Validation, Paranal sky** (`test_detect_lines` input; 4 259 lines):
- the fallback is 563 lines (13.2%, as the Task 1 probe predicted);
- 0 NaN in any output;
- all 563 fallback lines are **bit-identical** to legacy;
- the sentinels drop from 248 to 218;
- against legacy where both fit: |Δc| median 0.040 px, p99 2.0 px;
- **good lines 3 748 → 3 803** (+55, as Q3 predicted; the test threshold of
  3 275 still passes);
- `fit_arcspec` 2.87 s → 1.35 s.

**Validation, DEIMOS 600ZD arcs** (`WaveCalib_A_0_MSC0[1-4].fits`
`arc_spectra`; 92 slits, 10 170 lines; `detect_lines(sigdetect=5, fwhm=4)`):
- the fallback is **6.7%** (678 lines);
- against legacy: |Δc| median **0.009 px**, p90 0.038, p99 0.25;
  |Δσ/σ| median 0.9%;
- **`fit_arcspec` 4.24 s → 2.04 s, only 2.1×.**  cProfile shows the vectorized
  work at ~0.02 s for all 92 spectra; the rest is the 678 fallback lines at
  ~540 `gauss_3deg` evaluations each;
- **good lines 7 887 → 7 763 (−124; 67 slits lose lines).**  All 129 lost
  lines fail the width cut, and they are saturated, flat-topped lines that the
  `nonlinear_counts` cut does not catch on DEIMOS.  The same lines are 54% of
  the fallback time.  This is **Q6**, and it is what Task 3 has to settle,
  starting with whether GN recovers them.

**Tests:**
- `pytest pypeit/tests` (`pypeit14b`): **917 passed** in 303 s, including
  `test_detect_lines`;
- the arc, findobj, flexure, trace, wave and wavetilts subsets were also run
  separately: 12 passed.

The kill switch was checked: with `USE_VECTORIZED_ARCFIT = False`, the output
is the legacy code path.

**For you to commit:** `PypeIt/pypeit/core/arc.py` (or tell me to commit it as
"Vectorize fit_arcspec with an analytic weighted log-parabola fit"), and
`claude_prompts/speed_up/C.md`.  The scratch scripts (`val2.py`,
`deimos_arcs.py`, `why_lost.py`, `lost_stats.py`, `fb_stats.py`) are in the
session scratchpad.  `deimos_arcs.py` is the harness to reuse in Task 3.

### 2026-10-22 (Task 3 — Gauss–Newton polish, moment-seeded rescue, `curve_fit`-style variance; edge cases)

**Q&A applied.**
- **Q6(b): saturated lines may be lost.**  Added **prompt 7 / Task 7**, the
  final `Speed_Up_Arcfit_Report.md` in `pypeitdev/speed_up/Reports/`, as the
  last item before the PR, with worked figures of the saturated and
  negative-σ lines.
- **Q4(b) adopted**, which Task 2's measurement triggered.  With `GN_ITER = 3`
  alone, `fit_arcspec` was still only 2.4× faster on DEIMOS: the 679
  `curve_fit` fallback lines (6.7%) were ~99% of its time.
- **Q5** implemented as stated.

**Code (`pypeit/core/arc.py`, uncommitted):**
- **`_gauss_newton_refine(u, y, gpm, amp, u0, sig, ok, niter, lam=1e-3,
  tol=1e-10)`.**  Batched Levenberg–Marquardt on the exact `curve_fit`
  objective, over `fpm = inb & isfinite(y)`, i.e. *including the negative
  wings*.
    - The step is accepted only if χ² does not rise, and each line has its own
      damping factor (÷10 on acceptance, ×10 on rejection).
    - Lines stop once their χ² changes by less than `tol·χ²` or their damping
      exceeds 1e10, so `niter` is a **cap**.  Converged lines drop out of the
      arrays.
    - σ is returned as |σ|.
- **Helpers:** `_gauss_model` (model and analytic Jacobian), `_solve3`
  (guarded, NumPy-2-safe batched 3×3 solve), and `_moment_seed` (a
  vectorized `fitting.guess_gauss`, i.e. the seed `curve_fit` itself starts
  from).
- **`_gauss_center_variance`** (Q5): `s²·[(JᵀJ)⁻¹]₁₁` with
  `s² = Σr²/(n−3)`, which is `curve_fit`'s own `pcov` definition.  It is used
  whenever GN runs.  §C.2's `_center_variance` (written in Task 2) is used when
  `GN_ITER = 0`.  The median ratio to legacy `fitcov[1,1]` is 1.000 on both
  data sets.
- **Rescue** (`ARCFIT_RESCUE_ITER = 20`, a new constant; 0 restores Q4(a)).
  Lines that `attempt` but are not `ok` after the analytic fit and polish, and
  that have more than 3 finite pixels, get the moment seed plus up to 20 GN
  iterations.  Only lines that also fail this go to `curve_fit`.
- **Post-GN centroids are not restricted to the window**, just as `curve_fit`
  does not restrict them.  The `|u0| <= umax` guard now applies only to the
  analytic seed, where it stops extrapolation.  Keeping it after GN had pushed
  ~90 converged lines back to `curve_fit`.
- **Fallback hardening.**
    - Lines whose window has a non-finite pixel are kept out of `curve_fit`:
      legacy raised an uncaught `ValueError` on them.
    - If `curve_fit` returns non-finite parameters, all four outputs become
      **−999**.  Legacy leaked NaN there, which slips past `flexure.py:90`'s
      `== -999.0` check.
    - A non-finite `centerr` on a finite fit becomes `inf`, legacy's
      "covariance could not be estimated" value.
- **`ARCFIT_GN_ITER = 3`**, per the accepted Q3 (see Q7).  The docstrings
  describe the analytic → polish → rescue → `curve_fit` cascade.

**Measured** (`scripts/arcfit/arcfit_sweep.py`; best of 3; the "accepted"
column applies `detect_lines`' cuts):

| data | config | `fit_arcspec` | speedup | `curve_fit` calls | accepted (legacy) | median \|Δc\| |
|---|---|---|---|---|---|---|
| sky, 4 259 lines | legacy | 2.35 s | 1× | 4 259 | 3 748 | — |
| | GN 0, no rescue | 1.09 s | 2.1× | 563 | 3 803 | 4e-2 |
| | GN 3, no rescue | 1.12 s | 2.1× | 569 | 3 735 | 3e-4 |
| | **GN 3, rescue 20** | **0.097 s** | **24.1×** | **36 (0.8%)** | **3 762** | 5e-4 |
| | GN 10, rescue 20 | 0.112 s | 20.9× | 36 | 3 766 | 8e-6 |
| DEIMOS, 10 170 lines | legacy | 4.68 s | 1× | 10 170 | 7 887 | — |
| | GN 0, no rescue | 1.95 s | 2.4× | 678 | 7 763 | 1e-2 |
| | GN 3, no rescue | 1.93 s | 2.4× | 679 | 7 765 | 1e-6 |
| | **GN 3, rescue 20** | **0.29 s** | **16.1×** | **5 (0.05%)** | **7 767** | 1e-6 |
| | GN 10, rescue 20 | 0.35 s | 13.3× | 5 | 7 838 | 1e-7 |

Notes on the table:
- **Rescue fidelity.**  At 100 iterations with no early stop, every one of the
  678 DEIMOS rescue lines agreed with legacy after the cuts: 66 kept by both
  and within 0.02 px, 612 rejected by both.  The accepted set is the same at
  20 iterations.  On the blended sky, 26 of 563 converged to a different local
  minimum than `curve_fit` (i.e. disagree by more than 0.02 px).
- **Rescue cap.**  At 100 the rescue cost 0.85 s on DEIMOS, because a few
  slow-converging saturated lines keep every call iterating at ~110 µs per
  iteration.  20 gives 16× with the same accepted lines.
- **Lost DEIMOS lines (shipped config): 122.**  98% have peaks above 30k and
  86% are flat-topped, the same population as in Task 2.  This is Q6(b),
  accepted.  `GN = 10` recovers 71 of them (Q7).
- **`test_detect_lines` count: 3 762** (legacy 3 748, +14), within Q3's
  agreed band.

**§C.4 edge cases walked** (`scripts/arcfit/arcfit_edge_cases.py`, new
against legacy):

| case | result |
|---|---|
| negative wings | vectorized, matches legacy |
| zero-flux, all-negative and constant windows | legacy NaN → now −999 |
| NaN pixel | vectorized; legacy *raised* |
| peaks at index 0/1/N−2/N−1 | vectorized, exact |
| too few positive pixels | rescued |
| upward parabola | `curve_fit` fallback (legacy result) |
| singular matrix | guarded, then fallback |
| `exp()` overflow (1e300) | fallback; `centerr` NaN → inf |
| saturated plateau | vectorized |
| centre 4 px outside the window | vectorized, 34.5 |
| `sz_p == 0` | empty arrays |

No case raises, and no NaN is returned anywhere.

**Tests:** `pytest pypeit/tests` (`pypeit14b`): **917 passed** (303 s).

**Scripts saved** to `pypeitdev/speed_up/scripts/arcfit/`: `arcfit_load.py`,
`arcfit_sweep.py`, `arcfit_edge_cases.py` and `arcfit_lost_lines.py`.  They
need `REDUX_OUT/keck_deimos/600ZD_M_6500/Calibrations/WaveCalib_*`.

**For you to commit:** `PypeIt/pypeit/core/arc.py`, and in the dev suite
`claude_prompts/speed_up/C.md` and `pypeitdev/speed_up/scripts/arcfit/`.
Q7 is open.  Task 4's tests will pin down the cascade, including a test that
no `curve_fit` call happens on clean data, which now holds with the rescue.

### 2026-10-22 (Task 4 — tests, micro-benchmark; `ARCFIT_GN_ITER = 10` per Q7)

**Q7 → `ARCFIT_GN_ITER = 10`.**  You committed `arc.py` with it as
`f1cef0d11` ("3") while this task ran.  With it, **`test_detect_lines` gives
`len(arx_w)` = 3 766**: legacy 3 748, +18, inside Q3's agreed band, and above
the 3 275 threshold.  No investigation needed.

**`pypeit/tests/test_arc.py`** (module-level functions, fixed seeds).  Two
helpers:
- `_synthetic_arc(nspec=4096, spacing=20, fwhm=4, noise=1, seed=42)` puts
  lines on a regular grid with ±2 px jitter, amplitudes 10^1.5–10^3.5, and
  σ = fwhm/2.355 × U(0.9, 1.1).  §C.5's generator kept only 36 of 200 lines
  after its spacing cut; this one gives 203;
- `_legacy_fit` flips `USE_VECTORIZED_ARCFIT` through `monkeypatch.context`,
  not the sketch's try/finally.

Tests:
- `test_fit_arcspec_recovers_truth`.  The tolerances are relaxed from the
  sketch's 0.05 px / 5% max to medians of < 0.01 px and < 2%, and maxima of
  < 0.1 px and 10%.  The faintest lines (S/N ~ 30) reach 0.058 px, which is
  the noise and is the same for legacy.
- `test_fit_arcspec_matches_curve_fit`: centroid < 0.02 px, and width,
  amplitude and **`centerr`** within 2%.  The measured maximum is 2e-7 px, and
  the `centerr` ratio is 1.0000.
- `test_fit_arcspec_analytic_only` (new): `GN = 0`, rescue 0, median |Δc| vs
  legacy < 0.005 px (measured 2e-5).
- `test_fit_arcspec_kill_switch` (new): with the switch off, the output is
  bit-identical to `_fit_arcspec_curvefit`.
- `test_fit_arcspec_edge_cases`:
    - the sketch's case: the all-negative and zero windows return −999, the
      delta spike returns 32, and there is no NaN;
    - lines at index 0, 1, N−2 and N−1, recovered to 1e-4;
    - a NaN pixel (legacy raised);
    - empty `pixt`.
- `test_fit_arcspec_negative_wings` (new): a −30 offset puts the outer window
  pixels below zero.  The fit must not call `curve_fit`, and must equal it to
  1e-6.
- `test_fit_arcspec_no_curve_fit_on_clean_data`: `fitting.fit_gauss` is
  monkeypatched to raise.

**Mutation check.**  I made GN use only the positive pixels (`fpm = gpm`).
At first only `edge_cases` failed, because a −8 offset left every window
pixel positive.  The offset is now −30, with an assertion that two pixels are
negative, and the mutation fails both tests.  `arc.py` was restored from a
copy; it is identical to `f1cef0d11`.

**`pytest pypeit/tests` (`pypeit14b`): 924 passed** (917 + 7 new), 305 s.

**Micro-benchmark** (`scripts/arcfit/arcfit_microbench.py`; best of 5
vectorized, best of 2 legacy; for the PR description):

| input | lines | legacy | vectorized | speedup | per line |
|---|---|---|---|---|---|
| synthetic (`_synthetic_arc`, nspec 40 960) | 2 046 | 437 ms | 16.6 ms | **26×** | 214 → 8.1 µs |
| Paranal sky | 4 259 | 2 279 ms | 111 ms | **21×** | 535 → 26 µs |

The DEIMOS figure at `GN = 10` / rescue 20 is 13.3× (Task 3).

**For you to commit:** `PypeIt/pypeit/tests/test_arc.py`; in the dev suite,
`claude_prompts/speed_up/C.md` and
`pypeitdev/speed_up/scripts/arcfit/arcfit_microbench.py`.  No new questions.

### 2026-10-22 (Task 5 — in progress: dev-suite vetting running as a systemd service; changelog and docs done)

**Variants.**  Q7 changed the shipped value to `GN_ITER = 10`, so the
variants are:
- `legacy` (`USE_VECTORIZED_ARCFIT = False`, i.e. the pre-PR-C code path,
  which serves as the baseline);
- `gn10` (shipped);
- `gn0` (analytic seed, plus the rescue).

Each is reduced into its **own fresh output directory**,
`REDUX_OUT_C/<variant>/`.  That avoids the stale-`Science/` problem (B.md
QP7), and the legacy baseline stays on disk next to the new runs.  The
existing `REDUX_OUT/` is not touched.

**Variant switch without editing `arc.py`.**
`pypeitdev/speed_up/scripts/arcfit/variant_hook/sitecustomize.py`, on
`PYTHONPATH`, reads `PYPEIT_ARCFIT_VARIANT` and sets the module constants in
every interpreter.  I checked that it reaches the parent, `forkserver`
workers and `spawn` workers (`hookcheck.py`).  A Kast blue 600 smoke reduction
under `legacy` and `gn10` confirmed that it reaches `run_pypeit`: the fitted
pixel positions differ, and the RMS agrees to 5 digits (0.07390).
`pypeit_test` hands `os.environ` to `run_pypeit`, and it has to be run as
`python ./pypeit_test`: its shebang resolves to the broken `pypeit` env.

**Batch.**  `pypeitdev/speed_up/scripts/arcfit/arcfit_vet.sh` runs as the user
service `pypeit-arcfit-vet` (`MemoryMax=120G`, `MemorySwapMax=0`).  Started
2026-10-22 17:25 on PypeIt HEAD `88337631c`, with a clean `pypeit/` tree.
For each variant, in the order legacy → gn10 → gn0:
- `pypeit_test reduce -i shane_kast_blue shane_kast_red keck_deimos
  keck_lris_blue -t 4 -o REDUX_OUT_C/<v>`;
- then `pytest vet_tests/test_{wavelengths,wavetilts,extraction,skysub}.py
  --redux_out REDUX_OUT_C/<v>`.

This is about 45 setups per variant, 22 of them DEIMOS.  `-t 4` alone, rather
than B's `-t 1`, is a deliberate trade: the crash came from *two concurrent*
suites, and the memory cap contains a blow-up.  Check on it with:
- `systemctl --user status pypeit-arcfit-vet`
- `REDUX_OUT_C/progress.txt`

**Do not edit `pypeit/` while it runs**: the editable install means the
variants would see different code.

**Metrics.**  `scripts/arcfit/arcfit_metrics.py REDUX_OUT_C legacy gn10 gn0`
writes Markdown tables:
- per WaveCalib file: median and maximum slit RMS (what `test_wavelengths`
  asserts on), lines in the final fits, the maximum change of the wavelength
  solution in pixels, and the number of slits whose RMS is >10% worse than
  legacy;
- per Tilts file: tilt lines and 2D-fit points, and the median and maximum
  change of the tilt image in pixels.

The tilt-fit RMS is not stored, and the main reduction log does not record
it.  `test_wavetilts::test_run` asserts no RMS (it only evaluates the tilts),
so the tilt-image difference is the tilt metric.

**Changelog/docs (done):**
- `doc/releases/2.1.0dev.rst`: a §C.8 bullet under **Under-the-hood
  Improvements**, extended to cover the rescue, the saturated-line behaviour,
  the NaN → −999 change and the kill switch, plus a **Testing** bullet for the
  new `test_arc.py` tests.  `CHANGES.rst` is deprecated per its header and was
  not touched;
- `make clean; make htmlnoex` (`apirst` plus the build; examples skipped): rc 0,
  **`sphinx_warnings.out` empty**;
- `doc/api` needs no change for PR C, because `pypeit.core.arc` already had
  its page and the new private functions render in it.  The only diff was a
  blank line in `doc/api/pypeit.coadd2d.rst` from the apidoc patch script,
  unrelated, and I reverted it;
- `doc/pypeit_par.rst` is unchanged, since no parameter was added.

### 2026-10-23 (Task 5 — dev-suite results: vet tolerances pass, but DEIMOS identifications flip; Q8)

**The batch finished** at 01:09 after 7 h 44 m, with each variant's reduce
taking ~2.5 h at `-t 4` (peak memory well under the 120 G cap).
- **The reduce passed 35/35 setups for every variant** (`legacy`, `gn10`,
  `gn0`).
- **Vet tests: `legacy` and `gn10` have identical outcomes** (8 passed,
  13 failed).  All 13 failures are missing products for instruments outside
  the four reduced (not_alfosc, mdm, lris_red, hires, hamspec, gmos, focas,
  bok, echelle), raising "Calibration directory does not exist" or
  `FileNotFoundError`.
- **`gn0` additionally fails `test_shane_kast_red`**: `600_7500_d57` RMS
  0.0633 against a tolerance of 0.05.  This confirms that the pure analytic
  fit is not shippable.

**RMS on the vetted setups** (the exact slit or quantity each test asserts
on):

| vet test / setup | slit | tolerance | legacy | gn10 | gn0 |
|---|---|---|---|---|---|
| shane_kast_red 300_7500_Ne | 1 | 0.05 | 0.0308 | 0.0308 | 0.0413 |
| shane_kast_red 600_7500_d57 | 0 | 0.05 | 0.0369 | 0.0369 | 0.0633 **FAIL** |
| shane_kast_red 1200_5000_d57 | 0 | 0.055 | 0.0512 | 0.0512 | 0.0496 |
| keck_deimos 1200B_LVM_5200 | 3 | 0.15 | 0.1234 | 0.1234 | 0.1242 |
| keck_deimos 600ZD_M_6500 | 1 | 0.35 | 0.3356 | 0.3350 | 0.3100 |
| keck_deimos 900ZD_LVM_5500 | 1 | 0.1 | 0.0687 | 0.0687 | 0.0685 |
| keck_lris_blue multi_300_5000_d680 | max | 0.32 | 0.2970 | 0.2969 | 0.2877 |
| keck_lris_blue long_400_3400_d560 | max | 0.21 | 0.1947 | 0.1947 | 0.1853 |
| keck_lris_blue long_600_4000_d560 | max | 0.08 | 0.0621 | 0.0621 | 0.0772 |

**Full comparison** (`REDUX_OUT_C/arcfit_metrics.md`, from
`arcfit_metrics.py`; 38 WaveCalib and 38 Tilts files, `ncpu/` and
`step_by_step/` duplicates excluded):
- **Wavelength solutions.**  Median max |Δλ| over the common line range:
  **gn10 2.2e-6 px**, gn0 0.29 px.  For gn10, 10 files exceed 0.05 px and 7
  exceed 0.5 px, all on multi-slit DEIMOS (1200B_M, 1200G_M_5500/7750, the
  four 600ZD mosaics, 830G_L/LVM) plus LRIS `multi_300` at 0.096 px.
- **Lines in the final fits:** legacy 21 702, gn10 21 681, gn0 21 700.
- **Tilts.**  gn10 matches to median |Δtilt| ≤ 3e-4 px everywhere, with max
  ≤ 0.04 px except `600ZD` MSC02 (0.54 px) and `1200G_M_5500` (0.88 px).
  The traced-line counts are within ±5.  gn0 is noisier (max up to 62 px on
  `1200G_M_5500`).
- **Serial and `--ncpu 2` products are identical within each variant**
  (`830G_M_8500`, `multi_600_4000_slitmask`), and the hook reached the
  workers.

**Comparison method.**  The first |Δλ| metric was taken over the whole
detector, so it mostly measured extrapolation where one variant has extra lines
at the ends.  For example, `1200G_M_5500` slit 3 showed 1 408 px although the
two variants share all 22 of gn10's lines.  I restricted it to the pixel range
covered by **both** variants' lines.

**Root cause of the large gn10 differences** (`arcfit_slitdiff.py`, the
`trig.py` scratch probe, and `arcfit_gained_lost.py` over all 370 arc
spectra).  They are **identification flips**, triggered by discrete changes
in the detected line list:
- **lines gained:** 83, all sub-resolution spikes on which legacy `curve_fit`
  failed (`830G_L_8100`: 5 spikes with σ ≈ 0.45–0.55 px, where 1.43 px is
  expected);
- **lines lost:** 56 saturated plateaus (`600ZD` MSC01 slit 11, MSC03 slits 0,
  14 and 15);
- **shared lines converging to a different minimum:** MSC01 slit 2 (3.2 px).

Example: `600ZD` MSC01 slit 2 is misidentified at the blue end by ~30 px.
See **Q8**.

**Fidelity prototype** (Q8(A); saved as
`scripts/arcfit/prototype_defer_to_curvefit.patch`; **`arc.py` is restored
to `88337631c`**, and `test_arc.py` passes 8/8):
- the GN routine returns a `converged` flag (with a parameter-step `xtol`
  besides the χ² `tol`);
- non-converged polish and rescue lines are deferred to `curve_fit`;
- so are fits with σ < `ARCFIT_MIN_WIDTH = 0.35` × the window half-width.

Measured (`rules.py`, `tolsweep.py`, `xtolsweep.py`, `deferred.py`, `nfev.py`
in the scratchpad):
- **0 gained / 0 lost over all 370 spectra**, at 2.0× on the DEIMOS arcs and
  1.4× on the sky;
- the convergence rule carries the cost: ~500 DEIMOS lines, insensitive to
  `tol` (1e-10 to 1e-6), `xtol` (1e-6 to 1e-4) and the cap (10/30);
- **432 of the 517 deferred lines end in `curve_fit` `RuntimeError`**, after
  its full 800 evaluations (1.75 of 1.83 s);
- capping `maxfev` is not safe.  Over 7 505 fallback fits, successful ones
  reach 799 evaluations, and 22 plausible lines need more than 400.

**Changelog/docs** (done earlier today; see the in-progress entry).  If Q8 is
(A), the bullet will need its "more than 10 times faster" claim and its
saturated-line sentence revised.

**Disk:** `REDUX_OUT_C/` holds ~27 GB per variant (~80 GB).  Keep `legacy/`
as the baseline for the next run; `gn0/` can be deleted.

**For you to commit:** `PypeIt/doc/releases/2.1.0dev.rst`; in the dev suite,
`claude_prompts/speed_up/C.md` and `pypeitdev/speed_up/scripts/arcfit/`
(`arcfit_vet.sh`, `variant_hook/`, `arcfit_metrics.py`, `arcfit_slitdiff.py`,
`arcfit_gained_lost.py`, `prototype_defer_to_curvefit.patch`).
**Task 5 waits on Q8.**

### 2026-10-23 (Task 6 — in progress: option A applied with B as a switch; profiling batch running)

**Q8 → ship (A), keep (B) as an option.**
- The prototype patch was applied to `pypeit/core/arc.py`, with the three
  hand-off rules gated by the new module constant
  **`ARCFIT_MATCH_CURVEFIT = True`**: non-converged polish lines,
  non-converged rescue lines, and fits with σ < `ARCFIT_MIN_WIDTH` (0.35) ×
  the window half-width.  False gives (B).
- `_gauss_newton_refine` now also returns a per-line `converged` flag, and
  takes `xtol` alongside `tol`.  The docstrings of `fit_arcspec` and both
  constants describe the trade-off.
- **Tests:**
    - `test_fit_arcspec_negative_wings` now runs with
      `ARCFIT_MATCH_CURVEFIT = False`, since it tests the vectorized path
      itself.  Its noise-free, pedestal-offset line converges only linearly
      and hits the cap;
    - new `test_fit_arcspec_narrow_features`: under (A) a hot pixel goes to
      `curve_fit` and gets exactly its result; under (B) it does not, and
      comes back narrow;
    - new `test_detect_lines_matches_curve_fit`: on the Paranal sky, (A)
      accepts exactly legacy's lines, with centroids within 0.02 px.

  `pytest pypeit/tests`: **926 passed**.
- **Changelog** rewritten for (A)/(B) ("about twice as fast"; the
  `ARCFIT_MATCH_CURVEFIT = False` option and its caveat), and the Testing
  bullet extended.  `make clean; make htmlnoex`: rc 0, **0 warnings**, and the
  `:data:` cross-references resolve.  The stray `doc/api/pypeit.coadd2d.rst`
  blank-line change was reverted again.
- **Q9** posed: expose (B) as an `[rdx]` parameter?

**Batch** `scripts/arcfit/arcfit_task6.sh`, as the user service
`pypeit-arcfit-task6` (`MemoryMax=120G`).  Started 2026-10-23 07:08 on HEAD
`88337631c`, plus the uncommitted (A) changes (2 dirty files).  Progress is
logged to `REDUX_OUT_C/task6_progress.txt`.  In order:
1. the dev suite for variant **A** (`REDUX_OUT_C/A`; completes Task 5 for the
   shipped code);
2. cProfile `--ncpu 1` of Kast under legacy, A and B;
3. cProfile `--ncpu 1` of DEIMOS 600ZD under A, then legacy;
4. uninstrumented DEIMOS `--ncpu 4` (B's `run_with_rss.py` +
   `instr_run_pypeit.py` recipe) under A, then legacy;
5. cProfile DEIMOS under B.

Notes:
- The variant hook now accepts `A`/`B`.  The earlier `gn10` run equals `B`.
- The profile scripts take `--tag`, and the artifacts are
  `Reports/<stem>_C_<variant>.*`.
- Legacy is re-profiled at the current HEAD because no serial DEIMOS profile
  exists on the current code (see "After the B port").
- The profile scripts reduce in place in `REDUX_OUT/<setup>`, so the main
  `REDUX_OUT` DEIMOS and Kast products will be those of the last run, B.

The expected duration is ~13 h.  **Do not edit `pypeit/` while it runs**;
committing is fine.

### 2026-10-23 (Q9 → `[calibrations][wavelengths] fast_line_fit`, built in a worktree; port waits for the batch)

**Q9 answered: a user parameter in `WavelengthSolutionPar`.**  The batch was
running on the editable `pypeit/` tree, so the work is in a **separate git
worktree, `/mnt/tank/Astronomy/PypeIt/PypeIt_C_par`** (detached at
`88337631c`).  It holds copies of the uncommitted (A) changes, plus the
ignored `pypeit/pkg/version.py` and `pypeit/version.py`, and is tested with
`PYTHONPATH` pointing at it.

**Design.**
- **`fast_line_fit`** (bool, default **False**, meaning option A) is a new
  `WavelengthSolutionPar` key.  It has a description, an `__init__` argument
  and a `from_dict` key.
- It is applied by **`BuildWaveCalib.run`**, whose whole body now runs inside
  a new context manager, **`arc.arcfit_options(match_curvefit=not
  fast_line_fit)`**.  The context manager sets `arc.ARCFIT_MATCH_CURVEFIT`
  temporarily and restores it in a `finally`.  `git diff -w` on
  `wavecalib.py` is just the two added lines.
- Why a context manager rather than threading a keyword through
  `detect_lines`: ~15 wavelength-calibration call sites reach `fit_arcspec`,
  several without `par` at hand (`autoid.py:527/541/783/792/1140`,
  `wvutils.py:347/502/625`).
- Consequences:
    - the parameter affects **only the wavelength calibration**, as its
      location suggests; tilts, object finding and flexure keep the default
      (A);
    - it works unchanged in `--ncpu` workers, because each worker runs
      `BuildWaveCalib.run` itself.  No `parallel._worker_init` `cfg` entry is
      needed, unlike `fit2d_chunk`;
    - `ARCFIT_MATCH_CURVEFIT` remains the all-callers switch.

**Tests** (in `test_arc.py`):
- `test_arcfit_options`: sets and restores the option, including on an
  exception, and a `None` argument is a no-op;
- `test_fast_line_fit_par`: the default is False, and
  `[calibrations] [[wavelengths]] fast_line_fit = True` parses through
  `PypeItPar.from_cfg_lines`;
- `test_wavecalib_applies_fast_line_fit`: a stubbed `extract_arcs` records the
  option seen inside `run` (False for `fast_line_fit=True`, and vice versa),
  and the default is restored afterwards.

Worktree `pytest pypeit/tests`: **929 passed**.

**Docs.**  `doc/scripts/build_par_rst.py` adds one row, for
`fast_line_fit`, to `doc/pypeit_par.rst`.  Release notes:
- a new **Functionality** bullet (vectorized line fitting; `fast_line_fit`);
- the Under-the-hood bullet now points to the parameter;
- the Testing bullet is extended.

The "roughly halves its cost" and "more than 10 times faster" wording is
provisional until the Task 6 profiles are in.

**Port plan, once `pypeit-arcfit-task6` finishes.**  I am deliberately not
porting now:
- it would change the code under the running dev-suite and profiles;
- with the new wrapper, the hook's `B` variant would be overridden to (A)
  inside the wavelength calibration, which would invalidate the B profile.

Once it finishes:
1. copy the worktree's `pypeit/core/arc.py`, `pypeit/par/pypeitpar.py`,
   `pypeit/wavecalib.py`, `pypeit/tests/test_arc.py`, `doc/pypeit_par.rst` and
   `doc/releases/2.1.0dev.rst` over the main tree (the main tree's copies are
   unchanged since the worktree was made);
2. run `pytest` and `make htmlnoex`;
3. `git worktree remove`.

The batch's B profile is therefore the all-callers B
(`ARCFIT_MATCH_CURVEFIT = False`), and its A profile equals the default of
the final code.

### 2026-10-23 (Task 6 — batch complete: Task 5 for A, DEIMOS/Kast profiles, `--ncpu 4`; `fast_line_fit` ported)

The batch `pypeit-arcfit-task6` ran 07:08–20:10, and every step returned
rc 0.  Progress log: `REDUX_OUT_C/task6_progress.txt`.

**Task 5 for the shipped (A).**  The dev suite for variant A
(`REDUX_OUT_C/A`) passed **35/35**, and its **vet outcomes are identical to
legacy**.  `arcfit_metrics.py legacy A gn10` is in
`REDUX_OUT_C/arcfit_metrics_A.md`:
- 37 of 38 WaveCalib files match legacy (median max |Δλ| 1.4e-6 px), with
  the same line counts and RMS;
- the one exception is `600ZD_M_6500` MSC03.  It has 1 812 lines against
  1 804, its median RMS improves from 0.2656 to 0.2579, and one slit moves by
  up to 31 px.  This remains to be traced;
- for comparison, B (`gn10`) had 10 files above 0.05 px.

**DEIMOS 600ZD, `--ncpu 1`, cProfile, current HEAD** (`Reports/
keck_deimos_600zd_m_6500_C_{legacy,A,B}.*`):

| variant | wall | `fit_arcspec` | `fit_gauss` calls / cum | `measure_fwhm` (flexure) |
|---|---|---|---|---|
| legacy | 10 420 s | 851 s | 1 114 679 / 846 s | 801 s |
| **A (shipped)** | **10 095 s (−326 s, −3.1%)** | 526 s | 319 275 / 494 s | 571 s |
| B | 9 554 s (−867 s, −8.3%) | 44 s | 10 013 / 20 s | 126 s |

- **The baseline is reproduced:** legacy's 1.11 M `fit_gauss` calls and 846 s
  match the June profile (1.11 M, 840 s).
- **The vectorized work itself costs very little:** `_gauss_newton_refine`
  is 24 s under (A) and 19 s under (B).
- **(B)'s fit is 19× faster than legacy's.**  (A)'s is only 1.6× faster,
  because its hand-off goes to `curve_fit`, which is mostly spent on lines
  that then fail.
- **94% of legacy's arc-fit cost is `measure_fwhm` inside spectral
  flexure:** the archive-sky FWHM, recomputed 170 times.  That is **Q10**,
  still open.  A cache would remove ~800 s from legacy and ~560 s from (A),
  i.e. more than PR C's change to the fit itself.

**DEIMOS `--ncpu 4`, uninstrumented** (`REDUX_OUT_C/_ncpu4/{A,legacy}`, B's
`run_with_rss` recipe):

| | legacy | A |
|---|---|---|
| wall | 3 400.2 s | 3 368.6 s (−32 s, −0.9%) |
| calibrations | 1 480.1 s | 1 487.9 s |
| image processing | 76.7 s | 78.2 s |
| extraction | 660.7 s | 624.7 s |
| peak PSS | 36.7 GB | 36.6 GB |

At `--ncpu 4`, C's gain is within run-to-run noise (B measured 2.9% of
scatter).  As anticipated, it is a serial-time gain.  B's 3 391 s on older
code matches legacy here.

**Kast, `--ncpu 1`, cProfile** (`Reports/shane_kast_blue_A_C_*`):

| | legacy | A | B |
|---|---|---|---|
| wall | 88.5 s | 88.4 s | 100.7 s |
| `fit_arcspec` | 0.75 s | 0.47 s | 0.22 s |
| `curve_fit` calls | 1 297 | 109 | 5 |

The wall differences are machine noise (B is slower despite the fastest fit).
§C.7's "~1–3 s off Kast" is in fact 0.3–0.5 s.

**`fast_line_fit` ported to the main tree** after the batch:
- the main tree's six files were checked as unchanged, and the worktree's as
  pure supersets (except the intended release-note rewrites);
- copied over; `pytest pypeit/tests` **929 passed**; `make clean; make
  htmlnoex` rc 0, **0 warnings**;
- `doc/api/pypeit.coadd2d.rst` reverted again; worktree removed.

The uncommitted files are `pypeit/core/arc.py`, `pypeit/par/pypeitpar.py`,
`pypeit/wavecalib.py`, `pypeit/tests/test_arc.py`, `doc/pypeit_par.rst` and
`doc/releases/2.1.0dev.rst`.

**Release-note wording to fix:** "about twice as fast" stands (fit 1.6×), but
"more than 10 times faster" for `fast_line_fit` overstates the
wavelength-only case.  B's 19× applies to all callers, and most of the cost
is in flexure, which the wavelength-only parameter does not reach.  I will
rephrase this once Q10 is settled.

**Still to do for Task 6:**
- trace the `600ZD` MSC03 slit;
- check the spec1d `WAVE_RMS` and the QA arc-fit PNGs;
- the "after-C" section of `speed_up_results.md` (A+B+C totals: serial
  12 390 → 10 095 s, i.e. B's #2211 and A's merges plus C; `--ncpu 4`
  3 369 s);
- the pre-merge notes.

These wait on **Q10**, because the cache would change every number above.

### 2026-10-26 (Q10 → archive-sky FWHM cache implemented; session paused before the re-profile)

**Q10 answered: yes.**  Implemented (by an Opus 5.5 sub-agent) and left
uncommitted in the main tree, on top of the earlier uncommitted PR C files:
- **`pypeit/core/flexure.py`**: new `@functools.lru_cache(maxsize=None)`
  helper `_archive_sky_fwhm(sky_file)` that loads the archive sky and runs
  `autoid.measure_fwhm` on it once per file.  `get_archive_spectrum` now
  still loads the `OneSpec` every call (cheap, and so callers never share a
  mutable object) but takes the FWHM from the cache.  A failed measurement
  raises `PypeItError` as before; exceptions are not cached.  Each `--ncpu`
  worker keeps its own cache, so no `parallel._worker_init` plumbing.  The
  `'model'` branch is unchanged.  The result is bit-identical.
- **`pypeit/tests/test_flexure.py`**: `test_archive_fwhm_cache` counts
  `measure_fwhm` calls through a monkeypatch: one measurement for two calls
  on `paranal_sky.fits`, a second for `sky_kastb_600.fits`, a third after
  `cache_clear()`; the returned spectra are distinct objects with equal
  flux.  `pytest pypeit/tests/test_flexure.py`: **3 passed**.
- **`doc/releases/2.1.0dev.rst`**: new Under-the-hood bullet for the cache,
  a Testing bullet for the new test, and the `fast_line_fit` wording toned
  down (the shipped default "roughly halves" the line-fitting cost; the
  vectorized fit "itself is many times faster"; `fast_line_fit` removes the
  remaining `curve_fit` hand-offs from the wavelength calibration only).
- **`pypeitdev/speed_up/scripts/arcfit/arcfit_q10.sh`** written: DEIMOS
  600ZD cProfile at `--ncpu 1` under A (tag `C_A_cache`) then B (tag
  `C_B_cache`), each followed by `analyze_profile.py`; progress to
  `REDUX_OUT_C/q10_progress.txt`.

**Interrupted** at the user's request (exit and resume), then resumed the
same morning.  Correction to what I first wrote here: the sub-agent *had*
already launched the profile, as the user service **`pypeit-arcfit-q10`**
at **06:19:21**, before I stopped it mid-`pytest`.  The tree it profiles is
the final one (`flexure.py` and the test were last written at 06:13, and
nothing in `pypeit/` changed afterwards).  Caveat: the full test suite and
the doc build (below) ran on the same machine during the profile's first
~15 minutes, which may add a little to variant A's wall time; the
per-function cProfile numbers that matter (`measure_fwhm`, `fit_gauss`) are
not affected in any meaningful way on this many-core machine.

After the resume:
- `pytest pypeit/tests -q` (`pypeit14b`): **930 passed** (320 s);
- `make clean; make htmlnoex`: rc 0, **0 warnings**; the stray
  `doc/api/pypeit.coadd2d.rst` blank-line change was restored again;
- the profile service is running (variant A first, then B; ~2.8 h each).
  Progress: `REDUX_OUT_C/q10_progress.txt`; stdout in
  `REDUX_OUT_C/_profiles/profile_deimos.py.{A,B}_cache.stdout.txt`;
  artifacts `Reports/keck_deimos_600zd_m_6500_C_{A,B}_cache.*`.

**Remaining after the profile:** fold the cache numbers into the release
note, the "after-C" section of `speed_up_results.md` (A+B+C totals, serial
and `--ncpu 4`) and the pre-merge notes; then Task 7 (the report).  The
`600ZD` MSC03 trace and the spec1d `WAVE_RMS` / QA-PNG check do not depend
on the cache (it is bit-identical), so they are being done while the
profile runs (next entry).

Note to self: a read-only `git status`/`git log` was run once this session
by mistake; the no-git rule covers those too.

### 2026-10-26 (Task 6 — `600ZD` MSC03 traced to the identification step; spec1d `WAVE_RMS` and QA PNGs checked)

Done by an Opus 5.5 sub-agent while the Q10 profile runs; read-only, no
`pypeit/` change.  Scripts in `scripts/arcfit/`: `arcfit_msc03_slit11.py`
(four-way `full_template` reproduction: fwhm × fit path),
`arcfit_msc03_trace.py` (per-call `detect_lines` trace and the snippet-0
shift/stretch), `arcfit_msc03_judge.py` (line-list and dispersion checks;
figure), `arcfit_wave_rms.py`, `arcfit_png_cmp.py`.  Figures in
`Reports/figures/arcfit/` (`msc03_slit11_judge.png`,
`crop_Arc_1dfit_A_0_MSC03_S0695.png`, `sbs_FWHMfit_S0149.png`).

**The MSC03 exception is one slit, and (A) is right.**  Only slit 11
(spat_id 1063) differs; the other 21 slits agree to ≤1e-6 px.

| run | rms (px) | lines fit / kept | detected | λ(pix 0) |
|---|---|---|---|---|
| legacy | 0.2757 | 80 / 73 | 103 | 4191.26 Å |
| A | 0.2513 | 87 / 81 | 103 (same to 4.7e-6 px) | 4215.85 Å |
| gn10 | 0.2756 | 80 / 73 | 102 | as legacy |

- 71 identifications are common; all differences are blueward of ~5100 Å
  (pixel < 1500); the solutions differ by 38 px at pixel 0, 8.9 px at 1000,
  0.85 px at 2000.  Legacy alone has 174.23 px → 4301.311 and 766.22 px →
  4672.534 Å; (A) alone has ten blue lines (e.g. 174.23 → 4320.794,
  238.67 → 4359.560, 766.22 → 4681.450 Å).
- **Root cause: the identification step (ii)**, not detection and not the
  final fit.  Re-running `autoid.full_template` on the stored arc spectrum
  reproduces both results exactly, and the fwhm difference (1e-6) plays no
  part.  All 15 `detect_lines` calls inside `full_template` accept the same
  lines, centres within 2e-6–8.5e-4 px.  The chain: `get_xcorr_arc` builds
  its synthetic arcs from *all* peaks → the cross-correlation changes by
  1.6e-8 → `detect_lines(corr, cont_subtract=True, nfind=1)`'s continuum
  fit flips, moving the correlation peak 4131.8517 → 4131.8583 px → the
  initial shift 26.8517 → 26.8583 seeds `differential_evolution` in
  `xcorr_shift_stretch` (snippet 0, pixels 0–4106), which lands in a
  different optimum (legacy: shift 75.86, stretch 0.98896, stretch2 −1e-6;
  A: shift 98.59, stretch 0.97535, stretch2 +1e-6; stretch2 pinned at its
  bound in both, ≈ ±17 px of curvature).  Snippet 1 is identical.
- **(A) is the correct branch.**  Mapping the 12 detected blue lines
  (identical in both runs) through each solution: with (A), 10 of 12 fall
  within 0.5 px of a line-list line (median 0.14 px); with legacy, 2 of 12
  (median 7.2 px).  (A)'s dispersion rises smoothly 0.6035 → 0.6293 Å/px
  over 4300–5500 Å like slits 10, 12, 13 and the template; legacy's turns
  over (0.630 → 0.626 → 0.631).  (A) also has lower rms with more lines.
  Caution: legacy's optimum has the *higher* zero-lag correlation (0.778 vs
  0.767), so that objective cannot pick the right branch here.
- **Why the hand-off rules did not make it identical:** they guarantee the
  same accepted *set*, not bit-identical centres; the vectorized fit and
  `curve_fit` stop within their own tolerances, 1e-5–1e-3 px apart.  The
  correlation-peak fit (half-width 4, σ/half-width 1.73, so vectorized, no
  hand-off) gives tcent 4131.8517 / twid 6.9222 (legacy) vs 4131.8583 /
  6.9204 (A); on identical input both paths return exactly the same numbers
  (centre 4131.851679, σ 6.922171), so the change is in the input, not the
  fit.  The release-note wording ("accepts the same lines as before, with
  centroids that agree to better than 0.001 pixels") is accurate as it
  stands.  The slit-9 suspicion and the fragile step are **Q11**.

**spec1d `WAVE_RMS`, legacy vs (A):** DEIMOS 600ZD, 84 objects: exactly one
differs, `SPAT1068-SLIT1063-MSC03` (0.2757 → 0.2513; slit 11 above).  Kast
blue (3 setups) and Kast red (5 setups), 40 objects: max difference 1.1e-6;
nothing missing.

**QA PNGs:** DEIMOS MSC03 `Arc_1dfit`: 13 of 22 byte-identical; S1063 differs
as expected; S0695/S1293 differ in ~250 pixels (same markers, slight shift);
six others at anti-aliasing level (max 1–5).  `Arc_FWHMfit`: none
byte-identical (widths differ at 1e-6; plots look the same, S0149 side by
side).  Kast: `Arc_1dfit`, `Arc_tilts_2d`, `Arc_tilts_spec` byte-identical;
`Arc_FWHMfit` and `Arc_tilts_spat` differ at the 1–16 level.  The older
`task6_qa_samples` is the ncpu1/ncpu4 comparison, not A vs legacy.

### 2026-10-26 (Q10 — DEIMOS 600ZD `--ncpu 1` profile of (A) with the archive-FWHM cache)

`pypeit-arcfit-q10` step 1 finished 08:57 (rc 0; B started at once).
Artifacts: `Reports/keck_deimos_600zd_m_6500_C_A_cache.*`.  All four serial
profiles are on the same code except for the cache:

| | legacy | A | **A + cache** | B (no cache) |
|---|---|---|---|---|
| wall | 10 420 s | 10 094 s | **9 462 s** | 9 554 s |
| vs legacy | — | −326 s (−3.1%) | **−958 s (−9.2%)** | −867 s (−8.3%) |
| `measure_fwhm` (flexure) calls / cum | 170 / 801 s | 170 / 571 s | **1 / 3.2 s** | 170 / 126 s |
| `get_archive_spectrum` cum | 802 s | 571 s | **3.6 s** | 127 s |
| `spec_flex_shift` cum | 842 s | 591 s | **23 s** | 138 s |
| `detect_lines` calls / cum | 2 944 / 981 s | 2 944 / 655 s | **2 775 / 87 s** | 2 944 / 170 s |
| `fit_arcspec` cum | 851 s | 526 s | **57 s** | 44 s |
| `fit_gauss` calls / cum | 1.11 M / 846 s | 319 k / 494 s | **14 k / 42 s** | 10 k / 20 s |
| `curve_fit` cum | 666 s | 441 s | **40 s** | 18 s |
| `gauss_3deg` calls | 93.0 M | 71.4 M | **7.0 M** | 3.1 M |
| `_gauss_newton_refine` cum | — | 24 s | 12 s | 19 s |
| `wavecalib.run` / `wavetilts.run` / `extraction.run` | 764 / 1 741 / 2 038 s | 696 / 1 761 / 1 894 s | 693 / 1 727 / 1 606 s | 664 / 1 731 / 1 656 s |

- **The cache removes 568 s from (A)** (`measure_fwhm` 571 → 3 s), i.e.
  the single fix is worth more than the whole vectorized fit, as predicted
  in Q10.  The 169 skipped `measure_fwhm` calls are also why
  `detect_lines` is called 2 775 instead of 2 944 times.
- **Shipped (A) with the cache is now faster than the all-callers (B)
  without it** (9 462 vs 9 554 s), and the residual `curve_fit` load is
  40 s.  The remaining `fit_arcspec` cost (57 s) is 0.6% of the run; the
  remaining `fast_line_fit` upside on DEIMOS is therefore tens of seconds.
  The B + cache profile (running, expected ~11:40) will give the number.
- Wall differences between profiles include machine noise of a few percent
  (see B's `--ncpu 4` scatter); the `extraction.run` spread (1 606–2 038 s)
  is of that kind and unrelated to C.  The ~15 min overlap of this profile
  with the test suite and doc build (noted above) did not inflate it.
- Serial A+B+C versus the original 12 390 s baseline: **9 462 s (−23.6%)**
  on this machine, with the caveat that the baseline was measured on older
  code and a different day.

**Release note** updated with the DEIMOS numbers for the cache bullet.

### 2026-10-26 (Task 6 — complete apart from the `--ncpu 4` cached run; after-C results written; pre-merge notes)

**B + cache profile** (`pypeit-arcfit-q10` step 2, 08:57–11:35, rc 0;
`Reports/keck_deimos_600zd_m_6500_C_B_cache.*`): wall **9 495 s**, i.e.
the same as A + cache (9 462 s) within noise.  `fit_arcspec` 44 s (vs 57),
`fit_gauss` 7.5 k calls / 29 s (vs 14 k / 42), `measure_fwhm` 1 call /
0.7 s, `detect_lines` 75 s (vs 87).  **With the cache, (B) buys ~13 s on
DEIMOS**; the parameter's upside is gone on this setup, and the release
note now says so ("the hand-offs cost well under 1% of a serial DEIMOS
reduction").

**`speed_up_results.md`**: the "After workstream C" section is written
(serial DEIMOS table for all five variants, Kast, `--ncpu 4`, fidelity,
verdict, A+B+C totals: serial DEIMOS 12 394 → 9 462 s, −23.7%, indicative
only since the ends are on different code; Kast 121 → 88 s).

**`--ncpu 4` DEIMOS with the cache** launched 11:38 as the user service
`pypeit-arcfit-q10-ncpu4` (`scripts/arcfit/arcfit_q10_ncpu4.sh`, B's
`run_with_rss` + `instr_run_pypeit` recipe, output
`REDUX_OUT_C/_ncpu4/A_cache`, progress appended to `q10_progress.txt`),
~1 h.  It fills the one pending cell in the results table.

**Pre-merge steps (for the PR):**
1. User commits the uncommitted files: `pypeit/core/arc.py`,
   `pypeit/core/flexure.py`, `pypeit/par/pypeitpar.py`,
   `pypeit/wavecalib.py`, `pypeit/tests/test_arc.py`,
   `pypeit/tests/test_flexure.py`, `doc/pypeit_par.rst`,
   `doc/releases/2.1.0dev.rst`; and on the dev-suite side
   `claude_prompts/speed_up/C.md`, `pypeitdev/speed_up/Reports/
   speed_up_results.md`, `pypeitdev/speed_up/scripts/arcfit/*` (PNG figures
   and `.prof` artifacts are git-ignored).
2. #2209 (PR B) still needs Tim's re-review and merge; PR C is then
   retargeted to `develop` and `speed_up_arcfit` rebased/merged with
   `develop` (the user does the git).  The dev-suite branch `dev_speed_up`
   likewise.
3. One full `./pypeit_test all` (safe recipe under Running) at the tip of
   `speed_up_arcfit` before merging.  Because `fit_arcspec` touches every
   `detect_lines` caller, the setups most worth watching are the full
   DEIMOS set, the echelle setups (order-ID cross-correlations), and the
   IFU ones.
4. No identical-output check is possible for multi-slit products (#2208).
5. Task 7: the report `Speed_Up_Arcfit_Report.md`.  Q11 (the fragile
   `xcorr_shift_stretch` step and slit 9) awaits an answer; the report
   should mention it as a known limitation either way.

### 2026-10-26 (Task 6 — `--ncpu 4` DEIMOS with the cache: 3 254.8 s; Task 6 complete)

`pypeit-arcfit-q10-ncpu4` ran 11:38–12:32, rc 0 (`REDUX_OUT_C/_ncpu4/A_cache`).

| `--ncpu 4` | legacy | A | **A + cache** |
|---|---|---|---|
| wall | 3 400.2 s | 3 368.6 s | **3 254.8 s** |
| calibrations / image proc / extraction | 1 480.1 / 76.7 / 660.7 | 1 487.9 / 78.2 / 624.7 | 1 475.3 / 78.3 / 501.2 |
| peak PSS | 36.7 GB | 36.6 GB | 36.7 GB |

The cache's serial saving (~570 s, in the per-detector flexure step) shows
up as −124 s in the parallel extraction stage, as expected for 4 workers.
A+B+C at `--ncpu 4`: **3 254.8 s vs B's 3 391.2 s (−4.0%)**, 3.8x the June
serial baseline.  `speed_up_results.md` is updated; the doc build is being
re-run to check the release-note edits.  **Task 6 is complete**; next is
Task 7 (prompt 7) once Q11 is answered.

### 2026-10-26 (Q11 → known limitation only; no GitHub issue)

**Q11 answered: leave the pipeline alone in PR C, mention the fragility in
the report and the release notes, no GitHub issue.**  Applied:
- `doc/releases/2.1.0dev.rst`: a "Known limitation, not introduced by this
  change" sentence appended to the Under-the-hood `fit_arcspec` bullet,
  naming `wvutils.xcorr_shift_stretch` and the one 600ZD slit that moved
  30 px from a wrong to the correct solution.  Doc build re-run.
- The report (Task 7) will carry the full trace (slit 11 numbers, the
  amplification chain, the slit-9 suspicion) as a known limitation.
- No issue filed; the slit-9 question stays in this log only.

**Task 6 is complete.  Next: prompt 7** ("Read this doc.  Perform the 7th
task under Tasks"): the report `Speed_Up_Arcfit_Report.md` in
`pypeitdev/speed_up/Reports/`, with figures from scripts under
`pypeitdev/speed_up/scripts/`.

### 2026-10-26 (Task 7 — final report written)

**Report:** `pypeitdev/speed_up/Reports/Speed_Up_Arcfit_Report.md`.  It
has a table of contents, ~7 400 words including tables, and these sections:
- 0 Executive summary;
- 1 What was replaced, and why (June 840 s / 1.11 M; legacy re-profile
  846 s);
- 2 Method (log-parabola math, guards, GN polish with cap 10, rescue,
  fallback and the three hand-off rules, `centerr`, controls including
  `fast_line_fit` / `arcfit_options`);
- 3 Fidelity (sky and DEIMOS; the GN 3 vs 10 table; A identical on 370
  spectra);
- 4 Line-count changes under B, and why A ships;
- 5 Worked examples (Fig. 1 saturated, Fig. 2 negative σ);
- 6 Saturated features and identification (the requested discussion,
  including the future plateau model);
- 7 Fallback rate, where the time goes, and the Q10 cache;
- 8 Dev-suite vetting (vetted RMS table with legacy / A / gn10 / gn0, and a
  per-family summary of all 38 WaveCalib files plus tilts);
- 9 Re-profiling (Fig. 3, five-variant table, Kast, `--ncpu 4`, A+B+C
  totals with caveats);
- 10 Known limitation: MSC03 slit 11 (Fig. 4 = `msc03_slit11_judge.png`,
  slit 9, the Q11 decision);
- 11 Switches, options and risks;
- appendices: files changed, tests, scripts and figure regeneration.

**Scripts** (`pypeitdev/speed_up/scripts/arcfit/`, each with a run header):
- `report_fig_saturated.py` (`--list` prints the candidates);
- `report_fig_negsigma.py` (`--list` prints the statistics);
- `report_fig_profile.py`.

**Figures** (`Reports/figures/arcfit/`, PNGs git-ignored): `sat_examples.png`,
`negsigma_example.png`, `profile_deimos.png`.  The dataviz skill was loaded
and its palette used (blue for legacy, orange for B, ink points, grey
context).

**Examples chosen** (600ZD, legacy dev-suite WaveCalib `wv_fits[i].spec`,
pipeline fwhm ≈ 7.3 px, 11-px window):

| line | raw peak | legacy c / σ | B c / σ |
|---|---:|---|---|
| MSC04 slit 4, pix 6573 (edge) | 40 219 | 6570.46 / 3.03 | 6410.24 / 153.1 |
| MSC03 slit 11, pix 5407 (edge) | 39 129 | 5409.97 / 2.59 | 5478.88 / 66.5 |
| MSC03 slit 14, pix 5895 (flat top) | 39 538 | 5893.59 / 5.38 | 5819.00 / 176.1 |
| Paranal pix 6479 | — | 6477.605 / −2.166 | 6477.618 / +2.436 |
| Paranal pix 16750 | — | 16750.179 / −0.557 | 16750.179 / +0.557 |

A equals legacy on all of them.

**Numbers computed fresh** (pypeit14b, read-only, in-process toggles of
`USE_VECTORIZED_ARCFIT` and `ARCFIT_MATCH_CURVEFIT`):
- **600ZD stored `arc_spectra`, fwhm 4, 92 spectra:** legacy 7 887, A 7 887,
  B 7 838 accepted (Q7's 51 reproduced).  Of the 50 lost lines with peaks
  above 30k, all have an adjacent-pixel jump > 50% of the peak (median 96%),
  and none is in a final wavelength fit;
- **pipeline inputs, 86 spectra:** legacy 10 132, A 10 132, B 10 093.  46 are
  lost: 45 with peaks above 30k (39 edges, 6 flat tops) and 1 faint.  None is
  in a final fit (nearest `pixel_fit` ≥ 7.2 px, median 26 px);
- **2D `Arc_A_0_MSC04.fits`, slit 4:** ~39 900 counts across the slit over
  spectral pixels ~6505–6574, with cores at 79 503 (the frame maximum),
  dropping to ~1 250 at 6576;
- **Paranal sky:** legacy 3 748, A 3 748, B 3 766.  56 negative-σ fits, 49
  of which would pass the other cuts; **B keeps 38** of the 49 and A keeps
  none.  37 of the 38 have σ between 0.25 and 0.66 px (sub-resolution).
  B-vs-legacy |Δc| over the 38: median 0.031 px, max 3.4 px;
- **the per-family summary of `arcfit_metrics*.md`** (the gn0 extremes,
  e.g. 104 px on 1200G_M_5500 and 10 px on Kast 600_5000_d46; A tilts median
  ≤ 1.3e-7 px, max 0.005 px).

**Inconsistencies with the earlier logs and the brief:**
1. **What the "saturated lines" are.**  They are mostly *edges* of extended
   saturated plateaus (likely charge bleeding), not saturated Gaussian lines.
   The legacy centroid sits 2–4 px inside the edge, so it is not a line
   wavelength.  The brief's "centroid is nevertheless usable" holds only in
   the sense of a reproducible pattern anchor.  The report says so (§5.1,
   §6); see Q12.
2. **Negative σ.**  Q3 / the brief expected the new fit to keep these lines
   with "the same |σ|".  That is true only for option B, which keeps 38 of
   49.  Most are sub-resolution spikes, and only some have exactly the same
   |σ| (e.g. pixel 6479 differs by 12%).  Under the shipped A none is kept,
   consistent with `test_detect_lines_matches_curve_fit`.
3. **`arcfit_lost_lines.py` / `arcfit_load.py` read
   `REDUX_OUT/keck_deimos/600ZD_M_6500`,** which now holds the products of
   the last profile run.  The new scripts read `REDUX_OUT_C/legacy` instead.

**Not done:**
- the report is longer than the 2 500–4 000-word target, mostly because of
  the tables;
- the cause of the plateaus (bleeding) and the slit-9 suspicion were not
  verified further;
- which hand-off rule catches Paranal pixel 6479 under A was inferred, not
  instrumented.

Q12 added (default: leave the release note unchanged).

### 2026-10-28 (Task 8 — slide deck)

**Deck:** `pypeitdev/speed_up/Slides/Speed_Up_Arcfit_Slide_Deck.pptx`, 18
slides, 16:9, built with python-pptx by
`pypeitdev/speed_up/scripts/arcfit/slide_deck_build.py` (re-run it to
rebuild; python-pptx is not in pypeit14b, so it was installed with
`pip install --target <scratchpad>/pylib` and used via `PYTHONPATH`, leaving
the env untouched).  Each content slide has a one-sentence summary in a
highlighted band under the title (same position and style on every slide);
speaker notes carry the secondary numbers.

**Slides and number sources** (report = `Reports/Speed_Up_Arcfit_Report.md`):
1. Title (workstream C, PR C, `speed_up_arcfit` on `speed_up_B`/#2209, 2026-10-28).
2. What was replaced, and why: 1.11 M / 840 s / 93 M, 332 s; 12 393.8 s; 1 114 679 / 846 s (report §1).
3. The new fit, four-step cascade (report §2.1–2.4).
4. Shipped default A and option B: the three hand-off rules, `fast_line_fit`, 13.3× fit speed-up on 92 arcs (report §2.4, §2.6, §3).
5. Fidelity: GN 0/3/10 table, 0/0 lines under A over 370 spectra/33 354 lines, < 1e-3 px, Paranal p99 0.87 → 0.33 px (report §3).
6. Line-count changes under B: negative σ 56/49/38, saturated 51 (129 at GN 0), spikes +83; +83/−56 (report §4).
7. "Saturated lines" are plateau edges: 46 = 39 edges + 6 flat tops + 1 faint, none in a final fit (report §5.1; figure).
8. Negative σ (report §5.2; figure).
9. Why A ships (Q8): ~30 px MSC01 slit 2, RMS 0.588 → 0.617, 10 of 38 files, 830G_L_8100 0.051 → 0.27, 1200G_M_7750 0.42 → 0.13, ~13 s (report §4).
10. Discussion: saturated features buy identifications, incl. the future plateau model (report §6).
11. Fallback rate and the archive-sky cache (Q10): 0.05%, ~5%, 432 of 517, before/after cache table, 799 evaluations (report §7).
12. Dev-suite vetted RMS, legacy/A/gn10/gn0, 9 rows (report §8 table).
13. WaveCalib by setup family, condensed (report §8 family table; Tilts in notes).
14. Re-profiling serial DEIMOS 600ZD (report §9 table / `speed_up_results.md` "After workstream C"; figure).
15. A+B+C totals: −23.7% (12 394 → 9 462 s), −9.2% (10 420 → 9 462 s), −4.3% at `--ncpu 4` (3 400 → 3 255 s, legacy vs A + cache, from `speed_up_results.md`; −4.0% vs B's 3 391.2 s in the notes), Kast blue −27% (121 → 88 s); caveats (report §9).
16. Known limitation, MSC03 slit 11 (report §10, Q11; figure).
17. Switches, options and remaining risks (report §11).
18. What ships and what remains before merge: PR B merge, retarget to `develop`, one full `./pypeit_test all` (Task 6 pre-merge notes).

**Figures** (slide variants, drawn at their placed size so 20 pt in
matplotlib is 20 pt on the slide; all text ≥ 20 pt), PNGs in
`pypeitdev/speed_up/Slides/figures/`, scripts in `pypeitdev/speed_up/scripts/arcfit/`:
- `slide_fig_style.py` (shared style);
- `slide_fig_saturated.py` → `slide_sat_examples.png` (re-uses `report_fig_saturated.py`'s data functions; same three examples);
- `slide_fig_negsigma.py` → `slide_negsigma_example.png` (re-uses `report_fig_negsigma.run()`);
- `slide_fig_profile.py` → `slide_profile_deimos.png` (numbers hard-coded from `speed_up_results.md`, as in the report script);
- `slide_fig_msc03.py` → `slide_msc03_slit11.png` (same checks as `arcfit_msc03_judge.py`; re-run gives 10/12 vs 2/12 within 0.5 px, medians 0.14 / 7.24 px, matching the report).
The report PNGs were not reused directly because their text is ~9–10 pt at slide width.

**Font check:** the build script reopens the saved deck with python-pptx and
asserts every non-empty run has an explicit size ≥ 20 pt: 348 runs, minimum
20 pt, 0 runs without a size.  The skill's `validate.py` passes.

**Render QA:** LibreOffice → PDF → JPEG, every slide inspected; fixed a
wrapped stat label (slide 2), overflowing step cards (slide 3) and stat
cards (slide 11), a clipped Gaussian peak and an overflowing panel title in
the figures, a legend collision in the profile figure, numbers splitting
across lines (non-breaking spaces in digit groups), and two-line footers on
slides 14/16.  Final render clean.  LibreOffice renders Calibri with its
metric-compatible substitute, so the fit should carry over to PowerPoint.

**Not done / notes:** no new chart beyond the slide variants of existing
figures.  The report's "19× faster" for B (whole-run `fit_arcspec`, 851 vs
44 s) and the micro-benchmark's 13.3× are both correct; the deck quotes
13.3× with its context.  No new questions.

### 2026-11-02 (Task 9 — three additional figures and sections 5.3–5.5 in the report)

Session note: this run used Fable 5.1, not Opus 5.5 as the prompt asks; the
work was done directly, not delegated.  The PypeIt checkout had to be switched
to `speed_up_arcfit` first (it was on `etc-fixes`).

**Figures** (PNGs in `Reports/figures/arcfit/`, git-ignored; scripts in
`scripts/arcfit/`, run with `pypeit14b` and `PYPEIT_DEV` set):
- `report_fig_arc1dfit.py 830g` → `arc1dfit_830g.png` (**Figure 3**) and
  `report_fig_arc1dfit.py msc01s2` → `arc1dfit_msc01s2.png` (**Figure 4**).
  Rows 1–2 re-draw PypeIt's `Arc_1dfit` panels (spectrum + IDs, fit,
  residuals) from the stored legacy and `REDUX_OUT_C/gn10` WaveCalib files,
  with the identifications unique to each variant in orange.  Row 3 re-runs
  `detect_lines` on the stored arc under A and B (re-using
  `report_fig_saturated.run_slit`) and plots the B − legacy solution in
  pixels.  For `msc01s2` the left row-3 panel is the fit window of the one
  line whose centre differs.
- `report_fig_sigma.py` → `sigma_vs_wave.png` (**Figure 5**): fitted σ
  against wavelength for Kast blue 600/4310, Kast red 600/7500, LRIS blue
  multi_300 DET01, DEIMOS 600ZD MSC01 (16 slits), 830G_L_8100 and
  1200G_M_7750 MSC03 (34 slits), with the B-only lines in orange and the
  A-only lines as blue circles; reference lines for the expected σ, the
  width cut and A's hand-off threshold.  `--list` prints every A/B-only line.
- The previous Figures 3 and 4 (profile, MSC03 slit 11) are now 6 and 7;
  Appendix C's table and the §4 bullets point to the new sections.

**What the figures showed** (all in the report; the numbers were checked
against the WaveCalib products):
- **830G_L_8100 (§5.3).**  B's detected-line list has five extra
  sub-resolution spikes (σ 0.43–0.55 px, 140–1 300 counts; A hands them to
  `curve_fit`, which fails).  `full_template` assigns wavelengths to all
  five; the final fit rejects three but keeps Kr I 7856.98 at pixel 3526.65
  (−1.29 px) and Ar I 8016.99 at 3865.69 (−1.42 px, a duplicate of the real
  line 1.7 px away).  The larger RMS loosens the rejection and re-admits three
  lines legacy had rejected (8105.92, 8282.39, 8649.42 Å).  69 → 74 lines,
  RMS 0.051 → 0.270; the solution itself moves ≤ 0.23 px.
- **600ZD MSC01 slit 2 (§5.4).**  The blue-end `tcent` lists are identical.
  The only `detect_lines` difference is the 38 390-count plateau edge at
  pixel 7088 (A: c 7085.78, σ 3.48; B: c 7082.62, σ 6.06; the dev-suite B
  run drops it, its centre being 5.4 px from the peak at the 0.75·fwhm
  limit).  That one red-end feature flips the blue end: legacy puts
  Hg I 4047.71 and 4359.56 Å on the two brightest blue peaks (614.9 and
  1127.4, 8 700 counts); B leaves the bright peak unidentified and puts
  Hg I 4359.56 on a 180-count line 28.7 px to the red.  Legacy identifies
  14 lines below pixel 2400, B 3 (two with wrong wavelengths); the solution
  differs by −99 px at pixel 0, −33.7 at 1000, −7.5 at 2000, and the 67
  shared red lines agree within 1.6 px.  Legacy is the correct branch.  This
  is the Q8 "anchor" mechanism made concrete.
- **σ across setups (§5.5).**  Kast and LRIS: A and B accept identical lines.
  All differences are DEIMOS, in the two known populations: spikes at
  σ ≈ 0.5 px (830G: 5; 1200G_M_7750: 63, nine wavelengths recurring in 4–7 of
  34 slits, so lamp features, not defects) and plateau edges (600ZD: 6 A-only,
  B's σ ≈ 8.6 px).  1200G_M_7750 also has 4 A-only lines where `curve_fit`
  itself gives σ = 0.11–0.20 px.  Grey points below the hand-off line are
  lines `curve_fit` fits narrow and all three variants accept.

**Not done:** slides untouched (per the prompt).  Task 10 (extra tests /
coverage) is next.  No new questions; Q12 is still unanswered.

**For you to commit:** `pypeitdev/speed_up/Reports/Speed_Up_Arcfit_Report.md`,
`pypeitdev/speed_up/scripts/arcfit/report_fig_arc1dfit.py`,
`pypeitdev/speed_up/scripts/arcfit/report_fig_sigma.py`, and this file.

### 2026-11-02 (Task 10 — reject on sigma: measurement and Q&A)

Session note: Fable 5.1 again, not Opus 5.5.

**Code check.**  The only width constraints in PypeIt are `detect_lines`'
`twid > 0` and `twid < max_frac_fwhm × fwhm/2.35` (3 by default; 2 in
`tilts_find_lines` and `arc_lines_from_spec`; 10 in `findobj_skymask`).  No
lower bound exists apart from PR C's rule 3, which is a hand-off, not a cut.
`get_xcorr_arc` ignores the fitted width (uses `fwhm/2.35` for every line).

**Measurement** (`scripts/arcfit/arcfit_sigma_floor.py` →
`REDUX_OUT_C/arcfit_sigma_floor.npz`; `arcfit_sigma_floor_summary.py`;
~10 min).  All 370 spectra of the 38 legacy WaveCalib files, A and B fits,
lines matched to the stored `pixel_fit` to know which enter the final fits.
Candidate floors: absolute 0.85 px, 0.5 × fwhm_par/2.355, rule 3 as a cut,
and 0.4/0.5/0.6 × the per-spectrum median σ.  Results are tabulated in the
new Q&A section "Reject on sigma".  Headline: the absolute floor deletes 82
Kast red final-fit lines (measured FWHM 1.7–2.5 px there); rule 3 as a cut
deletes 63 (two Kast red setups run with `fwhm_fromlines = False`,
`fwhm = 4`); the self-calibrated 0.5 × median floor removes all 83 spikes and
only 6 final-fit lines, all DEIMOS.  Legacy already keeps 456 features of the
same width as the spikes (73 in final fits), so a floor is a behaviour change
relative to legacy too.

**Correction to Task 9.**  `report_fig_sigma.py` (and the new script) now use
the fwhm the pipeline used — the measured value, or the `fwhm` parameter when
`fwhm_fromlines = False` — via the new helper
`scripts/arcfit/arcfit_pipeline_fwhm.py` (parses the setup's `.par`).  Only
Kast red 600_7500_d57 and 1200_5000_d57 are affected.  Figure 5's Kast red
panel was regenerated (79 lines, fwhm 4.0; its real lines at σ ≈ 0.9 px sit
below A's hand-off line and are all fit by `curve_fit` under A), and report
§5.5 was reworded accordingly.  No other figure or number changed.

**Questions posed:** Q13 (which floor; default: 0.5 × per-spectrum median σ,
as a `detect_lines` cut), Q14 (B + floor vs A − rule 3 + floor; default: the
latter, because the 600ZD flips come from the plateau edges, not the spikes),
Q15 (in PR C or a follow-up; default: follow-up PR).

**For you to commit:** `claude_prompts/speed_up/C.md`,
`pypeitdev/speed_up/Reports/Speed_Up_Arcfit_Report.md`,
`pypeitdev/speed_up/scripts/arcfit/{arcfit_sigma_floor.py,arcfit_sigma_floor_summary.py,arcfit_pipeline_fwhm.py,report_fig_sigma.py}`.

### 2026-11-03 (Task 11 — rule implemented: B is the default, σ floor in detect_lines; new vet tests; dev suite vetted)

Model: Opus 5.5.  Decisions applied: Q13 (σ < 0.5 × median σ rejected),
Q14 (B without hand-off), Q15 (in this PR; A kept selectable; B default).

**Code (PypeIt, uncommitted on `speed_up_arcfit`):**
- `pypeit/core/arc.py`: `ARCFIT_MATCH_CURVEFIT = False`; new
  `ARCFIT_MIN_FRAC_MED_WIDTH = 0.5` and `ARCFIT_MIN_NLINES_MED_WIDTH = 5`;
  `detect_lines(..., min_frac_med_width=None)` (None → 0.5 under B, no floor
  under A or the kill switch, so A still reproduces legacy line lists; 0
  disables; skipped below 5 lines).  Docstrings updated.
- Floor disabled (`min_frac_med_width=0.`) for the non-arc callers:
  `trace.py` (edge peaks), `findobj_skymask.py` (object peaks), `flexure.py`
  (slitmask x-corr peak), `wvutils.xcorr_shift` (x-corr peak).  Flexure's
  sky cross-correlation uses all peaks' amplitudes, so it is unaffected.
- `[calibrations][wavelengths] fast_line_fit`: default **True**, description
  rewritten; now also applied in `BuildWaveTilts.run` (body moved to `_run`),
  so `False` gives A for both wavelengths and tilts.
- Tests: `pypeit/tests/test_arc.py` updated and extended (17 tests; full suite
  **934 passed**).  `doc/pypeit_par.rst` regenerated; release notes
  (`doc/releases/2.1.0dev.rst`) rewritten for the new default, the floor, the
  tests and the vet tests.

**Dev suite:**
- New `vet_tests/test_arcfit.py`: `test_arcfit_width_floor` (every final-fit
  line re-measured on the stored arc must have σ ≥ 0.8 × the floor) and
  `test_arcfit_deimos_830g_l_8100` (RMS < 0.1, ≥ 65 lines, no duplicate ID).
  Checked to discriminate: legacy fails the first (2 lines), B-without-floor
  fails both; the new default passes both.  A general duplicate-ID test was
  dropped because legacy 600ZD MSC01 already has duplicate IDs.
- `scripts/arcfit/arcfit_floor_vet.sh` → `REDUX_OUT_C/Bfloor` (service
  `pypeit-arcfit-floor`, 08:37–11:16): **35/35 reduced; vet 10 passed,
  13 failed = the usual missing-product failures**; new tests pass.
- `variant_hook/sitecustomize.py`: variants A/B now also neutralise
  `arc.arcfit_options`, otherwise the new `fast_line_fit` default would
  override them in wavecal/tilts.

**Results** (`REDUX_OUT_C/arcfit_metrics_Bfloor.md`; report §12): final-fit
lines 21 702 → 21 644.  Kast and LRIS blue unchanged (RMS within 2e-4,
|Δλ| ≤ 5e-4 px).  DEIMOS: 830G_L_8100 0.051 → **0.034**; 830G_LVM_8400
median 0.141 → 0.078; 1200G_M_7750 max 0.42 → 0.11; 600ZD flips as B (by
design).  **New difference vs B:** 1200G_M_5500 slits 2 and 11 change
identification at one end (~19 px) with lower RMS; a dispersion check
against the unchanged slits is inconclusive.  Tilts: 1200G_M_5500 slit 0
differs by up to 62 px at the extrapolated spectral end; the floor removed
one of 22 tilt lines, the new fit has lower RMS and no inversion rejections
(legacy 12 417), and equals gn0 to 0.01 px.

**Floor side effects noted:** `paranal_sky.fits` loses 437/3 766 lines
(broad σ distribution in a 0.05 Å/pix spectrum; only `test_detect_lines`
and the archive FWHM use it); archive-sky FWHM unchanged for Paranal and
Kast, 6.23 → 6.87 px for `sky_LRISb_600.fits` (18 marginal lines).

**Report:** `Speed_Up_Arcfit_Report.md` has an update banner and a new §12.
§0–§11 still describe A as "shipped"; the banner says so.  The slides are
not updated.

**For you to commit:** PypeIt — `pypeit/core/{arc,trace,findobj_skymask,flexure}.py`,
`pypeit/core/wavecal/wvutils.py`, `pypeit/wavetilts.py`,
`pypeit/par/pypeitpar.py`, `pypeit/tests/test_arc.py`, `doc/pypeit_par.rst`,
`doc/releases/2.1.0dev.rst`.  Dev suite — `vet_tests/test_arcfit.py`,
`pypeitdev/speed_up/scripts/arcfit/{arcfit_floor_vet.sh,variant_hook/sitecustomize.py}`,
the report and this file.  `REDUX_OUT_C/` now holds ~26 GB more (`Bfloor/`).

### 2026-11-04/05 ("PR" task 1 — full dev suite develop vs develop + PR C; in progress; the PR C run was killed by systemd-oomd)

Model: Opus 5.5.  The run is in progress; this is an interim record.

**Set-up.**  PR B (#2209) was merged into `develop` on 2026-11-03, and
`origin/develop` (90c41e1a9) had 50 commits that `speed_up_arcfit` lacked.
To isolate PR C, two git worktrees in `/mnt/tank/Astronomy/PypeIt/worktrees`:
`develop` (origin/develop, detached) and `arcfit` (origin/develop +
`git merge --squash --no-commit speed_up_arcfit`; the only conflict was the
generated `doc/pypeit_par.rst`; the squash touches exactly PR C's files).
No commit was made, and your branch is untouched.  The pypeit14b editable
install points at the main checkout, so each run selects its worktree with
`PYTHONPATH` (verified from a neutral cwd; `resources.files('pypeit')` puts
the unit tests in the worktree too).  Ignored build files (`version.py`,
`pkg/version.py`, a telluric grid, the unused cp313 bspline `.so`) were
copied in, so both report the main checkout's version string.

**develop: 332/334 reduction/afterburn tests passed** (12:57 → 05:46, ~15.5 h
of reductions + 1 h 9 m of vet tests at `-t 4`, `MemoryMax=200G`).  Failures:
`gemini_gnirs_echelle/32_SB_SXD` `pypeit_coadd_2dspec` ("Object with
user_obj_id 659 does not exist in file 3 for order 8") and its `pypeit_tellfit`.
Unit tests 950 passed; dev-suite unit tests 168 passed, 1 failed (ginga
timeout, headless).  Vet: 109 passed, 6 failed (`test_arcfit_width_floor`
— by design on develop; 4 × `test_specutils` "Output file does not exist";
`test_keck_hires` RMS), 3 xpassed.

**develop + PR C** (05:46 →): unit tests 967 passed, dev-suite unit tests the
same 1 failure; reductions identical in outcome to develop up to 304/334 (the
same two GNIRS failures) when, **at 21:38, systemd-oomd killed the service**:
the unit had reached its 200 G cap ("Current Memory Usage: 199.9G", memory
pressure avg60 60%), and oomd also killed Chrome, Cursor, Slack, Spotify and
terminal scopes — the apparent "crash".  The machine did not reboot.  Per-test
peaks on develop are ≤ 9 GB, so the cap was reached by four concurrent tests
plus page cache; which in-flight test (KOSMOS HeNeAr, LDSS3 VPH-RED_mos, UVES
564, MMIRS H3000_H) ballooned is not known.  **Lesson: I should have used the
documented safe recipe (`-t 1`, `MemoryMax=80G`) for a full suite.**

**Resume (2026-11-05 10:50):** the 23 unfinished setups' partial outputs were
removed and `scripts/arcfit/arcfit_pr_resume.sh` (service
`pypeit-arcfit-pr-resume`, `-t 1`, `MemoryMax=80G`) re-runs their reduce /
afterburn / ql tests (~8.7 h), then the vet tests, then the controls:
`develop2` (develop again) and `arcfitA` (PR C with option A forced via the
variant hook) for GMOS GN_E2V_MULTI_R400_600, GS_HAM_MULTI_R400_700 and MOSFIRE
J_multi.

**Interim findings** (partial comparison, `scripts/arcfit/arcfit_pr_metrics.py`):
- the first pass paired slits by index; GMOS GN_E2V_MULTI traces 20 slits on
  develop and 21 with PR C (and GS_HAM_MULTI 3 slits at different positions),
  so pairing must be by spat_id (fixed; paired by spat_id, GMOS slit 7 is
  unchanged to 0.01 px).  The GMOS slit-edge difference is what the controls
  will explain (noise, or PR C's B fit reaching `trace.py`'s peak fits);
- MOSFIRE J_multi (OH sky lines, many flat-topped) has the same slits but
  solutions that move by tens to hundreds of px on most slits;
- DEIMOS shows the expected changes; HIRES, X-Shooter, Binospec, FIRE, APF
  move by < ~4 px on a few orders.

### 2026-11-05/14 ("PR" task 1 — resume finished; `full_template` reshuffle traced (Q16); Q16 → Bxa implemented; full suite re-run)

**Resume run (Nov 5).**  All 29 tests in the 23 setups passed (`arcfit/report_resume.txt`).
The vet tests reached about 10% (`test_arcfit.py` passed) before the
service was killed in the second crash.  The controls never started.

**Interim comparison of develop vs B** (`pr_metrics.csv`, slits paired by
spat_id or order):
- Of 2 547 slits, 60 in 29 setups move by more than 1 px.  Their RMS
  improves for 26 and worsens for 25.
- Real regressions: KOSMOS C_2 slit 1, FOCAS 300B slit 1, GMOS
  GS_HAM_MULTI slits 18 and 37.
- Gains: DEIMOS 1200G slit 3, 900ZD slit 9, GN_HAM_B480 slit 0, 600ZD
  MSC02 slit 20.
- Per-slit figures are in `Reports/figures/pr_compare/slit_*.png`.

**Cause** (scratch harness `scratchpad/ftall.py`, which re-runs
`full_template` on stored arc spectra; variant A reproduces develop exactly):
- Forcing A inside `wvutils.get_xcorr_arc` alone restores develop on
  KOSMOS.
- Under A, lines whose `curve_fit` fails return −999 and are left out of
  the synthetic cross-correlation arc.  B returns centroids for 5–11 more
  lines per call, which reshuffles `full_template`'s shift and stretch.
- I tested the Bconv, Bgood and Bxa variants on 13 setups (Q16).  Bxa
  matched develop on every regression and kept the 830G gains.

**Q16 answered: (c) Bxa.**  Implemented in `speed_up_arcfit`, uncommitted:
- `wvutils.get_xcorr_arc` now runs `detect_lines` inside
  `arc.arcfit_options(match_curvefit=True)`, with a docstring note.
- `ARCFIT_MATCH_CURVEFIT` docstring updated.
- New test `test_get_xcorr_arc_uses_legacy_fit`.  On the Paranal sky, A and
  B disagree on which fits fail, but the synthetic arc is identical under
  both and the option is restored afterwards.  `test_arc.py`: 18 passed.
- Release notes: Under-the-hood and tests bullets updated.

The same patch is applied to the `worktrees/arcfit` worktree, which keeps the
develop base 90c41e1a9 so the existing develop run stays the reference.

**Full suite re-run (Nov 14 14:46).**
- Script `scripts/arcfit/arcfit_pr_bxa.sh`, service
  `pypeit-arcfit-pr-bxa`, safe recipe (`-t 1`, `MemoryMax=80G`).
- Runs `pypeit_test all` (which includes the vet tests) into
  `REDUX_OUT_PR/arcfitBxa`, then the develop2 and arcfitA controls.
- The develop run's summed test time is 60 h, so expect 1.5–2 days.
- The B run stays in `REDUX_OUT_PR/arcfit` for the report.

### 2026-11-14 (Task 12 — OOM, stopped at your request; "PR" task 1 — Bxa full suite relaunched after the reboot)

Model: Opus 5.5.

**OOM (Task 12, cut short).**  The systemd-oomd journal attributes the three events as follows:
- **Nov 4:** the `-t 4` service sat at its own 200 G cap, which created the pressure.
- **Nov 5:** the in-flight test was the vet test `test_datacube.py::test_coadd_datacube`.
- **Nov 14:** Cursor's scope was at 74 G and 78% pressure; PypeIt was at 5.4 G.

Per-test peak memory is unchanged between develop and PR C (ratios 0.8–1.15).
The datacube code is untouched by PRs A, B and C.

Run in isolation on plain develop, `test_coadd_datacube` reaches **≥ 50 GB**
inside `datacube.subpixellate` (I stopped it there).  The final cube is
(4751, 2489, 24), and its 2489-spaxel axis spans about 850″, roughly 40× the
KCWI slice length.  That is a possible develop issue, unrelated to this PR.
**Conclusion: PypeIt's speed-up work is not the cause.**

**Relaunch (16:47, after the reboot).**
- The reboot leaves oomd off for the user session (`90-no-oomd.conf`) and
  `zfs_arc_max` set to 128 G.
- The partial `REDUX_OUT_PR/arcfitBxa` was removed.  It came from the run
  killed on Nov 14 at 15:14, which got as far as DEIMOS 600ZD calibrations.
- `arcfit_pr_bxa.sh` was restarted unchanged, as service `pypeit-arcfit-pr-bxa`
  at `-t 1`.
- **`MemoryMax` is 150 G instead of 80 G**, because `test_coadd_datacube`
  needs at least 50 GB (develop's reference run had a 200 G cap).
- Expect 1.5–2 days, then the develop2/arcfitA controls.  Then I will write
  `Speed_Up_Arcfit_DevSuite_Comparison.md`.

### 2026-11-16/17 ("PR" task 1 — Bxa full suite finished; metrics; Q17)

Model: Opus 5.5.

**Run.**
- `pypeit-arcfit-pr-bxa` ran 16:47 Nov 14 → 21:41 Nov 16 at `-t 1` with
  `MemoryMax=150G`.
- It finished with no OOM kills and memory pressure at 0.  The cgroup sat
  at the cap from about 13:00 Nov 16, almost all of it page cache
  (anon ≤ 7 GB).
- `test_coadd_datacube` passed.
- The controls finished at 23:30 (develop2 at 22:38, arcfitA at 23:30).

**Metrics.**  `arcfit_pr_metrics.py` was run for three pairs, with output in
`REDUX_OUT_PR/cmp_{bxa,dev2,A}/`:
- develop vs arcfitBxa;
- develop vs develop2;
- develop vs arcfitA.

The results and the new regressions are in Q&A ("Bxa full-suite results")
and **Q17**.

The GNIRS order-8 cause of `test_load_spec1d` was checked directly in the
spec1d files: under Bxa, order 8 spans 8 433–9 464 Å with 14 non-monotonic
pixels; develop spans 8 239–9 463 Å and is monotonic.

**Waiting on Q17** before I write `Speed_Up_Arcfit_DevSuite_Comparison.md`.

### 2026-11-18 ("PR" task 2 — Q17 (b): four regressions traced; comparison report written; Q18)

Model: Opus 5.5.

**Traces.**  The harnesses are in `pypeitdev/speed_up/scripts/arcfit/q17/`
and their outputs in `REDUX_OUT_PR/q17/`.  The scratch `ftall.py` from Q16
was lost in the reboot and was rebuilt as `ft.py` (one slit) and
`ftall.py` (all slits).  Both reproduce the pipeline's `full_template`
results exactly.
- `mdm*.py`, `mos.py`, `tmm_pos.py`: the DEIMOS/MOSFIRE edge tracing, and the
  position-based test (passes on both branches).
- `gn6.py`: re-runs `BuildWaveTilts` on order 8 with chosen fit, FWHM and
  `spec_order`.  `gn6_scan.txt` holds the FWHM scan.
- `gn7.py`: `map_fwhm` under A and B; it reproduces 3.730 and 4.162 px.
- `ft.py` and `ftall.py`, with `FIXTPL=1` for the one-copy template;
  `capcorr.py` and `evcorr.py` for the tied correlation peaks.
- `guard.py`: counts the slits an RMS + monotonicity check on
  `full_template` would flag.

**Report.**
- `Reports/Speed_Up_Arcfit_DevSuite_Comparison.md`: metrics, solutions,
  line measurements and line fits; a table of the 37 slits that move by
  ≥ 1 px; and §5 with the four traces, each with a figure of the problem
  and the proposed fix.
- Figures:
  - `figures/pr_compare_bxa/`: 6 figures, from `arcfit_pr_figs.py` (titles
    wrapped);
  - `figures/q17/`: 5 figures, from the new `arcfit_q17_figs.py`.

**Findings beyond Q17.**
- Multislit `full_template` applies no RMS threshold.  `wavecalib.py:793`
  applies it only in the echelle redo path.
- GMOS GS_HAM_B480_550 MSC01 slit 0 now gets a 5-line junk fit, where
  develop had none.
- FIRE echelle orders 1, 2 and 6 lose 28–47% coverage although their
  solutions move by < 0.6 px.

No PypeIt code was changed.  **Waiting on Q18.**

### 2026-11-18 ("PR" task 3 — Q18 (a): fixes applied and verified)

Model: Opus 5.5.

**PypeIt (`speed_up_arcfit`, uncommitted; copied to `worktrees/arcfit`):**
- `pypeit/data/arc_lines/reid_arxiv/mmt_mmirs_{J_zJ,HK_zJ,K3000_Kspec}.fits`
  truncated to the first of their three identical copies (2040, 998 and 2040
  rows; headers kept, wavelengths monotonic).  The `.json` siblings are
  untouched.
- `pypeit/spectrographs/gemini_gnirs.py` (echelle, 32/mm):
  `tilts spec_order = [2, 4, 4, 4, 4, 4]`.
- `doc/releases/2.1.0dev.rst`: two Instrument-specific bullets.

**Dev suite (`dev_speed_up_C`, uncommitted):**
- `unit_tests/test_maskdesign_matching.py`: `test_add_missing_slits` finds
  the traces by position via a new `_trace_at` helper.
- `vet_tests/test_wavelengths.py`: `test_gmos` R150_869 tolerance 0.25 → 0.30.

**Verification** (`scripts/arcfit/arcfit_q18_fix.sh`, service
`pypeit-arcfit-q18`, 13:10–15:03):
- 6 MMIRS setups + GNIRS 32_SB_SXD re-reduced into
  `REDUX_OUT_PR/arcfitBxaFix`: 10/12 pass; the GNIRS `coadd_2dspec` failure and
  `tellfit` skip are develop's too.
- MMIRS nep_as1_MOS slit 18: RMS 0.114 px, 110 lines, within 0.08 Å of
  develop; the other 27 slits are unchanged from the unfixed run.
- GNIRS order 8 monotonic, 8 233–9 466 Å.
- Vet tests on `REDUX_OUT_PR/bxafix_merged`: 107 passed / 7 failed.  Five are
  develop's own failures.  `test_spat_flexure_science` fails because the
  earlier vet pass's Kast red `redoslit` test had overwritten the linked
  Kast red 600_5000_d46 spec2d files (no setup this test reads was re-run);
  `test_show_2dspec` is a ginga start-up timeout.
- `test_maskdesign_matching.py`: 3 passed.  PypeIt unit tests
  (`-k "spectrograph or gnirs or template or wavecal or arc"`): 58 passed.
- Report: new §7 in `Speed_Up_Arcfit_DevSuite_Comparison.md`.

No new questions.  Nothing is committed.

### 2026-11-18 ("PR" task 4 — main report brought up to date)

Model: Opus 5.5.

`pypeitdev/speed_up/Reports/Speed_Up_Arcfit_Report.md` (pre-edit copy in the
session scratchpad only):
- **Header:** dated 2026-11-18; dev-suite branch `dev_speed_up_C`; a reading
  guide: §0 is PR C as submitted, §1–§11 are the 2026-10-26 report (A then the
  default), §12–§15 are the later changes.
- **§0 rewritten:** B with the median-width floor is the default; A is used
  only via `fast_line_fit = False`, with the one internal exception of
  `get_xcorr_arc` (Bxa); speed now quoted for B + cache (9 495 s, −8.9%;
  A + cache 9 462 s, same within noise), with a note that the profiles predate
  §12–§13; the dev-suite comparison headline; the Q17 regressions and Q18
  fixes; the `full_template` safeguard as the known limitation.
- **§2.4, §2.6:** defaults updated (`ARCFIT_MATCH_CURVEFIT = False`,
  `fast_line_fit = True`, floor constants, `fast_line_fit` applied to the
  tilts too, `get_xcorr_arc`'s own `arcfit_options`).
- **§4** retitled "...why A shipped first", with a "superseded" note; **§6**
  item 4, **§11** switches and risk 1, **§12.5** first bullet amended.
- **New §13** (Q16, Bxa: problem, cause, the 13-setup table, code),
  **§14** (summary of `Speed_Up_Arcfit_DevSuite_Comparison.md` with links to
  its Summary, §1–§5 and the four traces), **§15** (Q18 fixes and their
  verification; the follow-ups).
- **Appendix A** (adds `wavetilts.py`, `wvutils.py`, `trace.py`,
  `findobj_skymask.py`, the GNIRS and MMIRS changes, the dev-suite tests),
  **B** (`pytest pypeit/tests` re-run on `fbbfa2c07`: **935 passed**; the new
  tests), **C** (the comparison scripts).
- All internal links and the links into the companion report were checked
  against the headings.

No new questions.

### 2026-11-18 ("PR" task 5 — speed query answered; Q19)

Model: Opus 5.5.

- Re-read the Oct 26 serial DEIMOS 600ZD profiles (`legacy`, `A`, `B`,
  `A_cache`, `B_cache`) with `pstats`: `detect_lines` time by caller, and
  the cumulative times of the main pipeline steps.
- Answer written in Q&A → Speed: the legacy fit was 8.2% of the run (851 of
  10 420 s), 801 s of that in flexure's repeated `measure_fwhm` of the
  Paranal sky; B and the cache remove the same time, so the credit depends
  on the order (B alone −8.3%, then the cache −0.6%); line fitting is now
  44 s (0.5%); the remaining time is B-spline fitting (flats, sky,
  extraction), tilt tracing and `full_template`'s `differential_evolution`.
- **Q19** asked: reword report §0's attribution; whether to plan a follow-up
  speed-up workstream.  No code or report changed.  **Waiting on Q19.**

### 2026-11-24 ("Revert to CurveFit?" item 1 — revert assessed; Q19 (a) applied; Q20)

- **Q19 (a) applied.** `Reports/Speed_Up_Arcfit_Report.md` §0: the "largest
  single saving came from the cache" bullet replaced by the order-dependent
  attribution (B first −866 s then cache −59 s; A first −326 s then −632 s),
  with line fitting proper at ~150 s (1.5%) of legacy.  The Speed bullet now
  gives 0.5% (B) vs 8.2% (legacy) of the run and defers the B-spline /
  `robust_fit` / `differential_evolution` work (Q19 (b)).  The §9 "Against
  the plan" caveat adds B's 866 s.
- **Speed of a revert**, from the Oct 26 DEIMOS profiles (pstats by caller):
  legacy `detect_lines` 981 s, of which `measure_fwhm` 801 s, the rest ~180 s;
  B + cache `detect_lines` 75 s.  Estimated legacy fit + cache ≈ 9 625 s
  (−7.6%) vs B + cache 9 495 s (−8.9%).  Not measured end to end.
- **Line-list survey** (`scripts/arcfit/arcfit_revert_survey.py`, ~2 min of
  fitting, 370 spectra, pipeline fwhm; output
  `REDUX_OUT_C/arcfit_revert_survey.npz`; summary
  `arcfit_revert_summary.py`):
  - L 33 368, LF 33 027, B 32 987 lines; LF ∩ B 32 981, centroids within
    1.7e-4 px (99th pct);
  - LF-not-B 46 = the §5.1 plateau edges; B-not-LF 6; none of the 52 in a
    final fit;
  - floor removes 341 legacy lines in 13 DEIMOS setups, 6 in final fits;
  - `detect_lines` time over the survey: B 5.9 s, L 36.9 s.
- **Plateau cuts tried, none clean** (`arcfit_revert_summary.py` flat-top
  ratio, `arcfit_revert_jump.py` adjacent-pixel jump vs a sampled Gaussian,
  `arcfit_revert_resid.py` Gaussian residual / amplitude, and combinations).
  Best trade-off: raw > 30k & flat > 0.995 & jump > 0.8 removes 33/46 and
  35 final-fit lines.  Wide-slit DEIMOS lines are flat-topped and bright
  blends fit poorly, so they look like plateau edges.  Upstream 2D
  saturation/bleed masking suggested instead.
- Answer and Q20 written in Q&A "Revert?".  No PypeIt code changed.
  **Waiting on Q20.**

### 2026-11-24 ("Revert to CurveFit?" item 2 — R implemented; DEIMOS run started; report rewritten; Q21)

- **PypeIt working tree (`speed_up_arcfit`, uncommitted):**
  - `pypeit/core/arc.py` rebuilt from develop:
    - constants `ARCFIT_MIN_FRAC_MED_WIDTH`/`ARCFIT_MIN_NLINES_MED_WIDTH`;
    - the floor in `detect_lines`, default always 0.5;
    - `fit_arcspec` is develop's loop, skipping non-finite windows,
      returning −999 for non-finite fits and `inf` for an undefined
      covariance;
    - all vectorized code, `arcfit_options` and the switches removed.
  - `wvutils.get_xcorr_arc`: `min_frac_med_width=0` instead of
    `arcfit_options(match_curvefit=True)`.
  - `wavecalib.py`, `wavetilts.py`, `par/pypeitpar.py` and
    `doc/pypeit_par.rst` checked out from the develop merge base `72e448f75`
    (no `fast_line_fit`).
  - `pypeit/tests/test_arc.py` rewritten: 8 tests.  Spikes are now σ = 0.4 px
    Gaussians; without the floor `curve_fit` accepts 14 of 17.
  - `doc/releases/2.1.0dev.rst` rewritten for R.
  - Kept unchanged: `flexure.py` (cache), `trace.py`, `findobj_skymask.py`,
    MMIRS templates, GNIRS.
  - `pytest pypeit/tests`: **924 passed**.
- **Worktree** `/mnt/tank/Astronomy/PypeIt/worktrees/revert` = develop
  90c41e1a9 + `git diff 72e448f75 -- pypeit` of the R tree.  Untracked data
  and `_bspline` .so were copied from the arcfit worktree.
- **Dev suite:** `scripts/arcfit/arcfit_revert_run.sh`, running as
  `systemd-run --user --unit=arcfit-revertR -p MemoryMax=80G`, started
  11:29.
  - It runs the 13 DEIMOS setups (`reduce afterburn -t 1`) into
    `REDUX_OUT_PR/revertR`, then `vet_tests -k "deimos or arcfit"` on that
    output only.
  - Expected ~10 h.
- **Suite-wide floor check** (`scripts/arcfit/arcfit_revert_floor_suite.py`
  on `REDUX_OUT_PR/develop`; `REDUX_OUT_PR/revert_floor_suite.txt`):
  143/249 setups affected, 5 163/254 101 lines removed, 681 in final fits.
  This makes Q20's "13 DEIMOS setups" too narrow; it is raised as **Q21**.
- **Issue draft:** `pypeitdev/speed_up/Reports/Issue_arc_saturation_bleed.md`.
- **Report:**
  - `Speed_Up_Arcfit_Report.md` rewritten: §0–§8 for R; the old §0–§15 and
    Appendices A–C demoted into Appendix D (D.0–D.18).
  - Backup at scratchpad `Speed_Up_Arcfit_Report.before_revert.md`.
  - §5 (validation) is a placeholder until the run finishes.
  - The companion comparison report has a note at the top that it describes
    the vectorized version.
  - Slides not touched.
- `vet_tests/test_arcfit.py` docstrings no longer mention `fast_line_fit`.
- **Waiting on Q21** (more setups?) and on the DEIMOS run.

### 2026-11-24 ("Revert to CurveFit?" item 3 — floor settings as user parameters)

- Stopped `arcfit-revertR` (systemd) after 17 min; logged in
  `REDUX_OUT_PR/progress.txt`.  `REDUX_OUT_PR/revertR` holds a partial
  600ZD run and will be overwritten.
- PypeIt (`speed_up_arcfit`, on top of your commit `2a899824e revert`,
  uncommitted):
  - `pypeitpar.WavelengthSolutionPar`: `min_frac_med_width` (default 0.5,
    `[int, float]`) and `min_nlines_med_width` (5, int), added to `__init__`
    and `from_dict` `parkeys`, with `validate` checks.
  - `arc.py`: the module constants removed; `detect_lines` takes
    `min_frac_med_width=0.5, min_nlines_med_width=5`.
  - `wvutils.py`: new `med_width_kwargs(par)` (empty dict for `par=None`);
    `arc_lines_from_spec` takes and passes both.
  - `autoid.py`: `reidentify`, `match_to_arxiv`, `map_fwhm` and
    `measure_fwhm` take both (with docstrings).  `full_template`,
    `echelle_wvcalib`, `ArchiveReid` and `HolyGrail` pass them from `par`.
  - `tracewave.tilts_find_lines` takes both.
  - `wavecalib.py` (`map_fwhm`, `match_to_arxiv`), `wavetilts.py` and
    `scripts/identify.py` pass `med_width_kwargs(par)`.
  - `doc/pypeit_par.rst` regenerated (`doc/scripts/build_par_rst.py`): +2
    rows.
  - Release notes updated.
  - `test_arc.py`: constants replaced by literals; new `test_med_width_pars`
    and `test_tilts_find_lines_med_width`.
  - `pytest pypeit/tests`: **926 passed**.
- `revert` worktree (develop 90c41e1a9 + PR) re-patched.
  - Three conflicts: newer develop passes `sigdetect`/`fwhm` to `map_fwhm`
    (`wavecalib.py`, `identify.py`) and uses `slit_sigdetect` in `map_fwhm`.
    Resolved by keeping both sides.
  - Develop's `test_wvcalib.py::test_map_fwhm_without_arc_lines_uses_configured_values`
    mocks `detect_lines` without `**kwargs`.  Patched in the worktree; **the
    same patch is needed when the PR is rebased onto develop**.
  - Worktree `pytest pypeit/tests`: **959 passed**.
- Dev suite: `vet_tests/test_arcfit.py` reads the two parameters from each
  reduction's `.par` file (defaults from `WavelengthSolutionPar`).  It passes
  on `REDUX_OUT_C/Bfloor` (2 passed).
- Report updated (§0, §1, Appendices A and B).
- Open: Q21 (which setups to run); whether `FlexurePar` should get the two
  parameters too.

### 2026-11-24 ("Revert to CurveFit?" item 4 — tests after merging develop)

- `speed_up_arcfit` HEAD `38dd4614a` merges `origin/develop` 3c861ba2a (the
  remote head, checked with `git ls-remote`).
- `pytest pypeit/tests` (`pypeit14b`): 1 114 passed, 1 failed
  (`test_display.py::test_plugin`: the env's stale entry points lack the
  `QLView` plugin develop added; not the PR).
- Develop reverted the arc-free-slits commit (`8b26e1804`), and with it the
  `test_wvcalib.py` mock; no rebase patch is needed now.
- Release notes: the PR bullets that git had merged into the released
  `3.0.0.rst` were moved to `3.1.0dev.rst` (Functionality, Instrument-specific,
  Testing, Under-the-hood) and rewrapped to 79 columns; `3.0.0.rst` restored
  to `origin/develop`.
- `doc/pypeit_par.rst` regenerated (column widths only).  `make htmlonly`
  succeeds; no warnings from the release notes or the parameter page.
- `vet_tests/test_arcfit.py` on `REDUX_OUT_C/Bfloor`: 2 passed.
- Report Appendices A and B updated.
- Next: the 143-setup dev-suite run (Q21), from the main checkout.

### 2026-11-24 ("Revert to CurveFit?" item 5 — Q21 run started)

- `worktrees/revert` moved (detached) to 38dd4614a.  Develop now has a
  pure-Python `pypeit.core.bspline`, so no compiled extension is needed;
  imports verified.
- New `scripts/arcfit/arcfit_revert_suite.sh`: 141 setups
  (`revert_floor_suite.txt`, nremoved > 0, without `QL_CALIB/*`),
  `reduce afterburn ql -t 1`, then a merged tree with develop and the vet
  tests.
- Started 13:41 under `systemd-run --user --unit=arcfit-revertR-suite
  -p MemoryMax=80G -p MemorySwapMax=0`; ~43 h expected.  Hourly checks.

### 2026-11-26 ("Revert to CurveFit?" item 5 — Q21 run done; report §5)

- `revertR` (Nov 24 13:41 – Nov 26 10:13): 211/211 passed.  Hourly checks
  by a session cron job (deleted at the end).
- Vet on `revertR_merged` (11:01): 9 failed, 105 passed, 1 skipped,
  3 xpassed.  `test_maskdesign_matching`: 3 passed.
- New `scripts/arcfit/arcfit_revert_extra.sh`: re-ran the five setups whose
  develop outputs the merged code cannot read (datamodel bumps) into
  `revertR_extra` (11/11 passed); the four affected vet tests then pass.
  Also re-checked by hand on the re-run setups (spatial flexure of HIRES
  Q1009, ESI Ech_2x1, DEIMOS 830G_LVM_8400; FIRE_Echelle orders).
- `arcfit_pr_metrics.py develop revertR cmp_revertR`, then the new
  `scripts/arcfit/arcfit_revert_compare.py` → `cmp_revertR/summary.txt`.
- Found that develop's revert of #2228 (8b26e1804) changes the FWHM map
  between the baseline and the merged code; demonstrated on the X-Shooter
  `VIS_1x1` arc.  Raised as **Q22**.
- Report: §5 written, §0 "Validation" filled, Appendix C updated.


### 2026-12-04 ("Revert to CurveFit?" item 6 — wavecal-only rebuild with both codes; Q23)

- Q22 answered: rebuild only the wavelength calibrations.  New worktrees
  `worktrees/wc_develop` (develop acdf11f82) and `worktrees/wc_R`
  (`speed_up_arcfit` 4818f1836).  `pypeit/pkg/version.py` was copied in,
  because it is generated at install time.
- New `scripts/arcfit/arcfit_wavecal_rebuild.py`.  It copies the .pypeit file
  into OUT, symlinks the stored Bias/Dark/Arc/Tiltimg files, and copies the
  Slits file.  It runs the `Calibrations` steps before `wv_calib` (loaded
  from disk), then `get_wv_calib(force='remake')` with QA off, and times
  each call.
- Problems found while writing it:
  - (1) A loaded calibration frame takes its `calib_dir` from its FITS
    header.  The first DEIMOS test therefore wrote
    `WaveCalib_B_0_DET02.fits` into `REDUX_OUT_PR/revertR/keck_deimos/1200G_M_5500`.
    That write came from the R code, and the file is identical to the original
    (RMS and line counts of all 13 slits checked).  I removed the stray .par
    file.  The driver now redirects `msarc`/`slits.calib_dir` to OUT and
    raises if the stored WaveCalib changes.  The run script makes the source
    setups read-only for the duration of the run.
  - (2) Three setups (`p200_ngps_{i,r}/1.5_2x3`,
    `shane_kast_blue/600_4310_d55`) are reduced in a
    `<spec>_A/` subdirectory.  The driver now looks there too.
  - (3) The copied Slits file kept its read-only mode, so echelle rewrites
    failed.  The driver now uses `copyfile`.
  - (4) The QA bug of Q23; the driver now runs in OUT with a `PNGs/` directory.
- New `scripts/arcfit/arcfit_wavecal_rebuild.sh` (unit `wcal_rebuild2`,
  12 in parallel): develop 09:51–10:08, R 10:08–10:25, 0 failures.  It then
  ran `arcfit_pr_metrics.py` for `wcal_develop` vs `wcal_R` (`cmp_wcal`) and
  for `revertR` vs `wcal_R` (`cmp_wcal_selfR`), then
  `arcfit_revert_compare.py` → `cmp_wcal/summary.txt`.
- The self-check differs only on Binospec IFU.  A second R rebuild of G270
  is identical to the first, so the rebuild is deterministic; the stored
  slits were re-saved after the flats.
- Report: new §5.1, §5 pointer, §0 "Validation" rewritten, Appendix C.
  Hourly checks by a session cron job (deleted at the end).

### 2026-12-04 ("Revert to CurveFit?" item 7 — the four "worse" cases; Q24)

- Q23 answered (b): the QA bug is left for later.
- Cases (from report §5.1): `apf_levy/bin2` orders 114 and 81, OSIRIS
  `R1000RMOS` DET01 slit 315, GMOS `GS_HAM_B480_550` slit 44.  Inputs:
  `wcal_develop`, `wcal_R` and the old develop run (`REDUX_OUT_PR/develop`).
- Checks done (inline Python, `pypeit14b`, `PYTHONPATH=worktrees/wc_R`):
  - APF:
    - re-ran `detect_lines` with and without the floor (7 and 6 detections
      removed; 4 of them real lines with residual < 0.1 px in develop's
      final fit);
    - 1D residuals (R's blue-end lines rejected, +2 to +9 px);
    - 2D-fit difference between the codes over all 55 orders: at most 0.016 px.
  - OSIRIS and GMOS:
    - slit flags in both runs' spec2d (OSIRIS 315 `BADSKYSUB` in both; GMOS
      44 `BADWVCALIB` in old develop, clean in R);
    - objects in the spec1d files;
    - cross-correlation of the science-frame sky along the slit center with
      the Paranal archive sky.  Not usable for GMOS B480, whose sky is too
      faint (cc ≈ 0.05 even in good slits).  For OSIRIS it gives 0.4–0.5 for
      the neighbors and ≈ 0 for all three slit-315 solutions;
    - arc plots against the neighbors (GMOS 44: no arc lines at all;
      OSIRIS 315: smeared, multi-peaked lines).
  - Multislit `full_template` keeps fits above the RMS threshold (no
    safeguard): `wavecalib.py` 800–813.
- UVES `860` order 81 (fit only under develop):
  - instrumented `match_to_arxiv` in a rebuild of the setup under both codes
    (`scratchpad/uves_dbg.py`): 6 matches under develop, 0 under R; the floor
    removes nothing from the order's own arc;
  - develop's 1D fit is off by up to 165 px from its 2D fit; the 2D fits of
    the two codes agree to 0.18 px;
  - spec1d: old develop 32 orders, R 31 (81 missing).  Raised as **Q24**.
- New `scripts/arcfit/arcfit_worse_figs.py` →
  `Reports/figures/arcfit/worse_{apf,osiris,gmos,uves}.png`.
- New `Reports/Speed_Up_Arcfit_DevSuite_Comparison_Worse.md`; main report
  §5.1 now points to it.

### 2026-12-04 ("Revert to CurveFit?" item 8 — archive arc exempt in `match_to_arxiv`; APF 0.3; echelle re-run)

- `pypeit/core/wavecal/autoid.py`: `match_to_arxiv` calls
  `arc_lines_from_spec(spec_arxiv, ..., min_frac_med_width=0.)`; docstring of
  `min_frac_med_width` says it applies only to `spec`.
  `doc/releases/3.1.0dev.rst` Under-the-hood bullet extended.  Main checkout
  (`speed_up_arcfit` 4818f1836 + diff), uncommitted.
- `pytest pypeit/tests`: 1 120 passed, 1 failed (`test_display.py::test_plugin`,
  known environment issue).
- `pypeit_files/apf_levy_bin2.pypeit`: `[calibrations] [[wavelengths]]
  min_frac_med_width = 0.3`.
- `arcfit_wavecal_rebuild.py`: new optional `ARCFIT_PFILE_DIR` (use an edited
  `.pypeit` file of the same name, keeping the stored run's raw-data paths).
- New `scripts/arcfit/arcfit_wavecal_rebuild_echelle.sh`; echelle setups
  listed in `REDUX_OUT_PR/wcal_echelle_setups.txt` (50: pypeline `Echelle`,
  incl. X-Shooter).  Run as systemd unit `wcal_rebuild_echelle`
  14:29–14:44: `wcal_R2` (R2 code, stored .pypeit files), `wcal_R2_apf03`
  (APF bin2 with the edited file), then `cmp_wcal_R2` (R vs R2) and
  `cmp_wcal_devR2` (develop vs R2).  0 failures.
- Results: R vs R2 differ only in UVES `860` B_1 order 81 (now fit); APF
  bin2 at 0.3 recovers develop's orders 114 and 81.  Checked the 1D and 2D
  fits per order (UVES 860 all 34 orders; APF all 55).
- Report §0, §1 table, new §5.2, §5.1 pointer, Appendices A and C; "worse"
  report: update notes in the bottom line, §1 and §4.

### 2026-12-04 ("PR" item 6 — final docs pass)

- Reviewed the PR diff (c8e3e1361 vs acdf11f82): release notes, parameter
  table, docstrings, user docs, instrument pages.
- Added `doc/calibrations/wave_calib.rst` "Minimum line width"
  (`wvcalib-min-width`); release notes: Documentation Updates entry, link
  from the Functionality bullet, "nearly all" → "most" (681/5 163 removed
  lines were in final fits).
- `build_par_rst.py`: no change.  `make htmlonly` (full `-aE` rebuild):
  0 warnings.
- Status note in Q&A/Docs.  PypeIt edits uncommitted.

### 2026-12-04 ("PR" item 7 — PR drafts; Q25)

- Read the final diffs: PypeIt `speed_up_arcfit` f579218d8 vs develop
  acdf11f82; dev suite `dev_speed_up_C` 7f880daf vs merge base 4ad817c7.
  Neither repo has a PR template.
- Drafts written in "PR Conversation" (PypeIt, dev suite), linking the main,
  comparison and "worse" reports and the saturation issue draft.
- Checks for Q25:
  - GS_HAM_R150_869 `LTT7379_0_MSC01` RMS: develop 0.234 px, R 0.194 px, so
    the 0.30 px tolerance is not needed;
  - 22 figure links in the four reports, 15 untracked (`*.png` in
    `.gitignore`).
- Nothing changed in either repository's code.
