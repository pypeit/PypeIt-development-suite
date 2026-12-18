# Separating and refactoring the PypeIt test suite

This is the plan for moving the PypeIt test suite out of `PypeIt-development-suite` into
a new repository, `PypeIt-test`, and refactoring it so that each instrument/setup is
tested on its own.  It supersedes the earlier version of this file, which covered only
the restructure, and the separate `dev-suite-test-refactor.md`.  Decisions made so far,
with the alternatives considered, are logged in section 8.

## 1. Context

Two problems motivate the work:

1. **The dev suite mixes two things at its top level.**
   - The regression/integration test harness and its inputs: `test_scripts/`,
     `unit_tests/`, `vet_tests/`, seven `*_files/` input directories,
     `test_priority_list`, `build_ql_calibs` and `nautilus/`.
   - Development-only material: `pypeitdev/` (1554 tracked files of notebooks and
     analysis scripts), `sensfunc_archive/`, `claude_prompts/`, `reports/`,
     `deprecated/`, and so on.

   The testing code moves to its own repository.
2. **The test suite can't run one instrument on its own.**
   - **The vet tests can't be run for one instrument.**  Each vet test reaches for
     specific products of specific instruments through hard-coded paths, and nothing
     declares that mapping.  So the only reliable way to run the vet tests is to run the
     whole dev suite first, which takes many hours.
   - **Cloud runs download everything.**  The Nautilus job copies all of `RAW_DATA`
     (90 GB) and `CALIBS` before every run, even for a single setup.  Running
     `shane_kast_blue` alone needs 40 MB.

The goal is to make every instrument/setup ("dataset") a self-contained testing path:
raw data → reduction → selected afterburn scripts → QL → that dataset's own unit and vet
tests, with the cloud downloading only what the requested datasets need.
`pypeit_test reduce` (and `all`, etc.) with no instrument still runs every dataset, but
as a set of independent dataset paths.

Along the way, the harness becomes an installable Python package with continuous
integration, it logs through PypeIt's own logger, and every run records the versions of
all the software it used.

## 2. How each instrument/setup is tested today

### The registry
- `setups.py:all_setups` lists 69 instruments and 247 setups as plain strings.
- `test_setups.py` holds 19 per-test-type dicts of the form
  `{instr: {setup: [kwargs, ...]}}`.  Each kwargs dict becomes one test instance, e.g.
  `_sensfunc['gemini_gmos']['GS_HAM_R400_860'] = [dict(std_file=..., sens_file=...)]`.
- `all_tests` orders them into phases (PREP → REDUCE → AFTERBURN → QL) and pairs each
  dict with a `PypeItTest` factory.
- `_raw_data_dirs` remaps the four `p200_ngps_{u,g,r,i}` instruments onto one shared
  `RAW_DATA/p200_ngps`.

### The runner (`test_main.py`)
- It builds one `TestSetup` per dataset containing its ordered `PypeItTest` list.
- `-t N` workers each pull a whole dataset from a priority queue (ordered by
  `test_priority_list`) and run its tests serially.  The rest of a dataset is skipped
  after its first failure.
- `-i`/`-s` filter datasets with odd rules: a bare setup name that matches nothing in
  an instrument runs *all* of that instrument's setups, and an unknown `instr/setup` is
  ignored silently.
- `PypeItTest` subclasses (`pypeit_tests.py`) wrap one script each.  The scripts are
  `pypeit_setup`, `run_pypeit` (plus its calib-only, std, ncpu and step-by-step
  variants), `pypeit_sensfunc`, `flux_setup`, `flux_calib`, `multislit_flexure`,
  `collate_1d`, `coadd_1dspec`, `coadd_2dspec`, the datacube setup/coadd/extract
  scripts, `tellfit` and `pypeit_ql`.  Each runs as a subprocess in
  `REDUX_OUT/<instr>/<setup>/` and passes if the return code is 0.
- **It has no logger.**  All status messages, and the report and CSV output, are written
  with `print()`, with a few helpers for colored text.

### What is already per-dataset
No reduce, afterburn or QL step reads another dataset's output.  The three couplings are:
- the NGPS shared raw directory;
- the global `REDUX_OUT/QL_CALIB` built by `build_ql_calibs` from
  `keck_nires/ABpat_wstandard` and `keck_mosfire/Y_long`;
- the unused `vlt_xshooter_nir-vis_*.coadd1d` files, which point at `../` of other
  setups.

### What is global
`pypeit_tests`, `unit` and `vet` each run as a single pytest call over a whole directory.
None of them is filtered by `-i`/`-s`, their results are scraped from the console
output, and their failures don't change the exit code.

### How the vet and unit tests depend on data

| Category | Examples |
|---|---|
| Single dataset (most vet tests) | collate1d, edgetrace, findobj, fluxspec, quicklook, scattlight, step_by_step, wavetilts; `test_ncpu` and `test_datacube_afterburn` are already parametrized per dataset |
| Several setups of one instrument | `test_echelles` (loops over `all_setups[instr]`), most of `test_wavelengths`, hamspec extraction, binospec joint fit, xshooter/hires flux+coadd1d |
| Several instruments | coadd2d offsets (nires+mosfire), spat_flexure_science (5 instruments), assign_maskinfo (deimos+mosfire), `test_scripts` collate_1d and setup_coadd2d, the specutils loaders (kast_blue+gnirs), kcwi+kcrm coordinates; unit: maskdesign_matching, processimage, chk_calibs, setup_gui |
| Generic sweeps over many instruments | unit `test_load_images`, `test_setups`, `test_spectrographs` (42 dataset/file-count pairs), `test_construct_basename` |
| No raw data or reduction products | unit `test_mosaic::transform`, `test_opticalmodel` (2 tests) and `test_telluric`, which need no dev-suite files at all; the `test_input_files` readers, which parse every dev-suite input file; vet `ncpu_registration`, which checks the registry against `test_ncpu.py` |

Other findings:
- **Unregistered raw data.**  The unit tests read about 15 raw setups that are not
  registered datasets (e.g. `keck_deimos/830G_L_8400`, `1200G_Cooper`, `wht_isis_blue`).
  `RAW_DATA` also holds setups that no test uses.  Originally, the dev suite let a
  developer run `pypeit_test` on such unregistered setups, as well as the registered
  ones.  The current runner no longer can:
  - it runs only setups listed in `all_setups` (`test_main.py:939–947`);
  - an instrument outside the registry aborts the run (`:844–862`).

  An unused `available_setups()` helper (`:660`), which lists the setup directories under
  `RAW_DATA/<instr>`, is left over from that feature.  Restoring it is open question 1.
- **Mini-pipeline tests.**  About 10 vet tests re-run PypeIt scripts and write into
  `REDUX_OUT` or the working directory: datacube, flux_coadd1d, sensfunc_from_onespec,
  skysub, redoslits (temporarily corrupts a Slits file), run_to_calibstep, and others.
- **Fragile references.**  Tests pick files by index into a sorted glob (`spec1d[1]`),
  use full file names containing timestamps, and parse log text.  The specutils loaders
  depend on whether the flux step already ran.

### What PypeIt records about its own environment
- 62 of PypeIt's 65 scripts start logging through `ScriptBase.init_log`
  (`pypeit/scripts/scriptbase.py`), which calls `log.init` (`pypeit/pkg/logger.py`).
  Nothing about the software environment is logged.
- `io.initialize_header` writes six versions into the headers of PypeIt's FITS outputs:
  Python, NumPy, SciPy, Astropy, scikit-learn and PypeIt.  No other dependency is
  recorded anywhere.
- `pypeit/pkg/version.py`, which holds PypeIt's own version, is generated by
  `setuptools_scm` and must not be edited.
- PypeIt declares 19 core dependencies and seven optional groups in `pyproject.toml`:
  `datacube`, `specutils`, `test`, `docs`, `qlview`, `devsuite` and `dev`.  The same list
  is available at run time from the installed package metadata
  (`importlib.metadata.requires('pypeit')`), even in installs that don't include
  `pyproject.toml`.

## 3. Where and how the work is done

The work happens in a new repository, `PypeIt-test`, seeded from the dev suite with its
history intact (decision 6).  It is kept locally until the end of Phase 2.  From then
until cut-over, it also has a temporary public copy, used for cloud runs and CI.

### The three branches involved
- **`PypeIt-development-suite:develop`** is the connection point (decision 13).  The
  team keeps developing there throughout, and `PypeIt-test` regularly merges from it.
- **`PypeIt-development-suite:dev-suite-restructure`** holds only this plan
  (decision 12).
  - It is edited as needed.  Nothing else depends on its commits, so it can be updated
    from `develop` in any way.
  - Since `agent_file`, which it branched from, was merged into `develop` (Phase 0), it
    only adds files under `claude_prompts/`, so it doesn't conflict with `develop`.
  - It is merged into `develop` at cut-over (Phase 10), just before the dev suite's
    testing code is removed.  Merging it early by mistake would only add this document.
- **`PypeIt-test:develop`** is where the restructure and refactor are built.  It is the
  only branch in `PypeIt-test` until after cut-over; when and how `PypeIt-test` gets a
  `main` branch is covered in Phase 10, step 7.

The dev suite and `PypeIt-test` share one VS Code workspace.  So this plan and the agent
skills, both of which stay in the dev suite (decisions 11 and 12), are reached from a
single place.

### Seeding `PypeIt-test`

Seed it by cloning the dev suite's `develop`, not by rewriting it:
```
git clone --branch develop https://github.com/pypeit/PypeIt-development-suite.git PypeIt-test
cd PypeIt-test
git remote rename origin devsuite
```
`PypeIt-test` then shares its commits with the dev suite, which is what makes the sync
below possible.  Rewriting the history (e.g. with `git filter-repo`) would give every
commit a new ID and break that connection.  The restructure (section 4) is then done
directly in `PypeIt-test`.

**The temporary public repository** (decision 10), created at the end of Phase 2:
- **Why.**  Nautilus jobs and GitHub Actions both need the repository on GitHub.
  `PypeIt-test` is therefore pushed to a public repository in a personal GitHub account,
  e.g. `<user>/PypeIt-test`.  `gen_kube_devsuite` already takes the repository URL
  (`--dev_fork`) and branch (`-d/--dev_branch`).
- **How it is used.**  It accepts no pull requests; work is merged locally and pushed.
- **What happens to it.**  It is deleted at cut-over, after the cleaned history is
  pushed to the `pypeit` organization.

Its history is the dev suite's history, which is already public, so nothing new is
exposed.  Forks of it would survive its deletion, which is one more reason not to invite
contributions to it.

**History.**
- Input files keep their history through both moves: into `tests/input_files/` and
  then into per-dataset directories.
- Most test files are split across many datasets, so their history stays with the
  original topic files rather than following the new per-dataset tests.
- The shared history makes `PypeIt-test` as large as the dev suite (1.7 GB packed),
  including the history of the deleted development material.  It is cleaned once, at
  cut-over, which brings it down to about 2 MB (see "Cleaning the history").  Until
  then, the Nautilus jobs use shallow clones, so the size does not affect them.

### Keeping up with development in the dev suite

Other developers keep adding datasets, input files and tests to the dev suite's
`develop` while the work is under way.  Because the two repositories share history,
those changes are **merged** into `PypeIt-test` rather than copied by hand:

```
git fetch devsuite
git merge devsuite/develop
```

Git follows renames when merging, so a change made in the dev suite to a file at its
old path is applied to the file at its new path.  What each kind of upstream change
turns into:

| Upstream change in the dev suite | Result of the merge in `PypeIt-test` |
|---|---|
| Edit to an existing `.pypeit` or afterburn input file | Applied automatically to the moved file, including in a per-dataset directory |
| Edit to a harness file, or to a unit or vet test not yet migrated | Applied automatically at its new path under `src/pypeit_test/` or `tests/` |
| New entry in `setups.py` or `test_setups.py` | Applied automatically to `src/pypeit_test/setups.py`/`registry.py`.  Re-running the converter regenerates the affected `dataset.toml` files, and the equivalence check flags anything it misses. |
| New input file (e.g. a new `pypeit_files/<instr>_<setup>.pypeit`) | Lands at its old path, which no longer exists in `PypeIt-test`.  Move it with the converter. |
| Edit to the top-level `pypeit_test` script | Merge conflict (modified upstream, deleted here).  Port the change into `pypeit_test.runner`, then resolve by keeping the deletion. |
| Edit to a unit or vet test file that has already been split into per-dataset tests | Merge conflict (modified upstream, deleted here).  Port the change by hand into the same-named topic file in the relevant dataset's `unit/` or `vet/` directory, then resolve by keeping the deletion. |
| Edit to development-only material, `wavecalib/` or the agent skills (`pypeitdev/`, `.claude/`, …) | Merge conflict (modified upstream, deleted here).  Resolve by keeping the deletion. |
| New file in development-only material | Lands in a directory `PypeIt-test` deleted.  Delete it again. |
| Edit to `README.rst`, `AGENTS.md` or `.gitignore` | Content conflict, because `PypeIt-test` rewrote these files.  Keep `PypeIt-test`'s version, and port anything about testing by hand. |

So most changes come across automatically.  The rest show up as merge conflicts or as
files at old paths, which is a reliable list of what needs porting by hand, rather than
something a person has to notice in the dev suite's log.  The plans branch never enters
this flow, so edits to this document never cause conflicts.

To keep this working:
- **Merge often**, e.g. weekly and before starting each phase, so each merge stays small.
- **Move files and edit them in separate commits.**  Git matches renamed files by
  content, so a file that is moved and heavily edited in the same commit may not be
  recognized as moved.
- **Keep the old registry and the converter until cut-over.**  They are what let
  upstream registry changes be merged and then converted, rather than re-typed.
- **Never rewrite `PypeIt-test` history** (no `filter-repo`, no rebase of `develop`)
  while syncing.  Squash-merging `PypeIt-test`'s own feature branches is fine.
- **A small `sync_devsuite` script** in `tools/` does the routine part of each merge:
  - run the merge;
  - resolve every conflict on development-only paths by keeping the deletion, and delete
    new files there;
  - run the converter;
  - list the remaining conflicts and any files left at old paths.

### Cleaning the history

**Why bother.**  `PypeIt-test` inherits the dev suite's whole history.  Almost all of it
is material the test repository doesn't need:
- raw data committed in 2017–2018 under `RAW_DATA/` and `RAW_DATA_old/`, about 1.2 GB;
- the development material in `dev_algorithms/`, later renamed `pypeitdev/`, about
  0.5 GB;
- old pixel-flat calibrations under `CALIBS/` and `PYPIT_CALIBS/`.

**Measured result.**  The cleanup was tested on a scratch mirror of the dev suite on
2026-11-19, using the keep-list below without the paths that don't exist yet (`src/`,
`tools/`, `.github/`), which add no older history.
- The packed repository went from **1.71 GiB to 1.88 MiB**.
- 2,167 of 3,712 commits remain.  Commits that touched only removed paths are dropped.
- The test files keep their full history.  For example, `test_scripts/test_main.py`
  still has 172 commits back to 2018-08-15, and
  `pypeit_files/keck_deimos_830g_m_8500.pypeit` still has 17.
- An earlier run that also kept `wavecalib/` gave 23.8 MiB.  Almost all of the
  difference is `wavecalib/TEST_DATA/`, which is not carried over (decision 8).

**When.**  At cut-over, after the final merge from the dev suite and before the first
push to the `pypeit` organization.
- Rewriting the history gives every commit a new ID, which ends any further merging from
  the dev suite.
- Done before publishing, nobody else is working in `PypeIt-test`, so nothing breaks.
- Done after the team has started working in `PypeIt-test`, it would force everyone to
  re-clone and rebuild their open branches.  It might not even shrink the hosted repo,
  because GitHub keeps old commits reachable through pull-request refs.

**How.**
1. **Run it in a fresh clone**, as `filter-repo` requires.  Install the tool with
   `pip install git-filter-repo`.
2. **Measure first** with `git filter-repo --analyze`.  It only writes reports, to
   `.git/filter-repo/analysis/`, and changes nothing.
3. **Filter with a keep-list**, not a drop-list:
   `git filter-repo --paths-from-file keep-paths.txt`.  `filter-repo` matches paths as
   they were in each commit, so the list must name *every* path the test material has
   had.  Otherwise its history before a move is lost.  The keep-list:
   ```
   src/                 tests/              tools/              .github/
   nautilus/
   pypeit_files/        pypit_files/
   coadd1d_files/       coadd2d_files/      fluxing_files/     sensfunc_files/
   tellfit_files/       flexure_files/
   test_scripts/        unit_tests/         vet_tests/
   pypeit_test          pypit_test          pypeit_syncraw     source_headless_test.sh
   build_ql_calibs      build_ql_masters    build_nires_masters
   test_priority_list   timings.json        doc/
   README.rst           README.md           AGENTS.md
   CLAUDE.md            CHANGES.rst         .gitignore         pyproject.toml
   ```
   (one path per line in the actual file).
   - `pypit_files/`, `pypit_test`, `build_ql_masters`, `build_nires_masters` and
     `README.md` are earlier names of current files.  `pypeit_test` is kept for the
     history of the top-level script that became `pypeit_test.runner`.
   - **`pyproject.toml` is kept for its new history.**  `PypeIt-test` adds a new
     top-level `pyproject.toml` for the package (section 4).  Keeping the path also
     keeps the old `pypeitdev` packaging file's history at that path, which is small and
     harmless.
   - **Extend the list** with any other top-level paths added before cut-over.
4. **Repack and check.**  Run `git reflog expire --expire=now --all` and
   `git gc --prune=now --aggressive`.  Then compare `git log --follow` counts for a few
   files against the unfiltered repo, and run `pypeit_test` from the cleaned clone.
5. **Push to a new, empty repository** in the `pypeit` organization (Phase 10).

**Side effects to expect:**
- `filter-repo` removes the `origin` remote.
- It updates commit IDs mentioned in commit messages, and writes the old-to-new mapping
  to `.git/filter-repo/commit-map`.
- Signed commits lose their signatures.
- Commit IDs quoted in issues, pull requests or documents elsewhere no longer resolve in
  `PypeIt-test`; they still resolve in the dev suite, which keeps the full history.

**Without rewriting.**  If the team decides against cleaning:
- day-to-day clones can stay small with `git clone --filter=blob:none`, which downloads
  file contents only as they are needed;
- the Nautilus jobs already use shallow clones;
- the hosted repository keeps the full 1.7 GB.

## 4. The restructure (done in Phase 2)

Immediately after seeding, `PypeIt-test` is restructured:
- **The harness code becomes an installable package** in `src/pypeit_test/`
  (decision 16).  Once it is installed with `pip install -e .`, the `pypeit_test`
  command is on the `PATH` and runs from any directory, so it no longer lives at the top
  level.
- **The PypeIt tests and their inputs** go under `tests/` (decision 14).  The harness
  tests, which test `PypeIt-test`'s own code, go inside the package, in
  `src/pypeit_test/tests/` (decision 22).
- **The development-only material is deleted** rather than moved (decision 7).

### Layout after the restructure

```
PypeIt-test/
├── pyproject.toml               # NEW: package metadata, dependencies, console scripts,
│                                #      pytest settings
├── README.rst  AGENTS.md  CLAUDE.md  CHANGES.rst  .gitignore   # README and AGENTS
│                                #      rewritten for PypeIt-test; CHANGES.rst retired
│                                #      in Phase 10 (decision 29)
├── .github/workflows/ci.yml     # NEW: continuous integration (section 5.7)
├── pypeit_syncraw               # unchanged location; syncs RAW_DATA; replaced by
│                                #      tools/mirror_raw_data in Phase 8
├── test_priority_list           # unchanged location; read and written by the runner;
│                                #      replaced by a top-level timings.json in Phase 4
├── RAW_DATA -> ...              # git-ignored, unchanged (decision 15)
├── Telluric -> ...  REDUX_OUT/  QL_CALIB/      # git-ignored, unchanged
│
├── src/pypeit_test/             # the harness, an installable package
│   ├── __init__.py
│   ├── paths.py                 # NEW: the one place test-suite paths are defined
│   ├── runner.py                # was test_scripts/test_main.py; main() is the
│   │                            #      pypeit_test command
│   ├── setups.py                # was test_scripts/setups.py: all_setups
│   ├── registry.py              # was test_scripts/test_setups.py (imports setups)
│   ├── pypeit_tests.py          # was test_scripts/pypeit_tests.py (PypeItTest subclasses)
│   └── tests/                   # harness tests: no raw data, run in CI (section 5.7)
│       ├── __init__.py
│       ├── conftest.py          # NEW: the fake PYPEIT_TST tree fixture
│       └── test_runner.py       # was test_scripts/test_pypeit_test.py
│
├── tests/                       # PypeIt tests and their inputs
│   ├── conftest.py              # shared fixtures: test_root, raw_data_dir, input_file_dir
│   ├── input_files/             # was the seven top-level *_files/ dirs
│   │   ├── pypeit/              # was pypeit_files/
│   │   ├── coadd1d/  coadd2d/  flux/  sensfunc/  tellfit/  flexure/
│   ├── unit/                    # was unit_tests/
│   └── vet/                     # was vet_tests/ (conftest.py and files/ kept)
│
├── tools/                       # scripts run from a checkout, not part of the package
│   ├── build_ql_calibs          # invoked by the QL tests
│   ├── source_headless_test.sh
│   └── sync_devsuite            # NEW (section 3)
│
└── nautilus/                    # unchanged location (remote execution of the suite)
```

Deleted, not carried over: `pypeitdev/`, `sensfunc_archive/`, `claude_prompts/`,
`reports/`, `deprecated/`, `wavecalib/` (decision 8), `fix_xshooter_names.py`,
`REDUX_OUT_C/`, the `pyproject.toml`, `setup.cfg` and `setup.py` that package
`pypeitdev`, and `.claude/` (decision 11).  The top-level `pypeit_test` script is also
removed; its checks move into `pypeit_test.runner.main`.

Rationale for the less obvious choices:
- **`src/` layout.**  A package directory called `pypeit_test/` can't sit at the top
  level next to the old `pypeit_test` script, and the `src/` layout also guarantees that
  tests import the installed package rather than a stray copy in the working directory.
- **Rename `test_main.py`/`test_setups.py`.**  They aren't tests, so they drop the
  `test_` prefix, which pytest would otherwise treat as test modules.
- **pytest's `importlib` import mode, set in `pyproject.toml`.**  `unit_tests` and
  `vet_tests` both contain `test_scripts.py` and `test_slitmask.py`, which collide if
  `pytest tests` is run as one session.  The `importlib` mode lets test modules with the
  same name coexist without `__init__.py` files, and it is required anyway once the
  tests move into per-dataset directories (section 5.1).  Tests import the harness as
  the installed `pypeit_test` package.
- **Harness tests inside the package, PypeIt tests in `tests/`.**  Everything about the
  harness, its code and its tests, is under `src/`, and `tests/` holds only PypeIt tests
  and their inputs.
  - Plain `pytest` at the top level (`testpaths = ["tests"]`) then runs only PypeIt
    tests.
  - The harness tests aren't subject to the PypeIt-test machinery in `tests/conftest.py`,
    and have their own `conftest.py`.
  - The main PypeIt repo keeps its tests inside its package the same way, in
    `pypeit/tests/`.
- **`input_files/<kind>/`**: drops the redundant `_files` suffix and groups all inputs.
  File names (`<instrument>_<setup>.<ext>`) are unchanged.  Phase 3 later moves these
  files into per-dataset directories.
- **`tools/`** holds the scripts that only make sense in a checkout.  `paths.tool_path()`
  finds them through `PYPEIT_TST`.
- **`test_priority_list` and `nautilus/` stay where they are**, so the sync with the dev
  suite needs no rename for them.  Phase 4 replaces `test_priority_list`.

### Commit sequence

Each numbered item is its own commit.  The moves and the edits stay separate, so that
`git log --follow` and the merge from the dev suite both recognize the moved files.

1. **Delete the development-only material** listed above, and remove its patterns
   (`pypeitdev/...`, `dev_algorithms/...`) from `.gitignore`.
2. **Move the testing files with `git mv`** to the layout above.
3. **Package the harness and fix the paths:**
   - Add `pyproject.toml`:
     - `[project]`: the name `pypeit-test`; the same supported Python versions as
       PypeIt's `pyproject.toml`; and `pypeit[dev]` as the dependency (decision 24).
       PypeIt's `dev` extra already includes what the harness uses: pytest, pytest-qt
       and psutil.  It stays unpinned during development, so a developer's editable
       PypeIt install satisfies it;
     - `[project.scripts]`: `pypeit_test = "pypeit_test.runner:main"`;
     - `[tool.pytest.ini_options]`: `testpaths = ["tests"]`, so plain `pytest` runs the
       PypeIt tests only, and `addopts = "--import-mode=importlib"`.
   - Add `src/pypeit_test/tests/__init__.py`, so the harness tests are part of the
     package and can be run with `pytest --pyargs pypeit_test`.
   - Move the checks in the old top-level `pypeit_test` script (that `run_pypeit` is on
     the `PATH`, and that the environment variable is set) into `runner.main`, and delete
     the script.
   - Add `src/pypeit_test/paths.py` with small functions (no module-level constants
     beyond what is needed):
     - `test_root()`, from the environment variable, raising a clear error if it is
       unset;
     - `raw_data_dir()`, `tests_dir()`, `input_file_dir(kind)`, `priority_list_file()`,
       `tool_path(name)`.
   - Replace the hard-coded paths with calls to `paths`:
     - `runner.py`: `RAW_DATA` (was test_main.py:654), `unit_tests` and `vet_tests` (was
       :910, :1007), `test_priority_list` (was :918).
     - `pypeit_tests.py`: `sensfunc_files`, `fluxing_files`, `flexure_files`,
       `coadd1d_files`, `tellfit_files` (was :494–747), `pypeit_files` and
       `coadd2d_files` (was :902, :910), `build_ql_calibs` (was :870).
     - `tests/unit/*.py` and `tests/vet/*.py`: about 150 `os.path.join(...)` patterns
       such as `os.path.join(os.getenv('PYPEIT_DEV'), 'RAW_DATA', ...)` and
       `... 'pypeit_files' ...`.  They are in test_load_images, test_setups,
       test_frametype, test_metadata, test_scienceimage, test_runcalibonly,
       test_setup_gui, and vet test_wavelengths and test_slitmask.  Convert them to the
       `paths` helpers or the `tests/conftest.py` fixtures, as a mechanical substitution
       in pathlib form (per AGENTS.md), touching only the path expressions.
     - `tests/vet/test_ncpu.py:94` (`parent.parent / 'test_scripts'`).
     - Imports: `from test_scripts...` → `from pypeit_test...` (runner, registry, the
       harness tests, and the vet tests that read the registry: `test_echelles`,
       `test_ncpu`, `test_wavelengths`).
   - `nautilus/gen_kube_devsuite`: in the job's command string, install `PypeIt-test`
     with `pip install -e .` after cloning it; call `pypeit_test` instead of
     `./pypeit_test`; and source `tools/source_headless_test.sh` instead of the top-level
     script (:165).
   - `.gitignore`: re-point the test-related patterns (e.g. `unit_tests/*.sorted`) to
     their new locations.
4. **Switch from `PYPEIT_DEV` to `PYPEIT_TST`** (decision 4) and rewrite the
   documentation.
   - `PYPEIT_TST` points to the top level of the `PypeIt-test` checkout, where
     `RAW_DATA` is placed or symlinked.  With `paths.py` in place, the switch touches:
     - `paths.test_root()` and the environment check in `runner.main`;
     - in `nautilus/`: the `env` block of `kube_dev_suite.yaml`, and
       `gen_kube_devsuite`'s own use of the variable (:105).  Also rename the directory
       the job clones into, which is hard-coded as `PypeIt-development-suite`
       (:163–164), to `PypeIt-test`, so that it matches the `PYPEIT_TST` value in the
       YAML.
   - Rewrite `README.rst` for `PypeIt-test`, including the installation steps (a
     `pypeit[dev]` install of PypeIt, then `pip install -e .`), and check that its
     `pypeit_test -h` listing matches the current output.
   - Rewrite `AGENTS.md` for `PypeIt-test`.  It reached `develop` with `agent_file` in
     Phase 0, so the seeded clone has it.  `CLAUDE.md` refers to it.
   - Add a note to the top of `README.rst`: the repository is pre-release, the dev suite
     remains authoritative until cut-over, and pull requests are not accepted.
5. **Make the harness tests data-free and add the first CI workflow** (section 5.7).
   - Add the fixture that builds a fake `PYPEIT_TST` tree in `tmp_path`, in
     `src/pypeit_test/tests/conftest.py`, and use it in `test_runner.py`, so the tests no
     longer need a real `RAW_DATA`.
   - Add `.github/workflows/ci.yml`.

### Verification

- **No old paths remain.**
  `grep -rnE "test_scripts|unit_tests|vet_tests|(pypeit|coadd1d|coadd2d|fluxing|sensfunc|tellfit|flexure)_files|PYPEIT_DEV|PypeIt-development-suite|\./pypeit_test" src tests tools nautilus`
  returns nothing.  (The pattern names the seven old directories explicitly, because a
  bare `_files/` would also match the new `tests/input_files/`.)
- **The package installs and the command works from anywhere.**  In a fresh environment
  with a `pypeit[dev]` install of PypeIt, run `pip install -e .`, then `pypeit_test -h` and
  `pypeit_test list` from a directory outside the checkout, with only `PYPEIT_TST` set.
- **Harness tests pass without raw data**: `pytest --pyargs pypeit_test`, with
  `PYPEIT_TST` unset or pointing at a directory with no `RAW_DATA`.
- **Plain `pytest` collects only PypeIt tests**: `pytest --collect-only` at the top
  level lists nothing from `src/pypeit_test/tests/`.
- **Unit tests run** (they need RAW_DATA): `pypeit_test unit` and `pytest tests/unit`.
- **Reductions and afterburn steps run.**
  - Run `pypeit_test reduce afterburn ql -i shane_kast_blue -s 600_4310_d55`.
  - Also run one setup that exercises each afterburn input directory: flux, sensfunc,
    coadd1d, coadd2d, tellfit and flexure.
- **Vet tests import cleanly.**  They are not run here, because they need output from
  every spectrograph.  Confirm `pytest tests/vet --collect-only` succeeds.
- **The Nautilus job runs.**  Dry-generate a YAML with `gen_kube_devsuite`, inspect the
  command string, and run one setup with `--dev_fork` pointing at the temporary public
  repository.
- **CI passes** on the temporary public repository.

## 5. Target design

### 5.1 The testing path for one dataset

**Core idea: everything about a dataset lives in one directory.**  That covers its
configuration, its input files, and its own unit and vet tests.  The dataset expands into
a `TestPlan`, an ordered list of `Step`s that ends by running the tests in its
directory.  Every test uses data from that one dataset only.

```
Dataset            instrument, setup, raw_dir, workdir (REDUX_OUT/<instr>/<setup>), config
 └─ TestPlan       the Steps for the requested stages, in dependency order
     ├─ FETCH      download the raw data                 (cloud only, section 5.5)
     ├─ UNIT       pytest <dataset dir>/unit/            (raw data only)
     ├─ PREP       setup                         (pypeit_setup, or copy + fix .pypeit)
     ├─ REDUCE     reduce, reduce_std, calib_only, ncpu, step_by_step, calib_step_by_step
     ├─ AFTERBURN  sensfunc, flux_setup, flux, flexure, collate1d, coadd1d, coadd2d,
     │             datacube_setup, datacube_coadd, datacube_extract, tellfit
     ├─ QL         ql (one Step per configured QL run)
     ├─ VET        pytest <dataset dir>/vet/             (this dataset's products)
     ├─ UPLOAD     copy logs and results to S3           (cloud only, section 5.5)
     └─ CLEANUP    delete the raw data and products      (cloud only, section 5.5)
```

**`Step`** (`src/pypeit_test/steps.py`): one class per script.  The current
`PypeItTest` subclasses port almost 1:1.  Each Step declares:
- `kind` and `stage`;
- `requires`: the step kinds it consumes.  For example, flux requires sensfunc and
  tellfit requires coadd1d.  This turns today's implicit order into explicit
  dependencies.
- `inputs()`: files it needs.  Used both for the preflight check and for the data
  manifest in section 5.4.
- `command()` and `outputs()`: the expected products, checked after the run, so "exit
  code 0 but no spec1d" fails at the step instead of later in a vet test.

After running, a Step records a `StepResult` (status, timing, memory, log path) in
`<workdir>/test_state.json`.  That file is how later stages, and later invocations, know
what has been done.

#### Per-dataset tests and shared helpers

Each dataset directory holds its own tests, in two subdirectories, and the tests call
shared helper functions (decision 5).

- **`unit/`** holds tests that need only the dataset's raw data.
- **`vet/`** holds tests that check the dataset's reduction products.
- **Each subdirectory holds several test files, one per topic.**  The usual file names
  come from a conventional list that mirrors today's topic files (decision 26).  The list
  is a convention, not a rule: a developer can add whatever other tests a dataset needs,
  and `pypeit_test validate` doesn't check the names.  For example:
  - `unit/`: `test_load_images.py`, `test_frametype.py`, `test_setups.py`,
    `test_metadata.py`;
  - `vet/`: `test_wavelengths.py`, `test_flexure.py`, `test_coadd2d.py`,
    `test_quicklook.py`.

  A dataset has only the files for the topics it covers.  The conventional names keep
  the datasets consistent and searchable.  They also allow one topic to be run across every
  dataset by path, e.g. `pytest tests/datasets/*/*/vet/test_wavelengths.py`, provided
  those datasets' products exist.
- **The helpers live in `src/pypeit_test/helpers/`**, organized by topic: `images.py`,
  `wavecalib.py`, `flexure.py`, `coadd.py`, `datacube.py`, `slitmask.py`, and so on.
  They hold the logic that today is duplicated or generalized inside topic-organized test
  files.  They are part of the harness, so each has its own harness tests (section 5.7).
- **Dataset-specific details stay in the per-dataset tests**: the file names, detectors,
  expected values and regression thresholds (decision 2).

For example, today's `unit_tests/test_load_images.py` sweeps about 20 instruments.  It
becomes a `grab_img` helper plus a short test in each dataset directory (the file name
and shape below are illustrative):

```python
# src/pypeit_test/helpers/images.py
def grab_img(ds, filename, det=1):
    """
    Read and process one raw frame of the dataset ``ds``.
    """
    ...

# tests/datasets/keck_deimos/830G_L_8400/unit/test_load_images.py
from pypeit_test.helpers.images import grab_img

def test_load_image(dataset):
    img = grab_img(dataset, 'DE.20100913.57161.fits', det=3)
    assert img.shape == (4096, 2128), 'DEIMOS detector 3 should have the full-frame shape'
```

The vet tests follow the same pattern.  For example, the RMS table in
`vet_tests/test_wavelengths.py` becomes a `check_wavecalib_rms(dataset, rms_max)` helper.
Each dataset's `vet/test_wavelengths.py` then calls it with its own threshold.

**Vet files declare the steps they depend on.**  Each vet file names the steps whose
products it checks, with a module-level marker:

```python
# tests/datasets/gemini_gmos/GS_HAM_R400_860/vet/test_fluxing.py
pytestmark = pytest.mark.requires_steps('sensfunc', 'flux')
```

- When a step a file depends on did not succeed in this run (according to
  `test_state.json`), the plugin skips that file and reports the reason.  The failure is
  then reported once, at the step, rather than again by every downstream check.
- With `--steps` (section 5.3), only the vet files that depend on the selected steps
  run.  For example, `--steps flux` runs `vet/test_fluxing.py` but not
  `vet/test_wavelengths.py`.
- A vet file without the marker depends on the reduction only.

This marker records which steps a file depends on.  It does not bind tests to datasets;
the directory does that.

**Each test uses data from one dataset only** (decision 3, with its amendment for the
few tests that can't be split).
- **Cross-dataset tests are split.**  Today's tests that span several setups or
  instruments become one test per dataset.  For example, coadd2d offsets for nires+mosfire
  become a nires test and a mosfire test, and `test_echelles` becomes one test in each
  echelle dataset.
- **Comparisons between datasets are dropped or replaced** by checks against stored
  reference values.  The one example is `gd50_coordinates_match_across_datasets`
  (kcwi vs kcrm), which becomes a coordinate check in each dataset.  The reference values
  come from local dev-suite runs of the datasets concerned, done by the developer
  migrating the test (decision 27).
- **Every unit test in `PypeIt-test` uses its dataset's raw data** (decision 20).  A unit
  test that doesn't belongs in the main repo's `pypeit/tests`.  The ones found so far
  (`test_mosaic::transform`, `test_opticalmodel`'s two data-free tests, `test_telluric`)
  move there.
- **The `test_input_files` readers become part of config validation.**  Loading a
  `dataset.toml` parses each of its input files with PypeIt's own input-file classes,
  so every input file is checked whenever the registry is loaded.
- **`ncpu_registration` is dropped.**  It checks that the registry and `test_ncpu.py`
  agree.  That link is now made by the `[[ncpu]]` table in `dataset.toml` and the
  `requires_steps('ncpu')` marker in the dataset's vet file.

**The `dataset` fixture** (`tests/conftest.py`, built on code in the package) identifies
the dataset by searching upward from the requesting test file for the nearest
`dataset.toml`.  No per-dataset `conftest.py` is needed.
- **What it returns**: a `DatasetContext` with `workdir`, `raw_dir`, the parsed
  `config`, and a `scratch` directory.
- **`products_dir`**, where the reduction products are.  This is usually `workdir`.  For
  datasets whose PREP step runs `pypeit_setup` (e.g. `shane_kast_blue/600_4310_d55`), it
  is `workdir/<instrument>_A/`, where today's `PypeItSetupTest` sends the outputs.  The
  QL outputs stay directly under `workdir`.  Tests use `products_dir` rather than
  knowing this rule.
- **File helpers.**  `find_one(pattern)` and `find_all(pattern)` raise a clear error when
  the wrong number of files match, in place of `[0]`/`[1]` on a glob.
- **Paths stay inside the dataset.**  The helpers refuse paths outside the dataset's
  `raw_dir` and `workdir`, which enforces the one-dataset rule.
- **Mini-pipeline tests write to `scratch`**, never into the workdir.
- **`--redux_out`** remains a plugin option, and `workdir` is resolved from it.

**pytest configuration.**  Because of the fixed topic names, many datasets hold a test
file with the same name, e.g. `vet/test_wavelengths.py`.  Setup names such as `1.5_2x3`
and `J0100+2802_…` are not valid Python package names, so the test directories cannot
be made into packages.  The `importlib` import mode set in Phase 2 lets the same-named
modules coexist, and tests import shared code from the installed `pypeit_test` package.

**Running the unit tests from the top level.**  Plain `pytest`, run at the top level of
the checkout, runs the unit tests of every dataset, and nothing else.
- `testpaths = ["tests"]` in `pyproject.toml` makes `pytest` collect from `tests/` only.
  The harness tests live in `src/pypeit_test/tests/` and are run separately (section
  5.7).
- A collection hook in `tests/conftest.py` skips every `vet/` directory unless
  `--redux_out` is given, because vet tests need reduction products.
- A unit test whose dataset's raw data is missing **fails**, with a message naming the
  missing raw directory (decision 20).  Plain `pytest` therefore needs all of
  `RAW_DATA`.  On a machine with only part of it, select the datasets that are present
  by path.
  - The `dataset` fixture raises this failure when the test *runs*, not when it is
    collected.  So `pytest --collect-only` still works without raw data, which CI
    relies on (section 5.7).
- Narrower runs use pytest's own path selection: `pytest tests/datasets/keck_deimos` for
  one instrument, or `pytest tests/datasets/keck_deimos/830G_L_8400` for one setup.
- `pypeit_test unit` with no `-i`/`-s` runs the same tests through the engine, with its
  scheduling, reports and exit code.

`tests/unit/` and `tests/vet/` go away once their tests are migrated.

### 5.2 Configuring a dataset: one TOML file per dataset

Each dataset is configured by one `dataset.toml` (decision 1), kept in the dataset's
directory together with its input files and tests:

```
tests/datasets/<instrument>/<setup>/
    dataset.toml
    <instr>_<setup>.pypeit  [<instr>_<setup>_std.pypeit]
    <instr>_<setup>.sens  .flux  .coadd1d  .coadd2d  .tell  .flex     (as needed)
    unit/                                                              (if any)
        test_load_images.py  test_frametype.py  ...
    vet/                                                               (if any)
        test_wavelengths.py  test_fluxing.py  ...
```

This replaces the per-kind `tests/input_files/<kind>/` directories from the restructure,
and the Python registry dicts.

- **Templates for new datasets.**  `tests/templates/dataset.toml` is a commented
  template listing every step kind and option.  The same directory has template `unit/`
  and `vet/` directories with a starting test file for each common topic.  To add a
  dataset, a developer copies `dataset.toml` and the test files for the topics they need
  into a new `tests/datasets/<instrument>/<setup>/`, and edits them.  The conventional
  topic file names are listed in the templates directory's README.
- **TOML is read with `tomllib`** (standard library for Python ≥3.11).  Duplicate keys
  are a parse error, so a dataset can't silently define the same step twice, as a
  duplicated key in the Python dicts can.
- **Validation.**  A dataclass schema (`src/pypeit_test/config.py`) rejects unknown keys
  and unknown step kinds, and checks that every referenced file exists.

Example, for a dataset with most afterburn steps:

```toml
# tests/datasets/gemini_gnirs_echelle/32_SB_SXD/dataset.toml
instrument = "gemini_gnirs_echelle"
setup      = "32_SB_SXD"
raw        = "gemini_gnirs_echelle/32_SB_SXD"   # relative to RAW_DATA; this is the default
tags       = ["echelle", "nir"]                 # optional, for -k style selection

[[reduce]]                                       # one table per reduce run
pypeit_file = "gemini_gnirs_echelle_32_sb_sxd.pypeit"

[[sensfunc]]
std_file  = "Science/spec1d_*HIP62745*.fits"
sens_file = "gemini_gnirs_echelle_32_sb_sxd.sens"

[[coadd1d]]
file = "gemini_gnirs_echelle_32_sb_sxd.coadd1d"

[[coadd2d]]
file = "gemini_gnirs_echelle_32_sb_sxd.coadd2d"

[[tellfit]]
coadd_file = "pisco_coadd.fits"
file       = "gemini_gnirs_echelle_32_sb_sxd.tell"

[[ql]]
name    = "cooked"
files   = ["N20160127S0001.fits", "N20160127S0002.fits"]
options = { "--setup_calib_dir" = "{calib_dir}" }   # {calib_dir} etc. replace the sentinels
```

Conventions:
- Each `[[kind]]` array of tables is one Step instance.  Several datasets have more than
  one: KCWI has two datacube targets and the QL tests have several runs.
- Stage order is fixed by the step kind.  An optional `after = [...]` adds
  dependencies within the dataset.
- **A dataset with no `[[reduce]]` is data-only.**  It registers raw data used only by
  its `unit/` tests (e.g. `keck_deimos/830G_L_8400`), so every raw directory any test
  touches is a registered dataset.
- **Development tests** (decision 32).  A directory is a dataset only if it holds a
  `dataset.toml`.  `development_test = true` puts the dataset in the development tests,
  which full runs, `-i` and bare `-s` select; without it (the default is false), the
  dataset is an example for users, run only when named as `-s <instr>/<setup>`.
- **Shared raw data**: the four NGPS datasets each set
  `raw = "p200_ngps/1.5_2x3"`.
- **QL calibrations**: `build_ql_calibs` writes into the dataset's own workdir instead of
  the global `REDUX_OUT/QL_CALIB`.  The QL runs that use it are configured on the same
  datasets that produce the calibrations (`keck_nires/ABpat_wstandard`,
  `keck_mosfire/Y_long`), so no dataset depends on another.
- **Migration**: a converter generates every `dataset.toml` from `setups.py`,
  `registry.py` and the input-file directories, and moves the input files.  An
  equivalence check compares the step list from the old dicts with the step list from
  the new files, so nothing is dropped.
- **Which is authoritative until cut-over.**  While `PypeIt-test` still merges changes
  from the dev suite (section 3), the old dicts remain authoritative for every dataset
  they define.
  - The converter regenerates those datasets' `dataset.toml` files after each merge, so
    those files are not edited by hand.
  - A dataset added only in `PypeIt-test` has no dict entry, so its `dataset.toml` is
    written by hand and the converter leaves it alone.
  - At cut-over the dicts are deleted, and every `dataset.toml` becomes authoritative.

### 5.3 Choosing which steps to run for a dataset

These run on the data selected by `-i`/`-s`:
- The test-type positionals map to stages: `unit`, `reduce` (PREP+REDUCE),
  `afterburn`, `ql`, `vet`, and `all`.
- **`pypeit_tests` stays as the one global stage** (decision 9).  It runs the main PypeIt
  repo's own pytest suite (`pypeit/tests`) once, before the dataset jobs, when
  `pypeit_tests` or `all` is requested.  It belongs to no dataset, and `-i`/`-s` don't
  affect it.
- **New `--steps sensfunc,flux,coadd1d`** narrows the run to those step kinds and
  automatically adds what they require.  The vet stage then runs only the vet files
  whose `requires_steps` marker names one of the selected steps (section 5.1).
- **New `--reuse`** skips a required step whose `test_state.json` records a success
  with the same PypeIt version and unchanged inputs (compared by a hash of the input
  files).  This makes "re-run only flux and its vet tests for one setup" a minutes-long
  task.
- **New `--no-deps`** runs exactly the named steps on whatever output already exists.
- **Selection rules are made strict:**
  - `-s` with a bare setup name matches setups of that name across instruments.
  - A filter that matches nothing is an error.
  - `instr/setup` must exist.
- **New `pypeit_test plan ... [--json]`** prints the expanded plans and the `RAW_DATA`
  subdirectories they need, without running anything.  Sections 5.4 and 5.5 build on
  this.
- **New `pypeit_test validate`** loads and validates every `dataset.toml`, including
  parsing its input files, without running anything or needing raw data.  CI runs it
  (section 5.7).

### 5.4 Running all requested tests

`pypeit_test all` (or any subset of stages, instruments and setups):

1. **Load and validate** every `tests/datasets/*/*/dataset.toml`, in sorted order, and
   apply the `-i`/`-s` filters.
2. **Expand** each selected dataset into a TestPlan for the requested stages and steps.
   If `pypeit_tests` was requested, run it now, before the dataset jobs.
3. **Preflight.**  The data manifest is the union of the `raw` directories of the
   selected datasets.  Because every test uses only its own dataset, nothing else is
   needed.
   - Locally, check that they exist; missing data fails just that dataset, not the
     whole run.
   - In the cloud, each dataset downloads its own data in its FETCH stage (section 5.5).
4. **Schedule** each dataset's plan as one job on a pool of `-t N` workers, the slowest
   first.
   - **Timings** (decision 25).  `timings.json` replaces `test_priority_list`.  It
     records each dataset's run time and disk use, as measured on Nautilus.
     - **The authoritative copy** is committed at the top level of the repository.
       Every run uses it to order the datasets, and cloud runs also use it for the disk
       budget (section 5.5).
     - **Every run writes an updated copy**, `REDUX_OUT/timings.json`, with the times
       and disk use it measured.  The committed copy is never changed by a run.
     - **`pypeit_test timings`** compares an updated copy with the authoritative one and
       reports the significant differences.  Those are datasets whose time or disk use
       changed by more than a threshold (relative and absolute, settled in Phase 4),
       and datasets added or removed.  Each run's report includes this comparison.
     - **Updating the authoritative copy is the developer's decision,** made in a pull
       request.  The values are meant to be Nautilus measurements, so an update normally
       comes from a cloud run.  A comparison from a local run is still reported, and the
       developer judges whether it is meaningful.
   - Within a job, the steps run in dependency order, and the dataset's `unit/` and
     `vet/` tests run as their stages come up.
   - pytest runs as
     `pytest <dataset dir>/vet --redux_out … -p no:cacheprovider --junitxml=<workdir>/vet.xml`
     (and likewise for `unit/`).  Results are read from the JUnit XML rather than
     scraped from the console, so several datasets can run their tests in parallel.
5. **Report.**  Aggregate the per-dataset `test_state.json` and JUnit files into the
   text report and CSV, and write the run's `versions.json` and `environment.json`
   (section 5.6).  The exit code counts step *and* pytest failures.

### 5.5 Running in the cloud: one dataset at a time

In a cloud job, each dataset's path is wrapped in four parts:
1. **FETCH** its raw data from the S3 mirror of `RAW_DATA` (decision 17);
2. **process** it: the UNIT through VET stages, as locally;
3. **UPLOAD** its logs and results to S3 (decision 18);
4. **CLEANUP**: delete its raw data and products from the pod.

`pypeit_test --cloud` turns on all three cloud stages.  They can also be set separately:
`--fetch`, `--upload <s3 prefix>` and `--cleanup`.  `gen_kube_devsuite` builds a job
that clones and installs PypeIt and `PypeIt-test` and then runs
`pypeit_test <args> --cloud --upload s3://pypeit/Reports/<run>/`.  The job no longer
copies all of `RAW_DATA` or `CALIBS` up front, and it lets the PypeIt cache fetch
telluric grids on demand.

**The S3 mirror of `RAW_DATA`.**
- Google Drive stays authoritative.  Developers keep adding data there, as now.
- `tools/mirror_raw_data` copies it to S3 (e.g. `s3://pypeit/RAW_DATA/`) with
  `rclone sync`.  It is run by hand before cloud runs, and the bucket is publicly
  readable (decision 33).
- **The same tool syncs `RAW_DATA` to a developer's machine** (decision 28), replacing
  `pypeit_syncraw`, which has remotes hard-coded per developer.
  - It copies from Google Drive, through the developer's own rclone remote, which is
    configured rather than hard-coded.
  - It syncs everything by default, or only the raw directories of chosen instruments
    and setups, using the same selection as `pypeit_test plan --json`.
  - So the code that fills the S3 mirror is also the code that fills a local
    `RAW_DATA`.
- `nautilus/rclone.conf` gains an S3 remote that uses the S3 credentials and endpoint the
  jobs already have.
- The bucket needs about 90 GB.  The old `full_dev_suite_6cpu.yaml` once read
  `s3://pypeit/RAW_DATA`, so a stale copy may already exist; the mirror replaces it.

**What is uploaded.**  Logs and results only (decision 18): each step's log,
`test_state.json`, the JUnit XML files, the text report and CSV, `versions.json`,
`environment.json`, and the run's updated `timings.json` with its comparison.  Reduction
products are never uploaded.

**Difficulties, and how the design handles them:**
1. **Never delete local data.**  CLEANUP deletes only what that job's FETCH stage
   downloaded, as recorded in the dataset's state, and only when `--cleanup` is given.
   A developer's local `RAW_DATA`, which is usually a symlink to shared storage, is
   never touched.  The cloud stages are off by default.
2. **Shared raw directories.**  The four NGPS datasets share one raw directory.  The
   scheduler fetches it once, runs those datasets one after another, and deletes it only
   after the last of them finishes.
3. **Disk space and eviction.**  Kubernetes evicts a pod that exceeds its
   ephemeral-storage limit, losing everything still running.
   - Peak disk use is the raw data plus the products of the datasets running at once,
     plus any data fetched ahead.
   - The disk use of each dataset is already measured (the performance CSV, and later
     the authoritative `timings.json`).  The scheduler uses it to start a dataset only if it fits a disk
     budget (`--disk-budget`), and `gen_kube_devsuite` uses it to size the pod's
     ephemeral-storage request.  That request can be far smaller than today's 450 Gi.
4. **Download latency.**  A worker that waits for its download sits idle.  The scheduler
   fetches the next datasets in the queue while others run, within the disk budget.
   Downloading from S3 inside the cluster also avoids Google Drive's rate limits and
   download quotas.
5. **A stale mirror.**  A dataset added to Google Drive but not yet mirrored can't be
   fetched.  `gen_kube_devsuite` checks the job's data manifest (`pypeit_test plan
   --json`) against the mirror before submitting, and lists anything missing.
6. **Diagnosing failures without products.**  Because only logs and results are
   uploaded, a failure is investigated by reproducing it locally.  `environment.json`
   records every package the job used, so the environment can be matched exactly.
7. **Losing a pod** to eviction, preemption, a node failure or a time limit.
   - Each dataset's results are uploaded as soon as it finishes, so completed work
     survives.
   - `--resume <s3 prefix>` reruns a job, skipping the datasets whose results are already
     in S3.
   - The run's report can be rebuilt from the uploaded per-dataset results
     (`pypeit_test report --from <s3 prefix>`), so it doesn't depend on the pod
     surviving to the end.
8. **Shared caches.**  The PypeIt cache (telluric grids, archived wavelength solutions)
   is shared by all datasets in a pod and is never cleaned up.  It counts toward the
   disk budget.
9. **Nautilus usage policies.**  The cluster expects requests to match actual use.
   Smaller, measured disk requests help; size the CPU and memory requests from the
   timings as well.

Because every dataset is independent, a later step can shard a full run across several
pods, each with its own subset of datasets, and rebuild the report from S3.

### 5.6 Logging and dependency versions

**The harness logs through PypeIt's logger.**  The new engine, and all harness code that
survives cut-over, uses `pypeit.log`.  `runner.main` calls `log.init` with a log file for
the run, and status messages that are now `print()` calls become log calls at the right
level.  Reports, CSV files and JSON results are output files, not log messages, and stay
as direct file writes.  The old runner is deleted at cut-over (Phase 10) and is left as
it is.

**PypeIt records its software environment at startup.**  This is a main-repo change
(decision 19).  It records two levels of detail in two places (decision 21):

| What | Contents | Where |
|---|---|---|
| **Explicit dependencies** | the Python version, the platform, PypeIt's version, and the installed version of each dependency declared in PypeIt's `pyproject.toml` | one marked line in the log, when each script starts |
| **Full environment** | every package installed in the Python environment, with its version, plus the source and commit of any editable or direct-from-git install | a JSON file only, never the log |

- **A new module, `pypeit/pkg/environment.py`.**  It can't go in `pypeit/pkg/version.py`,
  which `setuptools_scm` generates.  It provides three functions (names illustrative):
  - `explicit_dependencies()` returns the first row of the table.  It reads the
    declared dependencies from PypeIt's installed metadata
    (`importlib.metadata.requires('pypeit')`, which is generated from `pyproject.toml`)
    rather than from `pyproject.toml` itself, which regular installs don't include.  It
    parses them with `packaging`, already a PypeIt dependency, and looks up each
    installed version with `importlib.metadata.version`.
    - The 19 core dependencies are always listed; one that isn't installed is reported
      as missing.
    - Dependencies from the optional groups are listed only if installed, each tagged
      with the groups that declare it.  The `dev` group repeats the others, so each
      package appears once.
  - `full_environment()` returns the second row.  It lists every installed distribution
    (`importlib.metadata.distributions()`, the equivalent of `pip freeze`), sorted by
    name.  For editable and direct-from-git installs it adds the source URL and commit
    recorded in the package's `direct_url.json`.
  - `write_environment_file(path)` writes both to a JSON file.
- **`ScriptBase.init_log` uses them.**
  - It logs `explicit_dependencies()` once, as a single line with a fixed marker and a
    JSON payload, at INFO.  The default verbosity (2) logs DEBUG and above to both the
    console and the log file, so the line appears unless a run sets the verbosity to 0
    (WARNING and above only).
  - When the script writes a log file, it also writes the full environment next to it,
    as `<log file stem>.env.json`.  19 scripts write a log file by default (including
    `run_pypeit`, `sensfunc`, `flux_calib`, the coadds, `tellfit` and `collate_1d`); the
    rest do so only with `--log_file`.  A run with no log file writes no environment
    file.
- **`pypeit_version` reports them too.**  It doesn't call `init_log` today.  It gains
  two options: `--dependencies` prints the explicit dependencies, and
  `--environment <file>` writes the environment file.  Both are useful for bug reports.
- **Tests and documentation.**  The new module's tests need no data, so they go in
  `pypeit/tests`.  The change needs a release-notes entry, and the log line, its marker
  and the file format are documented so that other tools can rely on them.
- `io.initialize_header` is left as it is.

**`PypeIt-test` collects them.**
- `pypeit_test versions <directory>` reads a directory tree of step logs and environment
  files.  It writes:
  - `versions.json`: the explicit dependencies from the log lines;
  - `environment.json`: the full environments from the `.env.json` files.

  The engine runs the same code on each dataset's step logs and files when the dataset
  finishes, before CLEANUP.
- Each file lists each distinct environment once and names the datasets that ran in it,
  so a run whose datasets didn't all use the same software is easy to spot.
- Logs from PypeIt versions without the marker are recorded as "unknown" rather than
  treated as errors.
- In a cloud job, both files are uploaded with the logs and results (section 5.5).

### 5.7 Harness tests and continuous integration

`PypeIt-test` holds two kinds of tests, with different purposes and different rules:

| | PypeIt tests | Harness tests |
|---|---|---|
| **What they test** | the PypeIt code | `PypeIt-test`'s own code: the runner, engine, configuration, pytest plugin, helpers and tools |
| **Where they live** | each dataset's `unit/` and `vet/` directories, under the top-level `tests/` | inside the package, in `src/pypeit_test/tests/` |
| **How to run them** | plain `pytest` at the top level (unit), `pytest --redux_out …` (vet), or `pypeit_test` | `pytest --pyargs pypeit_test` |
| **Data** | need raw data (unit) or reduction products (vet); fail without them (decision 20).  A test of PypeIt code that needs neither belongs in the main repo. | no raw data and no reduction products (decision 22) |
| **Where they run** | locally and on Nautilus, by the developer | in GitHub Actions, on every push and pull request, and locally |

**The harness tests** extend today's `test_scripts/test_pypeit_test.py`.  That file
already replaces `subprocess.Popen` and `subprocess.run` with mocks, so it never runs
PypeIt.  But it still needs a real `RAW_DATA` directory, because the runner refuses to
start without one (`test_main.py:781`).  The rule for every harness test is the same: it
builds whatever it needs in a temporary directory.
- **A shared fixture**, in `src/pypeit_test/tests/conftest.py`, creates a fake
  `PYPEIT_TST` tree in `tmp_path`: an empty
  `RAW_DATA/<instr>/<setup>/` directory, or a few small placeholder files, for each
  dataset the test uses, plus any input files it needs.
- **Stub steps** stand in for PypeIt scripts: small commands that succeed, fail or write
  the expected output files on demand.  The engine is tested by scheduling them.
- **Synthetic logs** carry the dependency-version line, in the formats the version
  collector must handle.
- **Files generated, not stored.**  The harness tests generate their inputs in
  `tmp_path` rather than reading static files.  Any static file they do need must be
  declared as package data in `pyproject.toml`, because the tests are part of the
  package.

What the harness tests cover grows with each phase:

| Phase | Harness tests |
|---|---|
| 2 | the existing `test_pypeit_test.py` tests, moved to `src/pypeit_test/tests/test_runner.py` and made independent of a real `RAW_DATA`; `paths.py` |
| 3 | the `dataset.toml` schema and validation, including rejected keys and missing files; the converter and the equivalence check, on small synthetic registries |
| 4 | the strict `-i`/`-s` rules; `TestPlan` expansion and step dependencies; the scheduler, `test_state.json`, `--reuse` and `--no-deps`, with stub steps; JUnit-based reporting and the exit code; `plan --json`; `pypeit_test timings` and its thresholds |
| 5 | the pytest plugin, with pytest's `pytester` fixture: the `dataset` fixture, `DatasetContext` path checks, `find_one`/`find_all`, `requires_steps`, the collection rule for `vet/`, and the fixture's failure for missing raw data (which must not break `--collect-only`) |
| 5–7 | each helper in `src/pypeit_test/helpers/`, as it is written or changed (see "Testing the helpers" below) |
| 8 | the cloud stages, against a local directory standing in for S3: CLEANUP deletes only what FETCH downloaded and never touches a local `RAW_DATA`; reference counting for shared raw directories; the disk budget; `--resume`; `pypeit_test versions` on synthetic logs and environment files |
| any | `tools/sync_devsuite`, in throwaway git repositories with scripted upstream changes |

To keep the cloud stages testable without S3 credentials, FETCH and UPLOAD go through a
small transport interface, with an S3 implementation and a local-directory
implementation.

**Testing the helpers.**  The helpers in `src/pypeit_test/helpers/` are shared by many
datasets' unit and vet tests.  A bug in one, for example a check that can never fail,
silently weakens every test that uses it.  So each helper gets harness tests in
`src/pypeit_test/tests/`, one test module per helper module (e.g.
`test_helpers_images.py` for `helpers/images.py`).  Most helpers call PypeIt on real
data, so the tests work in three ways, depending on what the helper does:
- **Checks on reduction products** (e.g. `check_wavecalib_rms`).  The test builds a
  small synthetic product in `tmp_path` with PypeIt's own classes: a `WaveCalib`,
  `SpecObjs` or `SlitTraceSet` with a few rows of made-up values, written to FITS.  The
  helper then reads a real PypeIt file of the right format, without needing a reduction.
  PypeIt is installed in CI, so this needs no raw data.
- **Readers of raw frames** (e.g. `grab_img`).  Raw formats are instrument-specific and
  can't be faked in general, so the test replaces the PypeIt call that reads the frame
  (e.g. the spectrograph's raw-image reader) with a monkeypatched stub.  It then tests
  the helper's own logic: which file and detector it asks for, how it uses the
  `DatasetContext`, and its error messages.
- **Pure logic** (comparisons, tolerances, file selection).  Tested directly on
  in-memory values.

Rules for every helper test:
- **Show that a check can fail.**  Each check helper is tested with values that should
  pass *and* with values that should fail.  The failure must raise, with a message that
  names what was wrong.  This guards against checks that can never fail, like the
  `assert(cond, msg)` asserts found in `vet_tests/test_datacube.py`.
- **Keep the PypeIt call thin.**  A helper is easier to test when the call into PypeIt
  is a small, separate step from the helper's own logic.  Helpers are written that way.
- **No raw data or reduction products.**  As for all harness tests (decision 22).  How a
  helper behaves on real data is exercised by the PypeIt tests that use it, run locally
  and on Nautilus.  If that proves not enough, real-data helper tests can be added as
  marked tests that are skipped in GitHub Actions, like the other real-data harness
  tests deferred below.

**The CI workflow**, `.github/workflows/ci.yml`:
- **Where it runs.**  Until cut-over, in the temporary public repository; afterward, in
  `pypeit/PypeIt-test`.
- **Setup.**  A matrix over the Python versions PypeIt supports.  Install PypeIt with
  its `dev` extra from its `develop` branch, then `pip install -e .`.
- **What it runs**, all without `RAW_DATA`:
  - `pytest --pyargs pypeit_test`, which runs the harness tests against the installed
    package.  (Plain `pytest` would instead run every dataset's unit tests, which fail
    without raw data.)
  - `pypeit_test -h` and `pypeit_test list`.
  - From Phase 3, `pypeit_test validate`: every real `dataset.toml`, including its
    input files.  That needs no raw data.
  - From Phase 4, `pypeit_test plan --json all`, checking that every selection expands.
  - `pytest tests --collect-only --redux_out <empty directory>`, which imports every
    PypeIt test module, `vet/` included, without running them.

**Testing the harness with real data, if the data-free tests prove limiting.**  These
tests can't show that the harness works with real raw data.  If that becomes a problem,
add harness tests that do use real data: mark them (e.g. `@pytest.mark.realdata`), run
them locally, and skip them in GitHub Actions.  A related option is a separate CI job
that fetches one small dataset (`shane_kast_blue/600_4310_d55`, about 40 MB) from the S3
mirror and runs its whole path.  That job needs the runners to be able to read the
mirror, either because the bucket is publicly readable or through a repository secret.
Decision 33 assumes the bucket is publicly readable.

### 5.8 Open questions

Settled questions move to section 8 as decisions.  Questions 1–7 and 9–11 became
decisions 23–32, and question 8 (running the S3 mirror, and who can read it) became
decision 33.  No questions remain open.

## 6. Implementation plan

Each phase ends with a check that must pass before the next starts.  From Phase 2 on,
each phase is one or more branches in `PypeIt-test`, merged locally into its `develop`
and, from the end of Phase 2, pushed to the temporary public repository.  Each keeps
`pypeit_test all` working.  Checks that run `pypeit_test`, the dev suite, or Nautilus jobs
are run by the developer.  Before a phase starts, the open questions in section 5.8 marked
for it are settled and recorded as decisions in section 8.

**Commits and review** (decision 23).  Every commit in `PypeIt-test` starts its subject
with the phase it belongs to, e.g. `Phase 2: move the testing files with git mv`.  The
team can then pick out one phase's commits with `git log --grep '^Phase 2:'`.  The team
is asked to look at the code at the end of each phase.  Most feedback is expected at
cut-over (Phase 10).

### Phase 0: Commit the plan and merge `agent_file` — **complete (2026-11-23)**

**Status.**  `agent_file` was merged into `develop` (PR #443, `c2568392`), and `develop`
into `dev-suite-restructure` (`42b21b88`).  Verified on 2026-11-23:
- `git diff --stat origin/develop...dev-suite-restructure` lists only
  `claude_prompts/dev-suite-restructure.md`;
- `origin/develop` has `AGENTS.md`, the `CLAUDE.md` pointer, and the `agent_file` changes
  to `README.rst`, `.gitignore`, `source_headless_test.sh` and
  `test_scripts/pypeit_tests.py`;
- `claude_prompts/dev-suite-test-refactor.md` is gone.

The steps, as planned:
1. Commit this document to `dev-suite-restructure` under `claude_prompts/`, and delete
   `claude_prompts/dev-suite-test-refactor.md`.  Share it with the team.
2. **Merge `agent_file` into the dev suite's `develop`**, by the normal PR process.
   - `dev-suite-restructure` branches from `agent_file`.  That branch adds `AGENTS.md`
     and updates `CLAUDE.md`, `README.rst`, `.gitignore`, `source_headless_test.sh` and
     `test_scripts/pypeit_tests.py`.
   - **This step gates Phase 1.**  `PypeIt-test` is seeded from `develop`, so these
     changes, `AGENTS.md` in particular, must be there first.
   - Afterward, merge `develop` into `dev-suite-restructure`.  The branch then differs
     from `develop` only by this plan (section 3).  This works whether the PR is merged
     or squash-merged, because the content is the same.
3. **Check:** `git diff --stat origin/develop...dev-suite-restructure` lists only
   `claude_prompts/` files.

**Work that runs alongside, and does not gate the phases below:**
- **Bug fixes on the dev suite's `bug_fixes` branch.**  Fixes found while planning this
  work are on that branch, which is expected to be merged into `develop` during the
  restructure.  Once merged, the next sync brings the fixes into `PypeIt-test` like any
  other upstream change (section 3).  If the merge happens after the restructure,
  changes to harness files and to unit or vet tests not yet migrated are applied at
  their new paths.  Changes to tests already split into per-dataset files arrive as
  conflicts to port by hand.
- **Environment recording in the main PypeIt repo** (section 5.6), by the normal PR
  process: the new `pypeit/pkg/environment.py`, its use in `ScriptBase.init_log`, its
  tests and documentation, and the new `pypeit_version` options.  The Phase 8 check
  looks for `versions.json` and `environment.json` in the cloud job's results.  (Changed
  at the start of Phase 8: the work goes on PypeIt's `dev-suite-restructure` branch,
  whose PR follows Phase 9, and the check installs PypeIt from that branch.)
- **The `construct_template.rst` path** in the main PypeIt repo.  It points at
  `$PYPEIT_DEV/dev_algorithms/wavelengths/template_files/`, which no longer exists; in
  the current layout it should be `$PYPEIT_DEV/pypeitdev/wavelengths/template_files/`.
- **Regular dev-suite runs.**  The team keeps running the existing suite on the dev
  suite's `develop` throughout.  Those runs provide the reference results that the new
  engine is compared against (Phases 4 and 9).

### Phase 1: Seed `PypeIt-test` — **complete (2026-12-07)**
1. Clone the dev suite's `develop` as `PypeIt-test` and rename the remote to `devsuite`
   (section 3).
2. Add `PypeIt-test` to the VS Code workspace, alongside the dev suite.
3. Keep `PypeIt-test` local: it has no remote other than `devsuite` until the end of
   Phase 2.
4. **Check:** `git merge-base HEAD devsuite/develop` is `devsuite/develop` itself, i.e.
   the two share history.

### Phase 2: Restructure and package (section 4) — **complete (2026-12-08)**
1. Make commits 1–5 of section 4's commit sequence.
2. Write `tools/sync_devsuite` and do a first sync from `devsuite/develop`.
3. Create the temporary public repository in a personal GitHub account, add it as
   `PypeIt-test`'s `origin`, and push.  This is the first time `PypeIt-test` leaves the
   local machine, and the first CI run.
4. **Check:** section 4's verification list, including CI and one Nautilus job against
   the temporary repository.

### Phase 3: Dataset configuration — **complete (2026-12-09)**
1. Add `src/pypeit_test/config.py`: the dataclass schema, the TOML loader and the
   validation, with the `pypeit_test validate` command.  Validation includes parsing
   every input file with PypeIt's input-file classes, which replaces the
   `test_input_files` readers.
2. Add the templates in `tests/templates/`: `dataset.toml`, `unit/` and `vet/` starter
   files, and the README with the conventional topic file names.
3. Write the converter and the equivalence check.  Generate every `dataset.toml`.
4. Move the input files into `tests/datasets/<instr>/<setup>/` in their own commit.
   Then point the old runner's file lookups at the new locations.
5. Add `sync_devsuite`'s converter step, and the config validation to CI.
6. Add harness tests for the schema, the validation, the converter and the equivalence
   check, using small synthetic datasets and registries (section 5.7).
7. **Check:**
   - the harness tests pass in CI;
   - the equivalence check passes for all 247 setups;
   - the old runner's `reduce afterburn ql` passes on a handful of setups that cover
     every input-file kind;
   - a test sync with a dummy upstream change to a `.pypeit` file applies it in the
     dataset directory.

### Phase 4: New engine — **complete (2026-12-10)**
1. Add `src/pypeit_test/steps.py`, porting each `PypeItTest` subclass to a `Step` with
   `requires`, `inputs()`, `command()` and `outputs()`.
2. Add `TestPlan`, the worker-pool scheduler, `test_state.json`, and JUnit-based
   reporting.  The exit code counts step and pytest failures.
3. Add the authoritative top-level `timings.json`, seeded from `test_priority_list` and
   the performance CSV of a recent Nautilus run.  Have every run write
   `REDUX_OUT/timings.json`.  Add `pypeit_test timings` and its significance thresholds,
   and include its comparison in each run's report (section 5.4).
4. Add the CLI behind `--engine new`:
   - the strict `-i`/`-s` rules;
   - `--steps`, `--reuse` and `--no-deps`;
   - `plan [--json]`;
   - the global `pypeit_tests` stage.
5. Log through `pypeit.log` in all new engine code (section 5.6).
6. Move the QL calibrations into each dataset's workdir (`build_ql_calibs`).
7. **Settle open question 1** (section 5.8), record the answer as a decision, and
   implement running tests on unregistered datasets.  Add harness tests for it, using a
   fake raw directory that isn't in the registry.  *Settled as decision 32: every
   dataset has a committed `dataset.toml`, and the `development_test` flag decides
   whether it is part of the development tests.*
8. Add harness tests for the engine, using stub steps in a fake `PYPEIT_TST` tree:
   the selection rules, plan expansion and step dependencies, the scheduler,
   `test_state.json`, `--reuse` and `--no-deps`, reporting and the exit code,
   `plan --json`, and `pypeit_test timings` on synthetic timing files (section 5.7).
   Add `pypeit_test plan --json all` to CI.
9. **Check:**
   - `pytest --pyargs pypeit_test` passes, locally and in CI, without raw data;
   - a dataset without `development_test = true` (e.g. a hand-written `dataset.toml` for
     a raw setup in `RAW_DATA` that has none) is left out of a full run and of `-i`, and
     `pypeit_test reduce --engine new -s <instr>/<setup>` runs it;
   - on a local subset, `--engine new` reproduces the `reduce afterburn ql` results of a
     local `--engine old` run of the same datasets with the same PypeIt version: the same
     steps pass, with products in the same places.  The subset is the four datasets of
     Phase 3's check (`shane_kast_blue/600_4310_d55`, `gemini_gnirs_echelle/32_SB_SXD`,
     `keck_deimos/830G_M_8500`, `gemini_gmos/GS_HAM_R400_860`), which between them run
     every step kind except the datacube steps.  Optionally, the gaps can be narrowed
     with `keck_nires/ABpat_wstandard` (the QL calibrations built in the dataset's own
     `QL_CALIB`), `keck_lris_red/long_600_7500_d560` (`ignore_calibs`),
     `keck_kcrm/large_rl` (the datacube steps) and `p200_ngps_u/1.5_2x3` (a shared raw
     directory with `pypeit_setup`), checked on whether they pass and where their
     products land;
   - `plan --json` lists the right raw directories for a few selections;
   - a run writes `REDUX_OUT/timings.json`, and its report includes the comparison with
     the authoritative copy.

   **The full-suite comparison moves to Nautilus.**  A full local run isn't practical, so
   the comparison over the whole registry is made on Nautilus instead, as soon as the
   other checks pass.  It doesn't block Phase 5, but it must pass before the new engine
   becomes the default (Phase 9).
   - **How:** two Nautilus jobs on the same PypeIt commit, one with today's defaults
     (`all`, the old engine) and one with `'all --engine new'` passed through
     `gen_kube_devsuite`'s additional arguments.  Running `all`, rather than only
     `reduce afterburn ql`, also runs the vet tests on the new engine's products,
     which is the strongest check that the products are where the tests expect them.
   - **Pass criteria:** the same steps pass in both, all 337 of them on a clean
     run; the vet tests give the same results; and any step that fails only under the
     new engine is explained (e.g. a missing expected output the old engine didn't
     check for) and fixed, in the step's `outputs()` or in the dataset.
   - **What it adds over the local subset:** the expected-output checks on every
     dataset (e.g. the `spec2d` check on all 250 reductions); the datacube steps, the
     QL calibrations built by `build_ql_calibs`, `calib_only`, and the NGPS datasets'
     shared raw directory; and the scheduling, failure handling, report, exit status
     and timings comparison at full scale.
   - **Upload limitations:** until Phase 8, the job uploads only the report and the
     performance CSV, not `pypeit_test.log`, `test_state.json` or the updated
     `timings.json`.  The report holds the timings comparison, and the CSV holds the
     measurements, so this is enough for the comparison.

### Phase 5: pytest infrastructure and a pilot dataset — **complete (2026-12-10)**
1. Add to `tests/conftest.py`, with the code behind it in the package:
   - the `dataset` fixture and `DatasetContext` (`workdir`, `products_dir`, `raw_dir`,
     `config`, `scratch`, `find_one`/`find_all`, path checks);
   - `--redux_out`;
   - the `requires_steps` marker handling;
   - the collection rule for top-level runs: `vet/` directories only with
     `--redux_out`;
   - a clear failure naming the raw directory when a unit test's raw data is missing,
     raised by the `dataset` fixture when the test runs, not at collection (section 5.1).
2. Create `src/pypeit_test/helpers/` with the first helper modules, and their harness
   tests, using synthetic PypeIt products and stubs for the raw-frame readers ("Testing
   the helpers", section 5.7).  Set up the shared fixtures that build synthetic
   products, so later helpers can reuse them.
3. Pilot with `shane_kast_blue/600_4310_d55`, the dataset with the most vet coverage:
   - migrate all of its unit and vet tests into its `unit/` and `vet/` directories;
   - split the tests it shares with gnirs and deimos;
   - wire the UNIT and VET stages into the new engine.
4. Start a migration ledger, a table in `tests/MIGRATION.md`.  It maps every old test
   function to its new location(s), marked as dropped or moved where applicable.
   - Until Phase 7 finishes, the tests not yet migrated in `tests/unit/` and
     `tests/vet/` run only under `--engine old`, as global pytest runs.  The new engine
     runs only the migrated per-dataset tests.
5. Add harness tests for the plugin with pytest's `pytester` fixture: the `dataset`
   fixture, the `DatasetContext` path checks, `find_one`/`find_all`, `requires_steps`,
   the collection rule for `vet/`, and the fixture's failure for missing raw data
   (section 5.7).
6. **Check:**
   - the new harness tests pass in CI, including a passing and a failing case for each
     check helper;
   - `pypeit_test all --engine new -i shane_kast_blue -s 600_4310_d55` runs this
     dataset's unit and vet tests, in minutes;
   - `--steps flux --reuse` runs only the flux step and its vet files;
   - plain `pytest` at the top level runs the pilot's unit tests (and no harness tests),
     and the pilot's unit tests fail with a clear message if its raw data is moved away;
   - the old global vet run still passes for the rest.

### Phase 6: Migrate the vet tests — **complete (2026-12-14)**
1. One instrument, or a few, per branch.  For each test function:
   - move its logic into `src/pypeit_test/helpers/` if more than one dataset uses it,
     and add or update that helper's harness tests (section 5.7);
   - write the per-dataset tests in the topic files, with `requires_steps` markers;
   - split cross-dataset tests;
   - replace fragile references with `find_one` and reference values; take any new
     reference values from a local dev-suite run of the dataset (decision 27);
   - move mini-pipeline tests to `scratch`;
   - remove the old test from `tests/vet/`;
   - update the ledger.
2. Sync from the dev suite before each branch.  Port any conflicting upstream vet-test
   changes into the new files.
3. **Check, per branch:** the migrated datasets pass under `--engine new`; every helper
   the branch adds or changes has harness tests, which pass in CI; and the ledger has no
   unmapped entries for them.  **At the end:** `tests/vet/` holds no tests.

### Phase 7: Migrate the unit tests — **complete (2026-12-14)**

**Status.**  The four batches were merged into `develop` (`e149f903`).  The unit tests
that need no data were moved to PypeIt's `dev-suite-restructure` branch (`7cba9d91d`,
`b39f80b04`).  Its PR is deferred until Phase 9 is complete, so that it collects all
of the restructure's changes to the main repo.

The steps, as planned:
1. Same procedure, into `unit/`, including harness tests for every helper added or
   changed.  Add data-only datasets for the roughly 15 raw directories used only by unit
   tests.  Split the generic sweeps (`test_load_images`,
   `test_setups`, `test_spectrographs`, `test_construct_basename`) into per-dataset
   files.
2. Move every unit test that doesn't use its dataset's raw data to the main PypeIt repo,
   in a main-repo PR.  The ones known so far are `test_mosaic::transform`, the two
   `test_opticalmodel` tests and `test_telluric`; migration may find more.
3. **Check:** `tests/unit/` holds no tests, the ledger is complete, and, with all of
   `RAW_DATA` present, both `pypeit_test unit --engine new` and plain top-level `pytest`
   pass.

### Phase 8: Cloud — **complete (2026-12-18)**

**Status.**  The five batches (8a: the mirror; 8b: FETCH, UPLOAD, CLEANUP and the disk
budget; 8c: result records, `--resume` and `report --from`; 8d: the environment
summaries; 8e: `gen_kube_devsuite`) were merged into `develop` (`87d0c5d3`).  The
environment recording is on PypeIt's `dev-suite-restructure` branch (`46f453192`,
`88a562f79`), whose PR follows Phase 9.  The harness tests pass in CI.  On Nautilus, a
`shane_kast_blue` job (`reduce vet`, PypeIt from `dev-suite-restructure`) downloaded
39.8 MiB from the mirror, passed, uploaded each dataset's logs, results and environment
summaries and the run's files, and deleted each dataset's raw data and products as it
finished.  It also led to three fixes: argument parsing on Python 3.11, a hint to set
`ENDPOINT_URL` when `aws` fails without an endpoint, and cloning PypeIt with its tags
(a shallow clone gave it the version `0.1.dev1`); the run now also records the
PypeIt-test commit.  Sharding (step 6) is deferred.  The other two Nautilus checks, a
resumed job and a full `all` job, were moved to Phase 9 (2026-12-18), whose full cloud
run covers both.

**Decisions at the start (2026-12-14).**  The bucket serves public-read objects
anonymously but refuses anonymous listing, so:
- `tools/mirror_raw_data` uploads with public-read ACLs and writes a public
  `RAW_DATA/manifest.json`, listing every file's path, size and MD5.  FETCH downloads
  the files the manifest lists, over HTTPS, without credentials.  The manifest also
  gives the raw sizes for the disk budget and the stale-mirror check.
- The mirror and the local sync use `rclone`, UPLOAD uses `aws s3 cp` with the pods'
  credentials, and FETCH uses the standard library: no new Python dependency.
- `nautilus/gen_kube_mirror` writes a job that runs the mirror inside the cluster.
- The environment recording goes on PypeIt's `dev-suite-restructure` branch, and the
  Phase 8 Nautilus check installs PypeIt from it.
- `--disk-budget <GiB>` is unlimited by default; a dataset's footprint is its raw size
  plus its product disk use, plus a reserve for the PypeIt cache.
- Sharding is deferred.

The steps, as planned:
1. Add `tools/mirror_raw_data` and the S3 remote in `nautilus/rclone.conf`.  Mirror
   `RAW_DATA` to S3, as settled by decision 33.  Give the tool its local mode
   (Google Drive to a developer's `RAW_DATA`, whole or by instrument and setup), and
   delete `pypeit_syncraw` (decision 28).  Add harness tests for its selection logic,
   with rclone stubbed out.
2. Add the FETCH, UPLOAD and CLEANUP stages and `--cloud`/`--fetch`/`--upload`/
   `--cleanup` (section 5.5), including:
   - the disk budget and fetching ahead;
   - reference counting for shared raw directories;
   - recording what FETCH downloaded, so CLEANUP deletes only that;
   - `--resume` and `pypeit_test report --from`;
   - a transport interface for FETCH and UPLOAD, with S3 and local-directory
     implementations (section 5.7).
3. Add `pypeit_test versions` and the per-dataset collection of `versions.json` and
   `environment.json` (section 5.6).
4. Add harness tests for all of the above, using the local-directory transport and
   synthetic logs and environment files (section 5.7).
5. Change `gen_kube_devsuite`:
   - run `pypeit_test --cloud` with the S3 upload prefix, instead of copying `RAW_DATA`
     up front;
   - drop the `CALIBS` copy, and let the PypeIt cache fetch telluric grids;
   - check the data manifest against the mirror before submitting;
   - size the ephemeral-storage request from the measured disk use.
6. Optionally, add sharding.
7. **Check:**
   - the new harness tests pass in CI;

   **and on Nautilus, against the temporary repository:**
   - a `shane_kast_blue` job downloads about 40 MB from the mirror, passes, uploads its
     logs, results, `versions.json`, `environment.json` and updated `timings.json`, and
     leaves no raw data or products on the pod;
   - a job interrupted partway and rerun with `--resume` completes without repeating
     the finished datasets;
   - a full `all` job passes and matches the local new-engine results.

### Phase 9: New engine by default
1. Make `--engine new` the default, keeping `--engine old` for the remaining
   comparisons.
2. **Check:** full local and cloud `all` runs pass.  The ledger shows every old check
   accounted for.  Also, moved from Phase 8 (2026-12-18):
   - the cloud `all` job matches the local new-engine results;
   - a cloud job interrupted partway (e.g. by deleting its pod, so that Kubernetes
     starts another, or by rerunning it with `--resume`) completes without repeating
     the datasets already finished.

### Phase 10: Cut-over
1. **Freeze test development in the dev suite.**  Announce a date after which new
   datasets and tests go to `PypeIt-test`.
2. **Do the final sync** from `devsuite/develop` and port what it flags.
3. **Remove the old harness from `PypeIt-test`**: the dicts, `setups.py`, `registry.py`,
   the old engine's code path and its `print()`-based reporting, `pypeit_tests.py`, the
   converter, `test_priority_list`, `tools/sync_devsuite`, `--engine`, the migration
   ledger `tests/MIGRATION.md` (decision 30), and the empty `tests/unit/` and
   `tests/vet/`.  `runner.main` stays as the entry point of the `pypeit_test` command,
   now with only the new engine behind it.  Rewrite the README and AGENTS for the final
   layout.
4. **Add the documentation directory** (decision 29).  A top-level `doc/` holds
   `PypeIt-test`'s documentation, written to be included in PypeIt's own documentation:
   - **The user-facing material:** installing `PypeIt-test`, running `pypeit_test`,
     adding a dataset, the cloud workflow, and the harness tests.  `README.rst` keeps a
     short overview and points to `doc/`.
   - **Release notes**, in place of the carried-over `CHANGES.rst`, which is removed.
     They start at publication and follow PypeIt's practice of one file per release.

   `doc/` is already in the history keep-list used in the next step.
5. **Clean the history** in a fresh clone (section 3, "Cleaning the history"), with the
   keep-list extended for any new top-level paths.  Check the `git log --follow` counts
   and run `pypeit_test` on one dataset from the cleaned clone.  This permanently ends
   merging from the dev suite.
6. **Publish** by pushing the cleaned history to a new, empty `pypeit/PypeIt-test`.
   - CI now runs there.
   - Change the default `--dev_fork` in `gen_kube_devsuite` to the new repository.
   - The first release-notes entry in `doc/` records the publication.
   - Remove the pre-release note from the README.
   - Delete the temporary personal repository.
7. **Branches after cut-over: `develop` now, `main` at the next PypeIt release.**
   - **The convention to match.**  The dev suite has a stable `main` branch, paired with
     PypeIt's `release` branch, and a `develop` branch, paired with PypeIt's `develop`.
     `PypeIt-test` follows the same convention.
   - **At publication, `PypeIt-test` has only `develop`**, which is also its default
     branch on GitHub.  It is built and tested against PypeIt's `develop`, so it isn't
     yet a valid partner for PypeIt's `release` branch.
   - **Its `main` is created by hand at the next update of PypeIt's `release` branch**,
     from the `PypeIt-test` `develop` commit that passes against that release.  From
     then on, `main` is updated at each PypeIt release, as the dev suite's `main` is
     today.  The GitHub default branch then switches to `main`, as in the dev suite.
   - **Until then, the dev suite's `main` keeps testing PypeIt's `release` branch**, for
     example for bug fixes made on `release`.  So the dev suite's `main` keeps its testing
     code until `PypeIt-test` has a `main`: step 9.2 removes it from the dev suite's
     `develop` only.  It leaves `main` when `main` is next updated from `develop`, after
     `PypeIt-test`'s `main` exists.
   - `gen_kube_devsuite` already defaults to the `develop` branch of both repositories
     (`-p/--pypeit_branch`, `-d/--dev_branch`), so nothing changes there.
   - **CI follows the same pairing.**  Until `main` exists, CI installs PypeIt's
     `develop`.  Once it does, CI on `main` installs PypeIt's `release` branch, and CI on
     `develop` keeps installing PypeIt's `develop`.
   - **`main` eventually pins a minimum PypeIt release** in its `pypeit[dev]` requirement
     (decision 24).  `develop` stays unpinned.
8. **Main PypeIt repo.**  Switch every reference to dev-suite data, input files or test
   paths to `PYPEIT_TST` and the per-dataset layout, and add a release-notes entry.
   These changes go to PypeIt's `develop`.  Its `release` branch keeps its `PYPEIT_DEV`
   references, matching the dev suite's `main`, and picks the changes up at its next
   update, which is also when `PypeIt-test` gets its `main` (step 7).  The references:
   - `doc/scripts/make_example_files.py`, whose `.pypeit` files are now at
     `tests/datasets/<instr>/<setup>/`;
   - the `doc/dev/*config.rst`, `*frames.rst` and `slitmask_ids.rst` pages, which point
     at `${PYPEIT_DEV}/unit_tests/...` and now need the matching dataset `unit/`
     directories;
   - **the documentation sync** (decision 29).  Today `doc/Makefile` fetches one file,
     the dev suite's `README.rst`, from its `main` branch on GitHub (with `wget`, into
     `doc/include/dev_suite_readme.rst`).  It instead fetches `PypeIt-test`'s `doc/`
     directory.
     - Fetching a directory rather than one file needs a different mechanism, e.g. a
       GitHub archive of `doc/`, or a list of files; it is chosen when the PR is written.
     - The source follows the branch pairing in step 7.  PypeIt's `develop` docs pull
       `PypeIt-test`'s `develop` from cut-over.  PypeIt's `release` docs keep pulling the
       dev suite's `main` README until `PypeIt-test` has a `main`, then switch to it.
     - The PypeIt pages that include the dev-suite README are updated to include the new
       pages instead;
   - `pypeit/data/tests/copy_cooked_files.src`, which copies from
     `$PYPEIT_DEV/REDUX_OUT`.
9. **Dev suite.**
   1. Merge `dev-suite-restructure` into `develop`, which brings this plan into
      `claude_prompts/` as part of the historical record (decision 12).  Then delete the
      branch.
   2. Remove the testing code and inputs from the dev suite's `develop` (its `main` keeps
      them until `PypeIt-test` has a `main`; step 7).  Nothing else in the dev suite is
      moved or reorganized.  Rewrite the testing sections of `README.rst` and `AGENTS.md` to point
      at `PypeIt-test`, and drop the test-related patterns (`nautilus/...`,
      `unit_tests/*.sorted`) from `.gitignore`.  The dev suite keeps `PYPEIT_DEV` for the
      development-only material.
      - **Removed**, because they now live in `PypeIt-test`: `test_scripts/`,
        `unit_tests/`, `vet_tests/`, the seven `*_files/` directories, `nautilus/`,
        `pypeit_test`, `pypeit_syncraw`, `build_ql_calibs`, `source_headless_test.sh`
        and `test_priority_list`.
      - **Top level afterward**, as tracked on `develop` (git-ignored local data such as
        `RAW_DATA` is not shown):
        ```
        PypeIt-development-suite/
        ├── .claude/                  # agent skills (decision 11)
        ├── .gitignore
        ├── AGENTS.md
        ├── CHANGES.rst
        ├── CLAUDE.md
        ├── README.rst                # points at PypeIt-test for testing
        ├── REDUX_OUT_C/
        ├── claude_prompts/           # including this plan, from step 9.1
        ├── deprecated/
        ├── fix_xshooter_names.py
        ├── pypeitdev/
        ├── pyproject.toml            # these three package pypeitdev
        ├── setup.cfg
        ├── setup.py
        ├── reports/
        ├── sensfunc_archive/
        └── wavecalib/                # stays (decision 8)
        ```
   3. Rewrite the skills that operate on the test suite (`add-devsuite-setup`,
      `run-dev-suite`, and the dev-suite parts of `new-spectrograph`) for `PypeIt-test`
      and the new engine.
10. **Check:**
   - a fresh clone of `pypeit/PypeIt-test`, installed with `pip install -e .` over a
     `pypeit[dev]` install, passes
     `pypeit_test all` locally and on Nautilus, and its CI passes;
   - the main repo's `cd doc ; make html` builds with `PYPEIT_TST` set;
   - the acceptance criteria in section 7 are all met.

## 7. Acceptance criteria

- **Coverage parity.**
  - The new engine runs the same step set as the old dicts, checked by the equivalence
    test.
  - Every check in the old `unit_tests/` and `vet_tests/` has a counterpart in some
    dataset's `unit/` or `vet/` directory, or has moved to the main PypeIt repo.
  - A full `pypeit_test all` passes on the new engine.
- **Single-dataset turnaround.**
  `pypeit_test reduce afterburn vet -i shane_kast_blue -s 600_4310_d55` finishes in
  minutes and runs exactly that dataset's tests.
- **Narrow re-runs.**  `pypeit_test afterburn vet --steps flux --reuse -i gemini_gmos`
  re-runs only the flux step and the vet files that depend on it.
- **Unregistered datasets.**  A developer can run `pypeit_test` stages on a setup that
  is in `RAW_DATA` but not registered, in the way settled in Phase 4.
- **Unit tests from the top level.**  With all of `RAW_DATA` present, plain `pytest` at
  the top level runs every dataset's unit tests, and only those.  A unit test whose raw
  data is missing fails, naming the missing directory.
- **Small, clean cloud jobs.**  A cloud job for `shane_kast_blue` downloads about 40 MB,
  not 90 GB, uploads its logs, results, `versions.json` and `environment.json`, and
  leaves no raw data or reduction products on the pod.  (The shared PypeIt cache stays,
  by design; section 5.5.)
- **Timings.**  Every run writes `REDUX_OUT/timings.json` and reports how it differs from
  the authoritative top-level `timings.json`.
- **Recorded environment.**  Every PypeIt script that calls `init_log` logs its explicit
  dependencies, and one that writes a log file also writes its full environment next to
  it.  Every test run writes `versions.json` and `environment.json`.
- **Packaged and tested.**  `PypeIt-test` installs with `pip install -e .`, and the
  `pypeit_test` command runs from any directory.  The harness tests cover each harness
  component and every helper, need no raw data, and pass in CI with
  `pytest --pyargs pypeit_test`.  Each check helper is tested with values that should
  fail as well as values that should pass.
- **Self-containment.**
  - Every unit and vet test lives in a dataset directory under `tests/`.  The only other
    tests are the harness tests, in `src/pypeit_test/tests/`.
  - None of them reads outside its own dataset; the `DatasetContext` path checks
    enforce this.

## 8. Decision points

### 1. Configuration format
- **Question:** How should each dataset's test configuration be written?
- **Options considered:**
  - one TOML file per dataset;
  - Python modules (e.g. one `tests/datasets/<instr>.py` per instrument);
  - the current Python dicts in `test_setups.py`.
- **Decision:** one TOML file per dataset, plus a template that developers copy and edit
  to add a new dataset.
- **Rationale:** a per-dataset TOML file is easy to read and edit, and the template makes
  adding a dataset a copy-and-edit task.

### 2. Regression thresholds
- **Question:** Should the expected values in the vet tests (wavelength RMS tables,
  flexure offsets, slit counts) move into `dataset.toml` as data, or stay in the test
  code?
- **Options considered:**
  - move them into `dataset.toml`, so that one generic vet test could serve many
    datasets;
  - keep them in the vet tests.
- **Decision:** keep them in the vet tests for now, and revisit as development proceeds.
- **Rationale:** this follows from decision 5.  Each dataset has its own vet test files,
  which are the natural place for its expected values, and the shared logic lives in the
  helpers.

### 3. Cross-dataset tests
- **Question:** Should tests that use data from more than one instrument/setup be kept?
- **Options considered:**
  - keep them, in a cross-dataset stage that runs after all datasets finish and only when
    every dataset involved succeeded;
  - split them so that each test needs data from only one instrument/setup.
- **Decision:** split all tests so that each test needs data from only one
  instrument/setup.
- **Rationale:** with every test bound to a single dataset, each dataset is a
  self-contained testing path.  Its tests can run as soon as its reduction finishes, and a
  run (or cloud download) for one dataset never needs another.
- **Amendment (2026-12-10, Phase 6 batch F):** a few tests can't be split without losing
  what they test: fluxing and coadding the VIS and NIR arms of X-Shooter together, and
  cross-fluxing its two standard stars (and, in batch C, the HIRES flux/coadd test).
  Such a test stays in one dataset, which lists the other datasets in `depends_on`; the
  test names the ones it reads with `requires_datasets` and reaches them through
  `dataset.dependency(name)`.  The engine runs that dataset's vet tests after those
  datasets finish.  The test runs only if every dataset it reads is part of the same
  `pypeit_test` run and succeeded in it; otherwise it is skipped, and the report and log
  give the reason.  Datasets are never added to a run to satisfy a dependency, so a run
  or cloud download for one dataset still needs no other.  Use it only when a test
  can't be split.

### 4. Data environment variable
- **Question:** Once the tests leave the dev suite, should `PYPEIT_DEV` still mean "the
  directory that contains `RAW_DATA`", or should `PypeIt-test` get its own variable?
- **Options considered:**
  - keep `PYPEIT_DEV` for both repositories;
  - give `PypeIt-test` its own variable.
- **Decision:** migrate now; `PypeIt-test` uses `PYPEIT_TST`.
- **Rationale:** the two repositories will coexist, so the two locations have to be told
  apart in any case.

### 5. Where the unit and vet tests live
- **Question:** How are unit and vet tests bound to a dataset?
- **Options considered:**
  - keep the tests organized by topic, and bind each to its datasets with a pytest
    marker (e.g. `@pytest.mark.dataset('instr/setup')`) that a collection hook uses to
    select them;
  - place the tests inside each dataset directory, with shared helper functions for
    common functionality.
- **Decision:** for both unit and vet tests, place them inside each dataset directory,
  with a set of shared helper functions (now in `src/pypeit_test/helpers/`,
  decision 16).  For example, `grab_img` becomes a central helper, and each dataset has
  its own `test_load_image`.
- **Refinement:** each dataset directory has a `unit/` and a `vet/` subdirectory, each
  holding several test files named by topic from a conventional list (e.g.
  `vet/test_wavelengths.py`; decision 26).  This replaces the single `test_unit.py` and `test_vet.py`
  files proposed at first.
- **Rationale:** a dataset directory then holds everything about that dataset, its
  configuration, input files and tests.  The helpers keep the shared logic in one place.
  A single test file per stage would grow too large for datasets that are tested in many
  ways.  Topic files keep each dataset's tests organized, and the conventional names keep
  them consistent across datasets.

### 6. Where the development happens
- **Question:** Should the refactor be done as a series of PRs in
  `PypeIt-development-suite`, or in the new `PypeIt-test` repository?
- **Options considered:**
  - a series of PRs in the dev suite, splitting out the testing code afterward;
  - a new `PypeIt-test` started from scratch;
  - a new `PypeIt-test` seeded from the dev suite with its history intact.
- **Decision:** develop in `PypeIt-test`, seeded from the dev suite with its history
  intact, kept locally at first, and synced with the dev suite by merging until cut-over.
  The team has agreed.  How it is seeded is decision 13.
- **Rationale:**
  - Refactoring in the dev suite would move roughly 300 input files and 50 test files
    into per-dataset directories, then move them a second time when the repo is split.
  - Starting from scratch would lose the input files' history.  It would also require
    every change made in the dev suite during the refactor to be copied by hand.
  - Seeding from the dev suite keeps that history and lets its ongoing development be
    merged in.

### 7. Scope of the restructure
- **Question:** `PypeIt-test` deletes the development-only material.  Should the
  restructure still move that material into a `dev/` directory and update the dev
  suite's documentation?
- **Options considered:**
  - the full restructure: `tests/` and `dev/`, plus the dev-suite README, AGENTS and
    skills updates;
  - only the testing half.
- **Decision:** restructure only the testing half, and delete the development-only
  material from `PypeIt-test`.
- **Rationale:** the `dev/` moves, their `.gitignore` patterns, the `REDUX_OUT_C/`
  question and the dev-suite documentation updates would all be thrown away.  At
  cut-over, the dev suite's testing code is simply removed; its development-only material
  stays where it is (Phase 10, step 9.2).

### 8. `wavecalib/`
- **Question:** What happens to `wavecalib/` (wavelength-calibration tests with 23 MB of
  reference data, no RAW_DATA)?  Neither of its tests is runnable, and its data is not a
  RAW_DATA dataset.
- **Options considered:**
  - drop it from `PypeIt-test`;
  - fix it and keep it as data-only datasets;
  - treat it as development material.
- **Decision:** drop it from `PypeIt-test`.  It stays in the dev suite, including after
  cut-over: it is not among the testing files removed from the dev suite in Phase 10,
  step 9.2.
- **Rationale:** it hasn't run in a long time, and the per-dataset vet wavelength tests
  cover wavelength solutions.  Dropping it also takes the cleaned history from 23.8 MiB
  to 1.88 MiB.

### 9. The `pypeit_tests` test type
- **Question:** The current `pypeit_tests` type, also run by `all`, runs the main PypeIt
  repo's own pytest suite.  It belongs to no dataset.  Keep it?
- **Options considered:**
  - keep it as a global stage;
  - drop it and leave the PypeIt suite to developers and CI.
- **Decision:** keep it as the one global stage, run once before the dataset jobs.
- **Rationale:** `pypeit_test all` stays a single command that checks everything.

### 10. Cloud testing during development
- **Question:** Nautilus jobs clone from GitHub, but `PypeIt-test` stays unpublished
  until cut-over, and its history is cleaned before it is published.  How is the cloud
  path tested in the meantime?
- **Options considered:**
  - a temporary private GitHub repository used only by Nautilus;
  - a temporary public repository in a personal GitHub account, accepting no pull
    requests;
  - local runs only, testing the cloud path at cut-over.
- **Decision:** a temporary public repository in a personal GitHub account, accepting no
  pull requests, created at the end of Phase 2.  It is deleted at cut-over.  It also
  hosts CI until then (section 5.7).
- **Rationale:** it isn't clear how Nautilus would be given access to a private
  repository.  A public repository needs no credentials.  Its history is the dev suite's,
  which is already public.

### 11. Where the agent skills live
- **Question:** `.claude/skills/` in the dev suite holds skills for all PypeIt
  development (`add-devsuite-setup`, `run-dev-suite`, `new-spectrograph`,
  `add-parameter`, …).  `PypeIt-test` would inherit a copy, leaving two copies to
  diverge.  Where do they live after the split?
- **Options considered:**
  - keep them in one repository, with the others pointing at it;
  - move them to the main PypeIt repo;
  - split them by the repository each one operates on.
- **Decision:** they stay in the dev suite and are not copied into `PypeIt-test`.  The
  dev suite stays in the VS Code workspace, and `PypeIt-test` is added to it once seeded.
- **Rationale:** a single copy, available to both repositories through the shared
  workspace.  The skills that operate on the test suite (`add-devsuite-setup`,
  `run-dev-suite`) are rewritten in place for `PypeIt-test` at cut-over.

### 12. Where this plan lives
- **Question:** Where is this plan kept, and should `PypeIt-test` carry a copy?
- **Options considered:**
  - commit it to the dev suite's `develop`;
  - commit it to the `dev-suite-restructure` branch;
  - also carry a copy in `PypeIt-test`, e.g. under `doc/`.
- **Decision:** commit it to the `dev-suite-restructure` branch, with no copy in
  `PypeIt-test`.  The branch holds only the plan, is kept until cut-over, and is merged
  into `develop` just before the dev suite's testing code is removed.  It keeps its
  name, since it is already pushed.
- **Rationale:** with both repositories in one workspace, the plan is reached from a
  single source.  Merging the branch at cut-over keeps the plan's edit history in
  `claude_prompts/`, which the dev suite's AGENTS.md describes as the historical record
  of agent-aided development.

### 13. How `PypeIt-test` is seeded, and what connects the two repositories
- **Question:** Should `PypeIt-test` be seeded from a branch on which the restructure has
  already been done, or seeded first and restructured itself?  And which dev-suite branch
  does `PypeIt-test` merge from?
- **Options considered:**
  - restructure on `dev-suite-restructure`, seed `PypeIt-test` from it, and merge from
    `devsuite/develop`;
  - seed first, restructure in `PypeIt-test`, and use `dev-suite-restructure` as a relay
    branch, kept up to date with `develop` and merged into `PypeIt-test`;
  - seed from `develop`, restructure in `PypeIt-test`, merge directly from
    `devsuite/develop`, and keep `dev-suite-restructure` for the plan only.
- **Decision:** seed from `develop`, restructure in `PypeIt-test`, merge directly from
  `devsuite/develop`, and keep `dev-suite-restructure` for the plan only.
- **Rationale:**
  - Upstream changes reach `PypeIt-test` as soon as they land on `develop`, with no relay
    branch to keep current.
  - The plan's commits never enter `PypeIt-test`'s history, so editing it never causes
    sync conflicts.
  - Merging `dev-suite-restructure` by mistake would only add this document, not
    restructure the dev suite.
  - Git follows the moved files equally well whether the moves happen on a dev-suite
    branch or in `PypeIt-test`.

### 14. The testing directory name
- **Question:** What should the single top-level directory for testing code and inputs be
  called?
- **Options considered:** `tests/`, `devsuite/`, `testing/`.
- **Decision:** `tests/`.  Decisions 16 and 22 later moved the harness code and the
  harness tests into `src/pypeit_test/`, so `tests/` holds the PypeIt tests and their
  inputs.
- **Rationale:** it is conventional and matches the main repo's `pypeit/tests`.

### 15. Where `RAW_DATA` lives
- **Question:** Should `RAW_DATA`, the git-ignored raw-frame directory or symlink, stay
  at the top level or move into the testing directory?
- **Options considered:**
  - keep it at the top level, with the other git-ignored data and working directories
    (`Telluric`, `REDUX_OUT`, `QL_CALIB`);
  - move it into the testing directory.
- **Decision:** keep it at the top level.
- **Rationale:** every developer's symlink and the Nautilus rclone step point there.
  Moving it would break both and gain nothing.

### 16. Packaging the harness
- **Question:** CI and a formal package need the harness code in an importable package.
  A package can't be called `tests`, and a `pypeit_test/` package directory can't sit
  next to the top-level `pypeit_test` script.  Where does the code go, and does the
  script stay at the top level?
- **Options considered:**
  - `src/pypeit_test/`, made in Phase 2;
  - `src/pypeit_test/`, made in a later phase;
  - keep the plain `tests/framework/` directory, with no package.
- **Decision:** an installable package in `src/pypeit_test/`, made in Phase 2.
  `pypeit_test` becomes a console script installed with the package, so it no longer has
  to be at the top level of the repository.  This replaces the earlier requirement that
  `./pypeit_test` run from the top-level directory.
- **Rationale:** a package is what CI installs and tests.  Making it in Phase 2 moves
  the harness files once instead of twice.  An installed command runs from any
  directory.

### 17. Where cloud jobs get raw data
- **Question:** With the per-dataset cloud workflow (download, process, upload, clean
  up), where does each dataset's raw data come from?
- **Options considered:**
  - Google Drive, with a single downloader, limited concurrency, rate limiting and
    retries;
  - an S3 mirror of `RAW_DATA`, kept in sync with Google Drive;
  - decide when Phase 8 is implemented.
- **Decision:** mirror `RAW_DATA` to S3, and have cloud jobs download from the mirror.
  Google Drive stays authoritative.
- **Rationale:** many workers downloading separately from Google Drive risk its API rate
  limits and its download quotas on heavily shared files.  S3 is close to the cluster and
  has neither.  The cost is a sync job to keep the mirror current.

### 18. What cloud jobs upload
- **Question:** What does a cloud job copy to S3 for each dataset?
- **Options considered:**
  - logs and results, plus reduction products for failed datasets;
  - logs and results only;
  - everything, including all reduction products.
- **Decision:** logs and results only: step logs, `test_state.json`, JUnit XML, the
  report and CSV, `versions.json` and `environment.json`.
- **Rationale:** the smallest S3 footprint.  Failures are diagnosed by reproducing them
  locally, with `environment.json` recording the environment to match.

### 19. Where dependency versions are recorded
- **Question:** Where should the versions of PypeIt's dependencies be recorded when a
  processing script runs?
- **Options considered:**
  - in PypeIt itself, logged by every script at startup;
  - in `PypeIt-test` only, recorded by the harness before it launches each script.
- **Decision:** in PypeIt, recorded by `ScriptBase.init_log` when each script starts
  (section 5.6).  The code lives in a new `pypeit/pkg/environment.py`, because
  `pypeit/pkg/version.py` is generated by `setuptools_scm`.  `PypeIt-test` collects the
  results into `versions.json` and `environment.json`.
- **Rationale:** the versions then appear in every PypeIt log, including users' own
  reductions, not just in test runs.  `init_log` is the one place that 62 of PypeIt's
  65 scripts already pass through.

### 20. PypeIt tests without their data
- **Question:** What happens when a test of PypeIt code (a dataset's unit or vet test)
  can't find the raw data or reduction products it needs?
- **Options considered:**
  - skip the test with a reason, so that `pytest` works with partial or no `RAW_DATA`;
  - fail the test.
- **Decision:** fail, with a message naming what is missing.  This applies to the PypeIt
  tests only; the harness tests follow decision 22.
- **Rationale:** the PypeIt tests are the main purpose of `PypeIt-test`, and each exists
  to exercise PypeIt on real data.  A test of PypeIt code that needs neither raw data nor
  reduction products belongs in the main repo's `pypeit/tests`, not here.  Failing makes
  missing data impossible to overlook.

### 21. Two levels of environment detail
- **Question:** How much of the software environment is recorded, and where?
- **Options considered:**
  - log every installed package;
  - log the explicit dependencies, and write the full environment to a file.
- **Decision:** log the explicit dependencies (PypeIt's declared core and installed
  optional dependencies, with Python, platform and PypeIt versions), and write the full
  environment only to a file next to the log.
- **Rationale:** the explicit list is short enough to read in a log and covers what
  PypeIt depends on directly.  The full list is long, but it is what's needed to
  reproduce an environment exactly, so it goes to a file.
- **Details:**
  - optional-group dependencies are logged only when installed, each tagged with its
    groups;
  - the file is written as `<log file stem>.env.json`, only when the script writes a
    log file;
  - `pypeit_version` gains `--dependencies` and `--environment <file>`.

### 22. Harness tests
- **Question:** How is `PypeIt-test`'s own code (the runner, engine, configuration,
  pytest plugin, helpers and tools) tested, and do those tests need real data?
- **Options considered:**
  - data-free tests that run in GitHub Actions;
  - tests that use real raw data, run only locally;
  - both, with the real-data tests marked and skipped in GitHub Actions.
- **Decision:** data-free harness tests, extending today's `test_pypeit_test.py` and run
  in GitHub Actions on every push and pull request.  They build what they need in
  temporary directories: a fake `PYPEIT_TST` tree, stub steps in place of PypeIt scripts,
  synthetic logs, and, for the helpers, small synthetic PypeIt products and stubs for the
  raw-frame readers.  Real-data harness tests, marked and skipped in GitHub Actions, are
  deferred until the data-free tests prove limiting.
- **Refinement:** the harness tests live inside the package, in
  `src/pypeit_test/tests/`, and run with `pytest --pyargs pypeit_test`.  This replaces
  `tests/harness/`, proposed at first.
- **Rationale:** CI has no access to `RAW_DATA`, and the harness logic (selection,
  scheduling, state, cleanup safety, configuration) can be tested without it.  The
  limitation is that these tests can't show that the harness works with real data; the
  PypeIt tests run by developers exercise that path in the meantime.
  - Putting them inside the package keeps everything about the harness under `src/`
    and leaves `tests/` with only PypeIt tests.
  - Plain `pytest` at the top level then runs only PypeIt tests.
  - The harness tests aren't affected by the PypeIt-test machinery in
    `tests/conftest.py`.
  - The layout matches the main PypeIt repo's `pypeit/tests/`.

### 23. Phase commits and review
- **Question:** How does the team review the work while `PypeIt-test` accepts no pull
  requests?  (Open question 2.)
- **Options considered:**
  - review-only pull requests in the temporary repository;
  - links to pushed branches, discussed elsewhere;
  - review at phase boundaries.
- **Decision:** the team is asked to review the code at the end of each phase.  Every
  commit subject starts with its phase (e.g. `Phase 2: ...`), so one phase's commits can
  be listed with `git log --grep '^Phase 2:'`.  No tags are added.
- **Rationale:** most feedback is expected at cut-over (Phase 10), so lightweight
  reviews at phase boundaries are enough.  The phase prefix makes each review's commits
  easy to isolate.

### 24. Development install and Python versions
- **Question:** What does `PypeIt-test` require of PypeIt and of Python?  (Open
  question 3.)
- **Options considered:**
  - plain `pypeit`, unpinned;
  - `pypeit[devsuite]`, the extra that lists `psutil`;
  - `pypeit[dev]`.
- **Decision:** development always uses a `pypeit[dev]` install, which is
  `PypeIt-test`'s declared dependency.  `PypeIt-test` supports the same Python versions
  as PypeIt.  `develop` stays unpinned.  `main`, once it exists (Phase 10, step 7),
  eventually pins a minimum PypeIt release.
- **Rationale:** the `dev` extra already includes everything the harness uses (pytest,
  pytest-qt, psutil) and the tools PypeIt's own developers use.  Matching PypeIt's Python
  range avoids supporting combinations PypeIt doesn't.

### 25. Timings
- **Question:** Where does `timings.json` live, and how is it updated?  (Open
  question 5.)
- **Options considered:**
  - committed, and updated by every run;
  - local only, with a committed default;
  - one committed, authoritative copy, compared against each run's measurements.
- **Decision:** one authoritative `timings.json`, specific to Nautilus runs, committed
  at the top level.  Every run writes an updated copy to `REDUX_OUT/timings.json`.  A
  tool, `pypeit_test timings`, reports significant differences between the two, and
  every run's report includes that comparison.  A developer decides whether to update the
  authoritative copy, as part of a pull request.  Local runs write and compare too; the
  developer judges whether a local comparison is meaningful.
- **Rationale:** one committed copy gives every run the same ordering and disk budget,
  without a commit after every run.  The comparison shows when the committed values have
  drifted far enough to be worth updating.
- **Revised (2026-12-10, after the Phase 4 Nautilus pair):** the comparison judges the
  run *order*, the only thing the run times are used for.  It reports the rank
  correlation (Kendall's tau) and the overlap of the 20 slowest datasets, and simulates
  a run of every dataset, with the updated run times and the run's number of jobs,
  started in each copy's order; an update is recommended when the authoritative order
  makes it more than 2% longer.  The per-dataset list of significant changes (25% *and*
  2 minutes or 100 MiB) is still available, with `pypeit_test timings --details`.
  - **Why:** run times on Nautilus vary by tens of percent between runs.  The two Phase
    4 runs, concurrent on different pods, ran at 0.74 and 1.29 times the speed of the
    seed run, with about ±20% further scatter per dataset, so the per-dataset rule
    listed 110 "significant" changes.  A common factor changes no ranks, and with 8 jobs
    both runs' orders gave a simulated wall time within 0.1% of the ideal: no update was
    needed.
  - **Disk use** is not part of the order; when it needs updating is decided with the
    cloud disk budget (Phase 8).  Disk measurements on Nautilus also vary between runs
    (by up to half).

### 26. Topic file names
- **Question:** Are the conventional topic file names in a dataset's `unit/` and `vet/`
  directories enforced?  (Open question 6.)
- **Options considered:**
  - enforced: `pypeit_test validate` rejects other names;
  - a convention only.
- **Decision:** a convention only.  The templates' README lists the usual names, and
  `pypeit_test validate` doesn't check them.
- **Rationale:** developers shouldn't be restricted in the kinds of tests they add for an
  instrument.

### 27. Reference values for replaced comparisons
- **Question:** Where do the stored reference values that replace cross-dataset
  comparisons come from?  (Open question 7.)
- **Decision:** from local dev-suite runs of the datasets concerned, done by the
  developer migrating the test, who extracts the values to use.
- **Rationale:** the values must come from a known-good reduction of exactly those
  datasets, and a targeted local run provides that.

### 28. Syncing raw data
- **Question:** What happens to `pypeit_syncraw`, whose remotes are hard-coded per
  developer?  (Open question 9.)
- **Options considered:**
  - keep it as it is;
  - generalize it;
  - replace it with `tools/mirror_raw_data`.
- **Decision:** replace it with `tools/mirror_raw_data`, which gains a local mode.  It
  copies from Google Drive, through the developer's own configured rclone remote, and
  syncs either everything or only the raw directories of chosen instruments and setups,
  using the same selection as `pypeit_test plan --json`.  `pypeit_syncraw` is deleted in
  Phase 8.
- **Rationale:** the code that fills the S3 mirror is then the same code that fills a
  local `RAW_DATA`.  Google Drive stays the authoritative source for both.

### 29. Documentation and release notes
- **Question:** Once `PypeIt-test` has releases paired with PypeIt's, does it keep a
  changelog, and how is its documentation published?  (Open question 10.)
- **Decision:** a top-level `doc/` directory in `PypeIt-test` holds its documentation and
  its release notes, and is pulled into PypeIt's documentation.  This extends how
  PypeIt's `doc/Makefile` fetches the dev suite's `README.rst` today.
  - Changing PypeIt's doc build is another main-repo PR (Phase 10, step 8).
  - The source branch follows the branch pairing.  PypeIt's `develop` docs pull
    `PypeIt-test`'s `develop` from cut-over.  PypeIt's `release` docs keep pulling the dev
    suite's `main` README until `PypeIt-test` has a `main`, then switch to it.
  - The carried-over `CHANGES.rst` is replaced by the release notes in `doc/`.
- **Rationale:** the test suite's documentation stays next to its code, and readers find
  it in PypeIt's documentation, as they do today.

### 30. The migration ledger after cut-over
- **Question:** Is `tests/MIGRATION.md` kept after cut-over?  (Open question 11.)
- **Decision:** no; it is deleted with the old harness (Phase 10, step 3).
- **Rationale:** it exists to track the migration.  Once every old test is accounted
  for, it has no further use, and the history still holds it.

### 31. The new engine's command-line options
- **Question:** Which of today's `pypeit_test` options does the new engine keep?  (Open
  question 4.)
- **Decision:**
  - **Kept unchanged:** `-o/--outputdir`, `-t/--threads`, `-i/--instruments`,
    `-s/--setups`, `-r/--report`, `-v/--verbose`, `-w/--show_warnings`,
    `-m/--do_not_reuse_calibs` and `-c/--csv`.
  - **`-q/--quiet`** is kept, and sets the console log level to warnings and errors
    only (section 5.6).
  - **`--coverage`** is kept, with today's behavior: each step's PypeIt script runs under
    `coverage run`, the pytest stages collect coverage too, and all the data files are
    combined into one report at the end.
  - **`-p/--prep_only`** is dropped; `plan` shows what would run, and
    `--steps pypeit_setup` runs only `pypeit_setup`.
  - **`--debug`** is dropped; it only restricts a run to `shane_kast_blue`, which
    `-i shane_kast_blue` does.
- **Rationale:** the Nautilus job uses `-t`, `-r`, `-o`, `--csv`, `-v` and `--coverage`,
  and the performance CSV carries memory use as well as time.  The dropped options are
  covered by the new selection options.

### 32. Datasets outside the development tests
- **Question:** How does `pypeit_test` run on a setup that is in `RAW_DATA` but has no
  committed `dataset.toml`?  (Open question 1.)
- **First answer (2026-12-09, superseded the same day):** `--unregistered` let
  `-s <instr>/<setup>` name a raw directory with no `dataset.toml`, for which the engine
  built a default dataset (`pypeit_setup` and reduce, exactly one configuration
  allowed); `--config <path>` ran a `dataset.toml` kept outside `tests/datasets/`.
- **Decision:**
  - **Every dataset is a committed directory with a `dataset.toml`.**  A directory
    under `tests/datasets/<instr>/<setup>/` without one is not a dataset: it is ignored
    and can't be run (`pypeit_test validate` lists such directories, without failing).
    A `dataset.toml` is recognized only in its dataset's directory.  `--unregistered`
    and `--config` are dropped.
  - **The `development_test` key** (a top-level boolean in `dataset.toml`, default
    false) decides whether the dataset is part of the development tests.  Only those
    are selected by a full run, by `-i <instrument>`, and by a bare `-s <setup>`.
  - **Other datasets run only when named explicitly**, as `-s <instr>/<setup>`.  Reports
    mark them "(not in development tests)", and they are left out of `timings.json`
    (neither measured nor kept in the updated copy).
  - **They are still validated**: `pypeit_test validate`, run in CI, loads every
    `dataset.toml` and parses its input files, whatever the flag says.
  - **Their raw data must be hosted** with the rest of `RAW_DATA` (Google Drive, and the
    S3 mirror from Phase 8).
  - **Until cut-over**, the converter writes `development_test = true` into every
    registry dataset's `dataset.toml`, and the equivalence check fails if one lacks it.
    Datasets outside the development tests are hand-written, so the converter leaves
    them alone, and the old engine never runs them.
- **Rationale:** each dataset directory, in the development tests or not, looks the
  same and carries its full configuration, so users can check out a directory with its
  input files and `dataset.toml` for their own testing or learning.  Selection by
  instrument or setup name keeps meaning "the development tests", so including an
  example takes an explicit request.  Defaulting to false means a dataset joins the
  development tests only deliberately; the template sets the key explicitly, and
  `validate` counts the datasets without it, so one isn't left out by accident.

### 33. Running the S3 mirror, and who can read it
- **Question:** Who runs `tools/mirror_raw_data` to update the S3 mirror of `RAW_DATA`,
  and when?  Can the bucket be publicly readable?  (Open question 8.)
- **Decision (2026-12-14):**
  - **The mirror is updated by hand.**  Whoever submits a cloud run runs
    `tools/mirror_raw_data` first, if `RAW_DATA` on Google Drive has changed.
    `gen_kube_devsuite` checks the data manifest against the mirror before submitting,
    so a stale mirror stops the submission instead of failing datasets on the pod.  A
    scheduled sync can be added later.
  - **The data are public, and Phase 8 assumes the mirror is publicly readable.**
    FETCH reads it without credentials, and the optional CI job that runs a small
    dataset needs no secret.  Writing to the mirror, and uploading results, still use
    the existing Nautilus credentials.
  - **Confirmed in Phase 8 testing (2026-12-18):** the mirror's objects are publicly
    readable, so FETCH reads them without credentials, inside the cluster as well, and
    uploads use the pods' existing `prp-s3-credentials`.  (Had the bucket not been
    public, FETCH and the CI job would have taken a read-only credential instead; the
    transport interface, section 5.7, keeps such a change local.)
- **Rationale:** running the mirror by hand needs no new infrastructure, and the
  pre-submission check makes forgetting it a quick, clear failure.  Public read access
  matches the data's status and keeps secrets out of CI.
