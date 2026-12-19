# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

Gannet is a MATLAB toolkit for processing and quantifying edited ¹H MRS data (MEGA-PRESS, HERMES, HERCULES; GABA, Glx, GSH, Lac, EtOH). User documentation: <https://markmikkelsen.github.io/Gannet-docs>. Development happens on `dev`; `main` holds releases.

## Requirements

- MATLAB (developed on the latest release on macOS) with the Image Processing, Optimization, Signal Processing, and Statistics and Machine Learning toolboxes (`ToolboxCheck.m` enforces this).
- SPM12 is needed only for `GannetCoRegister` and `GannetSegment`. It is not installed in CI, so those modules have no automated tests.
- Gannet and Osprey share function names. If Osprey is on the path, Gannet can call the wrong functions.

## Tests

Tests use `matlab.unittest` and live in `tests/`. All test classes inherit from `tests/GannetTestCase.m`, which adds the repo (with subfolders) to the path, hides figures, and locates the test data.

```matlab
results = runtests('tests')                               % all tests
results = runtests('tests/DataReaderTest.m')              % one class
results = runtests('DataReaderTest/readsGEPfile')         % one method (with tests/ on path or as cwd)
```

From a shell: `matlab -batch "assertSuccess(runtests('tests'))"`.

- The test data (Big GABA S01 for GE, Philips and Siemens) goes in `tests/data/`, which Git ignores, or in a folder named by the `GANNET_TEST_DATA` environment variable. CI downloads it from the `test-data-v2` GitHub release. `tests/README.md` gives the expected layout.
- Tests that need missing data are skipped, unless `GANNET_TEST_DATA_REQUIRED=1` is set (as in CI); then they fail.
- `EndToEndTest` runs `GannetLoad` and `GannetFit`, which read their parameters from `GannetPreInitialise`. Changing a default there can change the reference GABA+/Cr and GABA+ (i.u.) values it checks (from Gannet 3.5.4, with a 10% tolerance). Local, uncommitted edits to `GannetPreInitialise.m` (e.g., `target`, `HERMES`) will also make it fail, so run the tests against the committed defaults.

CI (`.github/workflows/tests.yml`) runs on pushes to `main`/`dev` and on PRs, using the latest MATLAB release on Ubuntu. It ignores changes that touch only `*.md` files.

## Architecture

The repository root is flat: nearly every `.m` file is a function on the path. The exceptions are `PRIAM/` (helpers for `PhilipsRawRead`), `CoRegStandAlone/` (standalone co-registration and segmentation), `tests/`, and the vendored dependencies below. `lib/` is ignored by Git for now (to be removed in v3.6); any other empty folders in a local checkout (`coreg/`, `fit/`, `load/`, ...) are untracked placeholders that the code does not use.

### Pipeline modules

Users run five modules in order. Each one takes the `MRS_struct` returned by the module before it and returns it with more fields added:

1. **`GannetLoad(metabfiles, waterfiles)`**, or `GannetLoad(bids_dir, acq)` for BIDS datasets (it uses `bids-matlab`). It reads the raw data, applies the preprocessing chain and averages the subspectra. It is also the largest and most central module.
2. **`GannetFit(MRS_struct)`** models the edited peaks, plus the Cr/Cho/NAA and water references, and computes the Cr-referenced (`ConcCr`) and water-referenced (`ConcIU`) estimates. Phantom data must go through `GannetFitPhantom` instead.
3. **`GannetCoRegister(MRS_struct, struc)`** builds a voxel mask on the structural image. It calls the vendor-specific `GannetMask_<vendor>.m`.
4. **`GannetSegment(MRS_struct)`** runs SPM12 segmentation through `CallSPM12segmentation` and computes the GM/WM/CSF fractions in the voxel.
5. **`GannetQuantify(MRS_struct)`** computes water-referenced, tissue-corrected concentrations (the Gasparovic and Harris methods).

### `MRS_struct`: the shared state

- `MRS_struct.p`: parameters and flags. The defaults come from **`GannetPreInitialise.m`**, which users edit as a config file. The defaults include target(s), alignment method, the HERMES/HERCULES/PRIAM/phantom/join flags, and the output options (`mat`, `csv`, `hide`, `append`). Readers also fill in acquisition parameters here, such as `vendor`, `LarmorFreq` and `npoints`.
- `MRS_struct.fids` and `MRS_struct.spec`: data. Spectra are indexed by voxel and target, e.g. `MRS_struct.spec.(vox{kk}).(target{jj}).diff(ii,:)`.
- `MRS_struct.out`: results, e.g. `MRS_struct.out.(vox{kk}).GABA.Area(ii)`, along with FitError, FWHM, SNR, the tissue fractions and the concentrations.
- `MRS_struct.info`: run timestamps and version strings.
- The loop indices follow fixed conventions throughout: `ii` = dataset/subject, `kk` = voxel (`p.vox`, more than one for PRIAM), `jj` = target metabolite. Many helpers read the current dataset from `MRS_struct.ii`.

### Inside GannetLoad

- **Dispatching to a reader:** `DiscernDataType` maps the file extension to `MRS_struct.p.vendor`. `Philips_raw` (PRIAM) is handled first with `PhilipsRawRead`; for the other vendors a `switch` calls the matching reader: `GERead`, `PhilipsRead`, `PhilipsDataRead`, `SiemensTWIXRead` (which uses the bundled `mapVBVD_Gannet`/`twix_map_obj_Gannet`), `SiemensRead` (.rda), `SiemensDICOMRead`, `DICOMRead` or `NIfTIMRSRead`. A new format needs an entry in both places.
- **Preprocessing:** `SpecifyOnOffOrder`, which detects the ON/OFF or HERMES subspectrum order → `EddyCurrentCorrection` (only with a water reference, controlled by `p.metab_ECC` and `p.water_ECC`) → `PhaseCorrection` (skipped for phantoms) → frequency and phase alignment selected by `p.alignment`: `'RobustSpecReg'` (default, `RobustSpectralRegistration`), `'SpecReg'`/`'SpecRegDual'` (`SpectralRegistration`), `'SpecRegHERMES'` (`SpectralRegistrationHERMES`), `'Cr'`/`'Cho'`/`'NAA'` (`AlignUsingPeak`), `'H2O'` (`AlignUsingH2O`), or `'none'` → `SignalAveraging`, which applies weighted averaging and builds the DIFF/SUM spectra → `WaterRemovalHSVD` on the DIFF spectra.

### Shared helpers

- **Signal models:** the small `*Model.m` files (`GaussModel`, `FiveGaussModel`, `LorentzGaussModel`, `GABAGlxModel`, `LacModel`, `EtOHModel`, ...) are the functions that `GannetFit` minimizes with `lsqcurvefit`/`nlinfit`.
- **Output:** every module draws a figure and saves it with `SavePDF`: by default to `./<module>_output/` (e.g., `GannetLoad_output/`), or to one appended PDF per module in `./Gannet_output/` when `p.append` is on. For BIDS input it writes under `<bids>/derivatives/Gannet_output/pdfs/`. `ExportToCSV` writes the CSV when `p.csv` is on (from `GannetFit`, `GannetFitPhantom`, `GannetSegment`, and `GannetQuantify`), and `p.mat` saves `MRS_struct_<vox>.mat` to the current folder.
- **De-identification:** the `*DeIdentify.m` functions are standalone utilities and not part of the pipeline.

## Versioning conventions

- The overall Gannet version (semver) is set in **`GannetLoad.m`** as `MRS_struct.info.version.Gannet = 'x.y.z';`.
- Each module also has its own `YYMMDD` version string near the top of its file: `MRS_struct.info.version.load|fit|fit_phantom|coreg|segment|quantify = 'YYMMDD';`. Update a module's date when you change that module.
- `GannetVersion`, `VersionCheck` and `UpdateGannet` find these strings with regexes. Keep the exact `MRS_struct.info.version.<name> = '...'` form, on one line, with single quotes.
- Near the end of `GannetLoad.m`, `MRS_struct.version.Gannet = '3.5.0';` is a deliberate legacy line that keeps `VersionCheck` working in older installs. Do not bump it with the real version.

## Vendored dependencies

`bids-matlab/`, `dicm2nii/` and `export_fig/` are copies of upstream repos. A weekly GitHub Action (`update_dependencies.yml`) replaces them wholesale through a bot PR, so do not edit them in place. Fixes belong upstream, or in a Gannet-side wrapper.

## Working rules

- Branches: `dev` is the integration branch and `main` holds releases. `main-alt` is a lightly modified copy of `main` for comparing fitting approaches against `enh/new-model-fitting`; port only narrowly scoped changes into it. Other `enh/*` branches are feature work.
- Never commit or push without the maintainer's explicit approval.
- Do not commit local edits to `GannetPreInitialise.m` that are only for a particular dataset.
- Match the surrounding MATLAB style: 4-space indentation, no tabs, `MRS_struct` as the main variable name, and the `ii`/`jj`/`kk` loop indices above.
- When you change a module, update its version date (see above) and run the tests.
