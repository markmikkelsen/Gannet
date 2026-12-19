# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

Gannet is a MATLAB toolkit for processing and quantifying edited ¹H MRS data (MEGA-PRESS, HERMES, HERCULES; GABA, Glx, GSH, Lac, EtOH). Development happens on `dev`; `main` holds releases. `CONTRIBUTING.md` sets the review and credit rules for AI-assisted changes.

## Documentation

The user documentation at <https://markmikkelsen.github.io/Gannet-docs> describes the intended behavior. It is maintained separately from this repo, so it can lag behind the code: where the two disagree, trust the code and point out the mismatch. Before changing an area, read its page:

| Area | Page |
| --- | --- |
| Module calls, input formats, BIDS, batch | `getting-started.html` |
| `GannetPreInitialise` options | `gannetpreinitialise-settings.html` |
| `MRS_struct` fields | `output-structure-attributes.html` |
| Preprocessing (`GannetLoad`) | `preprocessing.html` |
| Signal models (`GannetFit`) | `signal-modeling.html` |
| SNR, FWHM, fit error | `data-quality-metrics.html` |
| Concentrations and tissue correction | `quantification-tissue-correction.html` |
| `PaperPlot`, de-identification, `CoRegStandAlone` | `additional-tools.html` |
| Joining files, batch scripts | `joining-data-files.html`, `batch-script.html` |
| Known issues | `faq.html` |

If a change alters user-facing behavior (options, inputs, outputs, field names or defaults), say which docs page needs updating.

## Requirements

- MATLAB (developed on the latest release on macOS) with the Image Processing, Optimization, Signal Processing, and Statistics and Machine Learning toolboxes (`ToolboxCheck.m` enforces this).
- SPM12 is needed only for `GannetCoRegister` and `GannetSegment`. It is not installed in CI, so those modules have no automated tests.
- Ghostscript is optional. With the bundled `export_fig`, it is needed only for `p.append` (merging PDF outputs).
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

1. **`GannetLoad(metabfiles, waterfiles)`** takes cell arrays of filenames, with the water files (optional) in the same order as the metabolite files. An optional third argument trims averages (an M×2 array or a `.csv` file). For BIDS datasets, call `GannetLoad(bids_dir, acq)` with the dataset folder and an optional `acq` label; it uses `bids-matlab` and finds water references through `ReferenceSignal` in `*_svs.json`. A logical first argument means the call came from the GUI. With `p.join = 1`, inputs are M×N cell arrays (M files joined per subject, N subjects; M×N×P for Siemens `.rda`). `GannetLoad` reads the raw data, applies the preprocessing chain and averages the subspectra. It is also the largest and most central module.
2. **`GannetFit(MRS_struct)`** models the edited peaks, plus the Cr/Cho/NAA and water references, and computes the Cr-referenced (`ConcCr`) and water-referenced (`ConcIU`) estimates. Phantom data must go through `GannetFitPhantom` instead. `GannetLoad` handles HERCULES, but `GannetFit` models only MEGA-PRESS and HERMES; HERCULES fitting is not supported, and neither is HERCULES phantom fitting.
3. **`GannetCoRegister(MRS_struct, struc)`** builds a voxel mask on the structural image (one per MRS file; for BIDS input, `struc` is omitted and found through `AnatomicalImage` in `*_svs.json`). It calls the vendor-specific `GannetMask_<vendor>.m`.
4. **`GannetSegment(MRS_struct)`** runs SPM12 segmentation through `CallSPM12segmentation` and computes the GM/WM/CSF fractions in the voxel and `ConcIU_CSFcorr`. With `p.normalize = 1`, it also normalizes the voxel masks to MNI space.
5. **`GannetQuantify(MRS_struct)`** computes water-referenced, tissue-corrected concentrations: `ConcIU_TissCorr` (Gasparovic et al.), plus `ConcIU_AlphaTissCorr` and `ConcIU_AlphaTissCorr_GrpNorm` (Harris et al.). It needs a water reference from `GannetLoad`.

Gannet reports water-referenced values in institutional units (i.u.), not absolute molar concentrations. The tissue and relaxation constants are hard-coded in `GannetFit.m` and `GannetQuantify.m`, and the docs list their values.

### `MRS_struct`: the shared state

- `MRS_struct.p`: parameters and flags. The defaults come from **`GannetPreInitialise.m`**, which users edit as a config file. The defaults include target(s), alignment method, the HERMES/HERCULES/PRIAM/phantom/join flags, and the output options (`mat`, `csv`, `hide`, `append`). Readers also fill in acquisition parameters here, such as `vendor`, `LarmorFreq` and `npoints`.
- `MRS_struct.fids` and `MRS_struct.spec`: data. Spectra are indexed by voxel and target, e.g. `MRS_struct.spec.(vox{kk}).(target{jj}).diff(ii,:)`.
- `MRS_struct.out`: results, e.g. `MRS_struct.out.(vox{kk}).GABA.Area(ii)`, along with FitError, FWHM, SNR, the tissue fractions and the concentrations.
- `MRS_struct.metabfile` and `MRS_struct.waterfile`: the input filenames.
- `MRS_struct.mask`: co-registration output (mask filenames, T1 slices for the figures, MNI overlap when `p.normalize` is on).
- `MRS_struct.info`: run timestamps and version strings. The docs still list `MRS_struct.version` and `MRS_struct.loadtime`; the code now uses `MRS_struct.info.version` and `MRS_struct.info.datetime`.
- The loop indices follow fixed conventions throughout: `ii` = dataset/subject, `kk` = voxel (`p.vox`, more than one for PRIAM), `jj` = target metabolite. Many helpers read the current dataset from `MRS_struct.ii`.

### Inside GannetLoad

- **Input formats:**

  | Extension | `p.vendor` | Reader | Notes |
  | --- | --- | --- | --- |
  | `.7` | `GE` | `GERead` | The water reference is inside the P-file |
  | `.dat` | `Siemens_twix` | `SiemensTWIXRead` | Recommended Siemens format |
  | `.rda` | `Siemens_rda` | `SiemensRead` | Not recommended (some preprocessing can't run); the edit-OFF file comes first |
  | `.ima` | `Siemens_dicom` | `SiemensDICOMRead` | One file per transient, one folder per acquisition |
  | `.dcm` | `DICOM` | `DICOMRead` | One file per transient, one folder per acquisition |
  | `.sdat` | `Philips` | `PhilipsRead` | `.spar` must sit beside the `.sdat`; metabolite and water files are usually `_act` and `_ref` |
  | `.data` | `Philips_data` | `PhilipsDataRead` | |
  | `.raw` | `Philips_raw` | `PhilipsRawRead` | PRIAM |
  | `.nii`, `.nii.gz` | `NIfTI` | `NIfTIMRSRead` | NIfTI-MRS |

  Readers for uncombined multi-coil data (GE, Siemens TWIX, Philips `.data`/`.raw`) also do the coil combination, using the water reference when there is one.
- **Dispatching to a reader:** `DiscernDataType` maps the file extension to `MRS_struct.p.vendor`. `Philips_raw` (PRIAM) is handled first with `PhilipsRawRead`; for the other vendors a `switch` calls the matching reader: `GERead`, `PhilipsRead`, `PhilipsDataRead`, `SiemensTWIXRead` (which uses the bundled `mapVBVD_Gannet`/`twix_map_obj_Gannet`), `SiemensRead` (.rda), `SiemensDICOMRead`, `DICOMRead` or `NIfTIMRSRead`. A new format needs an entry in both places.
- **Preprocessing:** `SpecifyOnOffOrder`, which detects the ON/OFF or HERMES subspectrum order → `EddyCurrentCorrection` (only with a water reference, controlled by `p.metab_ECC` and `p.water_ECC`) → `PhaseCorrection` (skipped for phantoms) → exponential line broadening (`p.LB`, default 3 Hz) and zero-filling to about 0.061 Hz/point (`p.ZeroFillTo`) → frequency and phase alignment selected by `p.alignment`: `'RobustSpecReg'` (default, `RobustSpectralRegistration`), `'SpecReg'`/`'SpecRegDual'` (`SpectralRegistration`), `'SpecRegHERMES'` (`SpectralRegistrationHERMES`), `'Cr'`/`'Cho'`/`'NAA'` (`AlignUsingPeak`), `'H2O'` (`AlignUsingH2O`), or `'none'` → `SignalAveraging`, which rejects outlier transients, averages them (weighted by default, `p.weighted_averaging`) and builds the DIFF/SUM spectra → `WaterRemovalHSVD` on the DIFF spectra (when `p.water_removal` is on).

### Shared helpers

- **Signal models:** the small `*Model.m` files (`GaussModel`, `FiveGaussModel`, `LorentzGaussModel`, `GABAGlxModel`, `LacModel`, `EtOHModel`, ...) are the functions that `GannetFit` minimizes: a `lsqcurvefit` (trust-region-reflective) pre-fit gives starting values for an `nlinfit` (Levenberg-Marquardt) fit. GABA and Glx are fitted together (`GABAGlxModel`, three Gaussians); `p.target` selects the model for the others.
- **Output:** every module draws a figure and saves it with `SavePDF`: by default to `./<module>_output/` (e.g., `GannetLoad_output/`), or to one appended PDF per module in `./Gannet_output/` when `p.append` is on. For BIDS input it writes under `<bids>/derivatives/Gannet_output/pdfs/`. `ExportToCSV` writes the CSV when `p.csv` is on (from `GannetFit`, `GannetFitPhantom`, `GannetSegment`, and `GannetQuantify`), and `p.mat` saves `MRS_struct_<vox>.mat` to the current folder.
- **Standalone tools, not part of the pipeline:** `PaperPlot` (publication-style spectra plots), the `*DeIdentify.m` functions, and `CoRegStandAlone/` (co-registration and segmentation for any single-voxel data, including non-edited data).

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
- Follow `CONTRIBUTING.md` for crediting AI-assisted commits and pull requests.
- Do not commit local edits to `GannetPreInitialise.m` that are only for a particular dataset.
- Match the surrounding MATLAB style: 4-space indentation, no tabs, `MRS_struct` as the main variable name, and the `ii`/`jj`/`kk` loop indices above.
- When you change a module, update its version date (see above) and run the tests.
