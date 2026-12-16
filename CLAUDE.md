# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

Gannet is a MATLAB toolkit for processing and quantifying edited ¹H MRS data (MEGA-PRESS, HERMES, HERCULES; GABA, Glx, GSH, Lac, EtOH). User documentation: <https://markmikkelsen.github.io/Gannet-docs>. Development happens on `dev`; `main` holds releases.

## Requirements

- MATLAB (developed on the latest release, R2025b on macOS) with the Image Processing, Optimization, Signal Processing, and Statistics and Machine Learning toolboxes (`ToolboxCheck.m` enforces this).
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
- `EndToEndTest` builds its parameters from `GannetPreInitialise`, so changing a default there can change the reference GABA+ values it checks.

CI (`.github/workflows/tests.yml`) runs on pushes to `main`/`dev` and on PRs, using the latest MATLAB release on Ubuntu.

## Architecture

The repository root is flat: nearly every `.m` file is a function on the path. The untracked, ignored folders `coreg/`, `fit/`, `load/`, `plot/`, `proc/`, `quant/`, `seg/`, `misc/`, `tools/` and `lib/` are empty placeholders that the code does not use.

### Pipeline modules

Users run five modules in order. Each one takes the `MRS_struct` returned by the module before it and returns it with more fields added:

1. **`GannetLoad(metabfiles, waterfiles)`**, or `GannetLoad(bids_dir, acq)` for BIDS datasets (it uses `bids-matlab`). It reads the raw data, applies the preprocessing chain and averages the subspectra. It is also the largest and most central module.
2. **`GannetFit(MRS_struct)`** models the edited peaks, plus the Cr/Cho/NAA and water references. Phantom data must go through `GannetFitPhantom` instead.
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

- **Dispatching to a reader:** `DiscernDataType` maps the file extension to `MRS_struct.p.vendor`. A `switch` on the vendor then calls the matching reader: `GERead`, `PhilipsRead`, `PhilipsDataRead`, `PhilipsRawRead` (PRIAM), `SiemensTWIXRead` (which uses the bundled `mapVBVD_Gannet`/`twix_map_obj_Gannet`), `SiemensRead` (.rda), `SiemensDICOMRead`, `DICOMRead` or `NIfTIMRSRead`. A new format needs an entry in both places.
- **Preprocessing:** `SpecifyOnOffOrder`, which detects the ON/OFF or HERMES subspectrum order → `EddyCurrentCorrection` (uses the water reference) → `PhaseCorrection` → frequency and phase alignment selected by `p.alignment` (`RobustSpectralRegistration`, `SpectralRegistration`, `SpectralRegistrationHERMES`, `AlignUsingPeak`, `AlignUsingH2O`) → `SignalAveraging`, which applies weighted averaging and builds the DIFF/SUM spectra → `WaterRemovalHSVD` on the DIFF spectra.
- **Signal models:** the small `*Model.m` files (`GaussModel`, `FiveGaussModel`, `LorentzGaussModel`, `GABAGlxModel`, `LacModel`, `EtOHModel`, ...) are the functions that `GannetFit` minimizes with `lsqcurvefit`/`nlinfit`.
- **Output:** every module draws a figure and saves it with `SavePDF` to `./Gannet_output/` (or to `<bids>/derivatives/Gannet_output/` for BIDS). `ExportToCSV` writes the CSV, and `p.mat` saves a `.mat` file.
- **De-identification:** the `*DeIdentify.m` functions are standalone utilities and not part of the pipeline.

## Versioning conventions

- The overall Gannet version (semver) is set in **`GannetLoad.m`** as `MRS_struct.info.version.Gannet = 'x.y.z';`.
- Each module also has its own `YYMMDD` version string near the top of its file: `MRS_struct.info.version.load|fit|coreg|segment|quantify = 'YYMMDD';`. Update a module's date when you change that module.
- `GannetVersion`, `VersionCheck` and `UpdateGannet` find these strings with regexes. Keep the exact `MRS_struct.info.version.<name> = '...'` form, on one line, with single quotes.

## Vendored dependencies

`bids-matlab/`, `dicm2nii/` and `export_fig/` are copies of upstream repos. A weekly GitHub Action (`update_dependencies.yml`) replaces them wholesale through a bot PR, so do not edit them in place. Fixes belong upstream, or in a Gannet-side wrapper.
