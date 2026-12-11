# Lab Interface application source

This directory is the clean source root for running and packaging the Python
version of the Lab Interface.

This is the single application implementation. The repository's older
`Lab Interface.py` entry point and root `imports` package forward here, so fixes
and packaged builds use the same code. Research scripts and acquisition data
remain outside the packaged application.

## Included

- `lab_interface.py`: application entry point
- `imports/TAExperiment.py`: transient-absorption processing
- `imports/SolitonTAExperimentSelfContained.py`: Soliton TA processing
- `requirements.txt`: pinned application dependencies
- `requirements-build.txt`: application dependencies plus PyInstaller
- `LabInterface-macos-arm64.spec`: native ARM64 PyInstaller configuration
- `build_macos_arm64.sh`: architecture checks, build, validation, and ZIP creation

The application opens experiment data through file dialogs, so example TA and
TCSPC datasets are intentionally not bundled with the application source.
Full acquisitions and experimental scripts live in the separate research
workspace described in the [repository guide](../README.md). The demo uses
`research_paths.py` to locate those datasets and write outputs outside this repo;
ordinary analysis and packaging checks do not require that workspace.

## Excluded from this build source

- MATLAB source and MATLAB Engine integrations
- older Lab Interface implementations
- standalone TCSPC experiments
- test scripts and test datasets
- editor settings and generated Python cache files

Run the source version from this directory with:

```sh
python lab_interface.py
```

### Export graphs and processed data

The right panel's **Save Current Graph(s) as PNG** exports the selected tab at
twice the displayed pixel dimensions, preserving its current axes, limits,
legends and overlays. In **Fitting**,
the TA and TCSPC graphs are stacked in one PNG. The TCSPC fitting tab also exports
its residual plot.

**Save Processed TA Data** exports the current working TA arrays, without plot
clipping, normalization or wavelength-window cropping:

- **MATLAB `.mat`** (default): a plain `TA` struct, with `TA.TAMean` arranged as
  delays in rows and detector channels in columns, `TA.times` as a column vector,
  and `TA.pixels` and `TA.spectralAxis` as row vectors. Units and available
  acquisition metadata are included. Burritos exports include `TA.wavelengths`;
  Soliton exports also retain `TAMeanSortedBackgroundSub_CC`, `timesSorted_CC`
  and `energyAxis_CC`. This is a data struct, not a serialized MATLAB class.
- **CSV**: one comment line, then spectral coordinates across the first numeric
  row, delays down the first column, and the processed DeltaOD matrix in the body.
  Read in MATLAB with `M = readmatrix('processed.csv', 'NumHeaderLines', 1)`;
  use `M(2:end,2:end)` for the signal matrix. Spectral coordinates use the native
  acquisition units (nm, eV, or detector channel), independent of display units.

These actions save the current processed dataset. Source acquisition files are
not modified.

### Interactive Plotly graphs

All visible analysis graphs, including the original trace tabs, Fitting, TCSPC,
and solvent/chirp dialogs, render with embedded Plotly. Existing Figure/Axes
objects retain the plot definitions and processing callbacks behind the renderer.
Use the Plotly modebar to pan, box-zoom, reset, and inspect values; click legends
for trace visibility. PNG export uses the displayed Plotly view.

The 2D map is a standalone graph. Its former spectrum-at-delay and kinetics-at-
wavelength panels have been removed. Selected positions can still be sent to the
separate trace tabs with **Plot selected slices**.

Heatmaps sample Matplotlib's `RdBu_r` palette and use a stronger transition away
from neutral white, fully opaque colors, and no heatmap smoothing. Color contrast
changes the display only; hover and data export retain the actual matrix values.
The demo does not add a preprocessing comparison tab.

### Embedded Plotly renderer

Plotly is embedded directly in the regular graph tabs and graph dialogs using
`tkwry` and locally bundled JavaScript. There is no separate explorer workspace.
PNG export saves the current Plotly graphs; matrix export retains the full
working data independently of the graph view.

Dependencies, including `tkwry`, are installed directly in the `LabInterface`
conda environment. Windows uses Microsoft Edge WebView2; macOS uses system
WKWebView. On this Windows setup, `run_lab_interface.cmd` launches the app and
`run_lab_interface_demo.cmd` opens it with TA and TCSPC examples loaded.
Application source and graph assets remain in the project folder.

Each running app shares one ephemeral browser session and one local JavaScript
asset tree. Graph data is generated in an operating-system temporary directory,
removed when graphs close, and cleaned up when the app exits. The app bundle is
not used for caches or exports, and no network access is needed to draw graphs.

Drag the dividers between the left controls, center plots, and right controls
to resize their widths. In the Fitting tab, drag the divider between the TA
and TCSPC charts to adjust their heights. Plots resize automatically as you
drag. Panel sizes apply for the current session.

See [Soliton processing inputs](SOLITON_PROCESSING.md) for acquisition settings,
the supplied MATLAB example values, and the processing sequence.

### Solvent reference dispersion correction

Choose **Dispersion Correction → Solvent Reference Correction** (the third
option). The solvent workspace can also be opened before loading a signal.
Import a Burritos JSON acquisition or Soliton TXT/CSV scans. Soliton imports
ask for the scan count, mirrored acquisition setting, and optional A, E, T0
energy calibration. No background or chirp correction is imposed on import.

The independent solvent TA map has spectral, delay, and color ranges;
pixel/energy/wavelength axes; linear, log, and lin-log scales; a colorbar
toggle; and toolbar zoom/pan. **Re-graph** applies the entered settings.
**Fit Time Zero** opens point selection on the unshifted solvent map. Select
the prompt feature across the spectrum, choose polynomial order 1–4, and
use **Fit and Save**. The curve is fitted in original detector pixels, even
when the displayed axis uses physical units.

**Background Correction** and **Dispersion Correction** process only the
solvent and are optional. **Apply to Signal** explicitly transfers its saved
chirp polynomial to the current signal. Correcting the solvent preview retains
the original fit. Applying it repeatedly replaces the signal correction.
Solvent and signal must have matching detector channels and calibration;
measure the reference using the same acquisition optics.

The raw solvent, processed maps, selected points, fit, acquisition settings,
and view are saved automatically and restored across restarts. Importing a
new solvent replaces this reference and clears its previous processing and
fit. A cancelled or failed import keeps the previous reference. The cache is
`LabInterface/solvent_reference.npz` under Local AppData on Windows,
`~/Library/Application Support` on macOS, or `$XDG_DATA_HOME` (default
`~/.local/share`) on Linux. The original acquisition files are not needed to
restore it. `LABINTERFACE_SOLVENT_REFERENCE` can override the cache file path.

The PyInstaller configuration and GitHub Actions workflow use this directory
as their source root.

### Spectral units and runtime checks

All application, solvent, and spectrum-import conversions use the same
vacuum-wavelength relation, `E[eV] = 1239.8419843320026 / wavelength[nm]`,
in both directions. Switching units rebuilds coordinates from the native
calibration; it never repeatedly converts stored coordinates or changes ΔOD
amplitudes. Invalid/nonpositive physical coordinates are masked. Pixels require
the acquisition calibration. Spectral densities per nm/per eV require an
additional Jacobian; coordinate conversion alone does not convert those units.

The macOS build targets Apple Silicon on macOS 14 or later with Python 3.13.
The minimum matches the pinned NumPy/SciPy ARM64 wheels. It bundles the native
`tkwry` extension, local Plotly JavaScript, Tk, and the Agg plotting model;
Plotly renders the visible graphs. Both the source application and the frozen
executable run automated GUI checks before the ZIP is produced. Checks cover
background correction for both TA formats, nm/eV/pixel switching, solvent fit
transfer/persistence, all graph tabs and correction dialogs, browser-based PNG
capture, chirp selection/removal, actual TCSPC reconvolution fitting, fit reports,
MATLAB/CSV exports, and the bundled SDT reader. The frozen app starts from an
unrelated working directory to catch dependencies on the source checkout.
The workflow retains the reports and logs as `LabInterface-macOS-diagnostics`,
including when the build fails. Native macOS verification requires running this
workflow on its Apple Silicon runner; passing tests on Windows is insufficient.

Button callback errors are shown in the app and written to `application.log`.
Native fault tracing writes to `fatal.log` when Python can handle the fatal
signal. On macOS, these files live under `~/Library/Logs/LabInterface`, outside
the app bundle. A successful correction updates the status bar without opening
a native success alert. `LABINTERFACE_LOG_DIR` overrides the log directory.

There is no error-filing form or automatic submission. Unexpected failures show
a plain message asking the user to contact the application owner directly, with
the local diagnostic location. PyInstaller's default traceback dialog is
disabled. Working error messages and the scientific TCSPC fit report remain.

Disconnected nsTA, Include zeros, outlier/recompute-average controls and the
placeholder TA kinetic-fitting form have been removed. The comparison graphs
and functional TCSPC fitter remain. Reconvolution automatically uses FFTs for
long histograms, while retaining direct convolution for short inputs. Reapplying
a Burritos chirp replaces the previous correction instead of shifting it again.

To run the same smoke checks from source (they do not alter real experiment
files or the saved solvent), use:

```sh
python lab_interface.py --smoke-test --smoke-output /tmp/labinterface-smoke.json
```

## Build through GitHub Actions

The repository workflow `.github/workflows/build-macos-arm64.yml` runs on an
Apple Silicon `macos-15` runner. It installs the pinned dependencies, builds a
native ARM64 application, verifies the executable architecture and ad-hoc code
signature, and uploads `LabInterface-macOS-arm64.zip` as a workflow artifact.

To build it:

1. Commit and push the application changes and regression tests to GitHub.
2. Open the repository's **Actions** page.
3. Select **Build macOS Apple Silicon app**.
4. Choose **Run workflow**.
5. When the run finishes, download **LabInterface-macOS-arm64** from its
   **Artifacts** section.

This produces an ad-hoc-signed application suitable for testing. Public
distribution without macOS security warnings requires an Apple Developer ID
certificate and notarization, which are intentionally not configured here.
