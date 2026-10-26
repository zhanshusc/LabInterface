# Lab Interface application source

This directory is the clean source root for running and packaging the Python
version of the Lab Interface.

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

The macOS build uses Python 3.13 and explicitly bundles the TkAgg plotting
backend. Both the source application and the frozen executable run automated
GUI smoke checks before the ZIP is produced. Checks cover background correction
and plot refreshes for both TA formats, nm/eV/pixel switching, correction dialogs,
solvent fit transfer/persistence, and the bundled SciPy optimizer and SDT reader.
The workflow retains the reports and logs as `LabInterface-macOS-diagnostics`,
including when the build fails. Native macOS verification requires running this
workflow on its Apple Silicon runner; passing tests on Windows is insufficient.

Button callback errors are shown in the app and written to `application.log`.
Native fault tracing writes to `fatal.log` when Python can handle the fatal
signal. On macOS, these files live under `~/Library/Logs/LabInterface`, outside
the app bundle. A successful correction updates the status bar without opening
a native success alert. `LABINTERFACE_LOG_DIR` overrides the log directory.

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

1. Commit and push `LabInterfaceApp` and `.github/workflows` to GitHub.
2. Open the repository's **Actions** page.
3. Select **Build macOS Apple Silicon app**.
4. Choose **Run workflow**.
5. When the run finishes, download **LabInterface-macOS-arm64** from its
   **Artifacts** section.

This produces an ad-hoc-signed application suitable for testing. Public
distribution without macOS security warnings requires an Apple Developer ID
certificate and notarization, which are intentionally not configured here.
