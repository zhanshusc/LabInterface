# Lab Interface

The application, build workflow, regression tests, and demo code live in this
repository. Start the installed conda environment's source app with
`run_lab_interface.cmd`, or use `python LabInterfaceApp/lab_interface.py`.

See [the application guide](LabInterfaceApp/README.md) for analysis, exports,
dependencies, and macOS packaging.

## Research workspace

Full datasets, MATLAB references, exploratory scripts, and generated outputs
live outside Git, normally in `~/Documents/LabInterfaceResearch`:

```text
LabInterfaceResearch/
  datasets/          # TA acquisitions, absorbance spectra, TCSPC files
  matlab_reference/  # original MATLAB implementations and examples
  experiments/       # standalone exploratory Python scripts
  outputs/           # exported plots, processed arrays, logs
  migration_backups/ # complete snapshot and relocation manifest
  workspace.json     # paths for this computer
```

`run_lab_interface_demo.cmd` loads the independent pyrazine TA and tryptamine
TCSPC examples from that workspace. The research folder has launchers for the
same application and demo; there is only one application source implementation.

The demo and acquisition-example script honor `LABINTERFACE_RESEARCH_DIR`,
`LABINTERFACE_DATA_DIR`, and `LABINTERFACE_OUTPUT_DIR`. A gitignored
`.labinterface-local.json` may set `research_directory` on this computer. These
paths are not required by the application or its automated tests.

Run `python -B -m unittest discover -s tests -v` for portable processing/export
regressions. Tests use small synthetic fixtures committed under `tests/fixtures`.
The macOS workflow also renders and exports real Plotly graphs in the source
and frozen application using synthetic data, without downloading research files.

Moving research files out appears as deletions in GitHub Desktop. Commit these
alongside the new source and test changes to remove research files from future
checkouts. Existing Git history is preserved. Nothing is pushed automatically.
