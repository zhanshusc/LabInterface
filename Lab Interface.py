"""Compatibility entry point; the packaged application lives in LabInterfaceApp."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "LabInterfaceApp"))
from imports.RuntimeSupport import configure_diagnostics, install_exception_handler

if __name__ == "__main__":
    configure_diagnostics()
    install_exception_handler()

# Preserve imports used by existing scripts while sharing one implementation.
from lab_interface import PsTAAnalysisApp, TAExperiment, SolitonTAExperimentSelfContained, messagebox, simpledialog, main

if __name__ == "__main__":
    raise SystemExit(main())
