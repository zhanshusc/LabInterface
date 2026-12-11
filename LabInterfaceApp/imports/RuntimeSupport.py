"""Windowed startup diagnostics and Tk dialog support; reports stay local."""
import faulthandler
import logging
from logging.handlers import RotatingFileHandler
import os
from pathlib import Path
import platform
import sys

_fatal_stream = None
_diagnostic_folder = None


def make_dialog_modal(dialog):
    """Acquire the Tk grab after mapping, without a nested visibility event loop."""
    def mapped(event):
        if event.widget is dialog and dialog.winfo_viewable():
            dialog.unbind("<Map>", binding)
            dialog.grab_set()
    binding = dialog.bind("<Map>", mapped, add="+")


def configure_diagnostics():
    """Keep diagnostics outside the signed/read-only application bundle."""
    global _fatal_stream, _diagnostic_folder
    if _diagnostic_folder is not None:
        return _diagnostic_folder
    override = os.environ.get("LABINTERFACE_LOG_DIR")
    if override:
        folder = Path(override)
    elif sys.platform == "darwin":
        folder = Path.home() / "Library" / "Logs" / "LabInterface"
    elif sys.platform == "win32":
        folder = Path(os.environ.get("LOCALAPPDATA", Path.home() / "AppData" / "Local")) / "LabInterface" / "logs"
    else:
        folder = Path(os.environ.get("XDG_STATE_HOME", Path.home() / ".local" / "state")) / "LabInterface"
    logger = logging.getLogger("LabInterface")
    logger.setLevel(logging.INFO)
    try:
        folder.mkdir(parents=True, exist_ok=True)
        if not logger.handlers:
            handler = RotatingFileHandler(folder / "application.log", maxBytes=2_000_000, backupCount=2, encoding="utf-8")
            handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
            logger.addHandler(handler)
        if _fatal_stream is None:
            _fatal_stream = (folder / "fatal.log").open("a", encoding="utf-8")
            faulthandler.enable(file=_fatal_stream, all_threads=True)
        logger.info("Startup: Python %s; %s; machine=%s; frozen=%s", platform.python_version(),
                    platform.platform(), platform.machine(), getattr(sys, "frozen", False))
        _diagnostic_folder = folder
        return folder
    except OSError:
        # An unwritable log directory must not prevent the lab application opening.
        if not logger.handlers:
            logger.addHandler(logging.NullHandler())
        return None


def install_exception_handler():
    """Show a plain error message rather than a disconnected reporting form."""
    def handle(kind, value, trace):
        if issubclass(kind, (KeyboardInterrupt, SystemExit)):
            return sys.__excepthook__(kind, value, trace)
        folder = configure_diagnostics()
        logging.getLogger("LabInterface").critical("Application failure", exc_info=(kind, value, trace))
        try:
            from tkinter import messagebox
            detail = f"\n\nLocal diagnostics: {folder}" if folder else ""
            messagebox.showerror("Lab Interface", f"{value}\n\nPlease report this directly to the application owner.{detail}")
        except Exception:
            sys.__excepthook__(kind, value, trace)
    sys.excepthook = handle


def __getattr__(name):
    if name == "FigureCanvasTkAgg":
        from .PlotlyCanvas import PlotlyFigureCanvas
        return PlotlyFigureCanvas
    raise AttributeError(name)
