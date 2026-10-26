"""Tk canvas lifetime management and diagnostics for the windowed application."""
import faulthandler
import logging
from logging.handlers import RotatingFileHandler
import os
from pathlib import Path
import platform
import sys
import tkinter as tk

from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg as TkCanvas

_fatal_stream = None


def make_dialog_modal(dialog):
    """Acquire the Tk grab after mapping, without a nested visibility event loop."""
    def mapped(event):
        if event.widget is dialog and dialog.winfo_viewable():
            dialog.unbind("<Map>", binding)
            dialog.grab_set()
    binding = dialog.bind("<Map>", mapped, add="+")


def configure_diagnostics():
    """Keep diagnostics outside the signed/read-only application bundle."""
    global _fatal_stream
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
        return folder
    except OSError:
        # An unwritable log directory must not prevent the lab application opening.
        if not logger.handlers:
            logger.addHandler(logging.NullHandler())
        return None


class FigureCanvasTkAgg(TkCanvas):
    """Cancel Tk callbacks while the canvas still exists, including dialog Close."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.get_tk_widget().bind("<Destroy>", self._cancel_pending_callbacks, add="+")

    def _cancel_pending_callbacks(self, event):
        if event.widget is not self.get_tk_widget():
            return
        for name in ("_idle_draw_id", "_event_loop_id"):
            pending = getattr(self, name, None)
            if pending is not None:
                try:
                    self.get_tk_widget().after_cancel(pending)
                except tk.TclError:
                    pass
                setattr(self, name, None)
