"""Independent solvent reference data and the solvent dispersion workspace."""
from copy import copy, deepcopy
import json
import os
from pathlib import Path
import sys
import tempfile
import tkinter as tk
from tkinter import filedialog, messagebox, simpledialog, ttk

import numpy as np
from matplotlib.figure import Figure
from .PlotlyCanvas import PlotlyNavigationToolbar as NavigationToolbar2Tk
from .RuntimeSupport import FigureCanvasTkAgg

from .TAExperiment import TAExperiment
from .SpectralAxis import convert_spectral_axis
from .SolitonTAExperimentSelfContained import SolitonTAExperimentSelfContained


class SolventReference:
    """Store raw, baseline-subtracted and chirp-corrected solvent maps separately.

    Fits always use the unshifted baseline map. Coefficients are in original
    detector pixels (highest power first), with delays in ps.
    """

    def __init__(self, times, pixels, axis, kind, raw, source, metadata=None):
        self.times = np.asarray(times, dtype=float).reshape(-1).copy()
        self.pixels = np.asarray(pixels, dtype=float).reshape(-1).copy()
        self.axis = np.asarray(axis, dtype=float).reshape(-1).copy()
        self.kind = kind
        self.raw = np.asarray(raw, dtype=float).copy()
        self.source = str(source)
        self.metadata = dict(metadata or {})
        self.baseline = self.raw.copy()
        self.corrected = self.raw.copy()
        self.coefficients = np.array([], dtype=float)
        self.points = np.empty((0, 2), dtype=float)
        self.background_cutoff = None
        self.dispersion_applied = False
        self.view = {}
        self.validate()

    def validate(self):
        if self.kind not in ("pixel", "energy", "wavelength"):
            raise ValueError("Unknown solvent spectral units.")
        if (self.times.size < 2 or self.pixels.size < 2
                or self.axis.shape != self.pixels.shape
                or self.raw.shape != (self.times.size, self.pixels.size)):
            raise ValueError("A solvent map needs at least two delays and two spectral channels.")
        if (not np.all(np.isfinite(self.times)) or np.any(np.diff(self.times) <= 0)
                or not np.all(np.isfinite(self.pixels)) or np.any(np.diff(self.pixels) <= 0)
                or not np.all(np.isfinite(self.raw))):
            raise ValueError("Solvent delays and pixels must increase; map values must be finite.")
        if np.count_nonzero(np.isfinite(self.axis) & (self.axis > 0)) < 2:
            raise ValueError("The solvent needs at least two valid spectral channels.")
        for array in (self.baseline, self.corrected):
            if array.shape != self.raw.shape or not np.all(np.isfinite(array)):
                raise ValueError("Invalid processed solvent matrix.")
        if (self.coefficients.size > 5 or not np.all(np.isfinite(self.coefficients))
                or (self.dispersion_applied and not self.coefficients.size)):
            raise ValueError("Invalid saved solvent chirp fit.")
        if self.points.ndim != 2 or self.points.shape[1] != 2 or not np.all(np.isfinite(self.points)):
            raise ValueError("Invalid saved solvent time-zero points.")
        if self.view:
            if self.view.get("mode") not in ("Pixel", "Energy (eV)", "Wavelength (nm)"):
                raise ValueError("Invalid saved solvent spectral mode.")
            for key in ("spectral_scale", "time_scale"):
                if self.view.get(key) not in ("Linear", "Log", "Lin-log"):
                    raise ValueError("Invalid saved solvent scale.")
            for key in ("spectral", "time", "color"):
                bounds = np.asarray(self.view.get(key, []), dtype=float)
                if bounds.shape != (2,) or not np.all(np.isfinite(bounds)) or bounds[0] >= bounds[1]:
                    raise ValueError("Invalid saved solvent view range.")
            if not isinstance(self.view.get("colorbar"), bool):
                raise ValueError("Invalid saved solvent colorbar setting.")
            self.display_axis(self.view["mode"])
            for key, scale_key in (("spectral", "spectral_scale"), ("time", "time_scale")):
                if self.view[scale_key] == "Log" and self.view[key][0] <= 0:
                    raise ValueError("Saved log ranges must be positive.")

    @classmethod
    def from_experiment(cls, dat, source, calibrated=False, metadata=None):
        if isinstance(dat, SolitonTAExperimentSelfContained):
            return cls(dat.timesSorted, np.arange(1, dat.energyAxis.size + 1),
                       dat.energyAxis, "energy" if calibrated else "pixel",
                       dat.TAMeanSorted, source, metadata)
        order = np.argsort(dat.times)
        times = np.asarray(dat.times)[order]
        times, first = np.unique(times, return_index=True)
        return cls(times, dat.pixels, dat.wavelengths, "wavelength",
                   np.asarray(dat.TAMean)[order][first], source, metadata)

    def display_axis(self, mode):
        if mode == "Pixel":
            return self.pixels.copy(), "Pixel (channel)"
        if self.kind == "pixel":
            raise ValueError("Upload an energy-calibrated solvent to display physical spectral units.")
        if mode not in ("Energy (eV)", "Wavelength (nm)"):
            raise ValueError("Unknown solvent spectral mode.")
        target = "energy" if mode == "Energy (eV)" else "wavelength"
        return convert_spectral_axis(self.axis, self.kind, target), mode

    def subtract_background(self, upper):
        if not np.isfinite(upper) or not self.times[0] <= upper <= self.times[-1]:
            raise ValueError(f"Choose a finite delay in [{self.times[0]:g}, {self.times[-1]:g}] ps.")
        index = int(np.argmin(np.abs(self.times - upper)))
        self.background_cutoff = float(self.times[index])
        self.baseline = self.raw - self.raw[:index + 1].mean(axis=0)
        self._update_corrected()

    def set_fit(self, coefficients, points):
        values = np.asarray(coefficients, dtype=float).reshape(-1)
        if not 2 <= values.size <= 5 or not np.all(np.isfinite(values)):
            raise ValueError("Fit a finite polynomial of order 1 through 4.")
        self.coefficients = values.copy()
        self.points = np.asarray(points, dtype=float).reshape(-1, 2).copy()
        self._update_corrected()

    def _update_corrected(self):
        if self.dispersion_applied and self.coefficients.size:
            shifts = np.polyval(self.coefficients, self.pixels)
            self.corrected = np.column_stack([
                np.interp(self.times + shift, self.times, self.baseline[:, column], left=0., right=0.)
                for column, shift in enumerate(shifts)
            ])
        else:
            self.corrected = self.baseline.copy()

    def coefficients_for_signal(self, pixels, axis, kind):
        """Transfer the pixel polynomial only across matching acquisition axes."""
        if not self.coefficients.size:
            raise ValueError("Use Fit Time Zero to select the solvent feature and save a chirp fit first.")
        pixels, axis = np.asarray(pixels), np.asarray(axis)
        if pixels.shape != self.pixels.shape or not np.array_equal(pixels, self.pixels):
            raise ValueError("Solvent and signal must use the same detector channels. Upload a matching solvent.")
        if (kind == "pixel") != (self.kind == "pixel"):
            raise ValueError("Solvent and signal must both have spectral calibration, or both use pixels.")
        if kind != "pixel":
            valid = np.isfinite(axis) & (axis > 0)
            solvent_valid = np.isfinite(self.axis) & (self.axis > 0)
            if np.any(valid & ~solvent_valid):
                raise ValueError("The solvent has no calibration for some signal channels.")
            solvent_nm = convert_spectral_axis(self.axis[valid], self.kind, "wavelength")
            signal_nm = convert_spectral_axis(axis[valid], kind, "wavelength")
            if not np.allclose(solvent_nm, signal_nm, rtol=1e-6, atol=1e-6):
                raise ValueError("Solvent and signal spectral calibrations differ. Upload a matching solvent.")
        return self.coefficients.copy()

    def save(self, path):
        """Atomically replace the cached reference; never deserialize executable objects."""
        self.validate()
        path = Path(path)
        info = dict(version=1, kind=self.kind, source=self.source, metadata=self.metadata,
                    background_cutoff=self.background_cutoff,
                    dispersion_applied=self.dispersion_applied, view=self.view)
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = None
        try:
            with tempfile.NamedTemporaryFile(dir=path.parent, suffix=".npz", delete=False) as handle:
                temporary = Path(handle.name)
                np.savez_compressed(handle, info=json.dumps(info), times=self.times,
                                    pixels=self.pixels, axis=self.axis, raw=self.raw,
                                    baseline=self.baseline, corrected=self.corrected,
                                    coefficients=self.coefficients, points=self.points)
            temporary.replace(path)
        finally:
            if temporary is not None and temporary.exists():
                temporary.unlink()

    @classmethod
    def load(cls, path):
        with np.load(path, allow_pickle=False) as saved:
            info = json.loads(str(saved["info"].item()))
            if info["version"] != 1:
                raise ValueError("Unsupported solvent reference version.")
            ref = cls(saved["times"], saved["pixels"], saved["axis"], info["kind"],
                      saved["raw"], info["source"], info["metadata"])
            for name in ("baseline", "corrected", "coefficients", "points"):
                setattr(ref, name, saved[name].copy())
            ref.background_cutoff = info["background_cutoff"]
            ref.dispersion_applied = info["dispersion_applied"]
            ref.view = info["view"]
            ref.validate()
            return ref


class SolventReferenceMixin:
    def _solvent_reference_path(self):
        override = os.environ.get("LABINTERFACE_SOLVENT_REFERENCE")
        if override:
            return Path(override)
        if sys.platform == "win32":
            folder = Path(os.environ.get("LOCALAPPDATA", Path.home() / "AppData" / "Local"))
        elif sys.platform == "darwin":
            folder = Path.home() / "Library" / "Application Support"
        else:
            folder = Path(os.environ.get("XDG_DATA_HOME", Path.home() / ".local" / "share"))
        return folder / "LabInterface" / "solvent_reference.npz"

    def _initialize_solvent_reference(self):
        self.solvent_reference = None
        self.solvent_window = None
        self._solvent_cache_error = ""
        path = self._solvent_reference_path()
        if path.is_file():
            try:
                self.solvent_reference = SolventReference.load(path)
            except Exception as exc:
                self._solvent_cache_error = f"Could not restore saved solvent: {exc}"

    def _commit_solvent_reference(self, reference):
        reference.save(self._solvent_reference_path())
        self.solvent_reference = reference
        self._solvent_cache_error = ""
        self._draw_solvent_map()

    def _open_solvent_reference_page(self):
        if self.solvent_window is not None and self.solvent_window.winfo_exists():
            self.solvent_window.lift()
            return
        dlg = tk.Toplevel(self)
        self.solvent_window = dlg
        dlg.title("Solvent Reference — Dispersion Correction")
        dlg.geometry("1160x860")
        dlg.minsize(980, 720)
        dlg.grid_columnconfigure(0, weight=1)
        dlg.grid_rowconfigure(5, weight=1)
        ttk.Label(dlg, padding=8, wraplength=1100, text=(
            "Import a solvent reference, then use Fit Time Zero to select its prompt feature. "
            "Background Correction and Dispersion Correction on this solvent are optional. "
            "Apply to Signal transfers the saved chirp fit. The solvent and fit are saved across restarts "
            "until you import a replacement. Use a reference measured with matching acquisition optics."
        )).grid(row=0, column=0, sticky="ew")
        buttons = ttk.Frame(dlg, padding=(8, 0))
        buttons.grid(row=1, column=0, sticky="ew")
        for label, callback in (("Import Solvent", self._import_solvent_reference),
                                ("Background Correction", self._solvent_background_correction),
                                ("Fit Time Zero", self._fit_solvent_time_zero),
                                ("Dispersion Correction", self._solvent_dispersion_correction),
                                ("Apply to Signal", self._apply_solvent_to_signal)):
            ttk.Button(buttons, text=label, command=callback).pack(side="left", padx=3, pady=4)
        self.solvent_info_var = tk.StringVar()
        ttk.Label(dlg, textvariable=self.solvent_info_var, padding=8, wraplength=1100).grid(
            row=2, column=0, sticky="ew")

        scales = ttk.Frame(dlg, padding=(8, 0))
        scales.grid(row=3, column=0, sticky="ew")
        self.solvent_mode_var = tk.StringVar(value="Pixel")
        self.solvent_spectral_scale_var = tk.StringVar(value="Linear")
        self.solvent_time_scale_var = tk.StringVar(value="Linear")
        self.solvent_colorbar_var = tk.BooleanVar(value=True)
        for label, variable, choices in (
                ("Spectral axis", self.solvent_mode_var, ["Pixel", "Energy (eV)", "Wavelength (nm)"]),
                ("Spectral scale", self.solvent_spectral_scale_var, ["Linear", "Log", "Lin-log"]),
                ("Time scale", self.solvent_time_scale_var, ["Linear", "Log", "Lin-log"])):
            ttk.Label(scales, text=label).pack(side="left", padx=4)
            ttk.Combobox(scales, textvariable=variable, values=choices, state="readonly",
                         width=17).pack(side="left", padx=4)
        ttk.Checkbutton(scales, text="Show Colorbar", variable=self.solvent_colorbar_var).pack(side="left")

        ranges = ttk.LabelFrame(dlg, text="Solvent Map Ranges", padding=6)
        ranges.grid(row=4, column=0, sticky="ew", padx=8, pady=4)
        self.solvent_range_vars = {}
        for col, (label, units) in enumerate((("Spectral", "selected units"), ("Time", "ps"), ("Color", "ΔA"))):
            group = ttk.Frame(ranges)
            group.grid(row=0, column=col, sticky="ew", padx=4)
            ranges.grid_columnconfigure(col, weight=1)
            self.solvent_range_vars[label] = self._add_numeric_range_inputs(group, label, units, 0, 1)
        range_buttons = ttk.Frame(ranges)
        range_buttons.grid(row=1, column=0, columnspan=3, sticky="ew", pady=4)
        for label, callback in (("Re-graph", self._regraph_solvent_map),
                                ("Reset Ranges", self._reset_solvent_ranges),
                                ("Near Time Zero", self._solvent_near_time_zero),
                                ("Full Delay Range", self._solvent_full_delay_range)):
            ttk.Button(range_buttons, text=label, command=callback).pack(side="left", padx=3)
        self.solvent_fig = Figure(figsize=(10, 5.5), dpi=100)
        self.solvent_canvas = FigureCanvasTkAgg(self.solvent_fig, master=dlg)
        self.solvent_canvas.get_tk_widget().grid(row=5, column=0, sticky="nsew", padx=8)
        toolbar_frame = ttk.Frame(dlg)
        toolbar_frame.grid(row=6, column=0, sticky="ew", padx=8)
        NavigationToolbar2Tk(self.solvent_canvas, toolbar_frame).update()
        self.solvent_status_var = tk.StringVar(value=self._solvent_cache_error)
        ttk.Label(dlg, textvariable=self.solvent_status_var, padding=8, wraplength=1100).grid(
            row=7, column=0, sticky="ew")
        ttk.Button(dlg, text="Close", command=self._close_solvent_page).grid(
            row=8, column=0, sticky="e", padx=12, pady=6)
        dlg.protocol("WM_DELETE_WINDOW", self._close_solvent_page)
        dlg.bind("<Escape>", lambda _: self._close_solvent_page())
        self._draw_solvent_map()

    def _import_solvent_reference(self):
        path = filedialog.askopenfilename(parent=self.solvent_window, title="Import Solvent TA Reference",
                                         filetypes=[("JSON acquisitions", "*.json"), ("Soliton TXT", "*.txt"),
                                                    ("Soliton CSV", "*.csv"), ("All Files", "*")])
        if not path:
            return
        try:
            suffix = Path(path).suffix.lower()
            if suffix in (".json", ""):
                reference = SolventReference.from_experiment(TAExperiment(path), path)
            elif suffix in (".txt", ".csv"):
                n = simpledialog.askinteger("Solvent Import", "Number of scans to combine:",
                                            parent=self.solvent_window, initialvalue=1, minvalue=1)
                if n is None:
                    return
                mirrored = messagebox.askyesno("Solvent Import", "Is this a mirrored delay scan?",
                                              parent=self.solvent_window)
                calibration = simpledialog.askstring(
                    "Solvent Energy Calibration", "Optional A, E, T0 coefficients, comma or space separated.\n"
                    "Leave blank for detector pixels.", parent=self.solvent_window, initialvalue="")
                if calibration is None:
                    return
                coefficients = None
                if calibration.strip():
                    coefficients = [float(v) for v in calibration.replace(",", " ").split()]
                    if len(coefficients) != 3 or not np.all(np.isfinite(coefficients)):
                        raise ValueError("Enter exactly three finite calibration coefficients: A, E, T0.")
                dat = SolitonTAExperimentSelfContained(Path(path).parent, Path(path).name, n)
                dat.loadSolitonScans_SC()
                if mirrored:
                    dat.unmirrorScans_SC()
                else:
                    dat.processSolitonTimes_SC()
                dat.energyAxis = self._infer_energy_axis_from_txt(path, coefficients)
                reference = SolventReference.from_experiment(
                    dat, path, coefficients is not None,
                    dict(n_scans=n, is_mirrored=mirrored, calibration=coefficients))
            else:
                raise ValueError("Use a Burritos JSON acquisition or Soliton time-plus-pixels TXT/CSV file.")
            self._commit_solvent_reference(reference)
            self.solvent_status_var.set("Solvent imported and saved. Fit its time-zero feature when ready.")
        except Exception as exc:
            messagebox.showerror("Solvent Import", str(exc), parent=self.solvent_window)

    def _require_solvent(self):
        if self.solvent_reference is None:
            self.solvent_status_var.set("Import a solvent reference first.")
            return False
        return True

    def _solvent_background_correction(self):
        if not self._require_solvent():
            return
        upper = simpledialog.askfloat("Solvent Background Correction", "Pre-signal upper delay (ps):",
                                      parent=self.solvent_window)
        if upper is None:
            return
        try:
            candidate = deepcopy(self.solvent_reference)
            candidate.view = self._current_solvent_view()
            candidate.subtract_background(upper)
            self._commit_solvent_reference(candidate)
            self.solvent_status_var.set(f"Solvent background subtracted through {candidate.background_cutoff:g} ps; saved.")
        except Exception as exc:
            self.solvent_status_var.set(f"Solvent background correction failed: {exc}")

    def _fit_solvent_time_zero(self):
        if self._require_solvent():
            self._open_interactive_dispersion_dialog(reference=self.solvent_reference)

    def _save_solvent_fit(self, reference, coefficients, points):
        # A fit dialog cannot overwrite a solvent imported after that dialog opened.
        if reference is not self.solvent_reference:
            raise ValueError("The solvent changed. Reopen Fit Time Zero for the current reference.")
        candidate = deepcopy(reference)
        candidate.view = self._current_solvent_view()
        candidate.set_fit(coefficients, points)
        self._commit_solvent_reference(candidate)
        self.solvent_status_var.set("Solvent time-zero fit saved. Apply to Signal when ready.")

    def _solvent_dispersion_correction(self):
        if not self._require_solvent():
            return
        if not self.solvent_reference.coefficients.size:
            self.solvent_status_var.set("Use Fit Time Zero first, then optionally correct the solvent preview.")
            self._fit_solvent_time_zero()
            return
        try:
            candidate = deepcopy(self.solvent_reference)
            candidate.view = self._current_solvent_view()
            candidate.dispersion_applied = True
            candidate._update_corrected()
            self._commit_solvent_reference(candidate)
            self.solvent_status_var.set("Solvent dispersion corrected and saved. The saved original chirp fit is retained.")
        except Exception as exc:
            self.solvent_status_var.set(f"Solvent dispersion correction failed: {exc}")

    def _apply_solvent_to_signal(self):
        if not self._require_solvent():
            return
        if self.data is None:
            self.solvent_status_var.set("Load a signal in the main window before applying the solvent fit.")
            return
        try:
            dat = self._get_working_dat()
            is_soliton = self.pipeline_type == "soliton"
            axis = np.asarray(dat.energyAxis if is_soliton else dat.wavelengths)
            kind = ("energy" if getattr(self, "soliton_has_energy_calibration", False) else "pixel") if is_soliton else "wavelength"
            pixels = np.arange(1, axis.size + 1, dtype=float) if is_soliton else dat.pixels
            coefficients = self.solvent_reference.coefficients_for_signal(pixels, axis, kind)
            # Processing assigns new arrays; the measured scans are read-only
            # here, so retain them without copying the full acquisition cube.
            candidate = copy(dat)
            if is_soliton:
                candidate.chirpCorrectionSoliton_SC(np.pad(coefficients, (5 - coefficients.size, 0)))
            else:
                # The acquisition scans retain the unshifted background-subtracted
                # values. Recombine them so repeated applications replace the chirp.
                candidate.combine_scans()
                candidate.correctDispersion(coefficients)
            candidate.solventReferenceSource = self.solvent_reference.source
            self.proc_dat = candidate
            self._refresh_dat("Saved solvent dispersion fit applied to signal.")
            self.solvent_status_var.set("Saved solvent fit applied to signal. The solvent reference is retained.")
        except Exception as exc:
            self.solvent_status_var.set(f"Could not apply solvent fit: {exc}")

    def _solvent_default_view(self):
        ref = self.solvent_reference
        mode = {"pixel": "Pixel", "energy": "Energy (eV)", "wavelength": "Wavelength (nm)"}[ref.kind]
        axis, _ = ref.display_axis(mode)
        axis = axis[np.isfinite(axis)]
        limit = float(np.percentile(np.abs(ref.corrected), 99)) or 1e-12
        return dict(mode=mode, spectral_scale="Linear", time_scale="Linear", colorbar=True,
                    spectral=[float(axis.min()), float(axis.max())],
                    time=[float(ref.times.min()), float(ref.times.max())], color=[-limit, limit])

    def _draw_solvent_map(self):
        if self.solvent_window is None or not self.solvent_window.winfo_exists():
            return
        ref = self.solvent_reference
        if ref is None:
            self.solvent_fig.clear()
            self.solvent_ax = self.solvent_fig.add_subplot(111)
            self.solvent_ax.text(.5, .5, "Import a solvent TA reference", ha="center", va="center")
            self.solvent_info_var.set("No solvent reference loaded.")
            self.solvent_canvas.draw_idle()
            return
        view = ref.view or self._solvent_default_view()
        self.solvent_mode_var.set(view["mode"])
        self.solvent_spectral_scale_var.set(view["spectral_scale"])
        self.solvent_time_scale_var.set(view["time_scale"])
        self.solvent_colorbar_var.set(view["colorbar"])
        for key, label in (("spectral", "Spectral"), ("time", "Time"), ("color", "Color")):
            for var, value in zip(self.solvent_range_vars[label], view[key]):
                var.set(f"{value:.10g}")
        self._render_solvent_view(view)
        fit = ", ".join(f"{v:.6g}" for v in ref.coefficients) if ref.coefficients.size else "not fitted"
        bg = "none" if ref.background_cutoff is None else f"through {ref.background_cutoff:g} ps"
        self.solvent_info_var.set(f"Reference: {ref.source}\nBackground: {bg} | Solvent dispersion: "
                                 f"{'applied' if ref.dispersion_applied else 'not applied'} | Chirp coefficients: {fit}")

    def _render_solvent_view(self, view):
        ref = self.solvent_reference
        axis, label = ref.display_axis(view["mode"])
        xvalid = np.isfinite(axis)
        tvalid = np.ones(ref.times.size, dtype=bool)
        if view["spectral_scale"] == "Log":
            xvalid &= axis > 0
            if view["spectral"][0] <= 0:
                raise ValueError("Spectral log range must be positive.")
        if view["time_scale"] == "Log":
            tvalid &= ref.times > 0
            if view["time"][0] <= 0:
                raise ValueError("Time log range must be positive.")
        if xvalid.sum() < 2 or tvalid.sum() < 2:
            raise ValueError("The selected scales need at least two valid coordinates on each axis.")
        order = np.argsort(axis[xvalid])
        x = axis[xvalid][order]
        z = ref.corrected[np.ix_(tvalid, xvalid)][:, order]
        self.solvent_fig.clear()
        self.solvent_ax = ax = self.solvent_fig.add_subplot(111)
        mesh = ax.pcolormesh(x, ref.times[tvalid], np.clip(z, *view["color"]), shading="auto",
                             cmap="RdBu_r", norm=self._ta_map_color_norm(*view["color"]))
        ax._lab_heatmap_data = (x, ref.times[tvalid], z)
        if ref.coefficients.size:
            curve = np.zeros(x.size) if ref.dispersion_applied else np.polyval(ref.coefficients, ref.pixels[xvalid][order])
            ax.plot(x, curve, color="limegreen", lw=2, label="Saved time-zero fit")
            ax.legend(loc="best")
        ax.set(title="Solvent Reference — TA Map", xlabel=label, ylabel="Time (ps)")
        self._apply_selected_scale(ax, "x", view["spectral_scale"], x)
        self._apply_selected_scale(ax, "y", view["time_scale"], ref.times[tvalid])
        ax.set_xlim(*view["spectral"])
        ax.set_ylim(*view["time"])
        if view["colorbar"]:
            self.solvent_fig.colorbar(mesh, ax=ax, label="Transient absorption / OD")
        self.solvent_fig.tight_layout()
        self._solvent_active_view = deepcopy(view)
        def sync_ranges(_):
            for name, bounds in (("Spectral", sorted(ax.get_xlim())), ("Time", sorted(ax.get_ylim()))):
                for variable, value in zip(self.solvent_range_vars[name], bounds):
                    variable.set(f"{value:.10g}")
        ax.callbacks.connect("xlim_changed", sync_ranges)
        ax.callbacks.connect("ylim_changed", sync_ranges)
        self.solvent_canvas.draw_idle()

    def _current_solvent_view(self):
        view = deepcopy(self._solvent_active_view)
        view["spectral"] = list(sorted(self.solvent_ax.get_xlim()))
        view["time"] = list(sorted(self.solvent_ax.get_ylim()))
        return view

    def _regraph_solvent_map(self):
        if not self._require_solvent():
            return
        try:
            view = dict(mode=self.solvent_mode_var.get(), spectral_scale=self.solvent_spectral_scale_var.get(),
                        time_scale=self.solvent_time_scale_var.get(), colorbar=self.solvent_colorbar_var.get())
            for key, label in (("spectral", "Spectral"), ("time", "Time"), ("color", "Color")):
                low, high = [float(v.get()) for v in self.solvent_range_vars[label]]
                if not np.all(np.isfinite([low, high])) or low >= high:
                    raise ValueError(f"{label}: enter finite Min < Max.")
                view[key] = [low, high]
            previous_mode = (self.solvent_reference.view or self._solvent_default_view())["mode"]
            if view["mode"] != previous_mode:
                axis, _ = self.solvent_reference.display_axis(view["mode"])
                finite = axis[np.isfinite(axis)]
                view["spectral"] = [float(finite.min()), float(finite.max())]
            # Validate/render before committing view settings to disk.
            self._render_solvent_view(view)
            candidate = deepcopy(self.solvent_reference)
            candidate.view = view
            self._commit_solvent_reference(candidate)
            self.solvent_status_var.set("Solvent view ranges saved.")
        except Exception as exc:
            self.solvent_status_var.set(f"Invalid solvent view: {exc}")

    def _reset_solvent_ranges(self):
        if not self._require_solvent():
            return
        try:
            candidate = deepcopy(self.solvent_reference)
            candidate.view = self._solvent_default_view()
            self._commit_solvent_reference(candidate)
        except Exception as exc:
            self.solvent_status_var.set(f"Could not save solvent ranges: {exc}")

    def _solvent_near_time_zero(self):
        if self._require_solvent():
            low, high = max(-2., self.solvent_reference.times[0]), min(2., self.solvent_reference.times[-1])
            if low < high:
                for var, value in zip(self.solvent_range_vars["Time"], (low, high)):
                    var.set(str(value))
                self._regraph_solvent_map()

    def _solvent_full_delay_range(self):
        if self._require_solvent():
            for var, value in zip(self.solvent_range_vars["Time"], self.solvent_reference.times[[0, -1]]):
                var.set(str(value))
            self._regraph_solvent_map()

    def _close_solvent_page(self):
        if self.solvent_reference is not None:
            try:
                candidate = deepcopy(self.solvent_reference)
                candidate.view = self._current_solvent_view()
                candidate.save(self._solvent_reference_path())
                self.solvent_reference = candidate
            except Exception as exc:
                self.solvent_status_var.set(f"Could not save solvent view: {exc}")
                return
        # Cancel the canvas's pending idle draw before its Tk widget disappears.
        # Otherwise reopening the workspace can dispatch a deleted Tcl command.
        pending = getattr(self.solvent_canvas, "_idle_draw_id", None)
        if pending is not None:
            self.solvent_canvas.get_tk_widget().after_cancel(pending)
            self.solvent_canvas._idle_draw_id = None
        self.solvent_window.destroy()
        self.solvent_window = None
