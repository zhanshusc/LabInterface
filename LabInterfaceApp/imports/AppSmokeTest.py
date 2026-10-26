"""Integration checks run inside the actual GUI process, including frozen builds."""
from contextlib import ExitStack
import json
from pathlib import Path
import platform
import sys
import tempfile
import traceback
from unittest.mock import patch

import matplotlib
import numpy as np
from tkinter import messagebox, simpledialog, ttk

from .SolventReference import SolventReference
from .SpectralAxis import HC_EV_NM


def run_smoke_test(app_class, output_path):
    output_path = Path(output_path).resolve()
    report = dict(python=platform.python_version(), platform=platform.platform(),
                  architecture=platform.machine(), frozen=bool(getattr(sys, "frozen", False)),
                  backend=matplotlib.get_backend(), checks=[], success=False)
    callback_errors = []
    exit_code = 1

    def descendants(widget):
        for child in widget.winfo_children():
            yield child
            yield from descendants(child)

    def press(root, text):
        next(w for w in descendants(root) if isinstance(w, ttk.Button) and w.cget("text") == text).invoke()
        if callback_errors:
            raise RuntimeError(callback_errors[-1])

    with tempfile.TemporaryDirectory(prefix="labinterface-smoke-") as directory, ExitStack() as stack:
        folder = Path(directory)
        stack.enter_context(patch.dict("os.environ", LABINTERFACE_SOLVENT_REFERENCE=str(folder / "reference.npz")))
        stack.enter_context(patch.object(app_class, "_maximize_main_window", lambda self: self.withdraw()))
        app = app_class()
        if sys.platform == "darwin":
            # Exercise actual Aqua window mapping/grabs in the CI login session.
            app.geometry("1280x800")
            app.deiconify()
        app.report_callback_exception = lambda kind, value, trace: callback_errors.append(
            "".join(traceback.format_exception(kind, value, trace)))
        report["tk"] = str(app.tk.call("info", "patchlevel"))
        report["tk_package"] = str(app.tk.call("package", "require", "Tk"))

        def unexpected_dialog(title, text, **kwargs):
            raise RuntimeError(f"{title}: {text}")

        stack.enter_context(patch.object(messagebox, "showerror", unexpected_dialog))
        stack.enter_context(patch.object(messagebox, "showinfo", unexpected_dialog))
        stack.enter_context(patch.object(simpledialog, "askfloat", return_value=-2.))

        def finish():
            nonlocal exit_code
            if callback_errors:
                report["error"] = "\n".join(callback_errors)
                report["success"] = False
            exit_code = 0 if report["success"] else 1
            app.destroy()

        def exercise():
            try:
                if matplotlib.get_backend().lower() != "tkagg":
                    raise AssertionError("The embedded application must use TkAgg.")
                if sys.platform == "darwin" and int(app.tk.call(
                        "package", "vcompare", report["tk_package"], "8.6.12")) < 0:
                    raise AssertionError("The macOS bundle requires Tk 8.6.12 or newer.")
                times = np.linspace(-3., 5., 81)
                pixels = np.arange(1., 17.)
                raw = np.exp(-((times[:, None] - pixels[None, :] * .015) / .4) ** 2) + pixels
                scan = folder / "scan1.csv"
                np.savetxt(scan, np.column_stack((times, raw)), delimiter=",")
                options = dict(n_scans=1, is_mirrored=False, background_upper_bound=-2.,
                               calibration=None, chirp_coefficients=[0.] * 5)
                with patch.object(app, "_get_soliton_import_options", return_value=options):
                    app.run_analysis(scan)
                app.plot_time_slices()
                app.plot_wavelength_slices()
                press(app, "Background Correction")
                count = np.argmin(abs(times + 2.)) + 1
                np.testing.assert_allclose(app.data, raw - raw[:count].mean(axis=0), atol=1e-12)
                report["checks"].append("Soliton background correction and all plot refreshes")
                # Unit changes use the immutable calibration and preserve column values.
                app.soliton_has_energy_calibration = True
                dat = app.proc_dat
                dat.energyAxis = dat.energyAxis_CC = np.linspace(1.5, 4., pixels.size)
                app._reset_spectral_mode_on_pull = True
                app._pull_current_dat_arrays()
                original_data = app.data.copy()
                for mode in ("Wavelength (nm)", "Pixel", "Energy (eV)"):
                    app.spectral_axis_mode_var.set(mode)
                    np.testing.assert_array_equal(app.data, original_data)
                    np.testing.assert_allclose(
                        app._wavelengths_to_current_spectral_axis(HC_EV_NM / dat.energyAxis),
                        app.wavelength, rtol=1e-14)
                    # Reversing spectral direction must reorder the plotted
                    # matrix with its coordinates, rather than relabel columns.
                    plotted = np.clip(original_data[:, np.argsort(app.wavelength)],
                                      float(app.map_vmin_var.get()), float(app.map_vmax_var.get()))
                    np.testing.assert_allclose(app.map_ax.collections[0].get_array(), plotted)
                np.testing.assert_allclose(app.wavelength, dat.energyAxis)
                report["checks"].append("Energy/wavelength/pixel switching, traces and map")
                app.dispersion_correction()
                chooser = next(w for w in app.winfo_children() if w.winfo_class() == "Toplevel")
                app.update_idletasks()
                press(chooser, "Solvent Reference Correction")
                ref = SolventReference(times, pixels, HC_EV_NM / dat.energyAxis,
                                       "wavelength", raw, "synthetic-solvent")
                ref.set_fit([.015, 0.], [[1., .015], [16., .24]])
                app._commit_solvent_reference(ref)
                app._fit_solvent_time_zero()
                app.update_idletasks()
                fit_dialog = next(w for w in app.winfo_children()
                                  if w.winfo_class() == "Toplevel" and w is not app.solvent_window)
                press(fit_dialog, "Cancel")
                report["checks"].append("Dispersion chooser and solvent fitting dialog open/close")
                press(app.solvent_window, "Background Correction")
                press(app.solvent_window, "Dispersion Correction")
                press(app.solvent_window, "Apply to Signal")
                expected = np.column_stack([np.interp(times + .015 * p, times, original_data[:, j], left=0., right=0.)
                                           for j, p in enumerate(pixels)])
                np.testing.assert_allclose(app.data, expected, atol=1e-12)
                press(app.solvent_window, "Apply to Signal")
                np.testing.assert_allclose(app.data, expected, atol=1e-12)
                press(app.solvent_window, "Close")
                app._initialize_solvent_reference()
                np.testing.assert_allclose(app.solvent_reference.coefficients, [.015, 0.])
                report["checks"].append("Solvent background/chirp, cross-unit transfer and persistence")
                # A cancelled Soliton import must not change the live pipeline.
                with patch.object(app, "_get_soliton_import_options", return_value=None):
                    try:
                        app.run_analysis(scan)
                    except ValueError:
                        pass
                np.testing.assert_allclose(app.data, expected, atol=1e-12)
                report["checks"].append("Cancelled import retains the active experiment")
                acquisition = dict(
                    Spectrometer=dict(num_pixels=16, wavelength_calibration=dict(slope=10., intercept=400.)),
                    TransientAbsorption=dict(time_delays=times.tolist(), scans=[dict(
                        TAMean=raw.tolist(), TAVariance=np.ones_like(raw).tolist(),
                        TANShots=np.ones_like(raw).tolist())]))
                json_path = folder / "signal.json"
                json_path.write_text(json.dumps(acquisition), encoding="utf-8")
                app.run_analysis(json_path)
                original = app.proc_dat
                original.correctDispersion([0., .2])
                press(app, "Background Correction")
                baseline = raw - raw[:count].mean(axis=0)
                expected = np.column_stack([original._interpolate_extrapolate(times + .2, times, baseline[:, j])
                                           for j in range(pixels.size)])
                np.testing.assert_allclose(app.data, expected, atol=1e-12)
                report["checks"].append("Burritos background correction preserves the chirp fit")
                globals_dict = app._fit_tcspc_multi_exp_reconv.__globals__
                solver = globals_dict["least_squares"]
                if solver is None:
                    raise AssertionError("The scipy optimizer is missing from the application.")
                report["sdt_reader_available"] = globals_dict["SdtFile"] is not None
                if report["frozen"] and not report["sdt_reader_available"]:
                    raise AssertionError("The SDT reader is missing from the frozen application.")
                np.testing.assert_allclose(solver(lambda value: value - 1., [0.]).x, [1.])
                report["checks"].append("Scipy optimizer (SDT reader required in frozen builds)")
                report["success"] = True
            except Exception:
                report["error"] = traceback.format_exc()
            app.after(50, finish)  # Flush actual Tk/Matplotlib idle callbacks before success.

        app.after(0, exercise)
        app.after(60_000, lambda: (callback_errors.append("Smoke test timed out"), finish()))
        app.mainloop()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    return exit_code
