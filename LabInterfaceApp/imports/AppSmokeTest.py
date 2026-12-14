"""Integration checks run inside the actual GUI process, including frozen builds."""
from contextlib import ExitStack
import json
from pathlib import Path
import platform
import sys
import tempfile
import time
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
                  backend=matplotlib.get_backend(), renderer="Plotly", checks=[], success=False)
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
            assets = getattr(app.canvas_tab2, "_assets", None)
            app.destroy()
            if assets is not None:
                report["plotly_assets_cleaned"] = not assets.parent.exists()
                if not report["plotly_assets_cleaned"]:
                    callback_errors.append("Plotly temporary assets were not cleaned up")
            if callback_errors:
                report["error"] = "\n".join(callback_errors)
                report["success"] = False
            exit_code = 0 if report["success"] else 1

        def exercise():
            try:
                if matplotlib.get_backend().lower() != "agg":
                    raise AssertionError("Only the Agg plotting model should be bundled; Plotly renders the graphs.")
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
                # Exercise the actual fitter and its report, not just a scipy import.
                time_ns = np.arange(0., 30., .05)
                irf = np.where(abs(time_ns - 3.) <= .5, np.exp(-.5*((time_ns-3.)/.1)**2), 0.)
                app.tcspc_decay_time_ns = app.tcspc_irf_time_ns = time_ns
                app.tcspc_irf_raw = irf
                app.tcspc_decay_raw = app._tcspc_reconvolved_multi_exp([1000.,5.,0.,2.,0.],time_ns,irf,.05,1)
                fitted = app._fit_tcspc_multi_exp_reconv(initial_params=[500.,4.5,0.,1.,0.],
                    fixed_params=[False,False,False,False,True])
                np.testing.assert_allclose(fitted["taus_ns"], [5.], rtol=.01)
                app.tcspc_fit_result = fitted
                app._plot_tcspc_fit_and_residuals(fitted)
                app._write_tcspc_fluofit_style_dat(fitted, folder / "fit.dat")
                from .DataExport import save_ta_data
                from scipy.io import loadmat
                save_ta_data(folder / "processed.mat", app.proc_dat, app.pipeline_type)
                save_ta_data(folder / "processed.csv", app.proc_dat, app.pipeline_type)
                np.testing.assert_array_equal(loadmat(folder / "processed.mat", struct_as_record=False)["TA"][0,0].TAMean, app.data)
                np.testing.assert_array_equal(np.loadtxt(folder / "processed.csv", delimiter=",", skiprows=1)[1:,1:], app.data)
                report["checks"].append("TCSPC fit, fit report, MATLAB/CSV matrix export")
            except Exception:
                report["error"] = traceback.format_exc()
                return app.after(50, finish)
            app.after(50, lambda: render_tab(0))

        def failed(error):
            report["error"] = str(error)
            report["success"] = False
            finish()

        def wait_for_canvas(canvas, continuation):
            deadline = time.monotonic() + 15
            def poll():
                if callback_errors:
                    return failed(callback_errors[-1])
                if canvas.last_error:
                    return failed(canvas.last_error)
                if canvas.ready and canvas.rendered_traces and canvas._idle_draw_id is None:
                    return continuation()
                if time.monotonic() > deadline:
                    return failed("Embedded Plotly did not render before timeout")
                app.after(50, poll)
            poll()

        cases = [
            ("TA spectra", 0, lambda: app.canvas_time),
            ("TA kinetics", 1, lambda: app.canvas_wl),
            ("TA map", 2, lambda: app.canvas_tab2),
            ("Fitting TA", 3, lambda: app.canvas_tab3_top),
            ("Fitting TCSPC", 3, lambda: app.canvas_tab3_bot),
            ("TCSPC fit and residuals", 4, lambda: app.tcspc_canvas),
        ]

        def render_tab(index):
            if index == len(cases):
                app._open_solvent_reference_page()
                return wait_for_canvas(app.solvent_canvas, solvent_rendered)
            label, tab, get_canvas = cases[index]
            app.tab_control.select(tab)
            canvas = get_canvas()
            canvas.draw()
            def rendered():
                report["checks"].append("Plotly rendered: " + label)
                if tab == 2:
                    # PNG must be returned by the embedded browser engine.
                    def png(data):
                        from io import BytesIO
                        from PIL import Image
                        with Image.open(BytesIO(data)) as image:
                            image.verify()
                        report["plotly_png"] = True
                        render_tab(index + 1)
                    canvas.capture_png(png, on_error=failed)
                elif label == "Fitting TCSPC":
                    from .PlotlyCanvas import export_plotly_canvases
                    def saved():
                        from PIL import Image
                        with Image.open(folder / "fitting.png") as image:
                            image.verify()
                        report["plotly_stacked_png"] = True
                        render_tab(index + 1)
                    export_plotly_canvases(folder / "fitting.png",
                        [app.canvas_tab3_top, app.canvas_tab3_bot], on_saved=saved, on_error=failed)
                else:
                    app.after(25, lambda: render_tab(index + 1))
            wait_for_canvas(canvas, rendered)

        def solvent_rendered():
            report["checks"].append("Plotly rendered: solvent reference map")
            app._fit_solvent_time_zero()
            dialog = next(w for w in app.winfo_children()
                          if w.winfo_class() == "Toplevel" and w is not app.solvent_window)
            canvases = [w._plotly_canvas for w in descendants(dialog) if hasattr(w, "_plotly_canvas")]
            wait_for_canvas(canvases[0], lambda: correction_rendered(dialog))

        def correction_rendered(dialog):
            report["checks"].append("Plotly rendered: interactive chirp dialog")
            canvas = next(w._plotly_canvas for w in descendants(dialog) if hasattr(w, "_plotly_canvas"))
            press(dialog, "Reset Points")
            def pick():
                canvas._web.eval_js("""(() => {
                    const plot = document.getElementById('plot');
                    const trace = plot.data.find(trace => trace.type === 'heatmap');
                    const ix = Math.floor(trace.x.length/2);
                    const iy = trace.meta.raw_y.reduce((best, value, i, values) =>
                        Math.abs(value) < Math.abs(values[best]) ? i : best, 0);
                    window.smokePoint = [ix, iy];
                    plot.emit('plotly_click', {points:[{data:trace,
                        customdata:[trace.meta.raw_x[ix], trace.meta.raw_y[iy]]}]});
                })()""", on_error=failed)
                wait_for_points(1, remove, "selection")
            def remove():
                def dispatch():
                    canvas._web.eval_js("""(() => {
                        const plot = document.getElementById('plot');
                        const trace = plot.data.find(trace => trace.type === 'heatmap');
                        const [ix, iy] = window.smokePoint, box = plot.getBoundingClientRect();
                        const xa = plot._fullLayout.xaxis, ya = plot._fullLayout.yaxis;
                        plot.dispatchEvent(new MouseEvent('contextmenu', {bubbles:true,
                            clientX:box.left+xa._offset+xa.d2p(trace.x[ix]),
                            clientY:box.top+ya._offset+ya.d2p(trace.y[iy])}));
                    })()""", on_error=failed)
                    wait_for_points(0, lambda: correction_finished(dialog), "removal")
                wait_for_canvas(canvas, dispatch)
            def wait_for_points(count, continuation, stage):
                deadline = time.monotonic() + 15
                def poll():
                    observed = len(canvas.figure.axes[0].lines[0].get_xdata())
                    if observed == count:
                        return continuation()
                    if time.monotonic() > deadline:
                        return failed(f"Chirp {stage} did not cross the browser bridge: "
                                      f"expected {count} point(s), observed {observed}; "
                                      f"canvas revision {canvas._revision}, rendered {canvas.rendered_revision}")
                    app.after(50, poll)
                app.after(50, poll)
            wait_for_canvas(canvas, pick)

        def correction_finished(dialog):
            report["checks"].append("Chirp selection and right-click removal through browser IPC")
            press(dialog, "Cancel")
            press(app.solvent_window, "Close")
            import tkwry._core
            from plotly.offline import get_plotlyjs
            report["tkwry_core_available"] = True
            report["plotly_javascript_available"] = bool(get_plotlyjs())
            report["success"] = True
            finish()

        app.after(0, exercise)
        app.after(90_000, lambda: (callback_errors.append("Smoke test timed out"), finish()))
        app.mainloop()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    return exit_code
