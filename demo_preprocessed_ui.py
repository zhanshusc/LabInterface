"""Launch the real Lab Interface with local, independently processed examples.

This launcher leaves application source and acquisition files unchanged.
Run with the LabInterface conda environment; --prepare-only writes diagnostics.
"""
from pathlib import Path
import copy
import json
import os
import sys

ROOT = Path(__file__).resolve().parent
from research_paths import data_directory, first_data_file, output_directory, require_data_file

OUTPUT = output_directory() / "preprocessing_demo"
OUTPUT.mkdir(parents=True, exist_ok=True)
os.environ["LABINTERFACE_LOG_DIR"] = str(OUTPUT / "logs")
os.environ["LABINTERFACE_SOLVENT_REFERENCE"] = str(OUTPUT / "demo_solvent_reference.npz")
sys.path.insert(0, str(ROOT / "LabInterfaceApp"))
import numpy as np
from scipy.optimize import least_squares
from scipy.special import xlogy
from sdtfile import SdtFile
from imports.TAExperiment import TAExperiment


def load_sdt(path):
    with SdtFile(path) as source:
        counts = np.asarray(source.data[0], dtype=float).reshape(-1)
        times = np.asarray(source.times[0], dtype=float) * 1e9
        saturated = int(np.count_nonzero(counts == np.iinfo(source.data[0].dtype).max))
        increment = int(source.measure_info[0]["incr"])
        if increment < 1:
            raise ValueError("Invalid SDT count increment")
    return times, counts, saturated, increment


def tail_fit(times, counts, start=8.0, end=45.0):
    mask = (times >= start) & (times <= end)
    x, y = times[mask] - start, counts[mask]

    def prediction(parameters):
        amplitude, lifetime, background = parameters
        return amplitude * np.exp(-x / lifetime) + background

    def residual(parameters):
        model = np.maximum(prediction(parameters), 1e-12)
        deviance = 2 * (model - y + xlogy(y, y / model))
        return np.sign(y - model) * np.sqrt(np.maximum(deviance, 0))

    result = least_squares(residual, [max(y[0], 1), 5.5, 0.1],
                           bounds=([0, .05, 0], [np.inf, 100, np.inf]),
                           x_scale="jac", max_nfev=1000)
    if not result.success:
        raise RuntimeError(result.message)
    model = np.full_like(counts, np.nan)
    model[mask] = prediction(result.x)
    residuals = np.full_like(counts, np.nan)
    residuals[mask] = residual(result.x)
    return dict(start_ns=start, end_ns=end, amplitude_counts=float(result.x[0]),
                lifetime_ns=float(result.x[1]), background_counts=float(result.x[2]),
                poisson_deviance_per_dof=float(np.sum(residuals[mask] ** 2) / (mask.sum() - 3)),
                model=model, residuals=residuals, mask=mask)


def prepare(validate=False):
    ta_path = require_data_file(data_directory() / "pyrazine_30mM_water_MA_s1_05042023")
    raw = TAExperiment(ta_path)
    processed = copy.copy(raw)
    processed.scans = copy.deepcopy(raw.scans)
    processed.subtractTABackground(-0.6)
    baseline_mask = raw.times <= raw.times[np.argmin(abs(raw.times + .6))]
    if validate:
        assert np.all(np.diff(raw.times) > 0)
        assert np.all(np.isfinite(processed.TAMean))
        assert not np.shares_memory(raw.scans[0].TAMean, processed.scans[0].TAMean)
        for before, after in zip(raw.scans, processed.scans):
            expected = before.TAMean - before.TAMean[baseline_mask].mean(axis=0)
            np.testing.assert_allclose(after.TAMean, expected, atol=1e-14)
            np.testing.assert_allclose(after.TAMean[baseline_mask].mean(axis=0), 0, atol=1e-14)
    decay_path = first_data_file("tcspc/tryptamine*.sdt")
    irf_path = first_data_file("tcspc/irf*.sdt")
    times, stored_counts, decay_max_bins, increment = load_sdt(decay_path)
    irf_times, stored_irf, irf_max_bins, irf_increment = load_sdt(irf_path)
    # SDT histogram values increment by this setting for each detected event.
    # Correct it before applying photon-count statistics; retain stored arrays.
    counts, irf = stored_counts / increment, stored_irf / irf_increment
    fit = tail_fit(times, counts)
    sensitivity = [tail_fit(times, counts, start) for start in [7., 8., 10., 12.]] if validate else []
    band = (raw.wavelengths >= 320) & (raw.wavelengths <= 700)
    report = dict(
        ta=dict(file=str(ta_path), chemical="pyrazine in water", scans=raw.nScans,
                matrix_shape=list(raw.TAMean.shape), pump_wavelength_nm=raw.pumpWavelength,
                delay_range_ps=[float(raw.times.min()), float(raw.times.max())],
                baseline_window_ps=[float(raw.times[baseline_mask].min()), float(raw.times[baseline_mask].max())],
                baseline_delays=int(baseline_mask.sum()),
                baseline_spectrum_rms_raw_OD=float(np.sqrt(np.mean(raw.TAMean[baseline_mask][:, band].mean(axis=0)**2))),
                baseline_spectrum_rms_processed_OD=float(np.sqrt(np.mean(processed.TAMean[baseline_mask][:, band].mean(axis=0)**2))),
                averaging="Per-scan pre-pump subtraction; shot-weighted scan combination",
                spectral_display_nm=[320, 700], trace_bandwidth_nm=10,
                chirp="Not applied: no independently established reference/calibration",
                smoothing="None; optional displayed kinetics average +/-5 nm only"),
        tcspc=dict(decay_file=str(decay_path), irf_file=str(irf_path), chemical="tryptamine",
                   total_stored_histogram_units=int(stored_counts.sum()),
                   total_photon_events=int(counts.sum()), count_increment=increment,
                   irf_count_increment=irf_increment, bin_width_ns=float(np.median(np.diff(times))),
                   raw_counts_preserved=True, saturated_decay_bins=decay_max_bins,
                   irf_bins_at_uint16_max=irf_max_bins,
                   irf_note="Possible clipped IRF peak; wavelength 261 nm differs from 350 nm emission. No prompt reconvolution used.",
                   fit_method="Divide stored histogram by metadata count increment; single-exponential tail plus nonnegative constant background; Poisson deviance; includes zero-count bins",
                   fit={key: value for key, value in fit.items() if key not in ["model", "residuals", "mask"]},
                   sensitivity=[{key: item[key] for key in ["start_ns", "lifetime_ns", "background_counts", "poisson_deviance_per_dof"]} for item in sensitivity]),
        interpretation="Separate chemicals and experiments. No shared lifetimes, joint fit, or state assignments.",
        checks="Not run: UI preview")
    (OUTPUT / "processing_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    np.savez_compressed(OUTPUT / "processed_examples.npz", ta_times_ps=raw.times,
                        ta_wavelength_nm=raw.wavelengths, ta_raw_OD=raw.TAMean,
                        ta_processed_OD=processed.TAMean, tcspc_time_ns=times,
                        tcspc_stored_histogram=stored_counts, tcspc_photon_events=counts,
                        irf_time_ns=irf_times, irf_stored_histogram=stored_irf,
                        irf_photon_events=irf,
                        tail_fit_counts=fit["model"], tail_fit_mask=fit["mask"])
    return raw, processed, times, counts, irf_times, irf, fit, report


def launch(prepared):
    try:
        from ctypes import windll
        windll.shcore.SetProcessDpiAwareness(1)
    except (ImportError, AttributeError, OSError):
        pass
    from imports.RuntimeSupport import configure_diagnostics
    from lab_interface import PsTAAnalysisApp

    raw, processed, times, counts, irf_times, irf, fit, report = prepared
    configure_diagnostics()
    app = PsTAAnalysisApp()
    app.title("Lab Interface - Pyrazine TA + Tryptamine TCSPC demo")
    failures = []
    original_exception_handler = app.report_callback_exception

    def callback_error(kind, value, trace):
        failures.append(str(value))
        (OUTPUT / "callback_errors.json").write_text(json.dumps(failures), encoding="utf-8")
        original_exception_handler(kind, value, trace)

    app.report_callback_exception = callback_error

    def load_examples():
        try:
            app.pipeline_type = "original"
            app.raw_dat, app.proc_dat = raw, processed
            app.raw_data = raw.TAMean.copy()
            app._reset_spectral_mode_on_pull = True
            app._pull_current_dat_arrays()
            app.time_slice_var.set("-0.8, 0.2, 1, 10, 100, 1000")
            app.time_trace_wl_range_var.set("320, 700")
            app.wl_slice_var.set("350, 450, 600")
            app.wl_avg_range_var.set("5")
            app.time_scale_var.set("Lin-log")
            band = (raw.wavelengths >= 320) & (raw.wavelengths <= 700)
            limit = float(np.quantile(np.abs(processed.TAMean[:, band]), .99))
            app.map_vmin_var.set(str(-limit))
            app.map_vmax_var.set(str(limit))

            def redraw_ta():
                app._pull_current_dat_arrays()
                app.update_2d_map()
                app.map_ax.set_xlim(320, 700)
                app.map_ax.set_title("Pyrazine TA - " + ("pre-pump baseline subtracted" if app.proc_dat is processed else "raw scan mean"))
                app.canvas_tab2.draw()
                app.plot_time_slices()
                app.plot_wavelength_slices()
                app.ax_wl.set_title("Pyrazine TA - " + ("baseline corrected" if app.proc_dat is processed else "raw") + "; +/-5 nm display averages")
                app.canvas_wl.draw()
                app._update_fitting_ta_chart(app.ax_wl)

            redraw_ta()
            app.tcspc_decay_path = report["tcspc"]["decay_file"]
            app.tcspc_irf_path = report["tcspc"]["irf_file"]
            app.tcspc_decay_time_ns, app.tcspc_decay_raw = times.copy(), counts.copy()
            app.tcspc_irf_time_ns, app.tcspc_irf_raw = irf_times.copy(), irf.copy()
            app.demo_tcspc_stored_counts = counts * report["tcspc"]["count_increment"]
            app.tcspc_decay_file_label.config(text="Decay: tryptamine, 261/350 nm; count increment 5 corrected")
            app.tcspc_irf_file_label.config(text="IRF: measured 261 nm scattering; possible clipped peak")
            app._reset_tcspc_initial_estimates()
            app.tcspc_fit_start_var.set("8")
            app.tcspc_fit_end_var.set("45")
            app.tcspc_fig.clear()
            grid = app.tcspc_fig.add_gridspec(2, 1, height_ratios=[3, 1], hspace=.1)
            app.tcspc_ax = ax = app.tcspc_fig.add_subplot(grid[0])
            residual_ax = app.tcspc_fig.add_subplot(grid[1], sharex=ax)
            ax.semilogy(times, np.ma.masked_less_equal(counts, 0), ".", ms=1.8, alpha=.6, label="Raw photon counts")
            irf_display = irf / irf.max() * counts.max()
            ax.semilogy(irf_times, np.ma.masked_less_equal(irf_display, 0), lw=1, label="IRF (peak-scaled display only)")
            ax.semilogy(times, fit["model"], lw=1.8, label=f"8-45 ns tail fit: {fit['lifetime_ns']:.3f} ns")
            ax.axvspan(0, 8, alpha=.08, color="gray", label="Excluded prompt region")
            ax.set(xlim=(3, 49), ylim=(.5, counts.max()*1.5), ylabel="Recorded counts / bin",
                   title="Tryptamine - illustrative tail fit; prompt IRF not used")
            ax.tick_params(labelbottom=False)
            ax.legend(fontsize=8)
            ax.grid(alpha=.25)
            residual_ax.plot(times, fit["residuals"], lw=.6)
            residual_ax.axhline(0, color="gray", lw=.7)
            residual_ax.set(xlabel="Time (ns)", ylabel="Deviance\nresidual")
            app.tcspc_fig.subplots_adjust(left=.12, right=.98, top=.91, bottom=.12)
            app.tcspc_canvas.draw()
            app._update_fitting_tcspc_chart()
            app.tcspc_last_summary = (
                f"DEMO: independent tryptamine tail fit\n"
                f"Single exponential + fitted constant background\n"
                f"Fit window: 8-45 ns; includes zero-count bins\n"
                "SDT count increment = 5: stored values / 5 = photon events\n"
                f"Lifetime: {fit['lifetime_ns']:.4f} ns\n"
                f"Background: {fit['background_counts']:.4g} counts/bin\n"
                f"Poisson deviance / DOF: {fit['poisson_deviance_per_dof']:.3f}\n\n"
                "IRF has a bin at 65535; possible clipping.\n"
                "IRF shown for context, not used in this tail fit.\n"
                "One exponential is illustrative; structured residuals may remain.\n"
                "Stored data preserved; no smoothing or tail-as-background subtraction.\n\n"
                "Perform TCSPC Fit runs the application's existing reconvolution fitter,\n"
                "which is separate from this demonstration tail fit."
            )
            app._set_tcspc_results_text(app.tcspc_last_summary)

            app.tab_control.select(2)
            app._update_right_panel_for_active_tab()
            app._update_status("DEMO READY | Pyrazine TA baseline corrected | Tryptamine TCSPC tail fitted | Plotly UI preview")
            app.update_idletasks()
            ready = dict(ready=True, pid=os.getpid(), title=app.title(),
                         active_tab=app.tab_control.tab(app.tab_control.select(), "text"),
                         ta_lines=len(app.fitting_ta_ax.lines), tcspc_lines=len(app.fitting_tcspc_ax.lines),
                         lifetime_ns=fit["lifetime_ns"], callback_errors=failures)
            (OUTPUT / "ui_ready.json").write_text(json.dumps(ready, indent=2), encoding="utf-8")
            print(json.dumps(ready), flush=True)
        except Exception:
            import traceback
            (OUTPUT / "launch_error.txt").write_text(traceback.format_exc(), encoding="utf-8")
            raise

    app.after(150, load_examples)
    app.mainloop()


if __name__ == "__main__":
    prepared = prepare()
    print("Opening Lab Interface with preprocessed TA and TCSPC examples.", flush=True)
    if "--prepare-only" not in sys.argv:
        launch(prepared)
