"""Exercise hidden Tk dialogs and their real callbacks without manual input."""
from pathlib import Path
import runpy
import sys
import tempfile
from unittest.mock import patch

import numpy as np
from matplotlib.backend_bases import MouseEvent
import tkinter as tk
from tkinter import ttk

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def descendants(widget):
    for child in widget.winfo_children():
        yield child
        yield from descendants(child)


for relative in ('Lab Interface.py', 'LabInterfaceApp/lab_interface.py'):
    ns = runpy.run_path(str(ROOT / relative), run_name='interface_check')
    cls = ns['PsTAAnalysisApp']
    cls._maximize_main_window = lambda self: self.withdraw()
    app = cls()
    original_toplevel = tk.Toplevel

    def hidden_dialog(*args, **kwargs):
        dlg = original_toplevel(*args, **kwargs)
        dlg.withdraw()
        return dlg

    try:
        with tempfile.TemporaryDirectory() as folder:
            times = np.arange(-3., 4.)
            matrix = np.column_stack((times, np.arange(28.).reshape(7, 4)))
            np.savetxt(Path(folder) / 'scan1.txt', matrix)
            dat = ns['SolitonTAExperimentSelfContained'](folder, 'scan1.txt', 1)
            dat.mainSoliton_SC([0., 2., 3., 4.], False, -2.)
            app.raw_dat = app.proc_dat = dat
            app.pipeline_type = 'soliton'
            app.soliton_has_energy_calibration = True
            app._reset_spectral_mode_on_pull = True
            app._pull_current_dat_arrays()
            app.plot_time_slices()
            app.plot_wavelength_slices()
            app.map_vmin_var.set('-5')
            app.map_vmax_var.set('10')
            app.update_2d_map()
            app.map_ax.set_xlim(2.2, 3.8)
            app.map_ax.set_ylim(-.75, 1.25)
            app.ax_time.set_xlim(2.1, 3.9)
            app.ax_time.set_ylim(-2., 6.)
            app.time_trace_manual_signal_range = (-2., 6.)
            app.ax_wl.set_xlim(-1.5, 2.5)
            app.ax_wl.set_ylim(-4., 8.)
            app._update_fitting_ta_chart(app.ax_time)

            def assert_views_preserved():
                np.testing.assert_allclose(app.map_ax.get_xlim(), [2.2, 3.8])
                np.testing.assert_allclose(app.map_ax.get_ylim(), [-.75, 1.25])
                np.testing.assert_allclose(app.map_ax.collections[0].get_clim(), [-5., 10.])
                assert app.map_ax.collections[0].cmap.name == 'RdBu_r'
                np.testing.assert_allclose(app.ax_time.get_xlim(), [2.1, 3.9])
                np.testing.assert_allclose(app.ax_time.get_ylim(), [-2., 6.])
                np.testing.assert_allclose(app.ax_wl.get_xlim(), [-1.5, 2.5])
                np.testing.assert_allclose(app.ax_wl.get_ylim(), [-4., 8.])
                assert app.time_trace_manual_signal_range == (-2., 6.)
                assert app.fitting_ta_ax.get_title() == app.ax_time.get_title()
                np.testing.assert_allclose(app.fitting_ta_ax.get_ylim(), [-2., 6.])

            with patch.object(tk, 'Toplevel', hidden_dialog), patch.object(ns['messagebox'], 'showinfo'), patch.object(ns['messagebox'], 'showerror') as errors:
                app.dispersion_correction()
                chooser = next(w for w in app.winfo_children() if isinstance(w, original_toplevel))
                assert any(isinstance(w, ttk.Button) and w.cget('text') == 'Interactive Point-Selection Correction' for w in descendants(chooser))
                chooser.destroy()
                app._open_soliton_chirp_dialog()
                dlg = next(w for w in app.winfo_children() if isinstance(w, original_toplevel))
                assert dlg.minsize() == (650, 240)
                entry = next(w for w in descendants(dlg) if isinstance(w, ttk.Entry))
                apply = next(w for w in descendants(dlg) if isinstance(w, ttk.Button) and w.cget('text') == 'Apply')
                entry.delete(0, 'end')
                entry.insert(0, 'bad input')
                apply.invoke()
                assert dlg.winfo_exists()
                entry.delete(0, 'end')
                entry.insert(0, '0, 0, 0, 0, 0.5')
                apply.invoke()
                assert not dlg.winfo_exists()
                np.testing.assert_allclose(dat.chirpCorrectionCoefficients, [0., 0., 0., 0., .5])
                np.testing.assert_allclose(app.data, dat.TAMeanSortedBackgroundSub_CC[:, 1:])
                assert_views_preserved()

                canvases = []
                globals_dict = cls._open_interactive_dispersion_dialog.__globals__
                original_canvas = globals_dict['FigureCanvasTkAgg']

                def capture_canvas(*args, **kwargs):
                    canvas = original_canvas(*args, **kwargs)
                    canvases.append(canvas)
                    return canvas

                with patch.dict(globals_dict, FigureCanvasTkAgg=capture_canvas):
                    app._open_interactive_dispersion_dialog()
                dlg = next(w for w in app.winfo_children() if isinstance(w, original_toplevel))
                canvas = canvases[0]
                canvas.draw()
                axes = canvas.figure.axes[0]
                np.testing.assert_allclose(axes.collections[0].get_array(), dat.TAMeanSortedBackgroundSub[:, 1:])
                copy_view = next(w for w in descendants(dlg) if isinstance(w, ttk.Button) and w.cget('text') == 'Use Main Map Ranges')
                copy_view.invoke()
                assert axes.collections[0].cmap.name == app.map_ax.collections[0].cmap.name
                samples = [-5., -1., 0., 2., 10.]
                np.testing.assert_allclose(axes.collections[0].norm(samples), app.map_ax.collections[0].norm(samples))
                # Channel 1 is masked: preserve original pixels 2, 3, 4.
                for pixel in (2.4, 3., 3.6):
                    x, y = axes.transData.transform((pixel, .1 * pixel))
                    event = MouseEvent('button_press_event', canvas, x, y, button=1)
                    canvas.callbacks.process('button_press_event', event)
                apply = next(w for w in descendants(dlg) if isinstance(w, ttk.Button) and w.cget('text') == 'Fit and Apply')
                apply.invoke()
                assert not dlg.winfo_exists()
                np.testing.assert_allclose(np.polyval(dat.chirpCorrectionCoefficients, [2., 3., 4.]), [.2, .3, .4], atol=.02)
                assert dat.chirpCorrectionCoefficients.size == 5
                np.testing.assert_allclose(app.data, dat.TAMeanSortedBackgroundSub_CC[:, 1:])
                with patch.object(ns['simpledialog'], 'askfloat', return_value=-1.):
                    app.background_correction()
                np.testing.assert_allclose(app.data, dat.TAMeanSortedBackgroundSub_CC[:, 1:])
                spectral_line = app.ax_time.lines[1]
                target_time = float(app.time_slice_var.get().split(',')[0])
                row = np.argmin(np.abs(app.times - target_time))
                np.testing.assert_allclose(spectral_line.get_ydata(), app.data[row])
                kinetic_line = app.ax_wl.lines[1]
                target_energy = float(app.wl_slice_var.get().split(',')[0])
                column = np.argmin(np.abs(app.wavelength - target_energy))
                np.testing.assert_allclose(kinetic_line.get_ydata(), app.data[:, column])
                assert '-1 ps' in app.status_label.cget('text')
                assert_views_preserved()
                dat.chirpCorrectionSoliton_SC([0., 0., 0., 0., 0.])
                app._refresh_dat('Zero-shift display regression check')
                np.testing.assert_allclose(app.map_ax.collections[0].get_array(), np.clip(dat.TAMeanSortedBackgroundSub[:, 1:], -5., 10.))
                assert_views_preserved()
                errors.assert_not_called()
        print(relative + ': dialogs, coefficient validation, interactive fit, and background refresh passed')
    finally:
        app.destroy()
