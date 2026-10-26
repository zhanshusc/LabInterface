"""Solvent reference regressions: numerical output, persistence and real Tk callbacks.

Run with: py -3.13 -B tests/test_solvent_reference.py
"""
from contextlib import ExitStack
import importlib
import json
import os
from pathlib import Path
import runpy
import sys
import tempfile
import tkinter as tk
from tkinter import ttk
import unittest
from unittest.mock import patch

import numpy as np
from matplotlib.backend_bases import MouseEvent

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def descendants(widget):
    for child in widget.winfo_children():
        yield child
        yield from descendants(child)


def button(widget, label):
    return next(w for w in descendants(widget) if isinstance(w, ttk.Button) and w.cget('text') == label)


class SolventReferenceTests(unittest.TestCase):
    def test_processing_and_persistence(self):
        for prefix in ('imports', 'LabInterfaceApp.imports'):
            module = importlib.import_module(prefix + '.SolventReference')
            model = module.SolventReference
            with self.subTest(source=prefix), tempfile.TemporaryDirectory() as directory:
                times = np.arange(-3., 4.)
                pixels = np.arange(1., 5.)
                raw = np.column_stack([times * (j + 1) + 10 for j in range(4)])
                ref = model(times, pixels, pixels, 'pixel', raw, 'solvent.csv')
                np.testing.assert_array_equal(ref.corrected, raw)  # Both corrections optional.
                ref.subtract_background(-2.)
                expected = raw - raw[:2].mean(axis=0)
                np.testing.assert_allclose(ref.baseline, expected)
                ref.subtract_background(-2.)
                np.testing.assert_allclose(ref.baseline, expected)  # Not cumulative.
                coeffs = [.1, 0.]
                points = np.column_stack((pixels, .1 * pixels))
                ref.set_fit(coeffs, points)
                np.testing.assert_allclose(ref.corrected, expected)  # Saving fit does not shift solvent.
                ref.dispersion_applied = True
                ref._update_corrected()
                shifted = np.column_stack([np.interp(times + .1 * p, times, expected[:, j], left=0., right=0.)
                                           for j, p in enumerate(pixels)])
                np.testing.assert_allclose(ref.corrected, shifted)
                np.testing.assert_array_equal(ref.raw, raw)
                ref.view = dict(mode='Pixel', spectral_scale='Linear', time_scale='Lin-log',
                                colorbar=True, spectral=[1.5, 3.5], time=[-1., 1.], color=[-2., 2.])
                cache = Path(directory) / 'reference.npz'
                ref.save(cache)
                restored = model.load(cache)
                for name in ('raw', 'baseline', 'corrected', 'times', 'pixels', 'coefficients', 'points'):
                    np.testing.assert_array_equal(getattr(restored, name), getattr(ref, name))
                self.assertEqual(restored.view, ref.view)
                self.assertTrue(restored.dispersion_applied)
                np.testing.assert_allclose(restored.coefficients_for_signal(pixels, pixels, 'pixel'), coeffs)
                with self.assertRaises(ValueError):
                    restored.coefficients_for_signal(pixels[:2], pixels[:2], 'pixel')
                with self.assertRaises(ValueError):
                    restored.coefficients_for_signal(pixels, pixels, 'energy')
                physical = model(times, pixels, [2., 2.5, 3., 4.], 'energy', raw, 'calibrated')
                physical.set_fit(coeffs, points)
                np.testing.assert_allclose(physical.coefficients_for_signal(
                    pixels, module.convert_spectral_axis(physical.axis, 'energy', 'wavelength'), 'wavelength'), coeffs)
                with self.assertRaises(ValueError):
                    physical.coefficients_for_signal(pixels, physical.axis + .01, 'energy')
                with self.assertRaises(ValueError):
                    physical.subtract_background(float('nan'))
                # A failed replacement preserves the prior on-disk reference.
                with patch.object(module.np, 'savez_compressed', side_effect=OSError('disk full')):
                    with self.assertRaises(OSError):
                        ref.save(cache)
                np.testing.assert_array_equal(model.load(cache).corrected, shifted)
                self.assertEqual(list(Path(directory).glob('*.npz')), [cache])

    def test_solvent_workspace_callbacks(self):
        for relative in ('Lab Interface.py', 'LabInterfaceApp/lab_interface.py'):
            ns = runpy.run_path(str(ROOT / relative), run_name='solvent_interface_check')
            cls = ns['PsTAAnalysisApp']
            cls._maximize_main_window = lambda self: self.withdraw()
            original_toplevel = tk.Toplevel

            def hidden_dialog(*args, **kwargs):
                dialog = original_toplevel(*args, **kwargs)
                dialog.withdraw()
                return dialog

            with self.subTest(source=relative), tempfile.TemporaryDirectory() as directory, ExitStack() as stack:
                cache = Path(directory) / 'solvent.npz'
                stack.enter_context(patch.dict(os.environ, LABINTERFACE_SOLVENT_REFERENCE=str(cache)))
                stack.enter_context(patch.object(tk, 'Toplevel', hidden_dialog))
                stack.enter_context(patch.object(ns['messagebox'], 'showinfo'))
                errors = stack.enter_context(patch.object(ns['messagebox'], 'showerror'))
                app = cls()
                stack.callback(app.destroy)
                # The third option can import a solvent even before a signal is loaded.
                app.dispersion_correction()
                chooser = next(w for w in app.winfo_children() if isinstance(w, original_toplevel))
                self.assertEqual(len([w for w in descendants(chooser) if isinstance(w, ttk.Button)]), 3)
                button(chooser, 'Solvent Reference Correction').invoke()
                solvent_window = app.solvent_window
                self.assertTrue(solvent_window.winfo_exists())
                self.assertIsNone(app.data)
                times = np.arange(-3., 4.)
                raw = np.column_stack([np.exp(-((times - .1 * p) / .7) ** 2) + p for p in range(1, 5)])
                scan = Path(directory) / 'scan1.csv'
                np.savetxt(scan, np.column_stack((times, raw)), delimiter=',')
                mixin_globals = cls._import_solvent_reference.__globals__
                with patch.object(mixin_globals['filedialog'], 'askopenfilename', return_value=str(scan)), \
                     patch.object(mixin_globals['simpledialog'], 'askinteger', return_value=1), \
                     patch.object(mixin_globals['messagebox'], 'askyesno', return_value=False), \
                     patch.object(mixin_globals['simpledialog'], 'askstring', return_value=''):
                    button(solvent_window, 'Import Solvent').invoke()
                self.assertIsNotNone(app.solvent_reference)
                np.testing.assert_allclose(app.solvent_reference.corrected, raw)
                self.assertIsNone(app.data)
                self.assertTrue(cache.is_file())
                retained = app.solvent_reference
                saved_bytes = cache.read_bytes()
                # Cancelling a selection and a failed replacement retain all state.
                with patch.object(mixin_globals['filedialog'], 'askopenfilename', return_value=''):
                    button(solvent_window, 'Import Solvent').invoke()
                with patch.object(mixin_globals['filedialog'], 'askopenfilename', return_value=str(scan)), \
                     patch.object(mixin_globals['simpledialog'], 'askinteger', return_value=None):
                    button(solvent_window, 'Import Solvent').invoke()
                self.assertIs(app.solvent_reference, retained)
                self.assertEqual(cache.read_bytes(), saved_bytes)
                with patch.object(mixin_globals['filedialog'], 'askopenfilename', return_value=str(Path(directory) / 'missing.json')):
                    button(solvent_window, 'Import Solvent').invoke()
                errors.assert_called_once()
                errors.reset_mock()
                self.assertIs(app.solvent_reference, retained)
                self.assertEqual(cache.read_bytes(), saved_bytes)
                # Range, clamp and signed log controls affect only the solvent.
                for name, values in (('Spectral', (1.25, 3.75)), ('Time', (-1., 1.)), ('Color', (-.5, .5))):
                    for var, value in zip(app.solvent_range_vars[name], values):
                        var.set(str(value))
                app.solvent_time_scale_var.set('Lin-log')
                button(solvent_window, 'Re-graph').invoke()
                np.testing.assert_allclose(app.solvent_ax.get_xlim(), (1.25, 3.75))
                np.testing.assert_allclose(app.solvent_ax.get_ylim(), (-1., 1.))
                np.testing.assert_allclose(app.solvent_ax.collections[0].get_clim(), (-.5, .5))
                self.assertEqual(app.solvent_ax.get_yscale(), 'symlog')
                # Invalid ranges and physical units on pixel-only imports are rejected.
                app.solvent_range_vars['Color'][0].set('nan')
                button(solvent_window, 'Re-graph').invoke()
                self.assertIn('finite Min < Max', app.solvent_status_var.get())
                app.solvent_range_vars['Color'][0].set('-.5')
                app.solvent_mode_var.set('Energy (eV)')
                button(solvent_window, 'Re-graph').invoke()
                self.assertIn('energy-calibrated', app.solvent_status_var.get())
                app.solvent_mode_var.set('Pixel')
                button(solvent_window, 'Re-graph').invoke()
                # Baseline correction retains toolbar zoom and manual colors.
                app.solvent_ax.set_ylim(-.75, .75)
                with patch.object(mixin_globals['simpledialog'], 'askfloat', return_value=-2.):
                    button(solvent_window, 'Background Correction').invoke()
                np.testing.assert_allclose(app.solvent_reference.baseline, raw - raw[:2].mean(axis=0))
                np.testing.assert_allclose(app.solvent_ax.get_ylim(), (-.75, .75))
                # Real mouse clicks in the reusable fit dialog save detector-pixel coefficients.
                canvases = []
                fit_globals = cls._open_interactive_dispersion_dialog.__globals__
                original_canvas = fit_globals['FigureCanvasTkAgg']

                def capture_canvas(*args, **kwargs):
                    canvas = original_canvas(*args, **kwargs)
                    canvases.append(canvas)
                    return canvas

                with patch.dict(fit_globals, FigureCanvasTkAgg=capture_canvas):
                    button(solvent_window, 'Fit Time Zero').invoke()
                dialog = next(w for w in app.winfo_children()
                              if isinstance(w, original_toplevel) and w is not solvent_window)
                canvas = canvases[-1]
                canvas.draw()
                ax = canvas.figure.axes[0]
                np.testing.assert_allclose(ax.collections[0].get_array(), app.solvent_reference.baseline)
                for p in (1.5, 2.5, 3.5):
                    x, y = ax.transData.transform((p, .1 * p))
                    canvas.callbacks.process('button_press_event', MouseEvent('button_press_event', canvas, x, y, button=1))
                button(dialog, 'Fit and Save').invoke()
                self.assertFalse(dialog.winfo_exists())
                ref = app.solvent_reference
                np.testing.assert_allclose(np.polyval(ref.coefficients, [1., 2., 3., 4.]), [.1, .2, .3, .4], atol=.01)
                self.assertFalse(ref.dispersion_applied)
                np.testing.assert_allclose(ref.corrected, ref.baseline)
                # Apply without performing solvent dispersion correction first.
                signal = ns['SolitonTAExperimentSelfContained'](directory, scan.name, 1)
                signal.mainSoliton_SC([1., 2., 3., 4.], False, -2.)
                app.raw_dat = app.proc_dat = signal
                app.pipeline_type = 'soliton'
                app.soliton_has_energy_calibration = False
                app._reset_spectral_mode_on_pull = True
                app._pull_current_dat_arrays()
                app.update_2d_map()
                expected = np.column_stack([np.interp(times + shift, times, signal.TAMeanSortedBackgroundSub[:, j], left=0., right=0.)
                                           for j, shift in enumerate(np.polyval(ref.coefficients, ref.pixels))])
                button(solvent_window, 'Apply to Signal').invoke()
                np.testing.assert_allclose(app.data, expected)
                button(solvent_window, 'Apply to Signal').invoke()
                np.testing.assert_allclose(app.data, expected)
                # Corrected solvent still transfers its original nonzero chirp.
                button(solvent_window, 'Dispersion Correction').invoke()
                self.assertTrue(app.solvent_reference.dispersion_applied)
                button(solvent_window, 'Apply to Signal').invoke()
                np.testing.assert_allclose(app.data, expected)
                # Original TA format also replaces, rather than accumulates, chirp.
                stats = dict(TAMean=raw.tolist(), TAVariance=np.ones_like(raw).tolist(), TANShots=np.ones_like(raw).tolist())
                acquisition = dict(Spectrometer=dict(num_pixels=4, wavelength_calibration=dict(slope=10., intercept=400.)),
                                   TransientAbsorption=dict(time_delays=times.tolist(), scans=[stats]))
                original_path = Path(directory) / 'signal.json'
                original_path.write_text(json.dumps(acquisition))
                original = ns['TAExperiment'](original_path)
                calibrated = mixin_globals['SolventReference'].from_experiment(original, 'solvent.json')
                calibrated.set_fit([0., .5], [[1., .5], [4., .5]])
                app._commit_solvent_reference(calibrated)
                app.raw_dat = app.proc_dat = original
                app.pipeline_type = 'original'
                app._reset_spectral_mode_on_pull = True
                app._pull_current_dat_arrays()
                original_expected = np.column_stack([original._interpolate_extrapolate(times + .5, times, raw[:, j]) for j in range(4)])
                button(solvent_window, 'Apply to Signal').invoke()
                np.testing.assert_allclose(app.data, original_expected)
                button(solvent_window, 'Apply to Signal').invoke()
                np.testing.assert_allclose(app.data, original_expected)
                # Mismatched calibration does not alter the signal.
                before = app.data.copy()
                app.solvent_reference.axis += 10.
                button(solvent_window, 'Apply to Signal').invoke()
                self.assertIn('calibrations differ', app.solvent_status_var.get())
                np.testing.assert_array_equal(app.data, before)
                app.solvent_reference.axis -= 10.
                # Closing/reopening and a new app session restore the reference.
                button(solvent_window, 'Close').invoke()
                app._open_solvent_reference_page()
                self.assertEqual(app.solvent_reference.source, 'solvent.json')
                button(app.solvent_window, 'Close').invoke()
                app._initialize_solvent_reference()
                self.assertEqual(app.solvent_reference.source, 'solvent.json')
                np.testing.assert_array_equal(app.solvent_reference.coefficients, [0., .5])
                self.assertEqual(app.solvent_reference.kind, 'wavelength')
                # A successful new import discards the old fit and optional corrections.
                app._open_solvent_reference_page()
                with patch.object(mixin_globals['filedialog'], 'askopenfilename', return_value=str(scan)), \
                     patch.object(mixin_globals['simpledialog'], 'askinteger', return_value=1), \
                     patch.object(mixin_globals['messagebox'], 'askyesno', return_value=False), \
                     patch.object(mixin_globals['simpledialog'], 'askstring', return_value=''):
                    button(app.solvent_window, 'Import Solvent').invoke()
                self.assertEqual(app.solvent_reference.coefficients.size, 0)
                self.assertIsNone(app.solvent_reference.background_cutoff)
                self.assertFalse(app.solvent_reference.dispersion_applied)
                button(app.solvent_window, 'Close').invoke()
                app.update_idletasks()
                errors.assert_not_called()


if __name__ == '__main__':
    unittest.main(verbosity=2)
