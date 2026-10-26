"""Reproduce state and numeric-input failures that previously broke callbacks."""
import json
from pathlib import Path
import runpy
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


class CallbackSafetyTests(unittest.TestCase):
    def test_failed_imports_and_invalid_input_keep_working_data(self):
        for entry in ('Lab Interface.py', 'LabInterfaceApp/lab_interface.py'):
            cls = runpy.run_path(str(ROOT / entry), run_name='callback_safety')['PsTAAnalysisApp']
            with self.subTest(entry=entry), tempfile.TemporaryDirectory() as directory, \
                 patch.object(cls, '_maximize_main_window', lambda self: self.withdraw()):
                app = cls()
                try:
                    times = np.arange(-3., 4.)
                    raw = np.arange(28.).reshape(7, 4)
                    acquisition = dict(
                        Spectrometer=dict(num_pixels=4, wavelength_calibration=dict(slope=10., intercept=400.)),
                        TransientAbsorption=dict(time_delays=times.tolist(), scans=[dict(
                            TAMean=raw.tolist(), TANShots=np.ones_like(raw).tolist(), TAVariance=np.ones_like(raw).tolist())]))
                    path = Path(directory) / 'signal.json'
                    path.write_text(json.dumps(acquisition))
                    app.run_analysis(path)
                    previous_dat = app.proc_dat
                    previous_data = app.data.copy()
                    scan = Path(directory) / 'scan1.csv'
                    np.savetxt(scan, np.column_stack((times, raw)), delimiter=',')
                    with patch.object(app, '_get_soliton_import_options', return_value=None):
                        with self.assertRaises(ValueError):
                            app.run_analysis(scan)
                    with self.assertRaises(FileNotFoundError):
                        app.run_analysis(Path(directory) / 'missing.json')
                    bad_options = dict(n_scans=1, is_mirrored=False, background_upper_bound=-100.,
                                       calibration=None, chirp_coefficients=[0.] * 5)
                    with patch.object(app, '_get_soliton_import_options', return_value=bad_options):
                        with self.assertRaises(ValueError):
                            app.run_analysis(scan)
                    self.assertIs(app.proc_dat, previous_dat)
                    self.assertEqual(app.pipeline_type, 'original')
                    np.testing.assert_array_equal(app.data, previous_data)
                    globals_dict = cls.background_correction.__globals__
                    with patch.object(globals_dict['messagebox'], 'showerror') as errors:
                        for cutoff in (float('nan'), float('inf'), -100., 100.):
                            with patch.object(globals_dict['simpledialog'], 'askfloat', return_value=cutoff):
                                app.background_correction()
                            np.testing.assert_array_equal(app.data, previous_data)
                        self.assertEqual(errors.call_count, 4)
                        old_axes = app.map_ax
                        app.map_vmin_var.set('nan')
                        app.update_2d_map()
                        self.assertIs(app.map_ax, old_axes)
                        self.assertIsNone(app._parse_range_values('nan, 1', 'spectral'))
                        self.assertIsNone(app._parse_range_values('1, 1', 'spectral'))
                        self.assertIsNone(app._parse_slice_values('inf', 'time'))
                        app.right_range_vars['2D Map View'] = dict(Color=dict(
                            min=globals_dict['tk'].StringVar(value='nan'),
                            max=globals_dict['tk'].StringVar(value='1'), units='ΔA'))
                        self.assertIsNone(app._parse_right_panel_ranges('2D Map View'))
                    app.map_vmin_var.set('0')
                    with patch.object(globals_dict['simpledialog'], 'askfloat', return_value=-2.), \
                         patch.object(globals_dict['messagebox'], 'showinfo') as info, \
                         patch.object(globals_dict['messagebox'], 'showerror') as errors:
                        app.background_correction()
                        np.testing.assert_allclose(app.data, raw - raw[:2].mean(axis=0))
                        info.assert_not_called()  # No native success alert after destroying input dialog.
                        errors.assert_not_called()
                    # Closing a canvas cancels its queued draw instead of leaving a deleted Tcl callback.
                    dialog = globals_dict['tk'].Toplevel(app)
                    dialog.withdraw()
                    canvas = globals_dict['FigureCanvasTkAgg'](globals_dict['Figure'](), master=dialog)
                    canvas.draw_idle()
                    pending = canvas._idle_draw_id
                    self.assertIsNotNone(pending)
                    dialog.destroy()
                    self.assertIsNone(canvas._idle_draw_id)
                    self.assertNotIn(pending, app.tk.call('after', 'info'))
                    app.update_idletasks()
                finally:
                    app.destroy()


if __name__ == '__main__':
    unittest.main(verbosity=2)
