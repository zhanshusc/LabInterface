"""Scientific coordinate, renderer-state and exported-data regressions."""
import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch
import tempfile
import unittest
import sys

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import TwoSlopeNorm
from matplotlib.figure import Figure
from scipy.io import loadmat

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from imports.DataExport import save_ta_data
from imports.PlotlyCanvas import (PlotlyFigureCanvas, _bundled_macos_tk_binary,
                                  _loaded_macos_tk_binary, figure_spec)
from imports.TAExperiment import TAExperiment
from LabInterfaceApp.lab_interface import PsTAAnalysisApp


class PlotlyCanvasTests(unittest.TestCase):
    def test_fast_reconvolution_matches_direct_convolution(self):
        app = PsTAAnalysisApp.__new__(PsTAAnalysisApp)
        time = np.arange(8192) * .01
        irf = np.exp(-((time - .5) / .07) ** 2)
        params = [1000., 5., .035, 2., .001]
        actual = app._tcspc_reconvolved_multi_exp(params, time, irf, .01, 1)
        shifted = app._tcspc_shift_curve(irf + params[-1], params[2] / .01)
        expected = np.convolve(shifted, params[0] * np.exp(-time / params[1]))[:time.size]
        expected = expected / shifted.sum() + params[3]
        np.testing.assert_allclose(actual, expected, rtol=1e-11, atol=1e-11)

    def test_invalid_tcspc_axes_fail_before_optimization(self):
        app = PsTAAnalysisApp.__new__(PsTAAnalysisApp)
        app.tcspc_irf_time_ns = np.arange(5.)
        app.tcspc_irf_raw = np.ones(5)
        app.tcspc_decay_raw = np.ones(5)
        for axis in ([0., 1., 1., 3., 4.], [0., 1., 2., np.nan, 4.], [0., 1., 2., 3., 5.]):
            app.tcspc_decay_time_ns = np.array(axis)
            with self.subTest(axis=axis), self.assertRaises(ValueError):
                app._fit_tcspc_multi_exp_reconv()

    def test_nonuniform_heatmap_coordinates_and_unclipped_values(self):
        figure = Figure()
        FigureCanvasAgg(figure)
        ax = figure.add_subplot()
        x = np.array([400., 450., 530., 700.])
        y = np.array([-2., -.7, 0., .2, 1., 10.])
        values = np.arange(24.).reshape(6, 4) - 3
        mesh = ax.pcolormesh(x, y, values, norm=TwoSlopeNorm(vmin=-1, vcenter=0, vmax=3), cmap="RdBu_r")
        figure.colorbar(mesh, ax=ax)
        figure.canvas.draw()
        spec = figure_spec(figure)
        json.dumps(spec, allow_nan=False)
        heatmap = spec["data"][0]
        np.testing.assert_allclose(heatmap["meta"]["raw_x"], x)
        np.testing.assert_allclose(heatmap["meta"]["raw_y"], y, atol=1e-12)
        np.testing.assert_array_equal(heatmap["z"], values)
        self.assertFalse(heatmap["zsmooth"])
        self.assertEqual(heatmap["zmax"], 3.)
        self.assertEqual(len([key for key in spec["layout"] if key.startswith("xaxis")]), 1)
        positions = np.array([stop[0] for stop in heatmap["colorscale"]])
        self.assertTrue(np.all(np.diff(positions) >= 0))
        self.assertAlmostEqual(positions[128], .25)  # Zero stays neutral for asymmetric limits.

    def test_bundled_macos_tk_framework_lookup(self):
        with tempfile.TemporaryDirectory() as directory:
            framework = Path(directory) / "Tk.framework" / "Versions" / "8.6"
            framework.mkdir(parents=True)
            binary = framework / "Tk"
            binary.write_bytes(b"test binary")
            self.assertEqual(_bundled_macos_tk_binary(directory), str(binary))

    def test_loaded_macos_tk_framework_lookup(self):
        images = [b"/System/Library/Frameworks/Tcl.framework/Versions/8.5/Tcl",
                  b"/System/Library/Frameworks/Tk.framework/Versions/8.5/Tk"]
        image_count = Mock(return_value=len(images))
        image_name = Mock(side_effect=lambda index: images[index])
        process = SimpleNamespace(_dyld_image_count=image_count, _dyld_get_image_name=image_name)
        with patch("imports.PlotlyCanvas.ctypes.CDLL", return_value=process):
            self.assertEqual(_loaded_macos_tk_binary(), images[1].decode())

    def test_plotly_click_preserves_raw_coordinates_when_canvas_hit_test_disagrees(self):
        figure = Figure()
        ax = figure.add_subplot()
        canvas = PlotlyFigureCanvas.__new__(PlotlyFigureCanvas)
        FigureCanvasAgg.__init__(canvas, figure)
        canvas._closed = False
        canvas._revision = 1
        canvas.last_error = None
        received = []
        canvas.mpl_connect("button_press_event", received.append)
        # Simulate a display-scale mismatch between WebView and Agg geometry.
        with patch.object(ax.transData, "transform", return_value=(1e6, 1e6)):
            canvas._message(json.dumps(dict(action="click", revision=1, axis=0,
                                            x=.5, y=.25, button=3)))
        self.assertIsNone(canvas.last_error)
        self.assertEqual(len(received), 1)
        self.assertIs(received[0].inaxes, ax)
        self.assertEqual((received[0].xdata, received[0].ydata, received[0].button),
                         (.5, .25, 3))

    def test_symlog_hover_values_masks_and_shared_time_axes(self):
        figure = Figure()
        FigureCanvasAgg(figure)
        top, bottom = figure.subplots(2, sharex=True)
        time = np.array([-10., -1., 0., 1., 100.])
        values = np.array([1., 2., np.nan, 3., 4.])
        top.plot(time, values, label="Measured")
        bottom.plot(time, np.zeros(5))
        top.set_xscale("symlog", linthresh=1.)
        figure.canvas.draw()
        spec = figure_spec(figure)
        json.dumps(spec, allow_nan=False)
        trace = spec["data"][0]
        self.assertEqual(trace["customdata"][2], [0., None])
        np.testing.assert_allclose(top.xaxis.get_transform().inverted().transform(trace["x"]), time)
        self.assertEqual(spec["layout"]["xaxis2"]["matches"], "x")
        self.assertEqual(trace["meta"]["line"], 0)

    def test_processed_exports_preserve_matrix_axes_and_native_units(self):
        matrix = np.arange(12.).reshape(3, 4) * .001
        dat = SimpleNamespace(TAMeanSortedBackgroundSub_CC=matrix,
            timesSorted_CC=np.array([-1., .1, 10.]), energyAxis_CC=np.array([1.5, 2., 2.5, 3.]), nScans=2)
        with tempfile.TemporaryDirectory() as directory:
            mat = Path(directory) / "processed data.mat"
            csv = Path(directory) / "processed data.csv"
            save_ta_data(mat, dat, "soliton")
            save_ta_data(csv, dat, "soliton")
            saved = loadmat(mat, struct_as_record=False)["TA"][0, 0]
            np.testing.assert_array_equal(saved.TAMean, matrix)
            self.assertEqual(saved.times.shape, (3, 1))
            self.assertEqual(saved.spectralAxis.shape, (1, 4))
            table = np.loadtxt(csv, delimiter=",", skiprows=1)
            np.testing.assert_array_equal(table[1:, 1:], matrix)
            np.testing.assert_array_equal(table[0, 1:], dat.energyAxis_CC)

    def test_replacing_burritos_chirp_is_not_cumulative(self):
        times = np.array([-2., -1., 0., 1., 2.])
        raw = np.arange(20.).reshape(5, 4)
        acquisition = dict(Spectrometer=dict(num_pixels=4, wavelength_calibration=dict(slope=10., intercept=400.)),
            TransientAbsorption=dict(time_delays=times.tolist(), scans=[dict(TAMean=raw.tolist(),
                TAVariance=np.ones_like(raw).tolist(), TANShots=np.ones_like(raw).tolist())]))
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "data.json"
            path.write_text(json.dumps(acquisition))
            dat = TAExperiment(path)
            dat.correctDispersion([.2])
            first = dat.TAMean.copy()
            dat.correctDispersion([.2])
            np.testing.assert_allclose(dat.TAMean, first)
            dat.correctDispersion([0.])
            np.testing.assert_allclose(dat.TAMean, raw)


if __name__ == "__main__":
    unittest.main(verbosity=2)
