"""Cross-module photon coordinate regressions, including invalid inputs."""
import importlib
from pathlib import Path
import runpy
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


class SpectralAxisTests(unittest.TestCase):
    def test_pump_photon_energy_uses_the_same_si_constants(self):
        for prefix in ('imports', 'LabInterfaceApp.imports'):
            model = importlib.import_module(prefix + '.TAExperiment').TAExperiment
            experiment = model.__new__(model)
            experiment.pumpWavelength = 532.
            expected = 6.62607015e-34 * 299792458 / (532e-9)
            self.assertAlmostEqual(experiment.pumpPhotonEnergy() / expected, 1., places=14)
            experiment.pumpWavelength = float('nan')
            with self.assertRaises(ValueError):
                experiment.pumpPhotonEnergy()

    def test_reversible_coordinate_arrays(self):
        for prefix in ('imports', 'LabInterfaceApp.imports'):
            axis = importlib.import_module(prefix + '.SpectralAxis')
            with self.subTest(prefix=prefix):
                self.assertAlmostEqual(axis.HC_EV_NM, 1239.8419843320026, places=11)
                for values in (np.geomspace(1e-6, 1e8, 101), np.array([[200., 700.], [420., 1100.]]), 532.):
                    converted = axis.wavelength_to_ev(values)
                    np.testing.assert_allclose(axis.ev_to_wavelength(converted), values, rtol=3e-16)
                    np.testing.assert_allclose(axis.wavelength_to_ev(axis.ev_to_wavelength(values)), values, rtol=3e-16)
                invalid = [0., -1., np.nan, np.inf, -np.inf]
                self.assertTrue(np.all(np.isnan(axis.wavelength_to_ev(invalid))))
                self.assertTrue(np.all(np.isnan(axis.ev_to_wavelength(invalid))))
                self.assertTrue(np.all(np.isnan(axis.convert_spectral_axis(invalid, 'wavelength', 'wavelength'))))
                with self.assertRaises(ValueError):
                    axis.convert_spectral_axis([1., 2.], 'pixel', 'energy')

    def test_app_solvent_and_spectrum_imports_agree(self):
        for prefix, entry in (('imports', 'Lab Interface.py'), ('LabInterfaceApp.imports', 'LabInterfaceApp/lab_interface.py')):
            axis = importlib.import_module(prefix + '.SpectralAxis')
            reference = importlib.import_module(prefix + '.SolventReference').SolventReference
            model = importlib.import_module(prefix + '.SolitonTAExperimentSelfContained').SolitonTAExperimentSelfContained
            cls = runpy.run_path(str(ROOT / entry), run_name='spectral_check')['PsTAAnalysisApp']
            with self.subTest(prefix=prefix), tempfile.TemporaryDirectory() as directory:
                wavelengths = np.array([400., 500., 600., 800.])
                energy = cls._nm_to_ev(wavelengths)
                np.testing.assert_allclose(energy, axis.wavelength_to_ev(wavelengths), rtol=1e-15)
                np.testing.assert_allclose(cls._ev_to_nm(energy), wavelengths, rtol=1e-15)
                pixels = np.arange(1., 5.)
                raw = np.arange(12.).reshape(3, 4)
                ref = reference([-1., 0., 1.], pixels, energy, 'energy', raw, 'reference')
                ref.set_fit([.1, 0.], [[1., .1], [4., .4]])
                displayed, _ = ref.display_axis('Wavelength (nm)')
                np.testing.assert_allclose(displayed, cls._ev_to_nm(energy), rtol=1e-15)
                np.testing.assert_array_equal(ref.raw, raw)  # Coordinate conversion preserves ΔOD.
                np.testing.assert_allclose(ref.coefficients_for_signal(pixels, wavelengths, 'wavelength'), [.1, 0.])
                # A rounded conversion is not silently accepted as a matching calibration.
                with self.assertRaises(ValueError):
                    ref.coefficients_for_signal(pixels, 1240. / energy, 'wavelength')
                path = Path(directory) / 'spectrum.csv'
                amplitudes = np.array([.1, .3, .4, .2])
                np.savetxt(path, np.column_stack((wavelengths, amplitudes)), delimiter=',')
                experiment = model(directory, 'unused.txt', 1)
                experiment.importAbsSpectrum(path, False)
                experiment.importPumpSpectrum(path)
                experiment.importFluorescenceSpectrum(path)
                for spectrum in (experiment.UVVis_unirradiated, experiment.pumpSpectrum, experiment.fluorescenceSpectrum):
                    np.testing.assert_allclose(spectrum['eV'], energy, rtol=1e-15)
                np.testing.assert_array_equal(experiment.UVVis_unirradiated['absorbance'], amplitudes)


if __name__ == '__main__':
    unittest.main(verbosity=2)
