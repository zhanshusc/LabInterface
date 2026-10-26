"""Photon coordinates shared by the GUI, solvent references and spectrum imports.

These functions convert vacuum wavelength in nm and photon energy in eV.
They preserve channel order and signal amplitudes (for example absorbance/ΔOD).
Spectral densities per nm/per eV need a separate Jacobian transformation.
"""
import numpy as np

# Exact SI definitions of Planck's constant, light speed and elementary charge.
EV_JOULES = 1.602176634e-19
HC_EV_NM = (6.62607015e-34 * 299792458 / EV_JOULES) * 1e9


def convert_spectral_axis(values, source, target):
    """Convert coordinates without changing shape/order; invalid values become NaN.

    Pixels require an acquisition calibration and cannot be treated as nm or eV.
    Conversion always uses the same constant in both directions.
    """
    if source not in ("wavelength", "energy", "pixel") or target not in ("wavelength", "energy", "pixel"):
        raise ValueError("Spectral units must be wavelength, energy or pixel.")
    if source != target and "pixel" in (source, target):
        raise ValueError("Pixel conversion requires the acquisition's spectral calibration.")
    values = np.asarray(values, dtype=float)
    result = np.full(values.shape, np.nan, dtype=float)
    valid = np.isfinite(values) & (values > 0)
    if source == target:
        result[valid] = values[valid]
    else:
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            result[valid] = HC_EV_NM / values[valid]
        result[~np.isfinite(result)] = np.nan
    return result


def wavelength_to_ev(values):
    return convert_spectral_axis(values, "wavelength", "energy")


def ev_to_wavelength(values):
    return convert_spectral_axis(values, "energy", "wavelength")
