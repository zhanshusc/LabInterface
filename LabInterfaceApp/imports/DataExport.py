"""Export the current TA arrays without display clipping or normalization."""
from pathlib import Path

import numpy as np
from scipy.io import savemat


def ta_export_fields(dat, pipeline, *, soliton_has_energy_calibration=True):
    """Return a MATLAB-compatible struct; matrix rows are delays, columns pixels."""
    if pipeline == "soliton":
        matrix = np.asarray(dat.TAMeanSortedBackgroundSub_CC, dtype=float)
        times = np.asarray(dat.timesSorted_CC, dtype=float).reshape(-1)
        energy = np.asarray(dat.energyAxis_CC, dtype=float).reshape(-1)
        if soliton_has_energy_calibration and energy.size == matrix.shape[1]:
            spectral, units = energy, "eV"
        else:
            spectral, units = np.arange(1, matrix.shape[1] + 1, dtype=float), "channel"
        native = dict(TAMeanSortedBackgroundSub_CC=matrix, timesSorted_CC=times[:, None],
                      energyAxis_CC=energy.reshape(1, -1))
        for name in ("background", "backgroundStdev", "chirpCorrectionCoefficients",
                     "backgroundSubtractionUpperBound"):
            if hasattr(dat, name):
                native[name] = np.asarray(getattr(dat, name))
    else:
        matrix = np.asarray(dat.TAMean, dtype=float)
        times = np.asarray(dat.times, dtype=float).reshape(-1)
        spectral = np.asarray(dat.wavelengths, dtype=float).reshape(-1)
        units = "nm"
        native = dict(wavelengths=spectral[None, :])
        for name in ("Calibration", "dispersionFitCoefficients", "dispersionFit"):
            if hasattr(dat, name):
                native[name] = np.asarray(getattr(dat, name))

    if matrix.ndim != 2 or matrix.shape != (times.size, spectral.size):
        raise ValueError("The processed TA matrix must match its delay and spectral axes.")
    if matrix.size == 0:
        raise ValueError("The processed TA matrix is empty.")
    fields = dict(TAMean=matrix, times=times[:, None],
                  pixels=np.arange(1, matrix.shape[1] + 1)[None, :],
                  spectralAxis=spectral[None, :], spectralUnits=units,
                  timeUnits="ps", signalUnits="DeltaOD", pipelineType=pipeline,
                  nTimes=times.size, nPixels=spectral.size,
                  nScans=int(getattr(dat, "nScans", 1)),
                  fileName=str(getattr(dat, "fileName", "")), **native)
    for name in ("solvent", "pumpWavelength", "pumpBandwidth", "pumpEnergy",
                 "opticalDensity", "jetPathLength", "pumpAngle", "pumpSpotSize", "probeSpotSize"):
        value = getattr(dat, name, None)
        if isinstance(value, (str, int, float, np.number)):
            fields[name] = value
    return fields


def save_ta_data(path, dat, pipeline, *, soliton_has_energy_calibration=True):
    path = Path(path)
    fields = ta_export_fields(dat, pipeline,
                             soliton_has_energy_calibration=soliton_has_energy_calibration)
    if path.suffix.lower() == ".mat":
        # A plain struct is portable; no MATLAB class definition is required.
        savemat(str(path), {"TA": fields}, appendmat=False, do_compression=True,
                long_field_names=True, oned_as="row")
    elif path.suffix.lower() == ".csv":
        matrix = fields["TAMean"]
        table = np.empty((matrix.shape[0] + 1, matrix.shape[1] + 1))
        table[0, 0] = np.nan
        table[0, 1:] = fields["spectralAxis"].reshape(-1)
        table[1:, 0] = fields["times"].reshape(-1)
        table[1:, 1:] = matrix
        np.savetxt(path, table, delimiter=",", fmt="%.17g",
                   header=f"First row: spectral axis ({fields['spectralUnits']}); first column: delay (ps); body: DeltaOD")
    else:
        raise ValueError("Choose a .mat or .csv file for processed TA data.")

