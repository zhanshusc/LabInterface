"""Run the example's complete Soliton pipeline and plot the processed signal.

From the repository root:
    py -3.13 tests/test_soliton_preprocessing.py
    py -3.13 tests/test_soliton_preprocessing.py --no-show

Pass measured chirp coefficients with --chirp a4 a3 a2 a1 a0.
The example supplies no nonzero fit: the default is explicitly an identity shift.
"""
import argparse
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from imports.SolitonTAExperimentSelfContained import SolitonTAExperimentSelfContained
from imports.SpectralAxis import ev_to_wavelength
from research_paths import data_directory, output_directory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sample_folder = data_directory() / 'TA_andAbsFilesForTommy' / (
        'Pyrazine_7p8mM_HPLCWater_73nJ_3H_MApump_ODjustunder0p5_20260314_309pm_8000shots_mirrored'
    )
    parser.add_argument('--scan', type=Path, default=sample_folder / 'scan1_unref_DOD.txt')
    parser.add_argument('--scans', type=int, default=1)
    parser.add_argument('--mirrored', action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument('--background', type=float, default=-1.85, help='Pre-signal cutoff in ps')
    parser.add_argument('--calibration', type=float, nargs=3, default=[276390., 12.4698, 1320.4], metavar=('A', 'E', 'T0'))
    parser.add_argument('--chirp', type=float, nargs=5, default=[0.] * 5, metavar=('A4', 'A3', 'A2', 'A1', 'A0'))
    parser.add_argument('--axis', choices=['energy', 'wavelength', 'pixel'], default='energy')
    parser.add_argument('--spectral-range', type=float, nargs=2, metavar=('MIN', 'MAX'))
    parser.add_argument('--detail-time', type=float, nargs=2, default=[-2., 2.], metavar=('MIN', 'MAX'))
    parser.add_argument('--color-limit', type=float, help='Symmetric display limit in delta OD; does not clip saved data')
    parser.add_argument('--output', type=Path, default=output_directory() / 'soliton_preprocessed.png')
    parser.add_argument('--no-show', action='store_true', help='Save the graph without opening a plot window')
    args = parser.parse_args()
    if not np.all(np.isfinite(args.calibration + args.chirp + [args.background])):
        parser.error('Calibration, chirp coefficients, and background cutoff must be finite.')
    for name in ('spectral_range', 'detail_time'):
        bounds = getattr(args, name)
        if bounds is not None and (not np.all(np.isfinite(bounds)) or bounds[0] >= bounds[1]):
            parser.error(f'{name.replace("_", " ")}: use finite MIN < MAX.')
    if args.color_limit is not None and (not np.isfinite(args.color_limit) or args.color_limit <= 0):
        parser.error('--color-limit must be positive and finite.')

    scan = args.scan.resolve()
    raw = SolitonTAExperimentSelfContained._read_matrix(scan)
    pixels = np.arange(1, raw.shape[1], dtype=float)
    a, e, t0 = args.calibration
    with np.errstate(divide='ignore', invalid='ignore'):
        squared_energy = e**2 - a / (pixels + t0)
    valid = np.isfinite(squared_energy) & (squared_energy > 0)
    energy = np.zeros(pixels.size)
    energy[valid] = np.sqrt(squared_energy[valid])

    experiment = SolitonTAExperimentSelfContained(scan.parent, scan.name, args.scans)
    # The actual application model performs data sanitation, loading, optional
    # unmirroring, sorting/deduplication, averaging, background subtraction, and chirp.
    experiment.mainSoliton_SC(energy, args.mirrored, args.background, args.chirp)
    times = experiment.timesSorted_CC
    signal = experiment.TAMeanSortedBackgroundSub_CC
    count = experiment.backgroundSubtractionUpperBoundInxed + 1

    # Test the scientific output, not merely whether a PNG can be generated.
    np.testing.assert_allclose(experiment.background, experiment.TAMeanSorted[:count].mean(axis=0))
    np.testing.assert_allclose(experiment.TAMeanSortedBackgroundSub[:count].mean(axis=0), 0., atol=1e-12)
    np.testing.assert_allclose(experiment.TAMeanSortedBackgroundSub, experiment.TAMeanSorted - experiment.background)
    assert np.all(np.diff(times) > 0), 'Processed delays must be unique and increasing.'
    assert signal.shape == (times.size, energy.size) and np.all(np.isfinite(signal))
    if not np.any(args.chirp):
        np.testing.assert_allclose(signal, experiment.TAMeanSortedBackgroundSub)

    if args.axis == 'pixel':
        valid = np.ones(pixels.size, dtype=bool)
        axis, label = pixels, 'Detector pixel'
    elif args.axis == 'wavelength':
        axis, label = ev_to_wavelength(energy[valid]), 'Probe wavelength (nm)'
    else:
        axis, label = energy[valid], 'Probe energy (eV)'
    order = np.argsort(axis)
    plotted_axis = axis[order]
    plotted_signal = signal[:, valid][:, order]
    if plotted_axis.size < 2 or times.size < 2:
        raise ValueError('At least two valid spectral channels and delays are needed for a map.')

    import matplotlib
    if args.no_show:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm

    # A robust display scale exposes the signal without changing saved values.
    limit = args.color_limit or float(np.percentile(np.abs(plotted_signal), 99)) or 1.
    norm = TwoSlopeNorm(vmin=-limit, vcenter=0., vmax=limit)
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5), layout='constrained')
    for ax, title in zip(axes, ('Processed TA: full delay range', 'Processed TA: time-zero detail')):
        mesh = ax.pcolormesh(plotted_axis, times, plotted_signal, shading='auto', cmap='RdBu_r', norm=norm, rasterized=True)
        ax.set(title=title, xlabel=label, ylabel='Delay (ps)')
        if args.spectral_range is not None:
            ax.set_xlim(*args.spectral_range)
    axes[1].set_ylim(*args.detail_time)
    fig.colorbar(mesh, ax=axes, label='Transient absorption (ΔOD)', extend='both')
    chirp_note = 'chirp: supplied coefficients' if np.any(args.chirp) else 'chirp: zero coefficients (no shift)'
    fig.suptitle(f'{scan.name}\n{args.scans} scan(s) | mirrored: {args.mirrored} | background through '
                 f'{experiment.backgroundSubtractionUpperBound:.4g} ps ({count} delays) | {chirp_note}', fontsize=11)
    output = args.output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=160)
    np.savez_compressed(output.with_suffix('.npz'), times_ps=times, energy_ev=energy,
                        detector_pixels=pixels, valid_energy_mask=energy > 0, signal_delta_od=signal,
                        background=experiment.background, chirp_coefficients=args.chirp,
                        calibration=args.calibration, background_cutoff_ps=experiment.backgroundSubtractionUpperBound,
                        n_scans=args.scans, mirrored=args.mirrored)
    print('PASS: calibration, loading, unmirroring/sorting, scan averaging, background subtraction, and chirp stage.')
    print(f'Processed matrix: {signal.shape}; background: {count} delays through {experiment.backgroundSubtractionUpperBound:g} ps')
    print(chirp_note)
    print(f'Graph: {output}\nProcessed arrays: {output.with_suffix(".npz")}')
    if not args.no_show:
        plt.show()
    plt.close(fig)


if __name__ == '__main__':
    main()
