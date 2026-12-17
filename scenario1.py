"""Run the flip-angle study and fit tissue T1 from reconstructed ROI means."""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import analytic as A
from phantom import load_brain
from simulate import off_resonance_hz
from recon import image_extent, mean_roi, tissue_weights
from study import acquire, write_csv


def peak_angle(angles, values):
    """Interpolate the sampled peak using its immediate neighbors."""
    i = int(np.argmax(values))
    if 0 < i < len(angles) - 1:
        samples = angles[i - 1:i + 2] - angles[i]
        a, b, _ = np.polyfit(samples, values[i - 1:i + 2], 2)
        if a < 0 and samples[0] <= -b / (2 * a) <= samples[-1]:
            return float(angles[i] - b / (2 * a))
    return float(angles[i])


def main(cfg: dict | None = None, brain=None) -> dict:
    cfg = cfg or A.load_config()
    brain = load_brain(cfg) if brain is None else brain
    out = Path(cfg["output"]["dir"]) / "scenario1"
    out.mkdir(parents=True, exist_ok=True)
    settings = cfg["scenario1"]
    angles = np.array(sorted(set(settings["flip_angles"])), dtype=float)
    if len(angles) < 3:
        raise ValueError("Scenario 1 requires at least three distinct flip angles")
    fov, matrix = settings["FOV"], settings["matrix"]
    tr, te = cfg["sequence"]["TR"], cfg["sequence"]["TE"]
    # Measure each tissue where the image shows it: fat is displaced along the
    # readout by its chemical shift (frequency offset x readout duration, in pixels).
    pixel_mm = fov / matrix
    readout_s = cfg["sequence"]["readout_duration"] * 1e-3
    rois = {
        name: tissue_weights(brain.mask(name), brain.axis, fov, matrix,
                             shift_x_mm=off_resonance_hz(tissue, cfg) * readout_s * pixel_mm)
        >= cfg["phantom"]["roi_min_fraction"]
        for name, tissue in brain.tissues.items()
    }
    if empty := [name for name, roi in rois.items() if not roi.any()]:
        raise ValueError(f"No sufficiently pure image pixels for {', '.join(empty)}")

    images, kspaces = [], []
    measured = {name: [] for name in rois}
    for angle in angles:
        print(f"Scenario 1 | {angle:g} deg", flush=True)
        kspace, image = acquire(cfg, brain, angle, fov, matrix)
        kspaces.append(kspace)
        images.append(image)
        for name, roi in rois.items():
            measured[name].append(mean_roi(image, roi))
    measured = {name: np.array(values) for name, values in measured.items()}
    predicted = {name: A.tissue_signal(tissue, angles, tr, te)
                 for name, tissue in brain.tissues.items()}
    wm, gm = measured["WM"], measured["GM"]
    difference = wm - gm
    relative = difference / (wm + gm)
    best = int(np.argmax(np.abs(difference)))
    changes = np.flatnonzero((difference[:-1] * difference[1:] < 0) | (difference[:-1] == 0))
    crossover = None
    if changes.size:
        i = changes[0]
        crossover = float(angles[i] if difference[i] == 0 else
                          angles[i] - difference[i] * (angles[i + 1] - angles[i])
                          / (difference[i + 1] - difference[i]))
    elif difference[-1] == 0:
        crossover = float(angles[-1])

    fits, rows = {}, []
    max_errors = []
    for name, values in measured.items():
        tissue = brain.tissues[name]
        try:
            fitted, slope, intercept = A.vfa_fit(values, angles, tr)
        except ValueError as error:
            print(f"Scenario 1 | {name} VFA fit failed: {error}", flush=True)
            fitted = slope = intercept = np.nan
        error = (values - predicted[name]) / predicted[name]
        max_errors.append(np.max(np.abs(error)))
        rows.extend(dict(tissue=name, flip_deg=angle, roi_pixels=int(rois[name].sum()),
                         simulated=signal, analytical=ideal, relative_error=delta)
                    for angle, signal, ideal, delta in zip(angles, values, predicted[name], error))
        fits[name] = dict(tissue=name, true_t1_ms=tissue["T1"], fitted_t1_ms=fitted,
                          relative_error=(fitted - tissue["T1"]) / tissue["T1"],
                          slope=slope, intercept=intercept,
                          analytical_ernst_deg=A.ernst_angle(tissue["T1"], tr),
                          sampled_peak_deg=angles[np.argmax(values)],
                          estimated_ernst_deg=peak_angle(angles, values))

    write_csv(out / "signals.csv", rows)
    write_csv(out / "vfa_t1.csv", list(fits.values()))
    ideal_difference = predicted["WM"] - predicted["GM"]
    ideal_relative = ideal_difference / (predicted["WM"] + predicted["GM"])
    write_csv(out / "contrast.csv", [
        dict(flip_deg=angle, difference=delta, relative_contrast=rel,
             analytical_difference=ideal_delta, analytical_relative_contrast=ideal_rel)
        for angle, delta, rel, ideal_delta, ideal_rel in zip(
            angles, difference, relative, ideal_difference, ideal_relative)
    ])
    np.savez_compressed(out / "images.npz", angles_deg=angles, fov_mm=fov,
                        kspace=kspaces, magnitude=images, **rois)
    _plots(out, brain.tissues, angles, fov, tr, te, measured, difference, relative, images)
    return dict(best_flip_deg=float(angles[best]),
                estimated_optimum_deg=peak_angle(angles, np.abs(difference)),
                crossover_deg=crossover,
                peak_relative_contrast_deg=float(angles[np.argmax(relative)]),
                max_signal_error=float(max(max_errors)), fits=fits)


def _plots(out, tissues, angles, fov, tr, te, measured, difference, relative, images):
    curve = A.contrast_curve(tissues["WM"], tissues["GM"], tr, te)
    fig, ax = plt.subplots()
    for name, signals in measured.items():
        line, = ax.plot(curve["angles"], A.tissue_signal(tissues[name], curve["angles"], tr, te),
                        label=name)
        ax.plot(angles, signals, "o", color=line.get_color())
    ax.set(xlabel="Flip angle (deg)", ylabel="Signal (a.u.)",
           title="Analytical curves and simulated ROI means")
    ax.legend()
    fig.savefig(out / "signal_vs_flip.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(2, 1, sharex=True)
    for ax, values, reference, label in zip(
            axes, (difference, relative), (curve["diff"], curve["rel"]),
            ("WM − GM (a.u.)", "(WM − GM) / (WM + GM)")):
        ax.plot(curve["angles"], reference, label="Analytical")
        ax.plot(angles, values, "o", label="Simulated")
        ax.axhline(0, color="0.7", linewidth=0.8)
        ax.set_ylabel(label)
    axes[0].legend()
    axes[-1].set_xlabel("Flip angle (deg)")
    fig.savefig(out / "wm_gm_contrast.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(1, len(angles), figsize=(2 * len(angles), 2.6),
                             layout="constrained")
    vmax = max(image.max() for image in images)
    extent = image_extent(images[0].shape[0], fov)
    for ax, angle, image in zip(axes, angles, images):
        handle = ax.imshow(image, cmap="gray", origin="lower", extent=extent, vmin=0, vmax=vmax)
        ax.set_title(f"{angle:g}°")
        ax.set_axis_off()
    fig.colorbar(handle, ax=axes, location="bottom", shrink=0.35, label="Signal (a.u.)")
    fig.savefig(out / "flip_angle_images.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=A.CONFIG_PATH)
    args = parser.parse_args()
    result = main(A.load_config(args.config))
    print(f"Strongest measured WM–GM separation at {result['best_flip_deg']:g} deg")
