"""Run the matrix and FOV sweeps and quantify synthetic lesion recovery."""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import analytic as A
from phantom import insert_lesions, load_brain
from recon import coordinates, image_extent, mean_roi, reconstruct, tissue_weights
from simulate import simulate_brain
from study import acquire, write_csv
from sequence import seq_name


def sweep_settings(s2):
    experiment_a, experiment_b = s2["experiment_A"], s2["experiment_B"]
    settings = {(experiment_a["FOV"], matrix): "A" for matrix in experiment_a["matrices"]}
    for fov in experiment_b["FOVs"]:
        key = (fov, experiment_b["matrix"])
        settings[key] = "A/B" if key in settings else "B"
    return settings


def _measure_lesions(image, healthy, brain, fov, settings, true_contrast):
    matrix = image.shape[0]
    pixel_mm = fov / matrix
    axis = coordinates(matrix, fov)
    white_fraction = tissue_weights(brain.mask("WM"), brain.axis, fov, matrix)
    results = []
    for lesion in brain.lesions:
        x, y = lesion.x_mm, lesion.y_mm
        distance = np.hypot(axis[None, :] - x, axis[:, None] - y)
        fine_distance = np.hypot(brain.axis[None, :] - x, brain.axis[:, None] - y)
        radius = lesion.diameter_mm / 2
        disk = (brain.labels == lesion.label) & (fine_distance <= radius)
        lesion_weights = tissue_weights(disk, brain.axis, fov, matrix)
        ring = ((distance >= radius + pixel_mm) & (distance <= radius + 3 * pixel_mm)
                & (white_fraction >= settings["roi_min_fraction"]))
        background = mean_roi(healthy, ring)
        lesion_signal = mean_roi(image, lesion_weights)
        measured_contrast = (lesion_signal - background) / background
        # At the same location, this control removes local variation and ringing
        # from the lesion contrast measurement.
        control = mean_roi(healthy, lesion_weights)
        paired_contrast = (lesion_signal - control) / control
        results.append(dict(
            lesion_mm=lesion.diameter_mm, x_mm=x, y_mm=y,
            diameter_pixels=lesion.diameter_mm / pixel_mm,
            lesion_signal=lesion_signal, background_signal=background,
            background_pixels=int(ring.sum()), control_signal=control,
            measured_contrast=measured_contrast, true_contrast=true_contrast,
            contrast_recovery=measured_contrast / true_contrast,
            paired_contrast_recovery=paired_contrast / true_contrast,
        ))
    return results


def main(cfg: dict | None = None, angle: float | None = None, brain=None) -> dict:
    cfg = cfg or A.load_config()
    brain = load_brain(cfg) if brain is None else brain
    s2 = cfg["scenario2"]
    angle = s2["flip_angle"] if angle is None else angle
    out = Path(cfg["output"]["dir"]) / "scenario2"
    out.mkdir(parents=True, exist_ok=True)
    lesioned = insert_lesions(brain, cfg)
    sequence = cfg["sequence"]
    reference = A.lesion_contrast(cfg["lesions"], cfg["tissues"]["WM"], angle,
                                  sequence["TR"], sequence["TE"])
    if not reference["ok"]:
        raise ValueError(f"Lesion contrast at {angle:g} deg is too weak: {reference['contrast']:+.1%}")
    true_contrast = reference["contrast"]
    support = brain.phase_support()
    summary, metrics, panels = [], [], []
    for (fov, matrix), experiment in sweep_settings(s2).items():
        print(f"Scenario 2 | {experiment}, {fov:g} mm, {matrix} × {matrix}, {angle:g} deg", flush=True)
        kspace, image = acquire(cfg, lesioned, angle, fov, matrix)
        path = out.parent / "seq" / f"{seq_name(angle, fov, matrix)}.seq"
        healthy = np.abs(reconstruct(simulate_brain(path, brain, fov, matrix, cfg)))
        resolution = A.kspace_params(fov, matrix)
        wrap = support[0] < -fov / 2 or support[1] > fov / 2
        outside = np.abs(brain.axis) > fov / 2
        occupancy = brain.labels > 0
        row = dict(experiment=experiment, flip_deg=angle, fov_mm=fov, matrix=matrix,
                   pixel_mm=resolution["pixel_mm"], dk_per_mm=resolution["dk"],
                   kmax_per_mm=resolution["kmax"],
                   scan_s=A.scan_time(sequence["TR"], matrix, sequence["NEX"]),
                   phase_min_mm=support[0], phase_max_mm=support[1],
                   phase_extent_mm=support[1] - support[0], phase_wrap=wrap,
                   object_fraction_outside_phase_fov=occupancy[outside].sum() / occupancy.sum())
        summary.append(row)
        measurements = _measure_lesions(image, healthy, lesioned, fov,
                                        cfg["phantom"], true_contrast)
        metrics.extend({**row, **measurement} for measurement in measurements)
        difference = image - healthy
        panels.append((row, image, kspace, difference))
        np.savez_compressed(out / f"{seq_name(angle, fov, matrix)}.npz",
                            fov_mm=fov, kspace=kspace, magnitude=image,
                            healthy_magnitude=healthy, difference=difference)

    target = s2["resolution_target_px"]
    best = {}
    for diameter in cfg["lesions"]["diameters_mm"]:
        candidates = [row for row in metrics if row["lesion_mm"] == diameter
                      and row["diameter_pixels"] >= target and not row["phase_wrap"]]
        best[diameter] = min(candidates, key=lambda row: (row["scan_s"], row["fov_mm"]),
                             default=None)
    write_csv(out / "protocols.csv", summary)
    write_csv(out / "lesion_recovery.csv", metrics)
    _plots(out, panels, lesioned.lesions)
    return dict(angle_deg=angle, protocols=summary, lesions=metrics,
                true_contrast=true_contrast, target_px=target, best=best)


def _plots(out, panels, lesions):
    fig, axes = plt.subplots(3, len(panels), squeeze=False,
                             figsize=(2.7 * len(panels), 7.3), layout="constrained")
    signal_max = max(image.max() for _, image, _, _ in panels)
    kspace_max = max(np.abs(kspace).max() for _, _, kspace, _ in panels)
    difference_max = max(np.abs(difference).max() for _, _, _, difference in panels)
    for col, (row, image, kspace, difference) in enumerate(panels):
        matrix, fov = row["matrix"], row["fov_mm"]
        extent = image_extent(matrix, fov)
        axes[0, col].set_title(f'{row["experiment"]} · {fov:g} mm · {matrix}²'
                              + ("\nPhase wrap" if row["phase_wrap"] else ""))
        image_handle = axes[0, col].imshow(image, origin="lower", extent=extent, cmap="gray",
                                          vmin=0, vmax=signal_max)
        floor = 1e-5
        db = 20 * np.log10(np.maximum(np.abs(kspace) / kspace_max, floor))
        k_extent = np.array(image_extent(matrix, matrix / fov))
        k_handle = axes[1, col].imshow(db, origin="lower", extent=k_extent, cmap="magma",
                                      vmin=20 * np.log10(floor), vmax=0)
        delta_handle = axes[2, col].imshow(difference, origin="lower", extent=extent,
                                          cmap="RdBu_r", vmin=-difference_max, vmax=difference_max)
        # Crop to the lesions: at full FOV they are only a few pixels wide.
        xs, ys = [l.x_mm for l in lesions], [l.y_mm for l in lesions]
        pad = 8.0
        axes[2, col].set(xlim=(min(xs) - pad, max(xs) + pad), ylim=(min(ys) - pad, max(ys) + pad))
        for lesion in lesions:
            axes[2, col].annotate(f"{lesion.diameter_mm:g} mm", (lesion.x_mm, lesion.y_mm),
                                  xytext=(0, -lesion.diameter_mm - 9), textcoords="offset points",
                                  ha="center", fontsize=6)
        for ax in axes[:, col]:
            ax.set_xticks([])
            ax.set_yticks([])
    for row, handle, label in zip(axes, (image_handle, k_handle, delta_handle),
                                  ("Magnitude (a.u.)", "K-space (dB)", "Lesion − control, cropped (a.u.)")):
        fig.colorbar(handle, ax=row, shrink=0.72, label=label)
    fig.savefig(out / "protocol_images.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(len(lesions), len(panels), squeeze=False,
                             figsize=(2.4 * len(panels), 2.2 * len(lesions)), layout="constrained")
    half_width = 3 * max(row["pixel_mm"] for row, *_ in panels)
    for i, lesion in enumerate(lesions):
        for j, (row, image, _, _) in enumerate(panels):
            ax = axes[i, j]
            ax.imshow(image, origin="lower", cmap="gray", vmin=0, vmax=signal_max,
                      extent=image_extent(row["matrix"], row["fov_mm"]))
            ax.set(xlim=(lesion.x_mm - half_width, lesion.x_mm + half_width),
                   ylim=(lesion.y_mm - half_width, lesion.y_mm + half_width),
                   xticks=[], yticks=[])
            if not i:
                ax.set_title(f'{row["fov_mm"]:g} mm · {row["matrix"]}²')
            if not j:
                ax.set_ylabel(f"{lesion.diameter_mm:g} mm lesion")
    fig.savefig(out / "lesion_closeups.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=A.CONFIG_PATH)
    parser.add_argument("--flip-angle", type=float)
    args = parser.parse_args()
    main(A.load_config(args.config), angle=args.flip_angle)
