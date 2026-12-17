"""Run the proposal in order and write a report from the measured results."""
from __future__ import annotations

import argparse
from pathlib import Path

import analytic as A
import scenario1
import scenario2
from phantom import load_brain, resolve_config
import numpy as np

from simulate import off_resonance_hz, sanity_check


def _report(path, cfg, sanity, first, second, brain):
    seq = cfg["sequence"]
    contrast = A.contrast_curve(cfg["tissues"]["WM"], cfg["tissues"]["GM"],
                                seq["TR"], seq["TE"])
    crossing = first["crossover_deg"]
    crossing_text = f"{crossing:.1f}°" if crossing is not None else "outside the sampled range"
    ideal_crossing = contrast["crossover_deg"]
    ideal_crossing_text = f"{ideal_crossing:.1f}°" if ideal_crossing is not None else "absent"
    lines = [
        "# Spoiled GRE simulation results",
        "",
        f"TR {seq['TR']:g} ms, TE {seq['TE']:g} ms. The brain anatomy comes from the "
        f"MRzero numerical phantom and uses the configured 3 T tissue values on a "
        f"{brain.labels.shape[0]} × {brain.labels.shape[1]} grid at {brain.spacing_mm:g} mm.",
        "",
        "## Head phantom",
        "",
        *_head_lines(cfg, brain),
        "",
        "## Uniform-phantom verification and imperfect spoiling",
        "",
        *_sanity_lines(cfg, sanity),
        "",
        "## Scenario 1 and hypothesis H1",
        "",
        f"The largest sampled WM–GM separation occurred at {first['best_flip_deg']:g}°. "
        f"Local interpolation estimated the peak at {first['estimated_optimum_deg']:.1f}° "
        f"(analytical {contrast['optimum_deg']:.1f}°). The interpolated crossover was "
        f"{crossing_text} (analytical {ideal_crossing_text}). The largest sampled relative "
        f"WM–GM contrast occurred at {first['peak_relative_contrast_deg']:g}°.",
        "",
        "The simulated peak estimates use local quadratic interpolation between sampled angles.",
        "",
        "| Tissue | Analytical Ernst angle | Estimated simulated peak | True T1 (ms) | Fitted T1 (ms) | Error |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for name, fit in first["fits"].items():
        lines.append(f"| {name} | {fit['analytical_ernst_deg']:.1f}° | "
                     f"{fit['estimated_ernst_deg']:.1f}° | {fit['true_t1_ms']:.0f} | "
                     f"{fit['fitted_t1_ms']:.0f} | {fit['relative_error']:+.1%} |")
    lines += [
        "",
        f"The largest absolute ROI signal error across all angles and tissues was "
        f"{first['max_signal_error']:.1%}. The VFA errors report how closely each tissue "
        "followed the ideal spoiled-GRE model. Tissues with long T2 (CSF) deviate most, for "
        "the spoiling reason given in the verification section above: their signal sits "
        "above the equation at large flip angles, which flattens the VFA line and biases T1.",
        "",
        "[Signal curves](scenario1/signal_vs_flip.png) · "
        "[Contrast curves](scenario1/wm_gm_contrast.png) · "
        "[Flip-angle images](scenario1/flip_angle_images.png) · "
        "[ROI measurements](scenario1/signals.csv)",
        "",
        "## Scenario 2 and hypothesis H2",
        "",
        f"The sweep used {second['angle_deg']:g}°, selected from Scenario 1. "
        f"The predicted WM-relative contrast of a pure lesion was {second['true_contrast']:+.1%}. "
        "Recovery divides the measured lesion contrast by that prediction. It is measured "
        "against a matched control: the same protocol simulated without lesions, so local "
        "anatomy and ringing around the lesion cancel. (The lesion-versus-surrounding-ring "
        "measure is kept in lesion_recovery.csv; it is biased by neighbouring structures at "
        "coarse resolution.) For lesions about one pixel across, recovery also depends on "
        "where the lesion falls on the pixel grid, so neighbouring sizes can come out close.",
        "",
        "| Experiment | FOV (mm) | Matrix | Pixel (mm) | Nominal time (s) | Phase wrap | "
        + " | ".join(f"{d:g} mm recovery" for d in cfg["lesions"]["diameters_mm"]) + " |",
        "| --- | ---: | ---: | ---: | ---: | --- | "
        + " | ".join("---:" for _ in cfg["lesions"]["diameters_mm"]) + " |",
    ]
    grouped = {}
    for row in second["lesions"]:
        grouped.setdefault((row["fov_mm"], row["matrix"]), {})[row["lesion_mm"]] = row
    for row in second["protocols"]:
        recovery = grouped[(row["fov_mm"], row["matrix"])]
        rates = " | ".join(f"{recovery[d]['paired_contrast_recovery']:.0%}"
                           for d in cfg["lesions"]["diameters_mm"])
        lines.append(f"| {row['experiment']} | {row['fov_mm']:g} | {row['matrix']}² | "
                     f"{row['pixel_mm']:.3f} | {row['scan_s']:.1f} | "
                     f"{'Yes' if row['phase_wrap'] else 'No'} | {rates} |")
    matrix_sweep = sorted((row for row in second["protocols"] if "A" in row["experiment"]),
                          key=lambda row: row["matrix"])
    low_matrix, high_matrix = matrix_sweep[0], matrix_sweep[-1]
    first_lesion = min(cfg["lesions"]["diameters_mm"])
    low_recovery = grouped[(low_matrix["fov_mm"], low_matrix["matrix"])][first_lesion]
    high_recovery = grouped[(high_matrix["fov_mm"], high_matrix["matrix"])][first_lesion]
    lo, hi = brain.phase_support()
    lines += [
        "",
        f"At fixed FOV, increasing the matrix from {low_matrix['matrix']}² to "
        f"{high_matrix['matrix']}² reduced pixel size from {low_matrix['pixel_mm']:.3f} to "
        f"{high_matrix['pixel_mm']:.3f} mm and raised nominal time from "
        f"{low_matrix['scan_s']:g} to {high_matrix['scan_s']:g} s. "
        f"The {first_lesion:g} mm lesion's matched-control recovery rose from "
        f"{low_recovery['paired_contrast_recovery']:.0%} to "
        f"{high_recovery['paired_contrast_recovery']:.0%}.",
        "",
        f"Object support along phase encoding spans {lo:.2f} to {hi:.2f} mm "
        f"({hi - lo:.0f} mm, set by the scalp, not the brain). "
        f"Any FOV below {hi - lo:.0f} mm folds the scalp back over the brain; the brain alone "
        f"({cfg['phantom']['brain_length_mm']:g} mm) would fit at 180 mm. "
        "The phase-wrap check compares this interval with each centered FOV. "
        "Nominal scan times exclude dummy repetitions.",
        "",
        f"Fastest tested settings meeting the {second['target_px']:g}-pixel and no-phase-wrap criteria",
        "",
    ]
    for diameter, row in second["best"].items():
        if row:
            lines.append(f"- {diameter:g} mm lesion — {row['fov_mm']:g} mm, {row['matrix']}², "
                         f"{row['scan_s']:.1f} s and {row['diameter_pixels']:.2f} pixels across.")
        else:
            lines.append(f"- {diameter:g} mm lesion — no tested setting met both criteria.")
    lines += [
        "",
        "[Protocol images and difference maps](scenario2/protocol_images.png) · "
        "[Lesion close-ups](scenario2/lesion_closeups.png) · "
        "[Protocol measurements](scenario2/protocols.csv) · "
        "[Lesion measurements](scenario2/lesion_recovery.csv)",
        "",
        "The resolution criterion is evaluated in a noise-free numerical phantom.",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def _head_lines(cfg, brain):
    head = cfg["phantom"]["head"]
    fat = cfg["tissues"][head["scalp_tissue"]]
    lo, hi = brain.phase_support()
    seq = cfg["sequence"]
    shift_hz = off_resonance_hz(fat, cfg)
    shift_px = shift_hz * seq["readout_duration"] * 1e-3
    lines = [
        f"The MRzero brain is scaled to {cfg['phantom']['brain_length_mm']:g} mm front to back "
        f"(average adult brain). A {head['skull_mm']:g} mm signal-free skull and a "
        f"{head['scalp_mm']:g} mm fat scalp (T1 {fat['T1']:g} ms, T2 {fat['T2']:g} ms) are added "
        f"outward from the brain surface, giving a head {hi - lo:.0f} mm long. "
        "References for every value are in REFERENCES.md.",
    ]
    if shift_hz:
        lines += [
            "",
            f"Fat precesses {abs(fat['chemical_shift_ppm']):g} ppm below water "
            f"({shift_hz:+.0f} Hz at {cfg['physics']['B0']:g} T). Because the readout "
            f"duration is fixed at {seq['readout_duration']:g} ms, the scalp is displaced by "
            f"{shift_px:+.2f} pixels along the readout at every matrix size "
            "(chemical shift artefact); there is no shift along phase encoding.",
        ]
    return lines


def _sanity_lines(cfg, sanity):
    seq = cfg["sequence"]
    lines = [
        f"Uniform blocks of each tissue were simulated at every flip angle. At "
        f"{sanity['angle_deg']:g}°, where spoiling is near-ideal, every tissue matched the "
        f"equation within {sanity['tolerance']:.0%} (largest error "
        f"{sanity['max_low_angle_error']:.2%}), which validates the signal scaling of the "
        "pipeline.",
        "",
        "| Tissue | T2 (ms) | T2 / TR | Largest deviation | at |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for name, r in sanity["worst"].items():
        lines.append(f"| {name} | {r['T2_ms']:g} | {r['T2_over_TR']:.1f} | "
                     f"{r['deviation']:+.1%} | {r['flip_deg']:g}° |")
    csf = sanity["worst"].get("CSF")
    if csf:
        lines += [
            "",
            "The equation assumes all transverse magnetization is destroyed before the next "
            f"pulse. With TR = {seq['TR']:g} ms, CSF keeps "
            f"{100 * np.exp(-seq['TR'] / cfg['tissues']['CSF']['T2']):.0f}% of it per TR "
            f"(T2 = {cfg['tissues']['CSF']['T2']:g} ms). Every scan first plays "
            f"{sanity['dummies']} warm-up pulses, enough for that leftover to decay to "
            f"{seq.get('transverse_dummy_tolerance', 0):g} of its size, so these numbers are "
            "settled steady-state values. What remains is imperfect spoiling: "
            f"{seq['rf_spoil_increment']:g}° RF spoiling only partly cancels the echoes that the "
            f"long-lived leftover forms, so the CSF signal departs from the equation, up to "
            f"{csf['deviation']:+.0%} at {csf['flip_deg']:g}°, while short-T2 tissues stay close. "
            "Without the transverse warm-up the deviation looked far larger at 90°; see "
            "verification/VERIFICATION.md.",
        ]
    lines += ["", "[Deviation from the equation by tissue and flip angle]"
              "(sanity/spoiling_deviation.png) · [table](sanity/spoiling_deviation.csv)"]
    return lines


def _write_resolved_config(cfg: dict) -> None:
    """Save the exact settings this run used, next to its results."""
    import yaml
    out = Path(cfg["output"]["dir"])
    out.mkdir(parents=True, exist_ok=True)
    (out / "config_used.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")


def main(cfg: dict) -> None:
    cfg = resolve_config(cfg)   # native mode: MRzero's own tissue values everywhere
    _write_resolved_config(cfg)
    print("1. Analytical predictions", flush=True)
    A.main(cfg)
    print("\n2. PyPulseq and uniform-phantom verification", flush=True)
    sanity = sanity_check(cfg)
    print(f"Low-angle check passed (largest error {sanity['max_low_angle_error']:.2%})",
          flush=True)
    brain = load_brain(cfg)
    print("\n3. Scenario 1 flip-angle sweep", flush=True)
    first = scenario1.main(cfg, brain)
    print(f"\n4. Scenario 2 flip angle selected from Scenario 1: {first['best_flip_deg']:g} deg",
          flush=True)
    print("\n5. Scenario 2 matrix and FOV sweeps", flush=True)
    second = scenario2.main(cfg, angle=first["best_flip_deg"], brain=brain)
    print("\n6. Results and hypothesis comparison", flush=True)
    path = Path(cfg["output"]["dir"]) / "report.md"
    _report(path, cfg, sanity, first, second, brain)
    print(f"Report written to {path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=A.CONFIG_PATH)
    args = parser.parse_args()
    main(A.load_config(args.config))
