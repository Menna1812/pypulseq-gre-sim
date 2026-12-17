"""Export and simulate the PyPulseq GRE sequence with MRzero's PDG solver."""
from __future__ import annotations

import argparse
import os
from pathlib import Path

import numpy as np

import analytic as A
import sequence as S
from recon import reconstruct


def t2dash_seconds(tissue: dict) -> float:
    """Convert effective T2* to the reversible component expected by MRzero."""
    rate = 1 / tissue["T2s"] - 1 / tissue["T2"]
    if rate < 0:
        raise ValueError("T2* must be less than or equal to T2")
    return 1e-3 / rate if rate else np.inf


def cpu_threads(cfg: dict) -> int:
    """Threads for PyTorch and FINUFFT: "auto" means every core of this machine."""
    value = cfg["simulation"]["cpu_threads"]
    if value == "auto":
        return os.cpu_count() or 1
    return int(value)


def off_resonance_hz(tissue: dict, cfg: dict) -> float:
    """Frequency offset of a tissue in Hz (fat: chemical shift x Larmor frequency)."""
    if not cfg["phantom"].get("chemical_shift", True):
        return 0.0
    larmor = cfg["physics"]["gamma_bar"] * cfg["physics"]["B0"]
    return tissue.get("chemical_shift_ppm", 0.0) * 1e-6 * larmor


def _record_check(row: dict, folder: Path):
    """Append the read-back measurements of a written .seq file to a CSV."""
    import csv
    target = folder / "acquisition_checks.csv"
    rows = []
    if target.exists():
        with target.open(newline="", encoding="utf-8") as f:
            rows = [r for r in csv.DictReader(f) if r["file"] != row["file"]]
    rows.append(row)
    with target.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(row))
        writer.writeheader()
        writer.writerows(rows)


def export_sequence(cfg: dict, angle: float, fov_mm: float, matrix: int,
                    *, plots: bool = False) -> Path:
    folder = Path(cfg["output"]["dir"]) / "seq"
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"{S.seq_name(angle, fov_mm, matrix)}.seq"
    sequence = S.build_gre(angle, fov_mm, matrix, cfg)
    sequence.write(str(path))
    _record_check(S.measure_acquisition(path, cfg), folder)
    if plots:
        (folder / "plots").mkdir(exist_ok=True)
        S.plot_sequence(sequence, cfg, folder / "plots" / path.stem)
    return path


def _import_cartesian(path: Path, fov_mm: float, matrix: int, averages: int, cfg: dict):
    import MRzeroCore as mr0
    import torch

    settings = cfg["simulation"]
    torch.set_num_threads(cpu_threads(cfg))
    seq = mr0.Sequence.import_file(str(path))
    expected = (np.arange(matrix) - matrix // 2) / (fov_mm * 1e-3)
    trajectory = seq.get_kspace().numpy()
    grid_shape = (averages, matrix, matrix)
    if (trajectory.shape[0] != averages * matrix**2
            or not np.allclose(trajectory[:, 0].reshape(grid_shape), expected[None, None, :], atol=0.01)
            or not np.allclose(trajectory[:, 1].reshape(grid_shape), expected[None, :, None], atol=0.01)):
        raise ValueError(f"Unexpected Cartesian trajectory in {path} for NEX={averages}")

    return seq


def _graph(seq, data, cfg):
    import MRzeroCore as mr0

    settings = cfg["simulation"]
    return mr0.compute_graph(seq, data, settings["max_states"], settings["min_state_magnitude"])


def _mean_kspace(signal: np.ndarray, matrix: int, averages: int) -> np.ndarray:
    """Average the NEX passes sample by sample (complex) before reconstruction."""
    if signal.size != averages * matrix**2 or not np.isfinite(signal).all():
        raise ValueError("MRzero returned an invalid Cartesian signal")
    passes = signal.reshape(averages, matrix, matrix)
    return passes[0] if averages == 1 else passes.mean(axis=0)


def simulate_cartesian(path: Path, phantom, voxel_area_mm2: float,
                       fov_mm: float, matrix: int, cfg: dict) -> np.ndarray:
    """Return a centered k-space matrix using MRzero's direct voxel encoding."""
    import MRzeroCore as mr0
    import torch

    averages = A.validate_nex(cfg["sequence"]["NEX"])
    seq = _import_cartesian(path, fov_mm, matrix, averages, cfg)
    data = phantom.build()
    graph = _graph(seq, data, cfg)
    threshold = cfg["simulation"]["signal_threshold"]
    with torch.inference_mode():
        signal = mr0.execute_graph(
            graph, seq, data, threshold, threshold, print_progress=False,
        ).numpy()
    return _mean_kspace(signal, matrix, averages) * (voxel_area_mm2 / fov_mm**2)


def simulate_brain(path: Path, brain, fov_mm: float, matrix: int, cfg: dict) -> np.ndarray:
    """Use MRzero for PDG and Fourier-encode each pathway on the fine brain grid.

    For uniform B0 and B1, every voxel of a tissue shares the same pathway
    magnetization. Evaluate it at the origin, then apply the Fourier transform
    of the tissue mask at that pathway's actual k-space coordinates. This
    preserves the gradients and residual pathways while avoiding a dense
    samples-by-voxels matrix.
    """
    averages = A.validate_nex(cfg["sequence"]["NEX"])
    seq = _import_cartesian(path, fov_mm, matrix, averages, cfg)
    sample_count = averages * matrix**2
    signal = np.zeros(sample_count, dtype=np.complex128)
    for name, tissue in brain.tissues.items():
        mask = brain.mask(name)
        if mask.any():
            signal += _encode_tissue(seq, tissue, mask, brain.spacing_mm, sample_count, cfg)
    return _mean_kspace(signal, matrix, averages) * (brain.spacing_mm / fov_mm)**2


def _encode_tissue(seq, tissue, mask, spacing_mm, sample_count, cfg):
    import finufft
    import MRzeroCore as mr0
    import torch

    # Run the PDG prepass per tissue so pruning reflects its own relaxation.
    data = mr0.CustomVoxelPhantom(
        [[0.0, 0.0, 0.0]], PD=tissue["PD"], T1=tissue["T1"] * 1e-3,
        T2=tissue["T2"] * 1e-3, T2dash=t2dash_seconds(tissue),
        D=0.0, B0=off_resonance_hz(tissue, cfg), voxel_size=0.0, voxel_shape="box",
    ).build()
    graph = _graph(seq, data, cfg)
    threshold = cfg["simulation"]["signal_threshold"]
    with torch.inference_mode():
        _, adc_magnetizations = mr0.execute_graph(
            graph, seq, data, threshold, threshold, print_progress=False, return_mag_adc=True,
        )
        positions, magnetizations, sample_indices = [], [], []
        sample_offset = 0
        for rep, states, emitted in zip(seq, graph[1:], adc_magnetizations, strict=True):
            adc = rep.adc_usage > 0
            count = int(adc.sum())
            if not count:
                continue
            trajectory = torch.cumsum(rep.gradm, dim=0)
            state_end = [
                state.kt_vec[:2] for state in states
                if state.dist_type == "+" and state.emitted_signal >= threshold
                and getattr(state, "kt_vec", None) is not None
            ]
            for end, magnetization in zip(state_end, emitted, strict=True):
                k = trajectory[adc, :2] + (end - trajectory[-1, :2])
                positions.append(k.numpy())
                magnetizations.append(magnetization.numpy().ravel())
                sample_indices.append(sample_offset + np.arange(count))
            sample_offset += count
    if sample_offset != sample_count or not positions:
        raise ValueError("MRzero returned incomplete ADC states for the tissue")

    k_cells = np.concatenate(positions).astype(np.float64) * (spacing_mm * 1e-3)
    encoding = finufft.nufft2d2(
        np.ascontiguousarray(2 * np.pi * k_cells[:, 1]),
        np.ascontiguousarray(2 * np.pi * k_cells[:, 0]),
        mask.astype(np.complex128),
        isign=-1, eps=1e-8, nthreads=cpu_threads(cfg),
    )
    box_dephasing = np.prod(np.sinc(k_cells), axis=1)
    contributions = encoding * np.concatenate(magnetizations) * box_dephasing
    signal = np.zeros(sample_offset, dtype=np.complex128)
    np.add.at(signal, np.concatenate(sample_indices), contributions)
    return signal


def uniform_tissue_signal(cfg: dict, tissue: dict, angle: float, fov: float,
                          matrix: int) -> float:
    """Mean image signal of a uniform block of one tissue filling the FOV."""
    import MRzeroCore as mr0

    size_m = fov * 1e-3
    phantom = mr0.CustomVoxelPhantom(
        [[0.0, 0.0, 0.0]], PD=tissue["PD"], T1=tissue["T1"] * 1e-3,
        T2=tissue["T2"] * 1e-3, T2dash=t2dash_seconds(tissue), D=0.0,
        B0=off_resonance_hz(tissue, cfg),
        voxel_size=[size_m, size_m, 1e-3], voxel_shape="box",
    )
    sequence_path = export_sequence(cfg, angle, fov, matrix)
    kspace = simulate_cartesian(sequence_path, phantom, fov**2, fov, matrix, cfg)
    image = np.abs(reconstruct(kspace))
    return float(image.mean()), float(image.std() / image.mean())


def sanity_check(cfg: dict) -> dict:
    """Uniform phantom of every tissue at every Scenario 1 flip angle.

    Correctness check (pass/fail): at the smallest flip angle spoiling is
    near-ideal, so every tissue must match the equation within the tolerance
    and the image must be uniform. That proves the pipeline's signal scaling.

    Spoiling table (a result, not pass/fail): the deviation from the ideal
    equation at every angle. It grows with flip angle and with T2/TR.
    """
    scenario = cfg["scenario1"]
    angles = sorted(set(scenario["flip_angles"]))
    fov, matrix = scenario["FOV"], scenario["matrix"]
    seq = cfg["sequence"]
    tolerance = cfg["simulation"]["sanity_tolerance"]
    rows, failures = [], []
    for name, tissue in cfg["tissues"].items():
        for angle in angles:
            mean, nonuniformity = uniform_tissue_signal(cfg, tissue, angle, fov, matrix)
            expected = float(A.tissue_signal(tissue, angle, seq["TR"], seq["TE"]))
            deviation = mean / expected - 1
            rows.append(dict(tissue=name, flip_deg=angle, T2_ms=tissue["T2"],
                             T2_over_TR=tissue["T2"] / seq["TR"], analytical=expected,
                             simulated=mean, deviation=deviation,
                             nonuniformity=nonuniformity))
            if angle == angles[0] and max(abs(deviation), nonuniformity) > tolerance:
                failures.append(f"{name}: deviation {deviation:+.2%}, "
                                f"nonuniformity {nonuniformity:.2%}")
    out = Path(cfg["output"]["dir"]) / "sanity"
    out.mkdir(parents=True, exist_ok=True)
    _write_rows(out / "spoiling_deviation.csv", rows)
    _plot_deviation(out / "spoiling_deviation.png", rows, cfg)
    if failures:
        raise RuntimeError(f"Uniform-phantom check failed at {angles[0]:g} deg: "
                           + "; ".join(failures))
    low = [r for r in rows if r["flip_deg"] == angles[0]]
    worst = {name: max((r for r in rows if r["tissue"] == name),
                       key=lambda r: abs(r["deviation"])) for name in cfg["tissues"]}
    return dict(angle_deg=angles[0], dummies=S.default_dummies(cfg, angles[0]),
                tolerance=tolerance,
                max_low_angle_error=max(abs(r["deviation"]) for r in low),
                rows=rows, worst=worst)


def _write_rows(path: Path, rows: list[dict]):
    import csv
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _plot_deviation(path: Path, rows: list[dict], cfg: dict):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6, 4))
    for name in cfg["tissues"]:
        r = [x for x in rows if x["tissue"] == name]
        ax.plot([x["flip_deg"] for x in r], [100 * x["deviation"] for x in r], "o-",
                label=f'{name} (T2 = {r[0]["T2_ms"]:g} ms)')
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_xlabel("Flip angle (deg)")
    ax.set_ylabel("Simulated vs ideal equation (%)")
    ax.set_title("Imperfect RF spoiling: uniform phantom of each tissue")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=A.CONFIG_PATH)
    args = parser.parse_args()
    result = sanity_check(A.load_config(args.config))
    print(f"All tissues match the equation within {result['tolerance']:.0%} at "
          f"{result['angle_deg']:g} deg (largest error {result['max_low_angle_error']:.2%}).")
    for name, r in result["worst"].items():
        print(f"  {name:4s} largest spoiling deviation {r['deviation']:+.1%} at {r['flip_deg']:g} deg")
