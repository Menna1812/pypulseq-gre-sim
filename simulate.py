"""Export and simulate the PyPulseq GRE sequence with MRzero's PDG solver."""
from __future__ import annotations

import argparse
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


def export_sequence(cfg: dict, angle: float, fov_mm: float, matrix: int,
                    *, plots: bool = False) -> Path:
    folder = Path(cfg["output"]["dir"]) / "seq"
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"{S.seq_name(angle, fov_mm, matrix)}.seq"
    sequence = S.build_gre(angle, fov_mm, matrix, cfg)
    sequence.write(str(path))
    if plots:
        (folder / "plots").mkdir(exist_ok=True)
        S.plot_sequence(sequence, cfg, folder / "plots" / path.stem)
    return path


def _import_cartesian(path: Path, fov_mm: float, matrix: int, cfg: dict):
    import MRzeroCore as mr0
    import torch

    settings = cfg["simulation"]
    torch.set_num_threads(settings["cpu_threads"])
    seq = mr0.Sequence.import_file(str(path))
    expected = (np.arange(matrix) - matrix // 2) / (fov_mm * 1e-3)
    trajectory = seq.get_kspace().numpy()
    if (trajectory.shape[0] != matrix**2
            or not np.allclose(trajectory[:, 0].reshape(matrix, matrix), expected[None, :], atol=0.01)
            or not np.allclose(trajectory[:, 1].reshape(matrix, matrix), expected[:, None], atol=0.01)):
        raise ValueError(f"Unexpected Cartesian trajectory in {path}")

    return seq


def _graph(seq, data, cfg):
    import MRzeroCore as mr0

    settings = cfg["simulation"]
    return mr0.compute_graph(seq, data, settings["max_states"], settings["min_state_magnitude"])


def _signal_grid(signal: np.ndarray, matrix: int) -> np.ndarray:
    if signal.size != matrix**2 or not np.isfinite(signal).all():
        raise ValueError("MRzero returned an invalid Cartesian signal")
    return signal.reshape(matrix, matrix)


def simulate_cartesian(path: Path, phantom, voxel_area_mm2: float,
                       fov_mm: float, matrix: int, cfg: dict) -> np.ndarray:
    """Return a centered k-space matrix using MRzero's direct voxel encoding."""
    import MRzeroCore as mr0
    import torch

    seq = _import_cartesian(path, fov_mm, matrix, cfg)
    data = phantom.build()
    graph = _graph(seq, data, cfg)
    threshold = cfg["simulation"]["signal_threshold"]
    with torch.inference_mode():
        signal = mr0.execute_graph(
            graph, seq, data, threshold, threshold, print_progress=False,
        ).numpy()
    return _signal_grid(signal, matrix) * (voxel_area_mm2 / fov_mm**2)


def simulate_brain(path: Path, brain, fov_mm: float, matrix: int, cfg: dict) -> np.ndarray:
    """Use MRzero for PDG and Fourier-encode each pathway on the fine brain grid.

    For uniform B0 and B1, every voxel of a tissue shares the same pathway
    magnetization. Evaluate it at the origin, then apply the Fourier transform
    of the tissue mask at that pathway's actual k-space coordinates. This
    preserves the gradients and residual pathways while avoiding a dense
    samples-by-voxels matrix.
    """
    seq = _import_cartesian(path, fov_mm, matrix, cfg)
    signal = np.zeros(matrix**2, dtype=np.complex128)
    for name, tissue in brain.tissues.items():
        mask = brain.mask(name)
        if mask.any():
            signal += _encode_tissue(seq, tissue, mask, brain.spacing_mm, matrix, cfg)
    return _signal_grid(signal, matrix) * (brain.spacing_mm / fov_mm)**2


def _encode_tissue(seq, tissue, mask, spacing_mm, matrix, cfg):
    import finufft
    import MRzeroCore as mr0
    import torch

    # Run the PDG prepass per tissue so pruning reflects its own relaxation.
    data = mr0.CustomVoxelPhantom(
        [[0.0, 0.0, 0.0]], PD=tissue["PD"], T1=tissue["T1"] * 1e-3,
        T2=tissue["T2"] * 1e-3, T2dash=t2dash_seconds(tissue),
        D=0.0, voxel_size=0.0, voxel_shape="box",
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
    if sample_offset != matrix**2 or not positions:
        raise ValueError("MRzero returned incomplete ADC states for the tissue")

    k_cells = np.concatenate(positions).astype(np.float64) * (spacing_mm * 1e-3)
    encoding = finufft.nufft2d2(
        np.ascontiguousarray(2 * np.pi * k_cells[:, 1]),
        np.ascontiguousarray(2 * np.pi * k_cells[:, 0]),
        mask.astype(np.complex128),
        isign=-1, eps=1e-8, nthreads=cfg["simulation"]["cpu_threads"],
    )
    box_dephasing = np.prod(np.sinc(k_cells), axis=1)
    contributions = encoding * np.concatenate(magnetizations) * box_dephasing
    signal = np.zeros(sample_offset, dtype=np.complex128)
    np.add.at(signal, np.concatenate(sample_indices), contributions)
    return signal


def sanity_check(cfg: dict) -> dict:
    """Verify absolute signal and image uniformity on a uniform CSF phantom."""
    import MRzeroCore as mr0

    scenario = cfg["scenario1"]
    angle = min(scenario["flip_angles"])
    fov, matrix = scenario["FOV"], scenario["matrix"]
    tissue = cfg["tissues"]["CSF"]
    size_m = fov * 1e-3
    phantom = mr0.CustomVoxelPhantom(
        [[0.0, 0.0, 0.0]], PD=tissue["PD"], T1=tissue["T1"] * 1e-3,
        T2=tissue["T2"] * 1e-3, T2dash=t2dash_seconds(tissue), D=0.0,
        voxel_size=[size_m, size_m, 1e-3], voxel_shape="box",
    )
    sequence_path = export_sequence(cfg, angle, fov, matrix)
    kspace = simulate_cartesian(sequence_path, phantom, fov**2, fov, matrix, cfg)
    image = np.abs(reconstruct(kspace))
    seq = cfg["sequence"]
    expected = A.tissue_signal(tissue, angle, seq["TR"], seq["TE"])
    mean = float(image.mean())
    error = abs(mean / expected - 1)
    nonuniformity = float(image.std() / mean)
    tolerance = cfg["simulation"]["sanity_tolerance"]
    if max(error, nonuniformity) > tolerance:
        raise RuntimeError(f"Uniform CSF check failed: signal error {error:.2%}, "
                           f"image nonuniformity {nonuniformity:.2%}")
    return dict(angle_deg=angle, dummies=S.default_dummies(cfg, angle),
                analytical=float(expected), simulated=mean, relative_error=float(error),
                nonuniformity=nonuniformity)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=A.CONFIG_PATH)
    args = parser.parse_args()
    result = sanity_check(A.load_config(args.config))
    print(f"Uniform CSF at {result['angle_deg']:g} deg after {result['dummies']} dummies: "
          f"simulation {result['simulated']:.6f}, theory {result['analytical']:.6f}, "
          f"error {result['relative_error']:.2%}, "
          f"image nonuniformity {result['nonuniformity']:.2%}")
