"""Regression checks for fine-grid encoding and subpixel ROI placement."""
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import analytic as A  # noqa: E402
from phantom import Brain  # noqa: E402
from recon import reconstruct, tissue_weights  # noqa: E402
from simulate import (export_sequence, simulate_brain, simulate_cartesian,  # noqa: E402
                      t2dash_seconds)


def test_fine_grid_encoding_matches_direct_mrzero(tmp_path):
    import MRzeroCore as mr0

    cfg = A.load_config()
    cfg["output"]["dir"] = tmp_path
    matrix, fov = 16, 64
    angle = 45
    axis = np.arange(32) - 16
    labels = np.zeros((32, 32), dtype=np.uint8)
    labels[4:10, 18:24] = 1
    labels[18:26, 8:20] = 2
    tissues = {name: cfg["tissues"][name] for name in ("WM", "GM")}
    brain = Brain(labels, axis, 1.0, tissues)
    path = export_sequence(cfg, angle, fov, matrix)
    direct = np.zeros((matrix, matrix), dtype=np.complex128)
    for name, tissue in tissues.items():
        y, x = np.nonzero(brain.mask(name))
        positions = np.column_stack([axis[x], axis[y], np.zeros_like(x)]).astype(np.float32) * 1e-3
        phantom = mr0.CustomVoxelPhantom(
            positions, PD=tissue["PD"], T1=tissue["T1"] * 1e-3,
            T2=tissue["T2"] * 1e-3, T2dash=t2dash_seconds(tissue), D=0.0,
            voxel_size=1e-3, voxel_shape="box",
        )
        direct += simulate_cartesian(path, phantom, 1.0, fov, matrix, cfg)
    encoded = simulate_brain(path, brain, fov, matrix, cfg)
    assert np.linalg.norm(encoded - direct) / np.linalg.norm(direct) < 1e-4
    # Off-center, asymmetric tissue patches also catch axis flips at the FFT.
    image = np.abs(reconstruct(encoded))
    assert image[6, 9] > 3 * image[10, 10]
    assert image[9, 7] > 3 * image[7, 9]


def test_pixel_overlap_preserves_a_subpixel_roi():
    axis = np.arange(16) * 0.25 - 2
    label = np.zeros((16, 16), dtype=bool)
    label[7, 10] = True
    weights = tissue_weights(label, axis, 4.0, 4)
    assert weights.sum() == pytest.approx(0.25**2)
    assert weights[2, 2] == weights[2, 3] == pytest.approx(0.25**2 / 2)
