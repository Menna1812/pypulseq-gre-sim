"""Checks for the realistic head phantom: size, layers and fat chemical shift."""
import copy
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import analytic as A  # noqa: E402
from phantom import Brain, load_brain  # noqa: E402
from recon import reconstruct  # noqa: E402
from simulate import cpu_threads, export_sequence, off_resonance_hz, simulate_brain  # noqa: E402

CFG = A.load_config()


def _extent(mask, spacing):
    rows = np.flatnonzero(mask.any(axis=1))
    cols = np.flatnonzero(mask.any(axis=0))
    return (rows[-1] - rows[0] + 1) * spacing, (cols[-1] - cols[0] + 1) * spacing


@pytest.fixture(scope="module")
def head():
    return load_brain(CFG)


def test_brain_is_scaled_to_configured_length(head):
    brain = np.zeros_like(head.labels, dtype=bool)
    for name in CFG["phantom"]["brain_tissues"]:
        brain |= head.mask(name)
    length, width = _extent(brain, head.spacing_mm)
    assert length == pytest.approx(CFG["phantom"]["brain_length_mm"], abs=head.spacing_mm)
    assert 120 < width < 150  # realistic adult brain width


def test_head_length_is_brain_plus_two_layers(head):
    layers = CFG["phantom"]["head"]
    expected = CFG["phantom"]["brain_length_mm"] + 2 * (layers["skull_mm"] + layers["scalp_mm"])
    length, _ = _extent(head.labels > 0, head.spacing_mm)
    assert length == pytest.approx(expected, abs=2 * head.spacing_mm)
    lo, hi = head.phase_support()
    assert hi - lo == pytest.approx(expected, abs=2 * head.spacing_mm)


def test_skull_gap_has_no_signal_and_scalp_is_fat(head):
    # Walk outward from the brain along +y through the centre column.
    col = head.labels.shape[1] // 2
    line = head.labels[:, col]
    brain_labels = [list(CFG["tissues"]).index(n) + 1 for n in CFG["phantom"]["brain_tissues"]]
    top_brain = np.flatnonzero(np.isin(line, brain_labels))[-1]
    fat_label = list(CFG["tissues"]).index("fat") + 1
    skull_cells = round(CFG["phantom"]["head"]["skull_mm"] / head.spacing_mm)
    gap = line[top_brain + 1: top_brain + 1 + skull_cells - 1]
    assert np.all(gap == 0)
    assert fat_label in line[top_brain + skull_cells: top_brain + skull_cells + 30]


def test_fat_frequency_offset():
    hz = off_resonance_hz(CFG["tissues"]["fat"], CFG)
    assert hz == pytest.approx(-3.4e-6 * CFG["physics"]["gamma_bar"] * 3.0)  # about -434 Hz
    assert off_resonance_hz(CFG["tissues"]["WM"], CFG) == 0.0
    off = copy.deepcopy(CFG)
    off["phantom"]["chemical_shift"] = False
    assert off_resonance_hz(CFG["tissues"]["fat"], off) == 0.0


def test_fat_shifts_along_readout_only(tmp_path):
    """Chemical shift: about -1.1 pixel along x (readout), nothing along y (phase)."""
    cfg = copy.deepcopy(CFG)
    cfg["output"]["dir"] = tmp_path
    fov, matrix, spacing, size = 240.0, 64, 1.0, 240
    axis = (np.arange(size) - size // 2) * spacing
    labels = np.zeros((size, size), np.uint8)
    labels[100:140, 90:130] = list(cfg["tissues"]).index("fat") + 1

    def centroid(c):
        brain = Brain(labels, axis, spacing, c["tissues"])
        path = export_sequence(c, 45, fov, matrix)
        image = np.abs(reconstruct(simulate_brain(path, brain, fov, matrix, c)))
        idx = np.arange(matrix)
        return (image.sum(0) * idx).sum() / image.sum(), (image.sum(1) * idx).sum() / image.sum()

    on = centroid(cfg)
    off_cfg = copy.deepcopy(cfg)
    off_cfg["phantom"]["chemical_shift"] = False
    off = centroid(off_cfg)
    expected = off_resonance_hz(cfg["tissues"]["fat"], cfg) * cfg["sequence"]["readout_duration"] * 1e-3
    assert on[0] - off[0] == pytest.approx(expected, abs=0.15)  # readout (x)
    assert abs(on[1] - off[1]) < 0.02                           # phase (y)


def test_cpu_threads_setting():
    cfg = copy.deepcopy(CFG)
    cfg["simulation"]["cpu_threads"] = "auto"
    assert cpu_threads(cfg) >= 1
    cfg["simulation"]["cpu_threads"] = 3
    assert cpu_threads(cfg) == 3
