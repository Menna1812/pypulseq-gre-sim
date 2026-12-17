"""Phantom modes (native values, Shepp-Logan, fallback), NEX, read-back check, dummies."""
import copy
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import analytic as A  # noqa: E402
import sequence as S  # noqa: E402
from phantom import Brain, load_brain, resolve_config  # noqa: E402
from recon import reconstruct  # noqa: E402
from simulate import export_sequence, simulate_brain  # noqa: E402

CFG = A.load_config()


def test_layered_config_overrides_only_its_keys():
    cfg = A.load_config(ROOT / "configs" / "native.yaml")
    assert cfg["phantom"]["properties"] == "native"
    assert cfg["output"]["dir"] == "results_native"
    assert cfg["sequence"] == CFG["sequence"]
    assert cfg["phantom"]["brain_length_mm"] == CFG["phantom"]["brain_length_mm"]


def test_native_mode_uses_the_phantoms_own_values():
    cfg = resolve_config(A.load_config(ROOT / "configs" / "native.yaml"))
    t2prime = cfg["phantom"]["native_t2prime_ms"]
    for name in ("WM", "GM", "CSF"):
        t = cfg["tissues"][name]
        assert t != CFG["tissues"][name]
        assert t["T2s"] == pytest.approx(1 / (1 / t["T2"] + 1 / t2prime), abs=0.06)
        assert t["T2s"] < t["T2"]
    fat, lesion = cfg["tissues"]["fat"], cfg["lesions"]               # same T2' for every tissue
    assert fat["T1"] == CFG["tissues"]["fat"]["T1"] and fat["T2"] == CFG["tissues"]["fat"]["T2"]
    assert fat["T2s"] == pytest.approx(1 / (1 / fat["T2"] + 1 / t2prime), abs=0.06)
    assert lesion["T2s"] == pytest.approx(1 / (1 / lesion["T2"] + 1 / t2prime), abs=0.06)
    lc = A.lesion_contrast(lesion, cfg["tissues"]["WM"], cfg["scenario2"]["flip_angle"],
                           cfg["sequence"]["TR"], cfg["sequence"]["TE"])
    assert lc["ok"], lc
    # segmentation stays on the Table 2 T1 values, so the anatomy is identical
    native = load_brain(cfg)
    table2 = load_brain(resolve_config(CFG))
    assert np.array_equal(native.labels, table2.labels)


def test_table2_mode_leaves_config_unchanged():
    assert resolve_config(CFG)["tissues"] == CFG["tissues"]


@pytest.fixture(scope="module")
def shepp():
    return load_brain(A.load_config(ROOT / "configs" / "shepp_logan.yaml"))


def test_shepp_logan_head_has_all_tissues_and_realistic_size(shepp):
    assert shepp.kind == "shepp_logan"
    for name in ("WM", "GM", "CSF", "fat"):
        assert shepp.mask(name).sum() > 1000
    lo, hi = shepp.phase_support()
    layers = CFG["phantom"]["head"]
    expected = CFG["phantom"]["brain_length_mm"] + 2 * (layers["skull_mm"] + layers["scalp_mm"])
    assert hi - lo == pytest.approx(expected, abs=1.0)


def test_unreadable_mrzero_file_falls_back_to_shepp_logan(tmp_path):
    bad = tmp_path / "broken.mat"
    bad.write_bytes(b"not a mat file")
    cfg = copy.deepcopy(CFG)
    cfg["phantom"]["source_file"] = str(bad)
    assert load_brain(cfg).kind == "shepp_logan"
    cfg["phantom"]["fallback"] = None
    with pytest.raises(Exception):
        load_brain(cfg)


def test_readback_check_measures_the_written_file(tmp_path):
    path = tmp_path / "x.seq"
    S.build_gre(30, 240.0, 32, CFG, n_dummy=5).write(str(path))
    m = S.measure_acquisition(path, CFG)
    assert m["TR_ms"] == pytest.approx(100.0) and m["TE_ms"] == pytest.approx(10.0, abs=0.005)
    assert m["rf_spoil_increment_deg"] == pytest.approx(117.0, abs=1e-3)
    assert m["adc_ms"] == pytest.approx(2.56) and m["dummies"] == 5
    wrong = copy.deepcopy(CFG)
    wrong["sequence"]["rf_spoil_increment"] = 169.0
    with pytest.raises(ValueError, match="spoiling"):
        S.measure_acquisition(path, wrong)


@pytest.mark.parametrize("bad", [0, -1, 1.5, True])
def test_nex_must_be_a_positive_integer(bad):
    with pytest.raises(ValueError):
        A.validate_nex(bad)


def test_nex_two_plays_two_passes_and_averages(tmp_path):
    cfg = copy.deepcopy(CFG)
    cfg["output"]["dir"] = tmp_path
    cfg["sequence"]["NEX"] = 2
    seq = S.build_gre(45, 240.0, 16, cfg, n_dummy=20)
    assert seq.duration()[0] == pytest.approx((20 + 2 * 16) * 0.1)
    assert A.scan_time(100, 16, 2) == pytest.approx(3.2)
    # a uniform block: averaging two settled passes gives the same image as one
    size, spacing = 120, 2.0
    axis = (np.arange(size) - size // 2) * spacing
    labels = np.ones((size, size), np.uint8)
    one = copy.deepcopy(cfg)
    one["sequence"]["NEX"] = 1
    images = []
    for c in (one, cfg):
        brain = Brain(labels, axis, spacing, c["tissues"])
        images.append(np.abs(reconstruct(simulate_brain(export_sequence(c, 45, 240.0, 16), brain,
                                                        240.0, 16, c))).mean())
    assert images[1] == pytest.approx(images[0], rel=1e-3)


def test_transverse_dummy_rule():
    assert A.transverse_dummies(1886.0, 100.0, 1e-4) == 174
    assert A.transverse_dummies(80.0, 100.0, 1e-4) == 8


def test_chemical_shift_aware_roi_reads_fat_correctly(tmp_path):
    """Fat appears ~1.1 px along the readout; an ROI shifted to match reads the true signal."""
    from recon import mean_roi, tissue_weights
    from simulate import off_resonance_hz
    cfg = copy.deepcopy(CFG)
    cfg["output"]["dir"] = tmp_path
    fov, matrix, spacing, size = 240.0, 64, 0.5, 480
    axis = (np.arange(size) - size // 2) * spacing + spacing / 2
    labels = np.zeros((size, size), np.uint8)
    labels[200:280, 230:250] = list(cfg["tissues"]).index("fat") + 1     # 10 mm wide strip
    brain = Brain(labels, axis, spacing, cfg["tissues"])
    image = np.abs(reconstruct(simulate_brain(export_sequence(cfg, 30, fov, matrix), brain,
                                              fov, matrix, cfg)))
    fat = cfg["tissues"]["fat"]
    shift = off_resonance_hz(fat, cfg) * cfg["sequence"]["readout_duration"] * 1e-3 * fov / matrix
    expected = float(A.tissue_signal(fat, 30, cfg["sequence"]["TR"], cfg["sequence"]["TE"]))
    errors = {}
    for name, s in (("plain", 0.0), ("shifted", shift)):
        roi = tissue_weights(brain.mask("fat"), axis, fov, matrix, shift_x_mm=s) >= 0.9
        errors[name] = abs(mean_roi(image, roi) / expected - 1)
    assert errors["shifted"] < 0.03
    assert errors["shifted"] < errors["plain"]
