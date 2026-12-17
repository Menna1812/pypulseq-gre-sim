"""Checks that the PyPulseq sequence matches the physics and the config."""
import sys
from pathlib import Path

import numpy as np
import pypulseq as pp
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import analytic as A  # noqa: E402
import sequence as S  # noqa: E402

CFG = A.load_config()
TR = CFG["sequence"]["TR"] * 1e-3
TE = CFG["sequence"]["TE"] * 1e-3
T_RO = CFG["sequence"]["readout_duration"] * 1e-3
N_DUMMY = 3  # keep the tests fast


def timeline(seq):
    """Walk the blocks and return RF centres, RF phases, and per-ADC (sample times, phase)."""
    t, rf_c, rf_ph, adcs = 0.0, [], [], []
    for i in seq.block_events:
        b = seq.get_block(i)
        if b.rf is not None:
            rf_c.append(t + b.rf.delay + pp.calc_rf_center(b.rf)[0])
            rf_ph.append(b.rf.phase_offset)
        if b.adc is not None:
            ts = t + b.adc.delay + (np.arange(b.adc.num_samples) + 0.5) * b.adc.dwell
            adcs.append((ts, b.adc.phase_offset, b.adc.dwell))
        t += b.block_duration
    return np.array(rf_c), np.array(rf_ph), adcs


@pytest.fixture(scope="module", params=[(30, 240.0, 64), (45, 180.0, 128), (10, 300.0, 32)])
def built(request):
    fa, fov, N = request.param
    return fa, fov, N, S.build_gre(fa, fov, N, CFG, n_dummy=N_DUMMY)


def test_total_duration(built):
    _, _, N, seq = built
    assert seq.duration()[0] == pytest.approx((N_DUMMY + N) * TR, abs=1e-9)


def test_tr_is_exact(built):
    _, _, _, seq = built
    rf_c, _, _ = timeline(seq)
    assert np.allclose(np.diff(rf_c), TR, atol=1e-9)


def test_te_is_exact(built):
    """TE = RF centre -> sample N/2 (the k = 0 sample), for every imaging line."""
    _, _, N, seq = built
    rf_c, _, adcs = timeline(seq)
    imaging_rf = rf_c[N_DUMMY:]
    for (ts, _, _), t_rf in zip(adcs, imaging_rf):
        assert ts[N // 2] - t_rf == pytest.approx(TE, abs=5e-6)  # within half a gradient raster


def test_adc_count_and_fixed_readout_duration(built):
    _, _, N, seq = built
    _, _, adcs = timeline(seq)
    assert len(adcs) == N
    for ts, _, dwell in adcs:
        assert ts.size == N
        assert N * dwell == pytest.approx(T_RO, rel=1e-6)  # BW = N / T_ro


def test_kspace_grid(built):
    """Samples sit on a Cartesian grid: step 1/FOV, k = 0 at sample N/2, line N/2."""
    _, fov, N, seq = built
    dk = 1.0 / (fov * 1e-3)
    k = seq.calculate_kspace(output_as_dict=True)["k_traj_adc"]
    kx = k[0].reshape(N, N)  # [line, sample]
    ky = k[1].reshape(N, N)
    expected = (np.arange(N) - N // 2) * dk
    assert np.allclose(kx[0], expected, atol=1e-3 * dk)
    assert np.allclose(ky[:, 0], expected, atol=1e-3 * dk)
    assert np.allclose(kx, kx[0], atol=1e-3 * dk)            # same readout every line
    assert np.allclose(ky, ky[:, :1], atol=1e-3 * dk)        # ky constant along a line


def test_rf_spoiling_is_quadratic_and_adc_follows(built):
    _, _, _, seq = built
    _, rf_ph, adcs = timeline(seq)
    inc = np.deg2rad(CFG["sequence"]["rf_spoil_increment"])
    n = np.arange(rf_ph.size)
    expected = (inc * n * (n + 1) / 2) % (2 * np.pi)
    diff = np.angle(np.exp(1j * (rf_ph - expected)))
    assert np.allclose(diff, 0, atol=1e-9)
    adc_ph = np.array([p for _, p, _ in adcs])
    assert np.allclose(np.angle(np.exp(1j * (adc_ph - rf_ph[N_DUMMY:]))), 0, atol=1e-9)


def test_flip_angle(built):
    fa, _, _, seq = built
    b = seq.get_block(1)
    area = np.trapezoid(np.abs(b.rf.signal), b.rf.t)  # Hz * s = turns
    assert 360 * area == pytest.approx(fa, rel=1e-3)


def test_all_settings_cover_both_scenarios():
    s = S.all_settings(CFG)
    assert len(s) == len(set(s)) == 11  # 7 flip angles + 4 extra Scenario 2 settings


def test_default_dummies_cover_longitudinal_and_transverse():
    TR = CFG["sequence"]["TR"]
    longitudinal = A.dummy_scans(4300.0, 10, TR)
    transverse = A.transverse_dummies(1886.0, TR, CFG["sequence"]["transverse_dummy_tolerance"])
    assert transverse == 174
    for angle in CFG["scenario1"]["flip_angles"]:
        n = S.default_dummies(CFG, angle)
        assert n >= transverse and n >= A.dummy_scans(4300.0, angle, TR)
    assert S.default_dummies(CFG, 10) == max(longitudinal, transverse)
