"""Cartesian spoiled gradient-echo (GRE) sequence in PyPulseq.

One TR = 5 blocks:
  1. RF       block (hard) pulse, flip angle alpha, RF-spoiling phase
  2. prephase Gx prephaser + Gy phase encode for line m
  3. TE fill  delay so the k-space-centre sample lands exactly at TE
  4. readout  Gx readout gradient + ADC (N samples, fixed duration)
  5. spoil    Gx spoiler + Gy rewinder + delay to fill the TR

Dummy TRs (no ADC, no phase encoding) come first to reach the steady state.

Run `python sequence.py` to write every .seq file of both scenarios to
results/seq/ and save waveform and k-space plots of each to results/seq/plots/.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pypulseq as pp

import analytic as A


def make_system(cfg: dict) -> pp.Opts:
    s = cfg["system"]
    return pp.Opts(
        max_grad=s["max_grad"], grad_unit="mT/m",
        max_slew=s["max_slew"], slew_unit="T/m/s",
        rf_ringdown_time=s["rf_ringdown_time"] * 1e-3,
        rf_dead_time=s["rf_dead_time"] * 1e-3,
        adc_dead_time=s["adc_dead_time"] * 1e-3,
        gamma=cfg["physics"]["gamma_bar"],
        B0=cfg["physics"]["B0"],
    )


def default_dummies(cfg: dict, flip_angle_deg: float) -> int:
    """Dummy TRs before recording, the larger of two requirements:

    - longitudinal: the slowest-recovering tissue (longest T1) within
      `dummy_tolerance` of its steady state at this flip angle;
    - transverse: leftover transverse magnetization of the longest-T2 tissue
      decayed below `transverse_dummy_tolerance` (RF spoiling scrambles it
      but only T2 removes it).
    """
    seq = cfg["sequence"]
    tissues = cfg["tissues"].values()
    longitudinal = A.dummy_scans(max(t["T1"] for t in tissues), flip_angle_deg, seq["TR"],
                                 seq["dummy_tolerance"])
    tol = seq.get("transverse_dummy_tolerance")
    transverse = A.transverse_dummies(max(t["T2"] for t in tissues), seq["TR"], tol) if tol else 0
    return max(longitudinal, transverse)


def _ceil_raster(t: float, raster: float) -> float:
    return math.ceil(round(t / raster, 6)) * raster


def build_gre(flip_angle_deg: float, fov_mm: float, N: int, cfg: dict,
              n_dummy: int | None = None) -> pp.Sequence:
    """Build one Cartesian spoiled GRE sequence (square FOV, N x N matrix).

    NEX > 1 plays NEX complete passes after one shared dummy preparation,
    with RF spoiling continuous across passes (averaged in k-space later).
    """
    s = cfg["sequence"]
    averages = A.validate_nex(s["NEX"])
    system = make_system(cfg)
    seq = pp.Sequence(system)
    raster = system.grad_raster_time

    TR = s["TR"] * 1e-3
    TE = s["TE"] * 1e-3
    T_ro = s["readout_duration"] * 1e-3
    fov = fov_mm * 1e-3
    dk = 1.0 / fov
    if n_dummy is None:
        n_dummy = default_dummies(cfg, flip_angle_deg)

    # --- 1. RF: block pulse, no slice selection --------------------------------
    rf = pp.make_block_pulse(
        flip_angle=np.deg2rad(flip_angle_deg), duration=s["rf_duration"] * 1e-3,
        delay=system.rf_dead_time, system=system, use="excitation",
    )

    # --- 4. readout: N samples over a fixed duration (BW = N / T_ro) -----------
    gx = pp.make_trapezoid(channel="x", flat_area=N * dk, flat_time=T_ro, system=system)
    adc = pp.make_adc(num_samples=N, duration=gx.flat_time, delay=gx.rise_time, system=system)
    # PyPulseq samples sit at the middle of each dwell: sample i is at
    # k_start + (i + 0.5) dk. Shifting the prephaser by dk/2 puts sample N/2
    # exactly on k = 0, the convention the FFT reconstruction expects.
    gx_pre_area = -gx.area / 2 - dk / 2

    # --- 2. prephasers: Gx prephaser and Gy phase encode share one duration ----
    pe_areas = (np.arange(N) - N // 2) * dk          # -N/2 ... N/2-1, linear order
    t_pre = max(
        pp.calc_duration(pp.make_trapezoid(channel="x", area=gx_pre_area, system=system)),
        pp.calc_duration(pp.make_trapezoid(channel="y", area=np.max(np.abs(pe_areas)), system=system)),
    )
    t_pre = _ceil_raster(t_pre, raster)
    gx_pre = pp.make_trapezoid(channel="x", area=gx_pre_area, duration=t_pre, system=system)

    # --- 5. spoiler: 2 full phase cycles across one pixel along x ---------------
    gx_spoil = pp.make_trapezoid(channel="x", area=2 * N * dk, system=system)

    # --- timing ----------------------------------------------------------------
    t_rf_to_end = pp.calc_duration(rf) - rf.delay - pp.calc_rf_center(rf)[0]
    t_centre_sample = adc.delay + (N // 2 + 0.5) * adc.dwell     # within readout block
    te_delay = TE - t_rf_to_end - t_pre - t_centre_sample
    te_delay = round(te_delay / raster) * raster
    if te_delay < 0:
        raise ValueError(f"TE {s['TE']} ms too short for this readout (need {1e3 * (TE - te_delay):.2f} ms)")

    t_used = pp.calc_duration(rf) + t_pre + te_delay + pp.calc_duration(gx, adc)
    tr_fill = _ceil_raster(TR - t_used, raster)
    t_spoil = max(pp.calc_duration(gx_spoil), t_pre)
    if tr_fill < t_spoil - 1e-9:
        raise ValueError(f"TR {s['TR']} ms too short: spoiler needs {1e3 * t_spoil:.2f} ms, "
                         f"only {1e3 * tr_fill:.2f} ms left")

    # --- assemble --------------------------------------------------------------
    rf_inc_step = s["rf_spoil_increment"]
    rf_phase, rf_inc = 0.0, 0.0

    def one_tr(line: int | None):
        nonlocal rf_phase, rf_inc
        rf.phase_offset = np.deg2rad(rf_phase)
        adc.phase_offset = np.deg2rad(rf_phase)       # receiver follows the RF phase
        rf_inc = (rf_inc + rf_inc_step) % 360.0       # quadratic RF spoiling
        rf_phase = (rf_phase + rf_inc) % 360.0

        seq.add_block(rf)
        if line is None or pe_areas[line] == 0:       # dummy or centre line: no Gy
            seq.add_block(gx_pre)
        else:
            gy_pre = pp.make_trapezoid(channel="y", area=pe_areas[line], duration=t_pre, system=system)
            seq.add_block(gx_pre, gy_pre)
        if te_delay > 0:
            seq.add_block(pp.make_delay(te_delay))
        if line is None:                              # dummy: same gradients, no ADC
            seq.add_block(gx)
        else:
            seq.add_block(gx, adc)
        if line is None or pe_areas[line] == 0:
            seq.add_block(pp.make_delay(tr_fill), gx_spoil)
        else:
            gy_rew = pp.make_trapezoid(channel="y", area=-pe_areas[line], duration=t_pre, system=system)
            seq.add_block(pp.make_delay(tr_fill), gx_spoil, gy_rew)

    for _ in range(n_dummy):
        one_tr(None)
    for _ in range(averages):          # NEX complete, identically ordered passes
        for m in range(N):
            one_tr(m)

    ok, report = seq.check_timing()
    if not ok:
        raise RuntimeError("PyPulseq timing check failed:\n" + "\n".join(map(str, report)))

    seq.set_definition("Name", "spoiled_gre")
    seq.set_definition("FOV", [fov, fov, 1e-3])
    seq.set_definition("Matrix", [N, N, 1])
    seq.set_definition("FlipAngle", float(flip_angle_deg))
    seq.set_definition("TR", TR)
    seq.set_definition("TE", TE)
    seq.set_definition("Dummies", int(n_dummy))
    seq.set_definition("NEX", averages)
    return seq


def seq_name(flip_angle_deg, fov_mm, N) -> str:
    return f"gre_fa{flip_angle_deg:g}_fov{fov_mm:g}_N{N}"


def _measure_rf_spoiling(filename, rf_phases, receiver_errors, configured_increment):
    """Recover the RF-spoiling increment from the file's phases (second difference)."""
    # Pulseq writes phases with six significant digits; a second difference can
    # amplify that rounding about fourfold.
    tolerance = 2.01e-5
    if len(rf_phases) < 3 or not np.isfinite(rf_phases).all():
        raise ValueError(f"{filename}: need three finite RF events to measure spoiling")
    increments = np.exp(1j * np.diff(rf_phases, n=2))
    measured = np.angle(np.mean(increments))
    if np.max(np.abs(np.angle(increments * np.exp(-1j * measured)))) > tolerance:
        raise ValueError(f"{filename}: RF phases are not a quadratic train")
    error = np.angle(np.exp(1j * (measured - np.deg2rad(configured_increment))))
    if abs(error) > tolerance:
        raise ValueError(f"{filename}: RF spoiling is {np.rad2deg(measured) % 360:.4f} deg, "
                         f"configured {configured_increment:g} deg")
    if np.max(np.abs(receiver_errors)) > 1.01e-5:
        raise ValueError(f"{filename}: ADC phase does not follow the RF phase")
    return float(np.rad2deg(measured) % 360.0)


def measure_acquisition(path: Path, cfg: dict) -> dict:
    """Re-open a written .seq file and measure what it actually does.

    Checks timing, TR, TE at the k = 0 sample, ADC count and readout, the
    quadratic RF-spoiling train and receiver phase, and the Cartesian grid,
    all from the file's own events. Raises ValueError on any mismatch.
    (Ported from Alaa Abd El-Nasser's verification work.)
    """
    path = Path(path)
    seq = pp.Sequence(make_system(cfg))
    seq.read(str(path))
    ok, errors = seq.check_timing()
    if not ok:
        raise ValueError(f"{path.name}: timing check failed: {errors}")
    n = int(seq.get_definition("Matrix")[0])
    fov = float(seq.get_definition("FOV")[0])
    dummies = int(seq.get_definition("Dummies"))
    averages = A.validate_nex(cfg["sequence"]["NEX"])
    tr_nom, te_nom = cfg["sequence"]["TR"] * 1e-3, cfg["sequence"]["TE"] * 1e-3
    t = 0.0
    rf_c, rf_ph, rx_err, echoes, readouts = [], [], [], [], []
    for block_id in seq.block_events:
        b = seq.get_block(block_id)
        if b.rf is not None:
            rf_c.append(t + b.rf.delay + pp.calc_rf_center(b.rf)[0])
            rf_ph.append(b.rf.phase_offset)
        if b.adc is not None:
            echoes.append(t + b.adc.delay + (n // 2 + 0.5) * b.adc.dwell - rf_c[-1])
            readouts.append((b.adc.num_samples, b.adc.dwell, b.gx.amplitude))
            rx_err.append(np.angle(np.exp(1j * (b.adc.phase_offset - rf_ph[-1]))))
        t += b.block_duration
    if (len(rf_c) != dummies + averages * n or len(readouts) != averages * n
            or any(r != readouts[0] for r in readouts) or readouts[0][0] != n):
        raise ValueError(f"{path.name}: inconsistent RF/ADC count or readout")
    increment = _measure_rf_spoiling(path.name, np.array(rf_ph), np.array(rx_err),
                                     cfg["sequence"]["rf_spoil_increment"])
    tr = np.diff(rf_c)
    te_tol = seq.block_duration_raster / 2
    if (not np.allclose(tr, tr_nom, atol=1e-9, rtol=0)
            or np.max(np.abs(np.asarray(echoes) - te_nom)) > te_tol + 1e-9):
        raise ValueError(f"{path.name}: TR or TE outside tolerance")
    k = seq.calculate_kspace(output_as_dict=True)["k_traj_adc"].reshape(3, averages, n, n)
    grid = (np.arange(n) - n // 2) / fov
    if (not np.allclose(k[0], grid, atol=0.01) or not np.allclose(k[1], grid[:, None], atol=0.01)
            or not np.allclose(k[2], 0, atol=0.01)):
        raise ValueError(f"{path.name}: k-space is not the expected Cartesian grid")
    samples, dwell, gx = readouts[0]
    return dict(file=path.name, flip_deg=float(seq.get_definition("FlipAngle")),
                fov_mm=fov * 1e3, matrix=n, NEX=averages, dummies=dummies,
                TR_ms=float(np.mean(tr)) * 1e3, TE_ms=float(echoes[n // 2]) * 1e3,
                adc_ms=samples * dwell * 1e3, bandwidth_hz=1 / dwell,
                readout_mT_m=gx / cfg["physics"]["gamma_bar"] * 1e3,
                rf_spoil_increment_deg=increment, nominal_scan_s=A.scan_time(tr_nom * 1e3, n, averages),
                total_s=t)


def all_settings(cfg: dict) -> list[tuple[float, float, int]]:
    """(flip angle, FOV, N) for every sequence of both scenarios, duplicates removed."""
    s1, s2 = cfg["scenario1"], cfg["scenario2"]
    out = [(a, s1["FOV"], s1["matrix"]) for a in s1["flip_angles"]]
    a2 = s2["flip_angle"]
    out += [(a2, s2["experiment_A"]["FOV"], N) for N in s2["experiment_A"]["matrices"]]
    out += [(a2, F, s2["experiment_B"]["matrix"]) for F in s2["experiment_B"]["FOVs"]]
    seen, unique = set(), []
    for x in out:
        if x not in seen:
            seen.add(x)
            unique.append(x)
    return unique


def plot_sequence(seq: pp.Sequence, cfg: dict, path_stem: Path):
    """Save one TR's waveforms (first imaging TR) and the full k-space trajectory."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    TR = cfg["sequence"]["TR"] * 1e-3
    n_dummy = int(seq.get_definition("Dummies"))
    t0, t1 = n_dummy * TR, (n_dummy + 1) * TR

    wave, _, _, t_adc, _ = seq.waveforms_and_times(append_RF=True)
    fig, axes = plt.subplots(3, 1, figsize=(8, 6), sharex=True)
    t_last = 0.0
    rf = wave[3] if len(wave) > 3 else None
    if rf is not None and rf.size:
        sel = (rf[0].real >= t0) & (rf[0].real <= t1)
        axes[0].plot(1e3 * (rf[0].real[sel] - t0), np.abs(rf[1][sel]), color="k")
    axes[0].set_ylabel("|RF| (Hz)")
    gamma = cfg["physics"]["gamma_bar"]
    for ax, w, name in zip(axes[1:], wave[:2], ("Gx (readout)", "Gy (phase)")):
        if w.size:
            sel = (w[0] >= t0) & (w[0] <= t1)
            ax.plot(1e3 * (w[0][sel] - t0), w[1][sel] / gamma * 1e3, color="k")
            t_last = max(t_last, 1e3 * (w[0][sel].max() - t0))
        ax.set_ylabel(f"{name}\n(mT/m)")
    sel = (t_adc >= t0) & (t_adc <= t1)
    axes[1].plot(1e3 * (t_adc[sel] - t0), np.zeros(sel.sum()), "|", color="tab:red", ms=8,
                 label="ADC samples")
    axes[1].legend(frameon=False, loc="upper left")
    # TE is measured from the RF centre (dead time + half the block pulse)
    rf_centre = cfg["system"]["rf_dead_time"] + cfg["sequence"]["rf_duration"] / 2
    for ax in axes:
        ax.axvline(rf_centre + cfg["sequence"]["TE"], color="tab:blue", ls=":", lw=1)
    axes[0].text(rf_centre + cfg["sequence"]["TE"], axes[0].get_ylim()[1] * 0.8, " TE",
                 color="tab:blue")
    axes[-1].set_xlim(0, t_last + 1.0)
    axes[-1].set_xlabel(f"Time within TR (ms); nothing happens from here until TR = "
                        f"{cfg['sequence']['TR']:g} ms")
    fig.suptitle(f"One TR (first imaging line): {path_stem.name}")
    fig.tight_layout()
    fig.savefig(f"{path_stem}_tr.png", dpi=120)
    plt.close(fig)

    k_adc = seq.calculate_kspace(output_as_dict=True)["k_traj_adc"]
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.plot(k_adc[0] * 1e-3, k_adc[1] * 1e-3, ".", ms=0.8, color="k")
    ax.set_xlabel("kx (1/mm)")
    ax.set_ylabel("ky (1/mm)")
    ax.set_aspect("equal")
    ax.set_title("Sampled k-space")
    fig.tight_layout()
    fig.savefig(f"{path_stem}_kspace.png", dpi=120)
    plt.close(fig)


def main(cfg: dict | None = None, plots: bool = True):
    cfg = cfg or A.load_config()
    out = Path(cfg["output"]["dir"]) / "seq"
    (out / "plots").mkdir(parents=True, exist_ok=True)
    TR = cfg["sequence"]["TR"]
    print(f"{'file':32s} dummies  total[s]")
    for fa, fov, N in all_settings(cfg):
        seq = build_gre(fa, fov, N, cfg)
        name = seq_name(fa, fov, N)
        seq.write(str(out / f"{name}.seq"))
        nd = int(seq.get_definition("Dummies"))
        print(f"{name:32s} {nd:5d}   {seq.duration()[0]:6.1f}")
        if plots:
            plot_sequence(seq, cfg, out / "plots" / name)
    print(f"\n.seq files written to {out}/")


if __name__ == "__main__":
    main()
