"""Analytical model of the Cartesian spoiled GRE experiment.

Every equation from Section 2 of the proposal lives here as a function.
These are the reference values that the simulated results are compared with.

Run `python analytic.py` to print Tables 4-7 (plus extra checks) and save the
reference plots to results/analytic/.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import yaml

CONFIG_PATH = Path(__file__).with_name("config.yaml")


def load_config(path: str | Path = CONFIG_PATH) -> dict:
    """Load a config. A file with `base_config: <path>` overrides that base file's keys."""
    path = Path(path).resolve()
    cfg = yaml.safe_load(path.read_text(encoding="utf-8"))
    if "base_config" not in cfg:
        return cfg
    base = yaml.safe_load((path.parent / cfg.pop("base_config")).read_text(encoding="utf-8"))
    return _merge_config(base, cfg)


def _merge_config(base: dict, overrides: dict) -> dict:
    merged = dict(base)
    for key, value in overrides.items():
        old = base.get(key)
        merged[key] = _merge_config(old, value) if isinstance(old, dict) and isinstance(value, dict) else value
    return merged


# ---------------------------------------------------------------------------
# 2.1 Spoiled GRE steady-state signal
# ---------------------------------------------------------------------------
def spgr_signal(PD, T1, T2s, alpha_deg, TR, TE):
    """S = PD * sin(a) * (1 - E1) / (1 - E1 cos(a)) * exp(-TE/T2*).

    Times in ms, angle in degrees. Accepts scalars or numpy arrays.
    Assumes ideal spoiling and a reached steady state.
    """
    a = np.deg2rad(alpha_deg)
    E1 = np.exp(-TR / T1)
    return PD * np.sin(a) * (1 - E1) / (1 - E1 * np.cos(a)) * np.exp(-TE / T2s)


def tissue_signal(tissue: dict, alpha_deg, TR, TE):
    """Convenience wrapper taking a tissue dict from config.yaml."""
    return spgr_signal(tissue["PD"], tissue["T1"], tissue["T2s"], alpha_deg, TR, TE)


# ---------------------------------------------------------------------------
# 2.2 Ernst angle
# ---------------------------------------------------------------------------
def ernst_angle(T1, TR):
    """Flip angle [deg] that maximises the signal of one tissue: cos(a) = E1."""
    return np.rad2deg(np.arccos(np.exp(-TR / T1)))


# ---------------------------------------------------------------------------
# 2.3 Contrast between two tissues
# ---------------------------------------------------------------------------
def contrast_curve(tissue_a: dict, tissue_b: dict, TR, TE, step=0.1):
    """Difference and relative contrast of tissue_a minus tissue_b vs flip angle.

    Returns a dict with the angle grid, both curves, the crossover angle
    (where the difference changes sign) and the angle of maximum |difference|.
    """
    angles = np.arange(step, 90.0 + step / 2, step)
    sa = tissue_signal(tissue_a, angles, TR, TE)
    sb = tissue_signal(tissue_b, angles, TR, TE)
    diff = sa - sb
    rel = diff / (sa + sb)

    # crossover: first sign change, refined by linear interpolation
    crossover = None
    idx = np.where(np.diff(np.sign(diff)) != 0)[0]
    if idx.size:
        i = idx[0]
        crossover = angles[i] - diff[i] * (angles[i + 1] - angles[i]) / (diff[i + 1] - diff[i])

    i_opt = int(np.argmax(np.abs(diff)))
    return {
        "angles": angles,
        "diff": diff,
        "rel": rel,
        "crossover_deg": crossover,
        "optimum_deg": float(angles[i_opt]),
        "max_diff": float(diff[i_opt]),
    }


# ---------------------------------------------------------------------------
# 2.4 Variable flip angle (VFA) T1 estimation
# ---------------------------------------------------------------------------
def vfa_fit(signals, alpha_deg, TR):
    """Fit S/sin(a) = E1 * S/tan(a) + b.  Returns (T1, slope E1, intercept b).

    T1 = -TR / ln(slope). Exact on noise-free spoiled GRE data.
    """
    S = np.asarray(signals, dtype=float)
    a = np.deg2rad(np.asarray(alpha_deg, dtype=float))
    x = S / np.tan(a)
    y = S / np.sin(a)
    slope, intercept = np.polyfit(x, y, 1)
    if not 0 < slope < 1:
        raise ValueError(f"VFA slope {slope:.4f} outside (0, 1): T1 cannot be estimated")
    return -TR / math.log(slope), slope, intercept


# ---------------------------------------------------------------------------
# 2.5 k-space, FOV and resolution
# ---------------------------------------------------------------------------
def kspace_params(FOV_mm, N):
    """Delta k = 1/FOV, kmax = N/(2 FOV), pixel = FOV/N  (k in 1/mm)."""
    return {
        "dk": 1.0 / FOV_mm,
        "kmax": N / (2.0 * FOV_mm),
        "pixel_mm": FOV_mm / N,
    }


# ---------------------------------------------------------------------------
# 2.6 Scan time
# ---------------------------------------------------------------------------
def validate_nex(value) -> int:
    """NEX must be a positive integer (number of complete Cartesian passes)."""
    if isinstance(value, bool) or not float(value).is_integer() or int(value) < 1:
        raise ValueError("NEX must be a positive integer")
    return int(value)


def scan_time(TR_ms, N_pe, NEX=1):
    """Nominal acquisition time [s] = TR * N_PE * NEX (dummy scans excluded)."""
    return TR_ms * N_pe * validate_nex(NEX) / 1000.0


# ---------------------------------------------------------------------------
# Section 6: readout gradient and ADC duration
# ---------------------------------------------------------------------------
def readout_gradient(BW_Hz, FOV_mm, gamma_bar=42.577478518e6):
    """Gx [mT/m] = BW / (gamma_bar * FOV)."""
    return BW_Hz / (gamma_bar * FOV_mm * 1e-3) * 1e3


def adc_duration(N, BW_Hz):
    """Readout (ADC) duration [ms] = N / BW."""
    return N / BW_Hz * 1e3


def readout_bandwidth(N, duration_ms):
    """Total receive bandwidth [Hz] = N / readout duration (fixed duration, BW scales with N)."""
    return N / (duration_ms * 1e-3)


# ---------------------------------------------------------------------------
# Approach to steady state (dummy scans)
# ---------------------------------------------------------------------------
def dummy_scans(T1, alpha_deg, TR, tol=0.01):
    """Number of TRs until the longitudinal transient is below `tol` of steady state.

    Starting from Mz = M0, the deviation from steady state shrinks by
    q = E1 * cos(a) every TR:  dev_n = (M0 - Mss) * q**n.
    We need dev_n / Mss < tol.
    """
    a = np.deg2rad(alpha_deg)
    E1 = np.exp(-TR / T1)
    q = E1 * np.cos(a)
    mss = (1 - E1) / (1 - q)          # steady state as a fraction of M0
    dev0 = (1 - mss) / mss            # initial relative deviation
    if dev0 <= tol:
        return 0
    return int(math.ceil(math.log(tol / dev0) / math.log(q)))


def transverse_dummies(T2, TR, tol=1e-4):
    """TRs for leftover transverse magnetization to decay below `tol`: e^(-n TR/T2) < tol.

    RF spoiling scrambles but does not remove the transverse pathways; they
    die out with T2. For CSF (T2 = 1886 ms, TR = 100 ms) this is 174 TRs.
    """
    return int(math.ceil(math.log(1.0 / tol) * T2 / TR))


# ---------------------------------------------------------------------------
# Lesion contrast check (Scenario 2)
# ---------------------------------------------------------------------------
def lesion_contrast(lesion: dict, background: dict, alpha_deg, TR, TE, warn_below=0.10):
    """Relative contrast (S_lesion - S_bg) / S_bg at one flip angle.

    Flags lesions whose longer-T1 (darker) and higher-PD (brighter) effects
    nearly cancel, which would make them invisible at every resolution.
    """
    sl = float(tissue_signal(lesion, alpha_deg, TR, TE))
    sb = float(tissue_signal(background, alpha_deg, TR, TE))
    c = (sl - sb) / sb
    return {"S_lesion": sl, "S_background": sb, "contrast": c, "ok": abs(c) >= warn_below}


# ---------------------------------------------------------------------------
# Report: reproduce the proposal's tables and save the reference plots
# ---------------------------------------------------------------------------
def main(cfg: dict | None = None):
    cfg = cfg or load_config()
    seq, tis = cfg["sequence"], cfg["tissues"]
    TR, TE = seq["TR"], seq["TE"]
    s1, s2 = cfg["scenario1"], cfg["scenario2"]
    angles = s1["flip_angles"]

    print("Table 4. Ernst angles (TR = %g ms)" % TR)
    for name, t in tis.items():
        print(f"  {name:4s} T1 = {t['T1']:6.0f} ms   Ernst = {ernst_angle(t['T1'], TR):5.1f} deg")

    print("\nTable 5. Predicted signal (a.u.)")
    print("  angle      WM      GM     CSF   WM-GM")
    for a in angles:
        s = {n: float(tissue_signal(t, a, TR, TE)) for n, t in tis.items()}
        print(f"  {a:4d}   {s['WM']:.4f}  {s['GM']:.4f}  {s['CSF']:.4f}  {s['WM'] - s['GM']:+.4f}")

    cc = contrast_curve(tis["WM"], tis["GM"], TR, TE)
    print(f"\nWM-GM crossover : {cc['crossover_deg']:.1f} deg")
    print(f"WM-GM optimum   : {cc['optimum_deg']:.1f} deg (difference {cc['max_diff']:.4f})")

    print("\nVFA sanity check on analytical data (should recover T1 exactly)")
    for name, t in tis.items():
        S = tissue_signal(t, np.array(angles), TR, TE)
        T1_fit, _, _ = vfa_fit(S, angles, TR)
        print(f"  {name:4s} true {t['T1']:6.0f} ms   fitted {T1_fit:8.2f} ms")

    print(f"\nDummy scans needed (transient < {seq['dummy_tolerance']:.0%})")
    print("  angle  " + "  ".join(f"{n:>4s}" for n in tis))
    for a in angles:
        n = [dummy_scans(t["T1"], a, TR, seq["dummy_tolerance"]) for t in tis.values()]
        print(f"  {a:4d}   " + "  ".join(f"{k:4d}" for k in n))

    print("\nTable 6. k-space and scan time")
    print("  set   FOV  N    pixel      dk     kmax  scan[s]")
    settings = [("A", s2["experiment_A"]["FOV"], N) for N in s2["experiment_A"]["matrices"]]
    settings += [("B", F, s2["experiment_B"]["matrix"]) for F in s2["experiment_B"]["FOVs"]]
    for tag, F, N in settings:
        k = kspace_params(F, N)
        print(f"  {tag}   {F:5.0f} {N:3d}  {k['pixel_mm']:6.3f}  {k['dk']:.5f}  {k['kmax']:.3f}  "
              f"{scan_time(TR, N, seq['NEX']):5.1f}")

    print("\nTable 7. Lesion diameter in pixels")
    seen = set()
    for _, F, N in settings:
        px = F / N
        if px in seen:
            continue
        seen.add(px)
        row = "  ".join(f"{d / px:5.2f}" for d in cfg["lesions"]["diameters_mm"])
        print(f"  pixel {px:5.3f} mm (FOV {F:.0f}, N {N}):  {row}")

    gb = cfg["physics"]["gamma_bar"]
    T_ro = seq["readout_duration"]
    print(f"\nReadout (fixed duration {T_ro} ms, bandwidth scales with N)")
    print("  set   FOV  N    BW[kHz]  Gx[mT/m]")
    for tag, F, N in settings:
        BW = readout_bandwidth(N, T_ro)
        print(f"  {tag}   {F:5.0f} {N:3d}  {BW / 1e3:7.1f}  {readout_gradient(BW, F, gb):7.2f}")

    les = cfg["lesions"]
    lc = lesion_contrast(les, tis["WM"], s2["flip_angle"], TR, TE)
    print(f"\nLesion contrast vs WM at {s2['flip_angle']} deg: {lc['contrast']:+.1%} "
          f"({'OK' if lc['ok'] else 'TOO WEAK: change lesion T1/PD'})")

    _plots(cfg, cc)


def _plots(cfg, cc):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    seq, tis = cfg["sequence"], cfg["tissues"]
    TR, TE = seq["TR"], seq["TE"]
    out = Path(cfg["output"]["dir"]) / "analytic"
    out.mkdir(parents=True, exist_ok=True)
    grid = np.linspace(0.1, 90, 900)
    colors = {"WM": "#1f77b4", "GM": "#d62728", "CSF": "#2ca02c"}

    fig, ax = plt.subplots(figsize=(6, 4))
    for name, t in tis.items():
        ax.plot(grid, tissue_signal(t, grid, TR, TE), color=colors.get(name), label=name)
        ae = ernst_angle(t["T1"], TR)
        ax.axvline(ae, color=colors.get(name), ls=":", lw=1)
    ax.set_xlabel("Flip angle (deg)")
    ax.set_ylabel("Signal (a.u.)")
    ax.set_title(f"Spoiled GRE signal, TR={TR:g} ms, TE={TE:g} ms (dotted: Ernst)")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out / "signal_vs_flip.png", dpi=150)
    plt.close(fig)

    fig, ax1 = plt.subplots(figsize=(6, 4))
    ax1.plot(cc["angles"], cc["diff"], color="k", label="WM - GM")
    ax1.axhline(0, color="0.6", lw=0.8)
    ax1.axvline(cc["optimum_deg"], color="k", ls=":", lw=1)
    ax1.set_xlabel("Flip angle (deg)")
    ax1.set_ylabel("WM - GM (a.u.)")
    ax2 = ax1.twinx()
    ax2.plot(cc["angles"], cc["rel"], color="#9467bd", ls="--", label="(WM-GM)/(WM+GM)")
    ax2.set_ylabel("Relative contrast", color="#9467bd")
    ax1.set_title(f"Crossover {cc['crossover_deg']:.1f} deg, max difference {cc['optimum_deg']:.1f} deg")
    fig.tight_layout()
    fig.savefig(out / "wm_gm_contrast.png", dpi=150)
    plt.close(fig)
    print(f"\nPlots saved to {out}/")


if __name__ == "__main__":
    main()
