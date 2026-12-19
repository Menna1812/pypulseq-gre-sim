"""Load the saved simulation results that the app shows.

Images are stored with row 0 at the bottom (matplotlib origin="lower"),
so they are flipped once here so that row 0 is the top of the screen.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

import analytic as A
from recon import coordinates

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
TISSUES = ("WM", "GM", "CSF", "fat")


def _rows(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file))


def to_screen(image: np.ndarray) -> np.ndarray:
    """Flip a stored image (row 0 = bottom) to screen order (row 0 = top)."""
    return np.flipud(np.asarray(image))


@dataclass
class Scenario1:
    cfg: dict
    angles: list[float]
    images: list[np.ndarray]            # screen order
    roi: dict[str, np.ndarray]          # boolean tissue masks, stored order
    simulated: dict[str, np.ndarray]    # ROI means per tissue at each angle
    difference: np.ndarray              # simulated WM - GM per angle
    curve_angles: np.ndarray = field(default_factory=lambda: np.linspace(1, 90, 357))
    curves: dict[str, np.ndarray] = field(default_factory=dict)
    contrast_curve: np.ndarray | None = None
    ernst: dict[str, float] = field(default_factory=dict)
    crossover: float = 0.0

    @property
    def TR(self) -> float:
        return float(self.cfg["sequence"]["TR"])

    @property
    def TE(self) -> float:
        return float(self.cfg["sequence"]["TE"])

    def theory(self, tissue: str, angle: float) -> float:
        return float(A.tissue_signal(self.cfg["tissues"][tissue], angle, self.TR, self.TE))

    def roi_means(self, stored_image: np.ndarray) -> dict[str, float]:
        """ROI means of a new image in stored order, same ROIs as the study."""
        return {t: float(np.mean(np.abs(stored_image)[mask])) for t, mask in self.roi.items()}


def load_scenario1(cfg: dict) -> Scenario1:
    store = np.load(RESULTS / "scenario1" / "images.npz")
    angles = [float(a) for a in store["angles_deg"]]
    threshold = cfg["phantom"]["roi_min_fraction"]
    roi = {t: store[t] >= threshold for t in TISSUES}
    rows = _rows(RESULTS / "scenario1" / "signals.csv")
    simulated = {t: np.array([float(r["simulated"]) for r in rows if r["tissue"] == t]) for t in TISSUES}
    contrast = _rows(RESULTS / "scenario1" / "contrast.csv")
    data = Scenario1(
        cfg=cfg,
        angles=angles,
        images=[to_screen(img) for img in store["magnitude"]],
        roi=roi,
        simulated=simulated,
        difference=np.array([float(r["difference"]) for r in contrast]),
    )
    TR, TE = data.TR, data.TE
    data.curves = {t: A.tissue_signal(cfg["tissues"][t], data.curve_angles, TR, TE) for t in TISSUES}
    data.contrast_curve = data.curves["WM"] - data.curves["GM"]
    data.ernst = {t: float(A.ernst_angle(cfg["tissues"][t]["T1"], TR)) for t in TISSUES}
    sign = np.sign(data.contrast_curve)
    first = int(np.argmax(sign > 0))
    data.crossover = float(data.curve_angles[first])
    return data


@dataclass
class Protocol:
    key: str
    label: str
    fov_mm: float
    matrix: int
    pixel_mm: float
    scan_s: float
    wraps: bool
    image: np.ndarray        # screen order
    difference: np.ndarray   # screen order, lesion image minus healthy image
    recovery: dict[float, float]


@dataclass
class Scenario2:
    protocols: list[Protocol]
    lesions: list[tuple[float, float, float]]   # (diameter mm, x mm, y mm)


def load_scenario2() -> Scenario2:
    folder = RESULTS / "scenario2"
    rows = _rows(folder / "lesion_recovery.csv")
    order = [(240.0, 64), (240.0, 128), (240.0, 256), (180.0, 128), (300.0, 128)]
    protocols, lesions = [], []
    for fov, matrix in order:
        mine = [r for r in rows if float(r["fov_mm"]) == fov and int(r["matrix"]) == matrix]
        store = np.load(folder / f"gre_fa45_fov{fov:g}_N{matrix}.npz")
        first = mine[0]
        protocols.append(Protocol(
            key=f"{fov:g}-{matrix}",
            label=f"{matrix}² · {fov:g} mm",
            fov_mm=fov,
            matrix=matrix,
            pixel_mm=float(first["pixel_mm"]),
            scan_s=float(first["scan_s"]),
            wraps=first["phase_wrap"] == "True",
            image=to_screen(store["magnitude"]),
            difference=to_screen(store["difference"]),
            recovery={float(r["lesion_mm"]): float(r["paired_contrast_recovery"]) for r in mine},
        ))
        if not lesions:
            lesions = [(float(r["lesion_mm"]), float(r["x_mm"]), float(r["y_mm"])) for r in mine]
    return Scenario2(protocols, lesions)


def crop_box(matrix: int, fov_mm: float, x_range: tuple[float, float], y_range: tuple[float, float]):
    """Pixel slices (screen order) covering a physical box, plus the box actually covered."""
    axis = coordinates(matrix, fov_mm)
    cols = np.where((axis >= x_range[0]) & (axis <= x_range[1]))[0]
    rows_stored = np.where((axis >= y_range[0]) & (axis <= y_range[1]))[0]
    rows_screen = matrix - 1 - rows_stored[::-1]
    half = fov_mm / matrix / 2
    covered = (axis[cols[0]] - half, axis[cols[-1]] + half,
               axis[rows_stored[0]] - half, axis[rows_stored[-1]] + half)
    return slice(rows_screen[0], rows_screen[-1] + 1), slice(cols[0], cols[-1] + 1), covered
