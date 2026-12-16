"""Build the numerical brain label map and insert the three synthetic lesions."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen
from shutil import copyfileobj

import numpy as np
from scipy.io import loadmat
from scipy.ndimage import distance_transform_edt, map_coordinates

from recon import coordinates


@dataclass(frozen=True)
class Lesion:
    label: int
    diameter_mm: float
    x_mm: float
    y_mm: float


@dataclass(frozen=True)
class Brain:
    labels: np.ndarray
    axis: np.ndarray
    spacing_mm: float
    tissues: dict
    lesions: tuple[Lesion, ...] = ()

    def mask(self, name: str) -> np.ndarray:
        return self.labels == (list(self.tissues).index(name) + 1)

    def phase_support(self) -> tuple[float, float]:
        indices = np.flatnonzero(np.any(self.labels, axis=1))
        return (float(self.axis[indices[0]] - self.spacing_mm / 2),
                float(self.axis[indices[-1]] + self.spacing_mm / 2))


def _phantom_file(cfg: dict) -> Path:
    source_url = cfg["phantom"]["source_url"]
    path = Path(cfg["output"]["dir"]) / "phantom" / source_url.rsplit("/", 1)[-1]
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(dir=path.parent, delete=False) as temp:
            temporary_path = Path(temp.name)
            try:
                with urlopen(source_url, timeout=30) as source:
                    copyfileobj(source, temp)
            except Exception:
                temp.close()
                temporary_path.unlink()
                raise
        temporary_path.replace(path)
    return path


def load_brain(cfg: dict) -> Brain:
    """Segment the MRzero source by T1, then assign the configured 3 T values."""
    maps = loadmat(_phantom_file(cfg))["cropped_brain"].transpose(1, 0, 2)
    pd, source_t1 = maps[..., 0], maps[..., 1] * 1e3
    tissues = cfg["tissues"]
    t1 = np.array([tissue["T1"] for tissue in tissues.values()])
    source_labels = (np.argmin(np.abs(source_t1[..., None] - t1), axis=-1) + 1).astype(np.uint8)
    source_labels[pd <= 0] = 0

    settings = cfg["phantom"]
    width, spacing = settings["width_mm"], settings["spacing_mm"]
    size = round(width / spacing)
    if not np.isclose(size * spacing, width):
        raise ValueError("Phantom width must be an integer multiple of grid spacing")
    largest_matrix = max(cfg["scenario1"]["matrix"], cfg["scenario2"]["experiment_B"]["matrix"],
                         *cfg["scenario2"]["experiment_A"]["matrices"])
    finest_pixel = min(cfg["scenario1"]["FOV"] / cfg["scenario1"]["matrix"],
                       cfg["scenario2"]["experiment_A"]["FOV"]
                       / max(cfg["scenario2"]["experiment_A"]["matrices"]),
                       min(cfg["scenario2"]["experiment_B"]["FOVs"])
                       / cfg["scenario2"]["experiment_B"]["matrix"])
    if (size <= largest_matrix or spacing >= finest_pixel
            or spacing > min(cfg["lesions"]["diameters_mm"]) / 4):
        raise ValueError("Phantom grid must exceed the acquisition resolution and sample "
                         "the smallest lesion with at least four cells across")
    axis = coordinates(size, width)
    native_spacing = width / max(source_labels.shape)
    y = axis / native_spacing + (source_labels.shape[0] - 1) / 2
    x = axis / native_spacing + (source_labels.shape[1] - 1) / 2
    iy, ix = np.meshgrid(y, x, indexing="ij")
    labels = map_coordinates(source_labels, [iy, ix], order=0, mode="grid-constant")
    return Brain(labels, axis, spacing, tissues)


def insert_lesions(brain: Brain, cfg: dict) -> Brain:
    """Place fixed disks in interior WM, far enough apart for local background ROIs."""
    settings = cfg["lesions"]
    diameters = settings["diameters_mm"]
    distance = distance_transform_edt(brain.mask("WM"), sampling=brain.spacing_mm)
    x, y = brain.axis[None, :], brain.axis[:, None]
    s2 = cfg["scenario2"]
    smallest_fov = min(s2["experiment_A"]["FOV"], *s2["experiment_B"]["FOVs"])
    margin = settings["min_separation_mm"] / 2
    inside = (np.abs(x) < smallest_fov / 2 - margin) & (np.abs(y) < smallest_fov / 2 - margin)
    available = np.where(inside, distance, 0)
    labels = brain.labels.copy()
    lesion_label = len(brain.tissues) + 1
    lesions = []
    for diameter in sorted(diameters, reverse=True):
        row, col = np.unravel_index(np.argmax(available), available.shape)
        if available[row, col] < diameter / 2 + brain.spacing_mm:
            raise ValueError(f"No interior WM location for the {diameter:g} mm lesion")
        cx, cy = brain.axis[col], brain.axis[row]
        radius_squared = (x - cx)**2 + (y - cy)**2
        labels[radius_squared <= (diameter / 2)**2] = lesion_label
        available[radius_squared < settings["min_separation_mm"]**2] = 0
        lesions.append(Lesion(lesion_label, diameter, float(cx), float(cy)))
    tissues = {**brain.tissues, "lesion": settings}
    return Brain(labels, brain.axis, brain.spacing_mm, tissues,
                 tuple(sorted(lesions, key=lambda lesion: lesion.diameter_mm)))
