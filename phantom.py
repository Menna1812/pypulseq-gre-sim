"""Build the numerical brain label map and insert the three synthetic lesions."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen
from shutil import copyfileobj

import numpy as np
from scipy.io import loadmat
from scipy.ndimage import binary_fill_holes, distance_transform_edt, map_coordinates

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
    """Build the head phantom: MRzero brain at realistic size, plus skull and scalp.

    1. Segment the MRzero source brain into the `brain_tissues` by nearest T1,
       then use the configured 3 T values (not the source's) for each tissue.
    2. Scale it so its front-to-back (phase-encode, y) length is `brain_length_mm`.
    3. Add a signal-free skull layer and a fat scalp layer outward from the brain.
    """
    settings = cfg["phantom"]
    maps = loadmat(_phantom_file(cfg))["cropped_brain"].transpose(1, 0, 2)
    pd, source_t1 = maps[..., 0], maps[..., 1] * 1e3
    tissues = cfg["tissues"]
    names = list(tissues)
    brain_names = settings["brain_tissues"]
    t1 = np.array([tissues[name]["T1"] for name in brain_names])
    nearest = np.argmin(np.abs(source_t1[..., None] - t1), axis=-1)
    source_labels = np.array([names.index(n) + 1 for n in brain_names], np.uint8)[nearest]
    source_labels[pd <= 0] = 0

    width, spacing = settings["grid_width_mm"], settings["spacing_mm"]
    size = round(width / spacing)
    if not np.isclose(size * spacing, width):
        raise ValueError("Phantom grid width must be an integer multiple of grid spacing")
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

    # Scale: the brain's extent along y (rows) becomes brain_length_mm.
    rows = np.flatnonzero(np.any(source_labels, axis=1))
    native_spacing = settings["brain_length_mm"] / (rows[-1] - rows[0] + 1)
    centre_row = (rows[0] + rows[-1]) / 2
    cols = np.flatnonzero(np.any(source_labels, axis=0))
    centre_col = (cols[0] + cols[-1]) / 2
    axis = coordinates(size, width)
    y = axis / native_spacing + centre_row
    x = axis / native_spacing + centre_col
    iy, ix = np.meshgrid(y, x, indexing="ij")
    labels = map_coordinates(source_labels, [iy, ix], order=0, mode="grid-constant")
    labels = add_head_layers(labels, spacing, cfg)
    return Brain(labels, axis, spacing, tissues)


def add_head_layers(labels: np.ndarray, spacing_mm: float, cfg: dict) -> np.ndarray:
    """Skull (no signal, label 0) then scalp, measured outward from the brain surface."""
    head = cfg["phantom"]["head"]
    brain = binary_fill_holes(labels > 0)
    outside = distance_transform_edt(~brain, sampling=spacing_mm)
    skull, scalp = head["skull_mm"], head["scalp_mm"]
    scalp_label = list(cfg["tissues"]).index(head["scalp_tissue"]) + 1
    out = labels.copy()
    out[(outside > skull) & (outside <= skull + scalp)] = scalp_label
    return out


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
