"""Build the numerical brain label map and insert the three synthetic lesions."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen
from shutil import copyfileobj

import copy

import numpy as np
from scipy.io import loadmat
from scipy.io.matlab import MatReadError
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
    kind: str = "mrzero"

    def mask(self, name: str) -> np.ndarray:
        return self.labels == (list(self.tissues).index(name) + 1)

    def phase_support(self) -> tuple[float, float]:
        indices = np.flatnonzero(np.any(self.labels, axis=1))
        return (float(self.axis[indices[0]] - self.spacing_mm / 2),
                float(self.axis[indices[-1]] + self.spacing_mm / 2))


def _phantom_file(cfg: dict) -> Path:
    """Local MRzero file: `phantom.source_file` if set, else downloaded once and cached."""
    if cfg["phantom"].get("source_file"):
        return Path(cfg["phantom"]["source_file"])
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


MAT_CHANNELS = ("PD", "T1", "T2", "B0", "B1")   # MRzero cropped_brain channels (T in s)

# Modified Shepp-Logan head: (intensity, semi-axis x, semi-axis y, centre x, centre y, angle deg)
SHEPP_LOGAN = (
    (1, .69, .92, 0, 0, 0), (-.8, .6624, .874, 0, -.0184, 0),
    (-.2, .11, .31, .22, 0, -18), (-.2, .16, .41, -.22, 0, 18),
    (.1, .21, .25, 0, .35, 0), (.1, .046, .046, 0, .1, 0), (.1, .046, .046, 0, -.1, 0),
    (.1, .046, .023, -.08, -.605, 0), (.1, .023, .023, 0, -.606, 0),
    (.1, .023, .046, .06, -.605, 0),
)


def _read_maps(cfg: dict) -> dict:
    maps = loadmat(_phantom_file(cfg))["cropped_brain"].transpose(1, 0, 2)
    if maps.ndim != 3 or maps.shape[2] != len(MAT_CHANNELS) or not np.isfinite(maps).all():
        raise ValueError("MRzero cropped_brain must hold five finite channels")
    return dict(zip(MAT_CHANNELS, np.moveaxis(maps, 2, 0)))


def _segment(maps: dict, cfg: dict) -> np.ndarray:
    """Label MRzero pixels as WM/GM/CSF by nearest Table 2 T1 (fixed in every mode)."""
    names = list(cfg["tissues"])
    brain_names = cfg["phantom"]["brain_tissues"]
    t1 = np.array([cfg["phantom"].get("segmentation_T1", {}).get(n, cfg["tissues"][n]["T1"])
                   for n in brain_names])
    nearest = np.argmin(np.abs(maps["T1"][..., None] * 1e3 - t1), axis=-1)
    labels = np.array([names.index(n) + 1 for n in brain_names], np.uint8)[nearest]
    labels[maps["PD"] <= 0] = 0
    return labels


def resolve_config(cfg: dict) -> dict:
    """Return the config with the tissue values this phantom mode actually uses.

    `phantom.properties: table2` (default) keeps the configured values.
    `native` replaces WM/GM/CSF with the MRzero file's own values (median PD,
    T1, T2 over each segmented class; T2* from an assumed T2'), as proposal
    section 3.1 asks, so every prediction uses the phantom's own numbers.
    T2' stands for field imperfection, not tissue, so the same assumed T2' also
    sets T2* of the scalp fat and the lesions (their PD, T1, T2 stay configured).
    """
    cfg = copy.deepcopy(cfg)
    settings = cfg["phantom"]
    if settings.get("kind", "mrzero") != "mrzero" or settings.get("properties", "table2") != "native":
        return cfg
    maps = _read_maps(cfg)
    settings["segmentation_T1"] = {n: cfg["tissues"][n]["T1"] for n in settings["brain_tissues"]}
    labels = _segment(maps, cfg)
    names = list(cfg["tissues"])
    t2prime = settings["native_t2prime_ms"]
    for name in settings["brain_tissues"]:
        mask = labels == names.index(name) + 1
        pd = float(np.median(maps["PD"][mask]))
        t1, t2 = (float(np.median(maps[k][mask])) * 1e3 for k in ("T1", "T2"))
        cfg["tissues"][name] = dict(PD=round(pd, 4), T1=round(t1, 1), T2=round(t2, 1),
                                    T2s=round(1 / (1 / t2 + 1 / t2prime), 1))
    for other in [t for n, t in cfg["tissues"].items() if n not in settings["brain_tissues"]]:
        other["T2s"] = round(1 / (1 / other["T2"] + 1 / t2prime), 1)
    cfg["lesions"]["T2s"] = round(1 / (1 / cfg["lesions"]["T2"] + 1 / t2prime), 1)
    return cfg


def load_brain(cfg: dict) -> Brain:
    """Build the head phantom at realistic size, plus skull and scalp.

    `phantom.kind: mrzero` (default) uses MRzero's brain slice, segmented into
    WM/GM/CSF; `shepp_logan` uses the modified Shepp-Logan head. If the MRzero
    file cannot be read and `fallback: shepp_logan` is set, the Shepp-Logan head
    is used instead and the reason is printed. Either is scaled so its
    front-to-back length is `brain_length_mm`, then skull and scalp are added.
    """
    settings = cfg["phantom"]
    kind = settings.get("kind", "mrzero")
    if kind == "mrzero":
        try:
            source_labels = _segment(_read_maps(cfg), cfg)
        except (OSError, KeyError, ValueError, TypeError, MatReadError) as error:
            if settings.get("fallback") != "shepp_logan":
                raise
            print(f"MRzero phantom unusable ({error}); using the Shepp-Logan head instead")
            kind = "shepp_logan"
    if kind == "shepp_logan":
        source_labels = _shepp_logan_labels(cfg)
    elif kind != "mrzero":
        raise ValueError(f"Unknown phantom kind {kind!r}")
    tissues = cfg["tissues"]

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
    return Brain(labels, axis, spacing, tissues, kind=kind)




def _shepp_logan_labels(cfg: dict, size: int = 400) -> np.ndarray:
    """Modified Shepp-Logan head on its own grid, intensity bands mapped to tissues.

    The outer bright ring and the brighter small ellipses become GM, the main
    interior WM, the two dark ellipses CSF. Scaled later like the MRzero brain.
    """
    u = (np.arange(size) - size / 2 + 0.5) / (size / 2)
    x, y = u[None, :], u[:, None]
    intensity = np.zeros((size, size))
    support = None
    for i, (level, a, b, x0, y0, angle) in enumerate(SHEPP_LOGAN):
        c, s = np.cos(np.deg2rad(angle)), np.sin(np.deg2rad(angle))
        xx, yy = (x - x0) * c + (y - y0) * s, -(x - x0) * s + (y - y0) * c
        inside = (xx / a) ** 2 + (yy / b) ** 2 <= 1
        support = inside if i == 0 else support
        intensity[inside] += level
    names = list(cfg["tissues"])
    labels = np.zeros((size, size), np.uint8)
    bands = {"CSF": intensity < 0.15, "WM": (intensity >= 0.15) & (intensity < 0.25),
             "GM": intensity >= 0.25}
    for name, band in bands.items():
        labels[support & band] = names.index(name) + 1
    return labels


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
                 tuple(sorted(lesions, key=lambda lesion: lesion.diameter_mm)), kind=brain.kind)
