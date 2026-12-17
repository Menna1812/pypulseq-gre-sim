"""Centered Cartesian reconstruction and physical-coordinate measurements."""
from __future__ import annotations

import numpy as np


def coordinates(size: int, fov_mm: float) -> np.ndarray:
    """Coordinates of image sample centers, with zero at index size // 2."""
    return (np.arange(size) - size // 2) * (fov_mm / size)


def reconstruct(kspace: np.ndarray) -> np.ndarray:
    """Reconstruct k-space in [phase encode, readout] order.

    Simulation k-space already includes the voxel area divided by FOV area.
    The inverse FFT therefore uses an unscaled inverse to preserve signal units.
    """
    return np.fft.fftshift(np.fft.ifft2(np.fft.ifftshift(kspace), norm="forward"))


def tissue_weights(labels: np.ndarray, footprint: np.ndarray, fov_mm: float,
                   matrix: int, shift_x_mm: float = 0.0) -> np.ndarray:
    """Fraction of each image pixel covered by a fine-grid binary mask.

    `shift_x_mm` moves the mask along the readout (x, columns) first: use it for a
    tissue the scanner displaces, such as fat by its chemical shift.
    """
    image_axis = coordinates(matrix, fov_mm)
    pixel_mm = fov_mm / matrix
    spacing = footprint[1] - footprint[0]

    def overlap(offset):
        distance = np.abs(image_axis[:, None] - (footprint[None, :] + offset))
        return np.clip((pixel_mm + spacing) / 2 - distance, 0, min(spacing, pixel_mm))

    return (overlap(0.0) @ labels @ overlap(shift_x_mm).T) / pixel_mm**2


def mean_roi(image: np.ndarray, weights: np.ndarray) -> float:
    """Calculate the weighted mean magnitude over a nonempty ROI."""
    total = np.sum(weights)
    if total <= 0:
        raise ValueError("ROI contains no image pixels")
    return float(np.sum(np.abs(image) * weights) / total)


def image_extent(size: int, fov_mm: float) -> tuple[float, float, float, float]:
    """Bounds for plotting image pixels at their physical coordinates."""
    axis = coordinates(size, fov_mm)
    half_pixel = fov_mm / (2 * size)
    return (axis[0] - half_pixel, axis[-1] + half_pixel,
            axis[0] - half_pixel, axis[-1] + half_pixel)
