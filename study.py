"""Shared acquisition and CSV output for the two GRE studies."""
from __future__ import annotations

import csv

import numpy as np

from recon import reconstruct
from simulate import export_sequence, simulate_brain


def acquire(cfg, brain, angle, fov, matrix):
    path = export_sequence(cfg, angle, fov, matrix, plots=True)
    kspace = simulate_brain(path, brain, fov, matrix, cfg)
    return kspace, np.abs(reconstruct(kspace))


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
