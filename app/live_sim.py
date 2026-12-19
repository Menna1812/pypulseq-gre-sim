"""Run one real simulation (PyPulseq -> MRzero -> FFT) in a background thread.

The window stays responsive while it runs. Sequence files go to a temporary
folder, so the saved results in results/ are never touched.
"""
from __future__ import annotations

import copy
import tempfile
import time
import traceback

import numpy as np
from PyQt6.QtCore import QThread, pyqtSignal

_BRAIN = None


class LiveSimulation(QThread):
    stage = pyqtSignal(str)
    finished_ok = pyqtSignal(float, object, float)   # angle, image (stored order), seconds
    failed = pyqtSignal(str, str)   # short message, full detail

    def __init__(self, cfg: dict, angle: float, parent=None):
        super().__init__(parent)
        self.cfg = copy.deepcopy(cfg)
        self.angle = float(angle)
        self._tmp = tempfile.TemporaryDirectory(prefix="gre_app_")
        self.cfg["output"]["dir"] = self._tmp.name

    def run(self):
        global _BRAIN
        start = time.perf_counter()
        try:
            self.stage.emit("Waking up the scanner")
            from phantom import load_brain
            from recon import reconstruct
            from simulate import export_sequence, simulate_brain
        except Exception as exc:  # MRzero, torch or PyPulseq missing
            traceback.print_exc()
            self.failed.emit("Needs torch + MRzero: pip install -r requirements.txt",
                             f"{exc.__class__.__name__}: {exc}")
            return
        try:
            s1 = self.cfg["scenario1"]
            fov, matrix = float(s1["FOV"]), int(s1["matrix"])
            if _BRAIN is None:
                self.stage.emit("Loading the brain phantom")
                _BRAIN = load_brain(self.cfg)
            self.stage.emit(f"Building the {self.angle:g}° sequence")
            path = export_sequence(self.cfg, self.angle, fov, matrix, plots=False)
            self.stage.emit("Simulating the spins")
            kspace = simulate_brain(path, _BRAIN, fov, matrix, self.cfg)
            self.stage.emit("Reconstructing the image")
            image = np.abs(reconstruct(kspace))
            self.finished_ok.emit(self.angle, image, time.perf_counter() - start)
        except Exception as exc:
            traceback.print_exc()
            self.failed.emit("The simulation stopped (details in the terminal)",
                             f"{exc.__class__.__name__}: {exc}")
        finally:
            self._tmp.cleanup()


_LESIONED = None


class LiveProtocol(QThread):
    """Scenario 2 live: simulate one protocol with and without lesions and measure them
    with the same function the study used, so the numbers mean the same thing."""
    stage = pyqtSignal(str)
    finished_ok = pyqtSignal(object)    # dict with images, recovery and protocol facts
    failed = pyqtSignal(str, str)

    def __init__(self, cfg: dict, fov_mm: float, matrix: int, parent=None):
        super().__init__(parent)
        self.cfg = copy.deepcopy(cfg)
        self.fov, self.matrix = float(fov_mm), int(matrix)
        self.angle = float(self.cfg["scenario2"]["flip_angle"])
        self._tmp = tempfile.TemporaryDirectory(prefix="gre_app_")
        self.cfg["output"]["dir"] = self._tmp.name

    def run(self):
        global _BRAIN, _LESIONED
        start = time.perf_counter()
        try:
            self.stage.emit("Waking up the scanner")
            import analytic as A
            from phantom import insert_lesions, load_brain
            from recon import reconstruct
            from scenario2 import _measure_lesions
            from simulate import export_sequence, simulate_brain
        except Exception as exc:
            traceback.print_exc()
            self.failed.emit("Needs torch + MRzero: pip install -r requirements.txt",
                             f"{exc.__class__.__name__}: {exc}")
            return
        try:
            cfg, fov, matrix = self.cfg, self.fov, self.matrix
            if _BRAIN is None:
                self.stage.emit("Loading the brain phantom")
                _BRAIN = load_brain(cfg)
            if _LESIONED is None:
                _LESIONED = insert_lesions(_BRAIN, cfg)
            seq = cfg["sequence"]
            true_contrast = A.lesion_contrast(cfg["lesions"], cfg["tissues"]["WM"], self.angle,
                                              seq["TR"], seq["TE"])["contrast"]
            self.stage.emit(f"Building the {matrix}² sequence")
            try:
                path = export_sequence(cfg, self.angle, fov, matrix, plots=False)
            except ValueError as exc:
                if "too large for this gradient" not in str(exc):
                    raise
                self.failed.emit(f"{matrix}² at {fov:g} mm is too fine for our gradients and timing. "
                                 "Try a bigger FOV or a smaller matrix.", str(exc))
                return
            self.stage.emit("Scanning the brain with lesions (1 of 2)")
            image = np.abs(reconstruct(simulate_brain(path, _LESIONED, fov, matrix, cfg)))
            self.stage.emit("Scanning the same brain without lesions (2 of 2)")
            healthy = np.abs(reconstruct(simulate_brain(path, _BRAIN, fov, matrix, cfg)))
            self.stage.emit("Measuring the lesions")
            rows = _measure_lesions(image, healthy, _LESIONED, fov, cfg["phantom"], true_contrast)
            support = _BRAIN.phase_support()
            resolution = A.kspace_params(fov, matrix)
            self.finished_ok.emit(dict(
                fov_mm=fov, matrix=matrix, image=image, difference=image - healthy,
                pixel_mm=resolution["pixel_mm"], scan_s=A.scan_time(seq["TR"], matrix, seq["NEX"]),
                wraps=bool(support[0] < -fov / 2 or support[1] > fov / 2),
                recovery={float(r["lesion_mm"]): float(r["paired_contrast_recovery"]) for r in rows},
                seconds=time.perf_counter() - start))
        except Exception as exc:
            traceback.print_exc()
            self.failed.emit("The simulation stopped (details in the terminal)",
                             f"{exc.__class__.__name__}: {exc}")
        finally:
            self._tmp.cleanup()
