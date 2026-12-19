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
