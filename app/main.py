"""GRE lab: a small desktop app for presenting the spoiled-GRE simulation.

Run from the repository folder:  python -m app
Keys: F11 presenter mode, Esc leave it, Ctrl+1 / Ctrl+2 switch scenarios.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import pyqtgraph as pg
from PyQt6.QtCore import Qt
from PyQt6.QtGui import QFont, QKeySequence, QShortcut
from PyQt6.QtWidgets import (QApplication, QButtonGroup, QFrame, QHBoxLayout, QMainWindow,
                             QPushButton, QVBoxLayout, QWidget)

import analytic as A

from . import theme
from .data import load_scenario1, load_scenario2
from .mascot import Mascot
from .page_scenario1 import Scenario1Page
from .page_scenario2 import Scenario2Page
from .widgets import FadeStack, label

DESIGN_SIZE = (1440, 900)   # the layout is drawn for this size; other screens scale from it


def fit_scale(width: int, height: int, boost: float = 1.0) -> float:
    base = min(width / DESIGN_SIZE[0], height / DESIGN_SIZE[1])
    return max(0.7, min(1.5, base * boost))


class MainWindow(QMainWindow):
    def __init__(self, app: QApplication):
        super().__init__()
        self.app = app
        self.scale = 1.0
        self.setWindowTitle("GRE lab · Team 16")
        screen = app.primaryScreen().availableGeometry()
        self.resize(min(DESIGN_SIZE[0], round(screen.width() * 0.96)),
                    min(DESIGN_SIZE[1], round(screen.height() * 0.94)))
        self.setMinimumSize(960, 620)
        self.window_scale = fit_scale(self.width(), self.height())

        cfg = A.load_config(ROOT / "config.yaml")
        self.page1 = Scenario1Page(load_scenario1(cfg))
        self.page2 = Scenario2Page(load_scenario2(), cfg)

        root = QWidget()
        root.setObjectName("root")
        self.setCentralWidget(root)
        outer = QHBoxLayout(root)
        self.outer = outer

        # ---------------- sidebar
        self.sidebar = QFrame()
        self.sidebar.setObjectName("sidebar")
        self.sidebar.setFixedWidth(250)
        side = QVBoxLayout(self.sidebar)
        self.side = side
        self.mascot = Mascot()
        side.addWidget(self.mascot, 0, Qt.AlignmentFlag.AlignHCenter)
        side.addWidget(label("GRE lab", "brand"), 0, Qt.AlignmentFlag.AlignHCenter)
        self.speech = label("Hi! I'm Gree. Pick a scenario.", "speech", wrap=True)
        self.speech.setAlignment(Qt.AlignmentFlag.AlignCenter)
        side.addWidget(self.speech)
        side.addSpacing(14)
        self.nav = QButtonGroup(self)
        for i, text in enumerate(("Scenario 1\nFlip angle && contrast", "Scenario 2\nLesions && resolution")):
            button = QPushButton(text)
            button.setObjectName("nav")
            button.setCheckable(True)
            button.setCursor(Qt.CursorShape.PointingHandCursor)
            self.nav.addButton(button, i)
            side.addWidget(button)
        self.nav.button(0).setChecked(True)
        self.nav.idClicked.connect(self.go_to)
        side.addStretch(1)
        self.presenter_button = QPushButton("Presenter mode  (F11)")
        self.presenter_button.setObjectName("soft")
        self.presenter_button.setCheckable(True)
        self.presenter_button.setCursor(Qt.CursorShape.PointingHandCursor)
        self.presenter_button.clicked.connect(self.set_presenter)
        side.addWidget(self.presenter_button)
        side.addSpacing(6)
        side.addWidget(label("Team 16 · Medical Imaging\nSpoiled GRE at 3 T", "footer"),
                       0, Qt.AlignmentFlag.AlignHCenter)
        outer.addWidget(self.sidebar)

        # ---------------- pages
        self.stack = FadeStack()
        self.stack.addWidget(self.page1)
        self.stack.addWidget(self.page2)
        outer.addWidget(self.stack, 1)

        self.page1.scanning.connect(self.mascot.set_scanning)
        self.page1.say.connect(self.speech.setText)
        self.page2.say.connect(self.speech.setText)
        self.page2.scanning.connect(self.mascot.set_scanning)

        self.apply_scale(self.window_scale)
        QShortcut(QKeySequence("F11"), self, activated=lambda: self.set_presenter(not self.isFullScreen()))
        QShortcut(QKeySequence("Escape"), self, activated=lambda: self.set_presenter(False))
        QShortcut(QKeySequence("Ctrl+1"), self, activated=lambda: self.go_to(0))
        QShortcut(QKeySequence("Ctrl+2"), self, activated=lambda: self.go_to(1))

    def go_to(self, index: int):
        self.nav.button(index).setChecked(True)
        self.stack.show_page(index)
        if index == 0:
            self.speech.setText("Slide the flip angle and watch the contrast flip!")
        else:
            self.speech.setText("Pick a protocol. Smaller pixels, sharper lesions.")

    def set_presenter(self, on: bool):
        self.presenter_button.setChecked(on)
        if on and not self.isFullScreen():
            self.showFullScreen()
        elif not on and self.isFullScreen():
            self.showNormal()
        if on:
            screen = self.screen().geometry()
            self.apply_scale(fit_scale(screen.width(), screen.height(), boost=1.15))
        else:
            self.apply_scale(self.window_scale)

    def apply_scale(self, scale: float):
        self.scale = scale
        self.app.setStyleSheet(theme.stylesheet(scale))
        font = self.app.font()
        font.setPixelSize(round(14 * scale))
        self.app.setFont(font)
        self.sidebar.setFixedWidth(round(250 * scale))
        m = round(22 * scale)
        self.outer.setContentsMargins(m, m, round(28 * scale), m)
        self.outer.setSpacing(round(26 * scale))
        self.side.setContentsMargins(round(18 * scale), m, round(18 * scale), round(20 * scale))
        self.side.setSpacing(round(8 * scale))
        self.mascot.set_size(round(116 * scale))
        self.page1.apply_scale(scale)
        self.page2.apply_scale(scale)


def main():
    pg.setConfigOptions(antialias=True)
    app = QApplication(sys.argv)
    app.setApplicationName("GRE lab")
    family = theme.load_font()
    font = QFont(family)
    font.setPixelSize(14)
    app.setFont(font)
    app.setStyleSheet(theme.stylesheet())
    window = MainWindow(app)
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
