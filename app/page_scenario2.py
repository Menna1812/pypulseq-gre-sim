"""Scenario 2: which protocol still shows 1, 2 and 3 mm lesions?"""
from __future__ import annotations

import numpy as np
from PyQt6.QtCore import Qt, pyqtSignal
from PyQt6.QtWidgets import (QComboBox, QHBoxLayout, QPushButton, QSizePolicy, QSpinBox,
                             QVBoxLayout, QWidget)

from .data import Protocol, Scenario2, crop_box, to_screen
from .live_sim import LiveProtocol
from .theme import LESION_COLORS
from .widgets import BarChart, Card, Chip, Dots, ImageView, PillGroup, label, to_qimage


MATRIX_CHOICES = [32, 40, 50, 64, 80, 100, 128, 160, 200, 256]


class Scenario2Page(QWidget):
    say = pyqtSignal(str)
    scanning = pyqtSignal(bool)

    def __init__(self, data: Scenario2, cfg: dict, parent=None):
        super().__init__(parent)
        self.setObjectName("page")
        self.data = data
        self.cfg = cfg
        self.worker = None
        self.live_index = None
        xs = [x for _, x, _ in data.lesions]
        ys = [y for _, _, y in data.lesions]
        cx, cy = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
        half = max(max(xs) - min(xs), max(ys) - min(ys)) / 2 + 12
        self.box = ((cx - half, cx + half), (cy - half, cy + half))
        self.diff_max = 0.9 * max(float(np.max(-p.difference)) for p in data.protocols)

        root = QVBoxLayout(self)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(18)
        self.root_layout = root
        root.addWidget(label("Scenario 2 · Can we still see small lesions?", "h1"))
        root.addWidget(label("Three lesions, 1, 2 and 3 mm wide, hide in deep white matter. "
                             "Pick a protocol and see how much of them survives.", "sub", wrap=True))
        self.pills = PillGroup([p.label for p in data.protocols])
        root.addWidget(self.pills)

        content = QHBoxLayout()
        content.setSpacing(22)
        self.content_layout = content
        root.addLayout(content, 1)

        left_column = QVBoxLayout()
        left_column.setSpacing(18)
        self.left_layout = left_column
        content.addLayout(left_column, 5)
        left = Card()
        left_column.addWidget(left, 1)
        self.full = ImageView(min_size=240)
        left.body.addWidget(self.full, 1)
        chips = QHBoxLayout()
        self.pixel_chip = Chip(kind="lav")
        self.time_chip = Chip(kind="amber")
        self.wrap_chip = Chip(kind="mint")
        for chip in (self.pixel_chip, self.time_chip, self.wrap_chip):
            chips.addWidget(chip)
        chips.addStretch(1)
        left.body.addLayout(chips)

        left_column.addWidget(self._build_live())

        right = QVBoxLayout()
        right.setSpacing(18)
        self.right_layout = right
        content.addLayout(right, 6)

        close = Card()
        right.addWidget(close, 1)
        head = QHBoxLayout()
        head.addWidget(label("Lesion close-up", "h2"))
        head.addStretch(1)
        head.addWidget(label("raw pixels", "hint"))
        close.body.addLayout(head)
        pair = QHBoxLayout()
        pair.setSpacing(16)
        self.crop_views = []
        for caption in ("image", "lesions only"):
            column = QVBoxLayout()
            view = ImageView(smooth=False, min_size=130, radius=16)
            column.addWidget(view, 1)
            column.addWidget(label(caption, "hint"), 0, Qt.AlignmentFlag.AlignHCenter)
            pair.addLayout(column)
            self.crop_views.append(view)
        close.body.addLayout(pair, 1)

        bars = Card()
        right.addWidget(bars, 1)
        bars.body.addWidget(label("How much lesion contrast survives", "h2"))
        sizes = [d for d, _, _ in data.lesions]
        self.bar_chart = BarChart([f"{d:g} mm lesion" for d in sizes], [LESION_COLORS[d] for d in sizes])
        bars.body.addWidget(self.bar_chart, 1)
        note = label("measured ÷ true lesion contrast", "hint")
        note.setToolTip("Measured lesion contrast divided by the true −25% contrast at 45°, "
                        "against the same spot without lesions")
        bars.body.addWidget(note)

        self.pills.changed.connect(self.show_protocol)
        self.pills.select(2)
        self.show_protocol(2, animate=False)

    # ------------------------------------------------------------- live
    def _build_live(self) -> Card:
        card = Card()
        head = QHBoxLayout()
        head.addWidget(label("Try your own protocol, live", "h2"))
        head.addStretch(1)
        self.preview = label("", "hint")
        head.addWidget(self.preview)
        card.body.addLayout(head)
        row = QHBoxLayout()
        row.setSpacing(10)
        # The readout is fixed at 2.56 ms, so the ADC sample time 2.56 ms / N must sit on the
        # scanner's 100 ns raster: only these matrix sizes are allowed.
        self.matrix_box = QComboBox()
        for n in MATRIX_CHOICES:
            self.matrix_box.addItem(f"{n}²", n)
        self.matrix_box.setCurrentIndex(MATRIX_CHOICES.index(160))
        self.matrix_box.setToolTip("Matrix size (only sizes that fit the 2.56 ms readout raster)")
        self.matrix_box.currentIndexChanged.connect(self._update_preview)
        self.fov_spin = QSpinBox()
        self.fov_spin.setRange(160, 320)
        self.fov_spin.setSingleStep(10)
        self.fov_spin.setValue(220)
        self.fov_spin.setSuffix(" mm")
        self.fov_spin.setButtonSymbols(QSpinBox.ButtonSymbols.NoButtons)
        self.fov_spin.setToolTip("Field of view, 160 to 320 mm (type, or use the arrow keys / mouse wheel)")
        self.fov_spin.valueChanged.connect(self._update_preview)
        row.addWidget(self.matrix_box)
        row.addWidget(label("·", "hint"))
        row.addWidget(self.fov_spin)
        self.run_button = QPushButton("Simulate")
        self.run_button.setObjectName("primary")
        self.run_button.setCursor(Qt.CursorShape.PointingHandCursor)
        self.run_button.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        self.run_button.clicked.connect(self._run_live)
        row.addWidget(self.run_button)
        self.dots = Dots()
        row.addWidget(self.dots)
        row.addStretch(1)
        card.body.addLayout(row)
        self.status = label("Allowed sizes fit the 2.56 ms readout. Very fine pixels may be "
                            "beyond the gradients.", "hint", wrap=True)
        card.body.addWidget(self.status)
        self._update_preview()
        return card

    def _update_preview(self):
        n, fov = self.matrix_box.currentData(), self.fov_spin.value()
        tr = float(self.cfg["sequence"]["TR"])
        self.preview.setText(f"pixel {fov / n:.2f} mm · scan {tr * n / 1000:.1f} s")

    def _run_live(self):
        if self.worker is not None:
            return
        n, fov = self.matrix_box.currentData(), self.fov_spin.value()
        self.worker = LiveProtocol(self.cfg, fov, n, self)
        self.worker.stage.connect(lambda text: self.status.setText(text + "…"))
        self.worker.finished_ok.connect(self._live_done)
        self.worker.failed.connect(self._live_failed)
        self.worker.finished.connect(self._worker_gone)
        self.run_button.setEnabled(False)
        self.status.setToolTip("")
        self.dots.start()
        self.scanning.emit(True)
        self.say.emit(f"Scanning {n}² at {fov} mm, twice…")
        self.worker.start()

    def _live_done(self, r: dict):
        protocol = Protocol(
            key="live", label=f"live · {r['matrix']}² · {r['fov_mm']:g} mm",
            fov_mm=r["fov_mm"], matrix=r["matrix"], pixel_mm=r["pixel_mm"], scan_s=r["scan_s"],
            wraps=r["wraps"], image=to_screen(r["image"]), difference=to_screen(r["difference"]),
            recovery=r["recovery"])
        if self.live_index is None:
            self.data.protocols.append(protocol)
            self.live_index = self.pills.add(protocol.label, live=True)
        else:
            self.data.protocols[self.live_index] = protocol
            self.pills.set_text(self.live_index, protocol.label)
        self.show_protocol(self.live_index)
        self.status.setText(f"Done in {r['seconds']:.0f} s · see the coral pill")

    def _live_failed(self, message: str, detail: str):
        self.status.setText(message)
        self.status.setToolTip(detail)
        self.say.emit("Oops, the scanner hiccuped.")

    def _worker_gone(self):
        self.dots.stop()
        self.run_button.setEnabled(True)
        self.scanning.emit(False)
        self.worker = None

    def show_protocol(self, index: int, animate: bool = True):
        p = self.data.protocols[index]
        self.pills.select(index)
        markers_full, markers_crop = [], []
        rows, cols, covered = crop_box(p.matrix, p.fov_mm, *self.box)
        x0, x1, y0, y1 = covered
        for diameter, x, y in self.data.lesions:
            colour = LESION_COLORS[diameter]
            fx = (x + p.fov_mm / 2) / p.fov_mm
            fy = (p.fov_mm / 2 - y) / p.fov_mm
            markers_full.append((fx, fy, (diameter / 2 + 3) / p.fov_mm, "", colour))
            markers_crop.append(((x - x0) / (x1 - x0), (y1 - y) / (y1 - y0),
                                 (diameter / 2 + 1.8) / (x1 - x0), f"{diameter:g}", colour))
        vmax = float(np.percentile(p.image, 99.5))
        live = p.key == "live"
        badge = ("live · " if live else "") + f"{p.matrix}² · FOV {p.fov_mm:g} mm"
        self.full.set_image(to_qimage(p.image, vmax), badge, "coral" if (p.wraps or live) else "lav",
                            markers_full, animate)
        self.crop_views[0].set_image(to_qimage(p.image[rows, cols], vmax), markers=markers_crop,
                                     animate=animate)
        self.crop_views[1].set_image(to_qimage(p.difference[rows, cols], self.diff_max, signed=True),
                                     markers=markers_crop, animate=animate)
        self.pixel_chip.setText(f"pixel {p.pixel_mm:.2f} mm")
        self.time_chip.setText(f"scan {p.scan_s:g} s")
        if p.wraps:
            self.wrap_chip.setText("wraps!")
            self.wrap_chip.setToolTip("FOV is smaller than the 191 mm head, so the scalp folds in")
            self.wrap_chip.set_kind("coral")
        else:
            self.wrap_chip.setText("no wrap")
            self.wrap_chip.setToolTip("")
            self.wrap_chip.set_kind("mint")
        self.bar_chart.set_values([p.recovery[d] for d, _, _ in self.data.lesions])
        best = p.recovery[max(p.recovery)]
        self.say.emit(f"{p.matrix}² keeps {round(100 * best)}% of the 3 mm lesion")

    def apply_scale(self, scale: float):
        self.full.setMinimumSize(round(240 * scale), round(240 * scale))
        for view in self.crop_views:
            view.setMinimumSize(round(130 * scale), round(130 * scale))
        self.bar_chart.setMinimumHeight(round(150 * scale))
        for layout, gap in ((self.root_layout, 14), (self.content_layout, 20), (self.right_layout, 14),
                            (self.left_layout, 14)):
            layout.setSpacing(round(gap * scale))
        for card in self.findChildren(Card):
            card.set_scale(scale)
