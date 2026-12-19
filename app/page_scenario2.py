"""Scenario 2: which protocol still shows 1, 2 and 3 mm lesions?"""
from __future__ import annotations

import numpy as np
from PyQt6.QtCore import Qt, pyqtSignal
from PyQt6.QtWidgets import QHBoxLayout, QVBoxLayout, QWidget

from .data import Scenario2, crop_box
from .theme import LESION_COLORS
from .widgets import BarChart, Card, Chip, ImageView, PillGroup, label, to_qimage


class Scenario2Page(QWidget):
    say = pyqtSignal(str)

    def __init__(self, data: Scenario2, parent=None):
        super().__init__(parent)
        self.setObjectName("page")
        self.data = data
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

        left = Card()
        content.addWidget(left, 5)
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
        badge = f"{p.matrix}² · FOV {p.fov_mm:g} mm"
        self.full.set_image(to_qimage(p.image, vmax), badge, "coral" if p.wraps else "lav",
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
        for layout, gap in ((self.root_layout, 14), (self.content_layout, 20), (self.right_layout, 14)):
            layout.setSpacing(round(gap * scale))
        for card in self.findChildren(Card):
            card.set_scale(scale)
