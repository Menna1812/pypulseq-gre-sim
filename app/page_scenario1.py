"""Scenario 1: how the flip angle sets grey/white-matter contrast."""
from __future__ import annotations

import numpy as np
import pyqtgraph as pg
from PyQt6.QtCore import QEasingCurve, QSize, Qt, QVariantAnimation, pyqtSignal
from PyQt6.QtGui import QFont, QIcon, QPixmap
from PyQt6.QtWidgets import (QButtonGroup, QHBoxLayout, QLabel, QPushButton, QSizePolicy, QSlider, QSpinBox,
                             QStackedWidget, QToolButton, QVBoxLayout, QWidget)

from .data import Scenario1
from .live_sim import LiveSimulation
from .theme import C, TISSUE_COLORS, TISSUE_NAMES
from .widgets import Card, Chip, Dots, ImageView, PillGroup, label, to_qimage


def _plot(title_x: str, title_y: str) -> pg.PlotWidget:
    plot = pg.PlotWidget(background="w")
    item = plot.getPlotItem()
    item.hideButtons()
    item.setMenuEnabled(False)
    plot.setMouseEnabled(False, False)
    item.showGrid(x=True, y=True, alpha=0.12)
    for side in ("left", "bottom"):
        axis = item.getAxis(side)
        axis.setPen(pg.mkPen(C["lav200"], width=1.5))
        axis.setTextPen(pg.mkPen(C["ink2"]))
        axis.enableAutoSIPrefix(False)
    item.setLabel("bottom", title_x, color=C["ink2"])
    item.setLabel("left", title_y, color=C["ink2"])
    item.setXRange(0, 92, padding=0)
    plot.setMinimumHeight(140)
    return plot


class Scenario1Page(QWidget):
    scanning = pyqtSignal(bool)
    say = pyqtSignal(str)

    def __init__(self, data: Scenario1, parent=None):
        super().__init__(parent)
        self.setObjectName("page")
        self.data = data
        self.index = data.angles.index(45.0)
        self.marker_angle = data.angles[self.index]
        self.live = None
        self.worker = None

        root = QVBoxLayout(self)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(18)
        self.root_layout = root
        root.addWidget(label("Scenario 1 · Flip angle and contrast", "h1"))
        root.addWidget(label("Slide the flip angle and watch grey and white matter swap places. "
                             "Every image is a real PyPulseq + MRzero simulation.", "sub", wrap=True))

        content = QHBoxLayout()
        content.setSpacing(22)
        self.content_layout = content
        root.addLayout(content, 1)

        # ---------------- left: the brain
        left = Card()
        content.addWidget(left, 5)
        self.view = ImageView(min_size=220)
        left.body.addWidget(self.view, 1)
        thumbs = QHBoxLayout()
        thumbs.setSpacing(4)
        self.thumb_group = QButtonGroup(self)
        self.thumbs = []
        for i, (angle, image) in enumerate(zip(data.angles, data.images)):
            button = QToolButton()
            button.setObjectName("thumb")
            button.setCheckable(True)
            button.setCursor(Qt.CursorShape.PointingHandCursor)
            button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextUnderIcon)
            button.setIcon(QIcon(QPixmap.fromImage(to_qimage(image))))
            button.setText(f"{angle:g}°")
            self.thumb_group.addButton(button, i)
            self.thumbs.append(button)
            thumbs.addWidget(button)
        self.thumb_group.idClicked.connect(self._set_index)
        left.body.addLayout(thumbs)

        # ---------------- right column
        right = QVBoxLayout()
        right.setSpacing(18)
        self.right_layout = right
        content.addLayout(right, 6)

        controls = Card()
        right.addWidget(controls)
        top = QHBoxLayout()
        self.angle_label = label("45°", "big")
        top.addWidget(self.angle_label)
        top.addSpacing(10)
        self.weight_chip = Chip()
        top.addWidget(self.weight_chip, 0, Qt.AlignmentFlag.AlignVCenter)
        top.addStretch(1)
        controls.body.addLayout(top)
        slider_row = QHBoxLayout()
        slider_row.addWidget(label(f"{data.angles[0]:g}°", "tick"))
        self.slider = QSlider(Qt.Orientation.Horizontal)
        self.slider.setRange(0, len(data.angles) - 1)
        self.slider.setPageStep(1)
        self.slider.setCursor(Qt.CursorShape.PointingHandCursor)
        self.slider.valueChanged.connect(self._set_index)
        slider_row.addWidget(self.slider, 1)
        slider_row.addWidget(label(f"{data.angles[-1]:g}°", "tick"))
        controls.body.addLayout(slider_row)
        chips = QHBoxLayout()
        self.contrast_chip = Chip(kind="lav")
        e = data.ernst
        self.ernst_chip = Chip(f"Ernst · WM {e['WM']:.1f}° · GM {e['GM']:.1f}°", "amber")
        self.ernst_chip.setToolTip("Flip angle where each tissue is brightest")
        chips.addWidget(self.contrast_chip)
        chips.addWidget(self.ernst_chip)
        chips.addStretch(1)
        controls.body.addLayout(chips)

        plots = Card()
        right.addWidget(plots, 1)
        head = QHBoxLayout()
        self.plot_title = label("Signal vs flip angle", "h2")
        head.addWidget(self.plot_title)
        head.addStretch(1)
        self.plot_switch = PillGroup(["Signals", "WM − GM"])
        self.plot_switch.layout().takeAt(self.plot_switch.layout().count() - 1)
        self.plot_switch.select(0)
        head.addWidget(self.plot_switch)
        plots.body.addLayout(head)
        self.plot_stack = QStackedWidget()
        plots.body.addWidget(self.plot_stack, 1)
        self._build_signal_plot()
        self._build_contrast_plot()
        self.plot_switch.changed.connect(self._switch_plot)
        legend = QHBoxLayout()
        for t, colour in TISSUE_COLORS.items():
            dot = QLabel(f'<span style="color:{colour};">●</span> {t}')
            dot.setToolTip(TISSUE_NAMES[t])
            dot.setObjectName("hint")
            legend.addWidget(dot)
        legend.addSpacing(8)
        legend.addWidget(label("line = equation · dot = simulated image", "hint"))
        legend.addStretch(1)
        self.legend_row = QWidget()
        self.legend_row.setLayout(legend)
        legend.setContentsMargins(0, 0, 0, 0)
        plots.body.addWidget(self.legend_row)

        live = Card()
        right.addWidget(live)
        live_head = QHBoxLayout()
        live_head.addWidget(label("Try any angle, live", "h2"))
        live_head.addStretch(1)
        live_head.addWidget(label("128² · FOV 240 mm", "hint"))
        live.body.addLayout(live_head)
        row = QHBoxLayout()
        row.setSpacing(12)
        self.spin = QSpinBox()
        self.spin.setRange(1, 90)
        self.spin.setValue(37)
        self.spin.setSuffix("°")
        self.spin.setButtonSymbols(QSpinBox.ButtonSymbols.NoButtons)
        self.spin.setToolTip("Type an angle, or use the arrow keys / mouse wheel")
        row.addWidget(self.spin)
        self.run_button = QPushButton("Simulate")
        self.run_button.setObjectName("primary")
        self.run_button.setCursor(Qt.CursorShape.PointingHandCursor)
        self.run_button.clicked.connect(self._run_live)
        self.run_button.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        row.addWidget(self.run_button)
        self.dots = Dots()
        row.addWidget(self.dots)
        self.status = label("", "hint", wrap=True)
        row.addWidget(self.status, 1)
        live.body.addLayout(row)

        self._marker_anim = QVariantAnimation(self, duration=480)
        self._marker_anim.setEasingCurve(QEasingCurve.Type.OutCubic)
        self._marker_anim.valueChanged.connect(self._move_marker)

        self.slider.setValue(self.index)
        self._set_index(self.index, animate=False)

    # ------------------------------------------------------------- plots
    def _build_signal_plot(self):
        d = self.data
        self.signal_plot = _plot("flip angle (°)", "signal (a.u.)")
        item = self.signal_plot.getPlotItem()
        self.curve_items = []
        for t, colour in TISSUE_COLORS.items():
            self.curve_items.append(item.plot(d.curve_angles, d.curves[t], pen=pg.mkPen(colour, width=3)))
            item.plot(d.angles, d.simulated[t], pen=None, symbol="o", symbolSize=10,
                      symbolBrush=colour, symbolPen=pg.mkPen("w", width=1.5))
        self.signal_line = pg.InfiniteLine(angle=90, pen=pg.mkPen(C["coral200"], width=2,
                                                                  style=Qt.PenStyle.DashLine))
        item.addItem(self.signal_line)
        self.dot_brushes = [pg.mkBrush(c) for c in TISSUE_COLORS.values()]
        self.signal_dots = pg.ScatterPlotItem(size=17, pen=pg.mkPen("w", width=3))
        item.addItem(self.signal_dots)
        self.signal_live = pg.ScatterPlotItem(size=22, symbol="star", pen=pg.mkPen("w", width=1.5),
                                              brush=pg.mkBrush(C["coral200"]))
        item.addItem(self.signal_live)
        self.plot_stack.addWidget(self.signal_plot)

    def _build_contrast_plot(self):
        d = self.data
        self.contrast_plot = _plot("flip angle (°)", "WM − GM signal")
        item = self.contrast_plot.getPlotItem()
        item.addItem(pg.InfiniteLine(pos=0, angle=0, pen=pg.mkPen(C["lav100"], width=2)))
        item.plot(d.curve_angles, d.contrast_curve, pen=pg.mkPen(C["lav600"], width=3),
                  fillLevel=0, brush=pg.mkBrush(C["lav50"]))
        item.plot(d.angles, d.difference, pen=None, symbol="o", symbolSize=11,
                  symbolBrush=C["coral200"], symbolPen=pg.mkPen("w", width=1.5))
        cross = pg.TextItem(f"crossover ≈ {d.crossover:.1f}°", color=C["ink2"], anchor=(0, 1.2))
        cross.setPos(d.crossover + 1, 0)
        item.addItem(cross)
        self.contrast_line = pg.InfiniteLine(angle=90, pen=pg.mkPen(C["coral200"], width=2,
                                                                    style=Qt.PenStyle.DashLine))
        item.addItem(self.contrast_line)
        self.contrast_dot = pg.ScatterPlotItem(size=18, pen=pg.mkPen("w", width=3),
                                               brush=pg.mkBrush(C["lav600"]))
        item.addItem(self.contrast_dot)
        self.contrast_live = pg.ScatterPlotItem(size=22, symbol="star", pen=pg.mkPen("w", width=1.5),
                                                brush=pg.mkBrush(C["coral200"]))
        item.addItem(self.contrast_live)
        self.plot_stack.addWidget(self.contrast_plot)

    def _switch_plot(self, index: int):
        self.plot_stack.setCurrentIndex(index)
        self.plot_title.setText(["Signal vs flip angle", "White minus grey matter"][index])
        self.legend_row.setVisible(index == 0)

    def _move_marker(self, angle):
        angle = float(angle)
        self.marker_angle = angle
        d = self.data
        self.signal_line.setPos(angle)
        self.signal_dots.setData([angle] * 4, [d.theory(t, angle) for t in TISSUE_COLORS],
                                brush=self.dot_brushes)
        self.contrast_line.setPos(angle)
        self.contrast_dot.setData([angle], [d.theory("WM", angle) - d.theory("GM", angle)])

    def _glide_to(self, angle: float, animate: bool = True):
        self._marker_anim.stop()
        if not animate:
            self._move_marker(angle)
            return
        self._marker_anim.setStartValue(float(self.marker_angle))
        self._marker_anim.setEndValue(float(angle))
        self._marker_anim.start()

    # ------------------------------------------------------------- state
    def _describe(self, angle: float, difference: float):
        self.angle_label.setText(f"{angle:g}°")
        cross = self.data.crossover
        if abs(angle - cross) < 3:
            self.weight_chip.setText("Crossover · they look alike")
            self.weight_chip.set_kind("coral")
        elif angle < cross:
            self.weight_chip.setText("PD-weighted · GM brighter")
            self.weight_chip.set_kind("mint")
        else:
            self.weight_chip.setText("T1-weighted · WM brighter")
            self.weight_chip.set_kind("lav")
        self.contrast_chip.setText(f"WM − GM {difference:+.3f}")

    def _set_index(self, index: int, animate: bool = True):
        self.index = int(index)
        d = self.data
        angle = d.angles[self.index]
        if self.slider.value() != self.index:
            self.slider.blockSignals(True)
            self.slider.setValue(self.index)
            self.slider.blockSignals(False)
        self.thumbs[self.index].setChecked(True)
        self.view.set_image(to_qimage(d.images[self.index]), f"simulated · {angle:g}°", animate=animate)
        self._describe(angle, float(d.difference[self.index]))
        self._glide_to(angle, animate)

    # ------------------------------------------------------------- live
    def _run_live(self):
        if self.worker is not None:
            return
        angle = float(self.spin.value())
        self.worker = LiveSimulation(self.data.cfg, angle, self)
        self.worker.stage.connect(self._stage)
        self.worker.finished_ok.connect(self._live_done)
        self.worker.failed.connect(self._live_failed)
        self.worker.finished.connect(self._worker_gone)
        self.run_button.setEnabled(False)
        self.dots.start()
        self.scanning.emit(True)
        self.say.emit(f"Scanning at {angle:g}°…")
        self.worker.start()

    def _stage(self, text: str):
        self.status.setText(text + "…")

    def _live_done(self, angle: float, image, seconds: float):
        d = self.data
        means = d.roi_means(image)
        self.signal_live.setData([angle] * 4, [means[t] for t in TISSUE_COLORS])
        difference = means["WM"] - means["GM"]
        self.contrast_live.setData([angle], [difference])
        self.view.set_image(to_qimage(image[::-1]), f"live · {angle:g}°", "coral")
        self.thumb_group.setExclusive(False)
        self.thumbs[self.index].setChecked(False)
        self.thumb_group.setExclusive(True)
        self._describe(angle, difference)
        self._glide_to(angle)
        self.status.setText(f"Done in {seconds:.0f} s · stars on the plot")
        self.status.setToolTip("The stars are the tissue values measured in this new image")
        self.say.emit(f"Here's your {angle:g}° brain!")

    def _live_failed(self, message: str, detail: str):
        self.status.setText(message)
        self.status.setToolTip(detail)
        self.say.emit("Oops, the scanner hiccuped.")

    def _worker_gone(self):
        self.dots.stop()
        self.run_button.setEnabled(True)
        self.scanning.emit(False)
        self.worker = None

    # ------------------------------------------------------------- presenter mode
    def apply_scale(self, scale: float):
        font = QFont(self.font())
        font.setPixelSize(round(13 * scale))
        for plot in (self.signal_plot, self.contrast_plot):
            item = plot.getPlotItem()
            for side in ("left", "bottom"):
                axis = item.getAxis(side)
                axis.setStyle(tickFont=font)
                axis.label.setFont(font)
        for curve in self.curve_items:
            curve.setPen(pg.mkPen(curve.opts["pen"].color(), width=3 * scale))
        size = round(54 * scale)
        for button in self.thumbs:
            button.setIconSize(QSize(size, size))
        self.view.setMinimumSize(round(220 * scale), round(220 * scale))
        for plot in (self.signal_plot, self.contrast_plot):
            plot.setMinimumHeight(round(140 * scale))
        for layout, gap in ((self.root_layout, 14), (self.content_layout, 20), (self.right_layout, 14)):
            layout.setSpacing(round(gap * scale))
        for card in self.findChildren(Card):
            card.set_scale(scale)
