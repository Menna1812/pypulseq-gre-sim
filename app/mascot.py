"""'Gree', a tiny MRI-scanner mascot drawn entirely with QPainter.

Idle: bobs gently and blinks now and then.
Scanning: a coral arc spins around the bore and the eyes look left and right.
Happy: eyes turn into little arcs for a moment.
"""
from __future__ import annotations

import math
import random

from PyQt6.QtCore import QPointF, QRectF, Qt, QTimer
from PyQt6.QtGui import QColor, QPainter, QPainterPath, QPen
from PyQt6.QtWidgets import QSizePolicy, QWidget

from .theme import C


class Mascot(QWidget):
    def __init__(self, parent=None, size: int = 116):
        super().__init__(parent)
        self.set_size(size)
        self.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        self._t = 0.0
        self._blink = 0
        self._happy = 0
        self.scanning = False
        self._timer = QTimer(self, interval=33)
        self._timer.timeout.connect(self._tick)
        self._timer.start()
        self._next_blink = random.uniform(2.5, 5.0)

    def set_size(self, size: int):
        self.setFixedSize(size, size)

    def set_scanning(self, on: bool):
        self.scanning = on
        if not on:
            self._happy = 60

    def _tick(self):
        self._t += 0.033
        self._next_blink -= 0.033
        if self._next_blink <= 0:
            self._blink = 5
            self._next_blink = random.uniform(2.5, 5.5)
        self._blink = max(0, self._blink - 1)
        self._happy = max(0, self._happy - 1)
        self.update()

    def paintEvent(self, _):
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        s = self.width()
        bob = math.sin(self._t * 2.2) * s * 0.018
        p.translate(0, bob)

        # patient table sticking out of the bore
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QColor(C["mint200"]))
        p.drawRoundedRect(QRectF(s * 0.30, s * 0.80, s * 0.40, s * 0.09), s * 0.04, s * 0.04)
        p.setBrush(QColor(C["mint50"]))
        p.drawRoundedRect(QRectF(s * 0.36, s * 0.86, s * 0.28, s * 0.08), s * 0.03, s * 0.03)

        # scanner housing
        house = QRectF(s * 0.08, s * 0.06, s * 0.84, s * 0.78)
        p.setBrush(QColor(C["lav200"]))
        p.drawRoundedRect(house, s * 0.26, s * 0.26)
        p.setBrush(QColor(C["lav100"]))
        p.drawRoundedRect(house.adjusted(s * 0.03, s * 0.03, -s * 0.03, -s * 0.06), s * 0.23, s * 0.23)

        # bore
        centre = QPointF(s * 0.5, s * 0.44)
        r = s * 0.27
        pulse = 0.5 + 0.5 * math.sin(self._t * 6) if self.scanning else 0.0
        bore = QColor(C["cream"]) if not self.scanning else _mix(C["cream"], C["mint50"], pulse)
        p.setBrush(bore)
        p.setPen(QPen(QColor(C["lav400"]), s * 0.035))
        p.drawEllipse(centre, r, r)

        if self.scanning:
            pen = QPen(QColor(C["coral200"]), s * 0.05)
            pen.setCapStyle(Qt.PenCapStyle.RoundCap)
            p.setPen(pen)
            box = QRectF(centre.x() - r, centre.y() - r, 2 * r, 2 * r)
            start = int(-self._t * 360 * 1.4) % 360
            p.drawArc(box, start * 16, 100 * 16)

        # face
        look = math.sin(self._t * 3.0) * s * 0.03 if self.scanning else 0.0
        eye_y = centre.y() - s * 0.02
        for dx in (-0.085, 0.085):
            ex = centre.x() + dx * s + look
            if self._happy:
                pen = QPen(QColor(C["ink"]), s * 0.025)
                pen.setCapStyle(Qt.PenCapStyle.RoundCap)
                p.setPen(pen)
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.drawArc(QRectF(ex - s * 0.04, eye_y - s * 0.02, s * 0.08, s * 0.07), 0, 180 * 16)
            elif self._blink:
                pen = QPen(QColor(C["ink"]), s * 0.022)
                pen.setCapStyle(Qt.PenCapStyle.RoundCap)
                p.setPen(pen)
                p.drawLine(QPointF(ex - s * 0.035, eye_y), QPointF(ex + s * 0.035, eye_y))
            else:
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(QColor(C["ink"]))
                p.drawEllipse(QPointF(ex, eye_y), s * 0.037, s * 0.045)
                p.setBrush(QColor("white"))
                p.drawEllipse(QPointF(ex + s * 0.012, eye_y - s * 0.017), s * 0.012, s * 0.012)
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QColor(C["pink100"]))
        for dx in (-0.15, 0.15):
            p.drawEllipse(QPointF(centre.x() + dx * s, centre.y() + s * 0.06), s * 0.035, s * 0.022)
        mouth = QPainterPath()
        mouth.moveTo(centre.x() - s * 0.035, centre.y() + s * 0.06)
        mouth.quadTo(centre.x(), centre.y() + s * (0.11 if self._happy else 0.095),
                     centre.x() + s * 0.035, centre.y() + s * 0.06)
        pen = QPen(QColor(C["ink"]), s * 0.02)
        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        p.setPen(pen)
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.drawPath(mouth)

        # two status lights on the housing
        p.setPen(Qt.PenStyle.NoPen)
        on = self.scanning and int(self._t * 4) % 2 == 0
        p.setBrush(QColor(C["coral200"] if on else C["lav50"]))
        p.drawEllipse(QPointF(s * 0.2, s * 0.17), s * 0.025, s * 0.025)
        p.setBrush(QColor(C["mint200"]))
        p.drawEllipse(QPointF(s * 0.8, s * 0.17), s * 0.025, s * 0.025)


def _mix(a: str, b: str, t: float) -> QColor:
    ca, cb = QColor(a), QColor(b)
    return QColor(round(ca.red() + (cb.red() - ca.red()) * t),
                  round(ca.green() + (cb.green() - ca.green()) * t),
                  round(ca.blue() + (cb.blue() - ca.blue()) * t))
