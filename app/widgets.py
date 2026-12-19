"""Reusable pastel widgets: cards, chips, a cross-fading image view,
animated bars, bouncing dots and a fading page stack."""
from __future__ import annotations

import math

import numpy as np
from PyQt6.QtCore import (QEasingCurve, QPoint, QPointF, QPropertyAnimation, QRectF, Qt,
                          QTimer, QVariantAnimation, pyqtSignal)
from PyQt6.QtGui import QColor, QFont, QImage, QPainter, QPainterPath, QPen, QPixmap
from PyQt6.QtWidgets import (QButtonGroup, QFrame, QGraphicsDropShadowEffect,
                             QGraphicsOpacityEffect, QHBoxLayout, QLabel, QPushButton,
                             QSizePolicy, QStackedWidget, QVBoxLayout, QWidget)

from .theme import C


# --------------------------------------------------------------------------- basics
class Card(QFrame):
    """White rounded card with a soft lavender shadow."""

    def __init__(self, parent=None, padding: int = 22):
        super().__init__(parent)
        self.setObjectName("card")
        shadow = QGraphicsDropShadowEffect(self)
        shadow.setBlurRadius(36)
        shadow.setOffset(0, 8)
        shadow.setColor(QColor(83, 74, 183, 34))
        self.setGraphicsEffect(shadow)
        self.body = QVBoxLayout(self)
        self.padding = padding
        self.set_scale(1.0)

    def set_scale(self, scale: float):
        pad = round(self.padding * scale)
        self.body.setContentsMargins(pad, pad, pad, pad)
        self.body.setSpacing(round(12 * scale))


def label(text: str, name: str = "", wrap: bool = False) -> QLabel:
    widget = QLabel(text)
    if name:
        widget.setObjectName(name)
    widget.setWordWrap(wrap)
    return widget


class Chip(QLabel):
    def __init__(self, text: str = "", kind: str = "lav"):
        super().__init__(text)
        self.set_kind(kind)

    def set_kind(self, kind: str):
        self.setProperty("chip", kind)
        self.style().unpolish(self)
        self.style().polish(self)


class PillGroup(QWidget):
    """A row of exclusive pill buttons."""
    changed = pyqtSignal(int)

    def __init__(self, labels: list[str], parent=None):
        super().__init__(parent)
        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(8)
        self.group = QButtonGroup(self)
        for i, text in enumerate(labels):
            button = QPushButton(text)
            button.setObjectName("pill")
            button.setCheckable(True)
            button.setCursor(Qt.CursorShape.PointingHandCursor)
            self.group.addButton(button, i)
            row.addWidget(button)
        row.addStretch(1)
        self.group.idClicked.connect(self.changed.emit)

    def add(self, text: str, live: bool = False) -> int:
        """Append a pill (before the trailing stretch) and return its index."""
        index = len(self.group.buttons())
        button = QPushButton(text)
        button.setObjectName("pill")
        button.setCheckable(True)
        button.setCursor(Qt.CursorShape.PointingHandCursor)
        button.setProperty("live", live)
        self.group.addButton(button, index)
        self.layout().insertWidget(index, button)
        return index

    def set_text(self, index: int, text: str):
        self.group.button(index).setText(text)

    def select(self, index: int):
        self.group.button(index).setChecked(True)


# --------------------------------------------------------------------------- images
def to_qimage(image: np.ndarray, vmax: float | None = None, signed: bool = False) -> QImage:
    """Grey 8-bit QImage from a float array. signed=True shows -image (dark lesions turn bright)."""
    data = -np.asarray(image, float) if signed else np.abs(np.asarray(image, float))
    data = np.clip(data, 0, None)
    top = vmax if vmax else float(np.percentile(data, 99.5)) or 1.0
    grey = np.ascontiguousarray((255 * np.clip(data / top, 0, 1)).astype(np.uint8))
    h, w = grey.shape
    return QImage(grey.data, w, h, w, QImage.Format.Format_Grayscale8).copy()


class ImageView(QWidget):
    """Rounded dark 'scanner screen' that cross-fades between images.

    markers: list of (x_frac, y_frac, radius_frac, text, colour) drawn on top.
    """

    def __init__(self, parent=None, smooth: bool = True, min_size: int = 220, radius: int = 22):
        super().__init__(parent)
        self.smooth = smooth
        self.radius = radius
        self._new: QImage | None = None
        self._old: QImage | None = None
        self._t = 1.0
        self.badge = ""
        self.badge_kind = "lav"
        self.markers: list[tuple] = []
        self.setMinimumSize(min_size, min_size)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self._fade = QVariantAnimation(self, startValue=0.0, endValue=1.0, duration=380)
        self._fade.setEasingCurve(QEasingCurve.Type.OutCubic)
        self._fade.valueChanged.connect(self._step)

    def _step(self, value):
        self._t = float(value)
        self.update()

    def set_image(self, image: QImage, badge: str = "", badge_kind: str = "lav",
                  markers=None, animate: bool = True):
        self._old = self._new if animate else None
        self._new = image
        self.badge, self.badge_kind = badge, badge_kind
        self.markers = markers or []
        if animate and self._old is not None:
            self._fade.stop()
            self._t = 0.0
            self._fade.start()
        else:
            self._t = 1.0
            self.update()

    def heightForWidth(self, width):
        return width

    def hasHeightForWidth(self):
        return True

    def _target(self, image: QImage) -> QRectF:
        side = min(self.width(), self.height())
        aspect = image.width() / image.height()
        w, h = (side, side / aspect) if aspect >= 1 else (side * aspect, side)
        return QRectF((self.width() - w) / 2, (self.height() - h) / 2, w, h)

    def paintEvent(self, _):
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform, self.smooth)
        side = min(self.width(), self.height())
        frame = QRectF((self.width() - side) / 2, (self.height() - side) / 2, side, side)
        clip = QPainterPath()
        clip.addRoundedRect(frame, self.radius, self.radius)
        p.fillPath(clip, QColor(C["screen"]))
        p.setClipPath(clip)
        if self._old is not None and self._t < 1:
            p.setOpacity(1 - self._t)
            p.drawImage(self._target(self._old), self._old)
        if self._new is not None:
            p.setOpacity(self._t)
            target = self._target(self._new)
            p.drawImage(target, self._new)
            p.setOpacity(1.0)
            self._draw_markers(p, target)
        p.setClipping(False)
        p.setOpacity(1.0)
        if self.badge:
            self._draw_badge(p, frame)

    def _draw_markers(self, p: QPainter, target: QRectF):
        font = QFont(self.font())
        font.setBold(True)
        font.setPixelSize(max(11, int(target.width() * 0.045)))
        p.setFont(font)
        for x, y, r, text, colour in self.markers:
            centre = QPointF(target.left() + x * target.width(), target.top() + y * target.height())
            radius = max(6.0, r * target.width())
            p.setPen(QPen(QColor(colour), 2.5))
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.drawEllipse(centre, radius, radius)
            if text:
                p.setPen(QColor(colour))
                p.drawText(QPointF(centre.x() + radius + 4, centre.y() - radius), text)

    def _draw_badge(self, p: QPainter, frame: QRectF):
        bg, fg = {"lav": (C["lav50"], C["lav600"]), "coral": (C["coral200"], "#FFFFFF"),
                  "mint": (C["mint50"], C["mint800"])}[self.badge_kind]
        font = QFont(self.font())
        font.setBold(True)
        font.setPixelSize(max(12, int(frame.width() * 0.045)))
        p.setFont(font)
        metrics = p.fontMetrics()
        w = metrics.horizontalAdvance(self.badge) + 24
        h = metrics.height() + 10
        rect = QRectF(frame.left() + 12, frame.top() + 12, w, h)
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QColor(bg))
        p.drawRoundedRect(rect, h / 2, h / 2)
        p.setPen(QColor(fg))
        p.drawText(rect, Qt.AlignmentFlag.AlignCenter, self.badge)


# --------------------------------------------------------------------------- bars
class BarChart(QWidget):
    """Animated rounded bars with percentage labels (values 0..1)."""

    def __init__(self, labels: list[str], colours: list[str], parent=None):
        super().__init__(parent)
        self.labels, self.colours = labels, colours
        self.values = [0.0] * len(labels)
        self._shown = [0.0] * len(labels)
        self._start = [0.0] * len(labels)
        self.setMinimumHeight(150)
        self._anim = QVariantAnimation(self, startValue=0.0, endValue=1.0, duration=650)
        self._anim.setEasingCurve(QEasingCurve.Type.OutBack)
        self._anim.valueChanged.connect(self._step)

    def set_values(self, values: list[float]):
        self._start = list(self._shown)
        self.values = list(values)
        self._anim.stop()
        self._anim.start()

    def _step(self, t):
        t = float(t)
        self._shown = [a + (b - a) * t for a, b in zip(self._start, self.values)]
        self.update()

    def paintEvent(self, _):
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        font = QFont(self.font())
        font.setBold(True)
        label_px = max(12, int(self.height() * 0.06))
        font.setPixelSize(label_px)
        p.setFont(font)
        top, bottom = label_px * 2.4, label_px * 2.2
        plot_h = self.height() - top - bottom
        n = len(self.labels)
        slot = self.width() / n
        bar_w = min(slot * 0.5, 110)
        guide_y = top
        p.setPen(QPen(QColor(C["lav100"]), 2, Qt.PenStyle.DashLine))
        p.drawLine(QPointF(8, guide_y), QPointF(self.width() - 8, guide_y))
        p.setPen(QColor(C["ink2"]))
        p.drawText(QRectF(0, guide_y - label_px * 1.6, self.width() - 8, label_px * 1.4),
                   Qt.AlignmentFlag.AlignRight, "100% = all of it")
        for i, (name, colour) in enumerate(zip(self.labels, self.colours)):
            shown = max(0.0, self._shown[i])
            x = slot * i + (slot - bar_w) / 2
            base = top + plot_h
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(QColor(C["lav50"]))
            p.drawRoundedRect(QRectF(x, top, bar_w, plot_h), 16, 16)
            h = min(shown, 1.05) * plot_h
            if h > 1:
                p.setBrush(QColor(colour))
                p.drawRoundedRect(QRectF(x, base - h, bar_w, h), 16, 16)
            p.setPen(QColor(C["ink"]))
            p.drawText(QRectF(x - 20, base - h - label_px * 1.7, bar_w + 40, label_px * 1.5),
                       Qt.AlignmentFlag.AlignCenter, f"{round(100 * shown)}%")
            p.setPen(QColor(C["ink2"]))
            p.drawText(QRectF(x - 30, base + 6, bar_w + 60, label_px * 1.6),
                       Qt.AlignmentFlag.AlignCenter, name)


# --------------------------------------------------------------------------- busy dots
class Dots(QWidget):
    """Three bouncing dots, shown while the simulation runs."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setFixedSize(56, 24)
        self._phase = 0.0
        self._timer = QTimer(self, interval=30)
        self._timer.timeout.connect(self._tick)
        self.hide()

    def start(self):
        self.show()
        self._timer.start()

    def stop(self):
        self._timer.stop()
        self.hide()

    def _tick(self):
        self._phase += 0.18
        self.update()

    def paintEvent(self, _):
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.setPen(Qt.PenStyle.NoPen)
        for i, colour in enumerate((C["coral200"], C["lav400"], C["mint200"])):
            lift = max(0.0, math.sin(self._phase - i * 0.9)) * 7
            p.setBrush(QColor(colour))
            p.drawEllipse(QPointF(10 + i * 18, 15 - lift), 5.5, 5.5)


# --------------------------------------------------------------------------- page stack
class FadeStack(QStackedWidget):
    """Stacked pages that fade and slide in."""

    def show_page(self, index: int, animate: bool = True):
        if index == self.currentIndex() or not animate or not self.isVisible():
            self.setCurrentIndex(index)
            return
        # Snapshot of the old page fades out on top while the new page slides up.
        snapshot = QLabel(self)
        snapshot.setPixmap(self.currentWidget().grab())
        snapshot.setGeometry(self.rect())
        snapshot.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        direction = 1 if index > self.currentIndex() else -1
        self.setCurrentIndex(index)
        page = self.widget(index)
        snapshot.raise_()
        snapshot.show()
        effect = QGraphicsOpacityEffect(snapshot)
        snapshot.setGraphicsEffect(effect)
        fade = QPropertyAnimation(effect, b"opacity", snapshot)
        fade.setDuration(300)
        fade.setStartValue(1.0)
        fade.setEndValue(0.0)
        fade.setEasingCurve(QEasingCurve.Type.OutCubic)
        fade.finished.connect(snapshot.deleteLater)
        end = page.pos()
        slide = QPropertyAnimation(page, b"pos", self)
        slide.setDuration(360)
        slide.setStartValue(end + QPoint(0, 30 * direction))
        slide.setEndValue(end)
        slide.setEasingCurve(QEasingCurve.Type.OutCubic)
        fade.start()
        slide.start()
        self._running = (fade, slide)
