# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Plot cards for the Analysis tab, the detail view, and a reflowing grid."""
import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
from matplotlib.widgets import SpanSelector
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (QCheckBox, QDialog, QFileDialog, QFrame, QGridLayout, QHBoxLayout, QLabel,
                               QPushButton, QSizePolicy, QVBoxLayout, QWidget)

from . import plotting

CARD_STYLE = 'QFrame#card { background: palette(base); border: 1px solid palette(mid); border-radius: 8px; }'
CHIP = 'font-family: "{mono}"; padding: 2px 8px; border-radius: 4px; background: #FDF0E7; color: #8A3A08;'


def mono_family():
    """The system's fixed-width font family (e.g. Menlo on macOS, DejaVu Sans Mono on Linux). Naming it
    directly avoids Qt's alias lookup for the generic family 'monospace' (slow, with a warning on macOS).
    Needs a running QApplication."""
    from PySide6.QtGui import QFontDatabase
    return QFontDatabase.systemFont(QFontDatabase.FixedFont).family()


class PlotCard(QFrame):
    """Small plot with title and value; click opens the detail view."""
    clicked = Signal(str)

    def __init__(self, key, title, parent=None):
        super().__init__(parent)
        self.key = key
        self.setObjectName('card')
        self.setStyleSheet(CARD_STYLE)
        lay = QVBoxLayout(self)
        top = QHBoxLayout()
        self.title = QLabel(f'<b>{title}</b>')
        self.value = QLabel('')
        self.value.setStyleSheet(CHIP.format(mono=mono_family()))
        top.addWidget(self.title); top.addStretch(1); top.addWidget(self.value)
        lay.addLayout(top)
        self.fig = Figure(figsize=(4.2, 2.6), dpi=100, layout='constrained')
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.canvas.setMinimumHeight(220)
        self.canvas.setMinimumWidth(200)
        self.canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.canvas.setCursor(Qt.PointingHandCursor)
        self.canvas.mpl_connect('button_press_event', lambda e: self.clicked.emit(self.key))
        lay.addWidget(self.canvas)
        self.setToolTip('Click for the detail view')

    def draw(self, S, T, window=None):
        spec = next(p for p in plotting.PLOTS if p[0] == self.key)
        self.fig.clear()
        ax = self.fig.add_subplot(111)
        ok = True
        try:
            spec[2](ax, S, T, window)
        except KeyError:
            ok = False
            ax.text(0.5, 0.5, 'not measured', ha='center', va='center', transform=ax.transAxes, color='gray')
        ax.tick_params(labelsize=8); ax.xaxis.label.set_size(9); ax.yaxis.label.set_size(9)
        self.value.setText(spec[3](S) if ok else '')
        self.canvas.draw_idle()


class FlowGrid(QWidget):
    """Grid of cards whose column count follows the width (min card width)."""

    def __init__(self, min_width=400, parent=None):
        super().__init__(parent)
        self.min_width = min_width
        self.grid = QGridLayout(self)
        self.grid.setSpacing(12)
        self.grid.setContentsMargins(0, 0, 0, 0)
        self.items = []
        self.cols = 0

    def add(self, w):
        self.items.append(w)
        self._layout(force=True)

    def _layout(self, force=False):
        cols = max(1, self.width() // self.min_width) if self.width() > 0 else 3
        if cols == self.cols and not force:
            return
        self.cols = cols
        for w in self.items:
            self.grid.removeWidget(w)
        for i, w in enumerate(self.items):
            self.grid.addWidget(w, i // cols, i % cols)
        for c in range(6):
            self.grid.setColumnStretch(c, 1 if c < cols else 0)

    def resizeEvent(self, e):
        super().resizeEvent(e)
        self._layout()


class PlotDetail(QDialog):
    """Large plot: matplotlib toolbar (zoom, pan, save), log/linear axes, cursor readout,
    and for mass-radius and S(q) a fit window to drag (refits the slope live)."""
    window_changed = Signal(str, float, float)

    def __init__(self, key, S, T, window=None, parent=None):
        super().__init__(parent)
        self.key, self.S, self.T = key, S, T
        self.spec = next(p for p in plotting.PLOTS if p[0] == key)
        self.window = window
        self.setWindowTitle(self.spec[1])
        self.resize(900, 640)
        lay = QVBoxLayout(self)
        self.fig = Figure(figsize=(8, 5.5), dpi=100, layout='constrained')
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        lay.addWidget(NavigationToolbar2QT(self.canvas, self))
        lay.addWidget(self.canvas, 1)
        row = QHBoxLayout()
        self.logx = QCheckBox('log x'); self.logy = QCheckBox('log y')
        self.logx.setChecked(key != 'coordination'); self.logy.setChecked(key != 'coordination')
        self.logx.toggled.connect(self._axes); self.logy.toggled.connect(self._axes)
        self.info = QLabel('')
        row.addWidget(self.logx); row.addWidget(self.logy); row.addSpacing(16); row.addWidget(self.info, 1)
        if self.spec[5]:
            hint = QLabel('Drag in the plot to set the fit window')
            hint.setStyleSheet('color: gray')
            row.addWidget(hint)
            use = QPushButton('Use this window')
            use.clicked.connect(self._use)
            row.addWidget(use)
        exp = QPushButton('Export data (CSV)…')
        exp.clicked.connect(self._export)
        exp.setEnabled(bool(self.spec[4]) and self.spec[4] in T)
        row.addWidget(exp)
        lay.addLayout(row)
        self.ax = self.fig.add_subplot(111)
        self._draw()
        self.canvas.mpl_connect('motion_notify_event', self._move)
        if self.spec[5]:
            self.span = SpanSelector(self.ax, self._span, 'horizontal', useblit=True, interactive=True,
                                     props=dict(alpha=0.15, facecolor='#C2560E'))

    def _draw(self):
        self.ax.clear()
        out = self.spec[2](self.ax, self.S, self.T, self.window)
        if self.spec[5] and out is not None and np.isfinite(out):
            self.info.setText(f'fit slope {out:.4f}' + (f'   window {self.window[0]:.4g} … {self.window[1]:.4g}' if self.window else ''))
        self._axes(redraw=False)
        self.canvas.draw_idle()

    def _axes(self, *_, redraw=True):
        self.ax.set_xscale('log' if self.logx.isChecked() else 'linear')
        self.ax.set_yscale('log' if self.logy.isChecked() else 'linear')
        if redraw:
            self.canvas.draw_idle()

    def _span(self, lo, hi):
        if hi > lo > 0:
            self.window = (lo, hi)
            self._draw()

    def _use(self):
        if self.window:
            self.window_changed.emit(self.key, *self.window)

    def _move(self, e):
        if e.inaxes and not self.info.text().startswith('fit'):
            self.info.setText(f'x = {e.xdata:.4g}   y = {e.ydata:.4g}')

    def _export(self):
        tkey = self.spec[4]
        path, _ = QFileDialog.getSaveFileName(self, 'Export data', f'{tkey}.csv', 'CSV (*.csv)')
        if path:
            a = self.T[tkey]
            if tkey == 'coordination':
                a = np.column_stack([np.arange(len(a)), a])
            np.savetxt(path, a, delimiter=',', fmt='%.8g')
