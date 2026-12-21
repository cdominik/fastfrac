# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""FastFrac viewer and interface (PySide6 + PyVista).

  python3 -m fastfrac [RUNDIR ...]

Tabs: Build & view (parameters | 3-D view | measurements, side panels are
drawers), Analysis (all plots, settings, merge rounds), Compare runs (table,
overlaid curves, ensembles). Runs are directories written by bin/fastfrac.
"""
import math
import os
import shutil
import sys
import time

import numpy as np
from PySide6.QtCore import QEvent, QLockFile, QObject, QSettings, Qt, QThread, QTimer, Signal
from PySide6.QtGui import QAction, QFont, QImage, QKeySequence, QPixmap
from PySide6.QtWidgets import (QAbstractItemView, QAbstractSpinBox, QApplication, QButtonGroup, QCheckBox, QComboBox, QDialog,
                               QDialogButtonBox,
                               QDoubleSpinBox, QFileDialog, QFormLayout, QFrame, QGridLayout, QGroupBox,
                               QHBoxLayout, QHeaderView, QLabel, QListWidget, QListWidgetItem, QMainWindow,
                               QLineEdit, QMessageBox, QProgressBar, QPushButton, QRadioButton, QScrollArea,
                               QSizePolicy, QSlider, QSpinBox, QSplitter, QTableWidget, QTableWidgetItem,
                               QTabWidget, QToolButton, QVBoxLayout, QWidget)

from . import measure as M
from . import plotting
from .io import load_run, save_run, write_coords
from .plotcards import mono_family, PlotCard, PlotDetail, FlowGrid, CARD_STYLE
from .runner import BuildJob, find_builder
from .threads import auto_threads, batch_parallel
from .tree import Hierarchy

NO_GL = os.environ.get('FASTFRAC_NO_GL') == '1'


# ====================================================================== helpers
def fnum(v, fmt='{:.4g}'):
    return fmt.format(v) if isinstance(v, (int, float)) and math.isfinite(v) else '–'


def section_title(text):
    l = QLabel(text.upper())
    l.setStyleSheet('font-weight: 600; letter-spacing: 1px; color: palette(dark);')
    return l


def card_frame():
    f = QFrame()
    f.setObjectName('card')
    f.setStyleSheet(CARD_STYLE)
    return f


JKR_TIP = ('JKR equilibrium overlap of an equal pair of unit-radius grains, 0 … 0.2 (keystrokes\n'
           'that would exceed 0.2 are refused). Every contact is constructed at\n'
           'd_eq = r_i + r_j − d₀ (2R)^(1/3) (R the reduced radius) instead of an exact point\n'
           'touch, so a JKR contact law sees a force-free aggregate.\n'
           '0 = point contacts (the default). ~1e-3 for 0.1 µm silicates.')
JKR_BTN_TIP = ('Compute d₀ from the physical unit radius, surface energy, Young’s modulus\n'
               'and Poisson ratio (silicate and water-ice presets).')


class TrimSpin(QDoubleSpinBox):
    """A double spin box for small parameters like the JKR d₀: shows the value
    trimmed (0.004, not 0.004000), and selects its whole content on focus - a
    click into the fixed-decimal display would otherwise drop the cursor among
    the zeros, where typed digits are refused by the decimal validator."""

    def textFromValue(self, v):
        return f'{v:g}'

    def focusInEvent(self, ev):
        super().focusInEvent(ev)
        QTimer.singleShot(0, self.selectAll)


def jkr_field(owner):
    """The JKR d₀ row - label, spin box, calculator button - built to stay on ONE line:
    the label sits inside the row (a spanning form row never wraps), and the spin box
    may shrink below its full digit width. owner gets .jkr, .jkr_btn and .jkr_mat:
    the (gamma, E, nu, a_u) the calculator produced the value from, so the build can
    record the intended physical interpretation (--jkr-material); editing the number
    by hand clears it (the material no longer matches)."""
    owner.jkr = TrimSpin(); owner.jkr.setRange(0.0, 0.2); owner.jkr.setDecimals(6)
    owner.jkr.setSingleStep(0.0005); owner.jkr.setValue(0.0)
    owner.jkr.setMinimumWidth(72)                # allow shrinking (as the drawer's other fields)
    owner.jkr.setToolTip(JKR_TIP)
    owner.jkr_btn = QPushButton('from E, γ')
    owner.jkr_btn.setToolTip(JKR_BTN_TIP)
    owner.jkr_btn.clicked.connect(owner._jkr_calc)
    owner.jkr_mat = None
    owner._jkr_setting = False

    def _hand_edited(*_):
        if not owner._jkr_setting:
            owner.jkr_mat = None
    owner.jkr.valueChanged.connect(_hand_edited)
    lab = QLabel('JKR d₀ (0 = off)')
    lab.setToolTip(JKR_TIP)
    row = QHBoxLayout(); row.setSpacing(5)
    row.addWidget(lab); row.addWidget(owner.jkr, 1); row.addWidget(owner.jkr_btn)
    return row


def jkr_args(owner):
    """The build arguments of the JKR field: the material form when the value came
    from the calculator (the run then records gamma, E, nu and a_u), the bare d0
    otherwise; nothing when off."""
    if owner.jkr.value() <= 0:
        return []
    if owner.jkr_mat:
        g, e, nu, au = owner.jkr_mat
        return [f'--jkr-material={g:g}:{e:g}:{nu:g}:{au:g}']
    return [f'--jkr-d0={owner.jkr.value():g}']


def jkr_calc(owner):
    """Open the material calculator for owner's JKR field (shared by both panels)."""
    dlg = JkrDialog(owner)
    if dlg.exec():
        owner._jkr_setting = True
        owner.jkr.setValue(dlg.d0)
        owner._jkr_setting = False
        owner.jkr_mat = dlg.material()


def compact_form(f):
    """Tight rows for the build drawer's form layouts: with labels wrapped above
    their fields (WrapLongRows) the platform default spacing doubles up and most
    of the drawer height is whitespace."""
    f.setVerticalSpacing(3)
    f.setHorizontalSpacing(6)
    f.setContentsMargins(8, 3, 8, 6)
    return f


class Collapsible(QWidget):
    """A titled section that starts collapsed."""

    def __init__(self, title, content, parent=None):
        super().__init__(parent)
        lay = QVBoxLayout(self); lay.setContentsMargins(0, 0, 0, 0)
        self.btn = QToolButton(text=title, checkable=True, checked=False)
        self.btn.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.btn.setArrowType(Qt.RightArrow)
        self.btn.setStyleSheet('QToolButton { border: none; font-weight: 600; }')
        self.btn.toggled.connect(self._toggle)
        self.content = content
        content.setVisible(False)
        lay.addWidget(self.btn); lay.addWidget(content)

    def _toggle(self, on):
        self.btn.setArrowType(Qt.DownArrow if on else Qt.RightArrow)
        self.content.setVisible(on)


# ====================================================================== state
UNSAVED_MARK = ' · unsaved'
UNSAVED_TIP = '\nNot saved: deleted when the viewer quits (Save run keeps it)'


class RunEntry:
    """A run directory in this session, loaded lazily."""

    def __init__(self, path):
        self.path = os.path.abspath(path)
        self._run = None
        self._hier = None
        self.results = None            # (S, T)
        self.unsaved = False           # built into the session's scratch folder, not yet saved

    @property
    def run(self):
        if self._run is None:
            self._run = load_run(self.path)
            res = M.load_results(os.path.join(self.path, 'measure'))
            if res:
                self.results = res
        return self._run

    @property
    def hier(self):
        if self._hier is None and self.run.tree is not None:
            self._hier = Hierarchy(self.run)
        return self._hier

    def prepare(self, level=0):
        """Everything slow for showing the run (reading, tree, gyration, colour groups);
        safe to call in a worker thread."""
        r = self.run
        h = self.hier
        if not hasattr(self, 'gyr'):
            self.gyr = M.gyration(np.asarray(r.pos, dtype=float), np.asarray(r.rad, dtype=float))
        if h is not None:
            h.groups(min(level, h.max_level))
        return self

    @property
    def label(self):
        r = self.run
        return f'{r.method} · Df {fnum(r.df, "{:.2f}")} · seed {r.get("seed", "?")} · N {r.n:,}'


class LoadWorker(QObject):
    """Reads and prepares a run in a thread (RunEntry.prepare)."""
    done = Signal(object, object)          # entry, None or exception

    def __init__(self, entry, level):
        super().__init__()
        self.entry, self.level = entry, level

    def run(self):
        try:
            self.entry.prepare(self.level)
            self.done.emit(self.entry, None)
        except Exception as ex:              # noqa: BLE001 - reported to the user
            self.done.emit(self.entry, ex)


class MeasureWorker(QObject):
    """Runs measurements in a thread; one or several run entries in sequence."""
    done = Signal(object, object)          # entry, (S, T) or exception
    stage = Signal(str)
    progress = Signal(int, str)            # permille of all runs of this job, text
    finished = Signal()

    def __init__(self, entries, params):
        super().__init__()
        self.entries, self.params = entries, params

    def run(self):
        k = len(self.entries)
        for i, e in enumerate(self.entries):
            try:
                pre = f'{i + 1} / {k}: ' if k > 1 else ''
                last = [-1]

                def prog(f, name, i=i, pre=pre, last=last):
                    pm = int(1000 * (i + f) / k)
                    if pm != last[0]:
                        last[0] = pm
                        self.progress.emit(pm, pre + name)
                S, T = M.measure(e.run, progress=prog, **self.params)
                if os.path.isdir(e.path):    # not an unsaved run deleted meanwhile (the viewer is quitting)
                    M.write_results(os.path.join(e.path, 'measure'), S, T)
                self.done.emit(e, (S, T))
            except Exception as ex:          # noqa: BLE001 - reported to the user
                self.done.emit(e, ex)
        self.finished.emit()


# ====================================================================== 3-D view
class OffscreenView(QLabel):
    """Fallback without OpenGL in Qt (FASTFRAC_NO_GL=1): renders off screen, shows the image;
    clicks still select."""
    clicked = Signal(int, int)
    wheeled = Signal(float)

    def __init__(self):
        super().__init__()
        import pyvista as pv
        self.plotter = pv.Plotter(off_screen=True, window_size=(900, 640))
        self.setMinimumSize(400, 300)
        self.setAlignment(Qt.AlignCenter)

    def refresh(self):
        img = self.plotter.screenshot(None, return_img=True)
        h, w, _ = img.shape
        q = QImage(np.ascontiguousarray(img).data, w, h, 3 * w, QImage.Format_RGB888).copy()
        self.setPixmap(QPixmap.fromImage(q))

    def wheelEvent(self, e):
        self.wheeled.emit(1.15 if e.angleDelta().y() > 0 else 1 / 1.15)

    def mouseReleaseEvent(self, e):
        pm = self.pixmap()
        if pm is None or pm.isNull():
            return
        ox = (self.width() - pm.width()) / 2; oy = (self.height() - pm.height()) / 2
        x = e.position().x() - ox; y = e.position().y() - oy
        self.clicked.emit(int(x), int(pm.height() - y))


def pad16(img):
    """Pad an image (rows, columns, channels) at its right and bottom edges to multiples of 16
    pixels, which most video codecs need; imageio would otherwise rescale it (with a warning)."""
    h, w = img.shape[:2]
    ph, pw = (-h) % 16, (-w) % 16
    if not (ph or pw):
        return img
    return np.pad(img, ((0, ph), (0, pw)) + ((0, 0),) * (img.ndim - 2), mode='edge')


class ViewPanel(QWidget):
    picked = Signal(int)                 # monomer index

    def __init__(self, parent=None):
        super().__init__(parent)
        from .view3d import Scene
        lay = QVBoxLayout(self); lay.setContentsMargins(0, 0, 0, 0); lay.setSpacing(0)
        bar = QWidget(); bl = QHBoxLayout(bar); bl.setContentsMargins(4, 6, 4, 6)
        self.left_btn = QToolButton(); self.right_btn = QToolButton()
        for b in (self.left_btn, self.right_btn):
            b.setAutoRaise(True); b.setStyleSheet('QToolButton { font-size: 15px; padding: 2px 6px; }')
        bl.addWidget(self.left_btn)
        self.mode = QComboBox(); self.mode.setToolTip('Colour by'); self.mode.setMinimumContentsLength(8)
        self.mode.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.level = QSlider(Qt.Horizontal); self.level.setMaximumWidth(160)
        self.level.setToolTip('Hierarchy level (←/→ with the view focused)')
        self.level_label = QLabel('')
        self.replay = QSlider(Qt.Horizontal); self.replay.setMaximumWidth(160)
        self.replay.setToolTip('Growth replay: the aggregate after its first k arrivals (particle–cluster)\n'
                               'or merges (cluster–cluster, snapping to the merge sizes). Full right: the\n'
                               'whole aggregate. Positions are final: each step appears where it ended up.\n'
                               '↑/↓ with the view focused step by 1 % of the history, Shift+↑/↓ by single steps.')
        self.replay_label = QLabel('')
        # display options as checkable actions in a "Show" menu (also in the main View menu)
        self.cb_rg = QAction('R_g circle', self, checkable=True, checked=True)
        self.cb_com = QAction('Centre of mass', self, checkable=True, checked=True)
        self.cb_ax = QAction('Principal axes', self, checkable=True)
        self.cb_sb = QAction('Scale bar', self, checkable=True, checked=True)
        self.cb_par = QAction('Parallel projection', self, checkable=True)
        self.cb_par.setToolTip('No perspective: the scale bar then holds at every depth')
        self.quality = QComboBox(); self.quality.addItems(['Splats (fast)', 'Spheres (export)'])
        show = QPushButton('Show')          # a push button with a menu: the system's own pull-down button
        from PySide6.QtWidgets import QMenu
        sm = QMenu(show)
        for a in (self.cb_rg, self.cb_com, self.cb_ax, self.cb_sb):
            sm.addAction(a)
        sm.addSeparator(); sm.addAction(self.cb_par)
        show.setMenu(sm)
        self.level.setMinimumWidth(60)
        bl.addWidget(QLabel('Colour')); bl.addWidget(self.mode, 1); bl.addSpacing(6)
        bl.addWidget(QLabel('Level')); bl.addWidget(self.level, 1); bl.addWidget(self.level_label); bl.addSpacing(6)
        bl.addWidget(QLabel('Grow')); bl.addWidget(self.replay, 1); bl.addWidget(self.replay_label); bl.addSpacing(6)
        bl.addWidget(show)
        bl.addStretch(1); bl.addWidget(self.quality); bl.addWidget(self.right_btn)
        lay.addWidget(bar)
        if NO_GL:
            self.widget = OffscreenView()
            plotter = self.widget.plotter
            self.widget.clicked.connect(self._click)
            self.widget.wheeled.connect(lambda f: self._do(lambda: self.scene.zoom(f)))
        else:
            from pyvistaqt import QtInteractor
            self.widget = QtInteractor(self)
            plotter = self.widget
            self._install_click()
        self.scene = Scene(plotter)
        lay.addWidget(self.widget, 1)
        bar2 = QWidget(); b2 = QHBoxLayout(bar2); b2.setContentsMargins(8, 4, 8, 4)
        self.status = QLabel('No run loaded'); self.status.setStyleSheet('color: palette(dark)')
        self.status.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)     # shrinks with the window
        b2.addWidget(self.status, 1)
        from PySide6.QtWidgets import QMenu
        views = QPushButton('View')
        vm = QMenu(views)
        for text, fn in (('Reset view', lambda: self._do(self.scene.reset_view)),
                         ('Look along principal axis 1', lambda: self._do(lambda: self.scene.view_axis(1))),
                         ('Look along principal axis 2', lambda: self._do(lambda: self.scene.view_axis(2))),
                         ('Look along principal axis 3', lambda: self._do(lambda: self.scene.view_axis(3)))):
            a = vm.addAction(text); a.triggered.connect(fn)
        views.setMenu(vm)
        reset = QPushButton('Reset'); reset.setToolTip('Reset view (Alt+0)'); reset.clicked.connect(lambda: self._do(self.scene.reset_view))
        b2.addWidget(reset); b2.addWidget(views)
        self.spin_btn = QPushButton('Spin'); self.spin_btn.setCheckable(True); self.spin_btn.toggled.connect(self._spin)
        self.fly_btn = QPushButton('Fly'); self.fly_btn.setCheckable(True)
        self.fly_btn.setToolTip('Fly through the aggregate (key F). W/S forward/back, A/D sideways, E/Q up/down, '
                                'Shift faster;\narrow keys turn and look up/down (or drag with the mouse button '
                                'held); + and - (or the wheel / a two-finger swipe) change the moving speed, '
                                '[ and ] the turning rate; R records the flight, '
                                'C switches collision on/off (default off), L switches\nbetween free (unlimited up/down, loops) and level (horizon level);\nEsc ends and restores the view. With a selected '
                                'cluster the flight starts at its edge.')
        self.fly_btn.toggled.connect(self._fly)
        self.fly_movie_btn = QPushButton('Flight movie…'); self.fly_movie_btn.setEnabled(False)
        self.fly_movie_btn.setToolTip('Render a recorded flight as a movie (30 frames per second). To record: '
                                      'start a flight (Fly or F),\npress R (the status line shows ● recording), fly, '
                                      'press R again or end the flight with Esc.')
        self.fly_movie_btn.clicked.connect(self.save_flight_movie)
        img = QPushButton('Image…'); img.clicked.connect(self.save_image)
        mov = QPushButton('Spin movie…'); mov.clicked.connect(self.save_movie)
        mov.setToolTip('Save a movie of the aggregate rotating about its vertical axis')
        # order: Reset, View, Image…, Spin, Spin movie…, Fly, Flight movie…
        for wdg in (img, self.spin_btn, mov, self.fly_btn, self.fly_movie_btn):
            b2.addWidget(wdg)
        lay.addWidget(bar2)
        self.timer = QTimer(self); self.timer.timeout.connect(lambda: self._do(lambda: self.scene.spin(0.8)))
        from .fly import Flight
        self.flight = Flight(self.scene)
        self._keys = set(); self._fast = False; self._look_from = None; self._wheel_acc = 0
        self._fly_timer = QTimer(self); self._fly_timer.setInterval(16); self._fly_timer.timeout.connect(self._fly_tick)
        self.widget.setFocusPolicy(Qt.StrongFocus)
        if NO_GL:
            self.widget.installEventFilter(self)
        self._click_timer = QTimer(self); self._click_timer.setSingleShot(True)
        self._click_timer.timeout.connect(self._single_click)
        self.mode.currentIndexChanged.connect(self._mode)
        self.level.valueChanged.connect(self._level)
        self.replay.valueChanged.connect(self._replay)
        self.cb_rg.toggled.connect(lambda on: self._do(lambda: self.scene.set_overlay('rg', on)))
        self.cb_com.toggled.connect(lambda on: self._do(lambda: self.scene.set_overlay('com', on)))
        self.cb_ax.toggled.connect(lambda on: self._do(lambda: self.scene.set_overlay('axes', on)))
        self.cb_sb.toggled.connect(lambda on: self._do(lambda: self.scene.set_overlay('scalebar', on)))
        self.cb_par.toggled.connect(lambda on: self._do(lambda: self.scene.set_parallel(on)))
        self.quality.currentIndexChanged.connect(lambda i: self._do(lambda: self.scene.set_quality(['splats', 'spheres'][i])))

    # -- rendering hook (the off-screen fallback must refresh its image)
    def _do(self, fn):
        fn()
        if NO_GL:
            self.widget.refresh()

    def _install_click(self):
        """Mouse handling on top of VTK's trackball camera. Clicks are taken from Qt (an event
        filter: positions in logical points, converted with the screen's pixel ratio and
        flipped to VTK's bottom-left origin), so picking matches on HiDPI/Retina screens.
        Press and release without dragging = click (select), two clicks = centre here.
        The wheel magnifies (Scene.zoom) instead of moving the camera."""
        self.widget.installEventFilter(self)
        self._press = None
        style = self.widget.iren.interactor.GetInteractorStyle()
        # observers on the style replace its own wheel handling (camera dolly)
        style.AddObserver('MouseWheelForwardEvent', lambda *_: self.scene.zoom(1.15))
        style.AddObserver('MouseWheelBackwardEvent', lambda *_: self.scene.zoom(1 / 1.15))

    FLY_KEYS = {Qt.Key_W: 'w', Qt.Key_A: 'a', Qt.Key_S: 's', Qt.Key_D: 'd', Qt.Key_Q: 'q', Qt.Key_E: 'e',
                Qt.Key_Left: 'left', Qt.Key_Right: 'right', Qt.Key_Up: 'up', Qt.Key_Down: 'down'}

    def eventFilter(self, obj, ev):
        from PySide6.QtCore import QEvent
        t = ev.type()
        if t == QEvent.KeyPress and not self.flight.active and ev.key() == Qt.Key_F and not ev.isAutoRepeat():
            self.fly_btn.setChecked(True)
            return True
        if t == QEvent.KeyPress and not self.flight.active and \
                ev.key() in (Qt.Key_Left, Qt.Key_Right, Qt.Key_Up, Qt.Key_Down):
            k = ev.key()
            if k in (Qt.Key_Left, Qt.Key_Right):          # hierarchy level
                if self.level.isEnabled():
                    self.level.setValue(self.level.value() + (1 if k == Qt.Key_Right else -1))
            else:                                         # growth replay; Shift: single events
                step = 1 if ev.modifiers() & Qt.ShiftModifier else max(1, self.replay.maximum() // 100)
                self.replay.setValue(self.replay.value() + (step if k == Qt.Key_Up else -step))
            return True
        if self.flight.active:                    # flight: all keys and mouse events are ours (not VTK's)
            if t == QEvent.KeyPress:
                k = ev.key()
                if k == Qt.Key_Escape:
                    self.fly_btn.setChecked(False)
                elif ev.isAutoRepeat():
                    pass
                elif k in self.FLY_KEYS:
                    self._keys.add(self.FLY_KEYS[k])
                elif k == Qt.Key_Shift:
                    self._fast = True
                elif k == Qt.Key_R:
                    self.flight.toggle_recording()
                elif k == Qt.Key_C:
                    self.flight.collision = not self.flight.collision
                elif k == Qt.Key_L:
                    self.flight.toggle_level()
                    if NO_GL:
                        self.widget.refresh()
                elif k in (Qt.Key_Plus, Qt.Key_Equal):
                    self.flight.change_speed(1)
                elif k in (Qt.Key_Minus, Qt.Key_Underscore):
                    self.flight.change_speed(-1)
                elif k == Qt.Key_BracketRight:
                    self.flight.change_turn(1)
                elif k == Qt.Key_BracketLeft:
                    self.flight.change_turn(-1)
                self._fly_status()
                return True
            if t == QEvent.KeyRelease:
                if not ev.isAutoRepeat():
                    if ev.key() in self.FLY_KEYS:
                        self._keys.discard(self.FLY_KEYS[ev.key()])
                    elif ev.key() == Qt.Key_Shift:
                        self._fast = False
                return True
            if t == QEvent.MouseButtonPress and ev.button() == Qt.LeftButton:
                self._look_from = ev.position(); return True
            if t == QEvent.MouseMove and self._look_from is not None:
                p = ev.position()
                self.flight.look(p.x() - self._look_from.x(), p.y() - self._look_from.y())
                self._look_from = p
                if NO_GL:
                    self.widget.refresh()
                return True
            if t in (QEvent.MouseButtonRelease, QEvent.MouseButtonDblClick):
                self._look_from = None; return True
            if t == QEvent.Wheel:                 # one speed step per notch (120 units): a trackpad
                self._wheel_acc += ev.angleDelta().y()   # swipe sends many small events
                steps = int(self._wheel_acc / 120)
                if steps:
                    self._wheel_acc -= steps * 120
                    self.flight.change_speed(steps)
                self._fly_status(); return True
            return False
        if NO_GL:
            return False
        # the second press of a double-click arrives as MouseButtonDblClick, not as a press
        if t in (QEvent.MouseButtonPress, QEvent.MouseButtonDblClick) and ev.button() == Qt.LeftButton:
            self._press = ev.position()
        elif t == QEvent.MouseButtonRelease and ev.button() == Qt.LeftButton and self._press is not None:
            p = ev.position()
            if abs(p.x() - self._press.x()) + abs(p.y() - self._press.y()) <= 4:
                r = self.widget.devicePixelRatioF()
                x = p.x() * r
                y = (self.widget.height() - p.y()) * r
                self._click(x, y)
            self._press = None
        return False                         # VTK still gets every event (rotation etc.)

    @staticmethod
    def double_click_s():
        """The system's double-click interval (seconds)."""
        return max(0.2, QApplication.doubleClickInterval() / 1000.0)

    def _click(self, x, y):
        """First click starts a timer of the system's double-click interval; a second click
        within it (and within a few pixels) is a double-click."""
        now = time.time()
        last = getattr(self, '_last_click', None)
        tol = 6 * (self.widget.devicePixelRatioF() if hasattr(self.widget, 'devicePixelRatioF') else 1)
        if last and now - last[0] < self.double_click_s() and abs(x - last[1]) + abs(y - last[2]) <= tol:
            self._click_timer.stop()
            self._last_click = None
            i = self.scene.pick(x, y)
            if i is not None:
                self._do(lambda: self.scene.center_on(i))
                self.message.emit(f'view centred on monomer {i + 1:,}')
            else:
                self.message.emit('no monomer within 6 px of the cursor')
            return
        self._last_click = (now, x, y)
        self._click_timer.start(int(self.double_click_s() * 1000))

    message = Signal(str)

    def _single_click(self):
        if not getattr(self, '_last_click', None):
            return
        _, x, y = self._last_click
        self._last_click = None
        try:
            i = self.scene.pick(x, y)
        except Exception as ex:              # noqa: BLE001 - shown to the user
            self.message.emit(f'picking failed: {ex}')
            return
        if i is None:
            self.message.emit(f'no monomer within 6 px of the cursor (display {x:.0f}, {y:.0f})')
        else:
            self.picked.emit(i)

    def set_entry(self, e):
        self.entry = e
        self.mode.blockSignals(True)
        self.scene.set_run(e.run, e.hier, getattr(e, 'gyr', None))
        self.mode.clear()
        for k, lab in self.scene.modes():
            self.mode.addItem(lab, k)
        self.mode.setCurrentIndex(max(0, self.mode.findData(self.scene.mode)))
        self.mode.blockSignals(False)
        h = e.hier
        self.level.blockSignals(True)
        self.level.setEnabled(h is not None)
        self.level.setRange(0, h.max_level if h else 0)
        self.level.setValue(self.scene.level)
        self.level.blockSignals(False)
        self._level_text()
        # growth replay points: arrivals (pc: every monomer) or the sizes of the root
        # lineage (cc: tree nodes starting at monomer 1, each merge appended a block)
        if e.run.tree is not None:
            starts = e.run.tree[:, 1].astype(int)
            self._replay_pts = np.unique(e.run.tree[starts == 1, 2].astype(int))
        else:
            self._replay_pts = np.arange(1, e.run.n + 1)
        self.replay.blockSignals(True)
        self.replay.setRange(0, len(self._replay_pts) - 1)
        self.replay.setValue(len(self._replay_pts) - 1)
        self.replay.blockSignals(False)
        self.replay_label.setText('all')
        g = self.scene.gyr
        self.status.setText(f'{e.run.n:,} monomers · Rg = {g["rg"]:.4g} a · drag: rotate, wheel: zoom, '
                            'shift-drag: pan, click: select a cluster, double-click: centre here')
        self.status.setToolTip(self.status.text())
        if NO_GL:
            self.widget.refresh()

    def _replay(self, v):
        pts = getattr(self, '_replay_pts', None)
        if pts is None or len(pts) == 0:
            return
        full = v >= len(pts) - 1
        k = int(pts[min(v, len(pts) - 1)])
        self.replay_label.setText('all' if full else f'{k:,}')
        self._do(lambda: self.scene.set_prefix(None if full else k))

    def _level_text(self):
        h = getattr(self, 'entry', None) and self.entry.hier
        if h:
            n = len(h.nodes_at(self.level.value()))
            self.level_label.setText(f'{self.level.value()} / {h.max_level} · {n} clusters')
        else:
            self.level_label.setText('–')

    def _mode(self, i):
        k = self.mode.itemData(i)
        if k:
            self._do(lambda: self.scene.set_mode(k))

    def _level(self, v):
        self._level_text()
        self._do(lambda: self.scene.set_level(v))

    def _spin(self, on):
        self.timer.start(30) if on else self.timer.stop()

    def save_image(self):
        path, _ = QFileDialog.getSaveFileName(self, 'Save image', 'aggregate.png', 'PNG (*.png)')
        if path:
            self.scene.screenshot(path, scale=2)

    # ------------------------------------------------------------------ flight
    def _fly(self, on):
        if on:
            if self.scene.run is None:
                self.fly_btn.setChecked(False); return
            if self.spin_btn.isChecked():
                self.spin_btn.setChecked(False)
            self._overlays = (self.cb_rg.isChecked(), self.cb_com.isChecked())   # hidden while flying
            self.cb_rg.setChecked(False); self.cb_com.setChecked(False)
            self.flight.start(self.scene.selected)
            self._keys.clear(); self._fast = False
            self._t_last = time.time(); self._status_t = 0.0
            self.widget.setFocus()
            self._fly_timer.start()
            self._fly_status()
        else:
            self._fly_timer.stop()
            self.flight.stop()
            self._keys.clear()
            rg, com = getattr(self, '_overlays', (self.cb_rg.isChecked(), self.cb_com.isChecked()))
            self.cb_rg.setChecked(rg); self.cb_com.setChecked(com)
            self.fly_movie_btn.setEnabled(len(self.flight.path) > 1)
            self.message.emit(f'flight ended; recorded {len(self.flight.path)} frames: Flight movie… renders them'
                              if len(self.flight.path) > 1
                              else 'flight ended (nothing recorded: press R during a flight to record it for a movie)')
        if NO_GL:
            self.widget.refresh()

    def _fly_tick(self):
        now = time.time(); dt = min(0.1, now - self._t_last); self._t_last = now
        if self.flight.step(dt, self._keys, self._fast) and NO_GL:
            self.widget.refresh()
        if now - self._status_t > 0.2:
            self._status_t = now; self._fly_status()

    def _fly_status(self):
        if self.flight.active:
            self.message.emit(self.flight.hud())

    def save_flight_movie(self):
        path = self.flight.movie_states(fps=30)     # evenly timed and smoothed (see Flight.movie_states)
        if len(path) < 2:
            return
        fn, _ = QFileDialog.getSaveFileName(self, 'Save flight movie', 'flight.mp4', 'MP4 (*.mp4)')
        if not fn:
            return
        self.write_flight_movie(fn, path)

    def write_flight_movie(self, fn, path):
        """Render the camera states in path to fn (MP4 with imageio-ffmpeg, else PNG frames)."""
        cam = self.scene.p.camera
        saved = (cam.GetPosition(), cam.GetFocalPoint(), cam.GetViewUp(), cam.GetViewAngle())
        try:
            import imageio.v2 as imageio
            w = imageio.get_writer(fn, fps=30, quality=8); frames = None
        except Exception:                    # noqa: BLE001 - no imageio/ffmpeg: PNG frames instead
            w = None; frames = os.path.splitext(fn)[0] + '_frames'; os.makedirs(frames, exist_ok=True)
        cam.SetViewAngle(70.0)
        for k, state in enumerate(path):
            self.flight.set_state(state)
            img = self.scene.p.screenshot(None, return_img=True)
            if w:
                w.append_data(pad16(img))
            else:
                from PIL import Image
                Image.fromarray(img).save(os.path.join(frames, f'frame_{k:04d}.png'))
            QApplication.processEvents()
        if w:
            w.close()
        cam.SetPosition(*saved[0]); cam.SetFocalPoint(*saved[1]); cam.SetViewUp(*saved[2]); cam.SetViewAngle(saved[3])
        self.scene.p.renderer.ResetCameraClippingRange(); self.scene.p.render()
        if NO_GL:
            self.widget.refresh()
        return frames or fn

    def save_movie(self):
        path, _ = QFileDialog.getSaveFileName(self, 'Save rotation movie', 'aggregate.mp4', 'MP4 (*.mp4)')
        if not path:
            return
        try:
            import imageio.v2 as imageio
            w = imageio.get_writer(path, fps=30, quality=8)
            frames = None
        except Exception:                    # noqa: BLE001 - no imageio/ffmpeg: PNG frames instead
            w = None
            frames = os.path.splitext(path)[0] + '_frames'
            os.makedirs(frames, exist_ok=True)
        p = self.scene.p
        for k in range(240):
            self.scene.spin(1.5)
            img = p.screenshot(None, return_img=True)
            if w:
                w.append_data(pad16(img))
            else:
                from PIL import Image
                Image.fromarray(img).save(os.path.join(frames, f'frame_{k:04d}.png'))
            QApplication.processEvents()
        if w:
            w.close()
        else:
            QMessageBox.information(self, 'Movie', f'imageio-ffmpeg is not installed; frames written to\n{frames}')


# ====================================================================== panels
# a styled scroll bar is never a macOS transient overlay, so it stays visible and
# signals that there is more to scroll; colors come from the palette (dark mode too)
SCROLLBAR_QSS = """
QScrollBar:vertical { background: transparent; width: 11px; margin: 0; }
QScrollBar::handle:vertical { background: palette(mid); border-radius: 5px; min-height: 24px; }
QScrollBar::handle:vertical:hover { background: palette(dark); }
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical { height: 0px; }
QScrollBar::add-page:vertical, QScrollBar::sub-page:vertical { background: none; }
"""


class WheelOnClick(QObject):
    """Lets a field take the scroll wheel only while it has focus. Scrolling the
    drawer past an unfocused spin box or combo must scroll the drawer, not spin the
    value; a click on the field arms it. An ignored wheel event propagates to the
    scroll area, so nothing is lost."""

    def eventFilter(self, obj, ev):
        if ev.type() == QEvent.Wheel and not obj.hasFocus():
            ev.ignore()
            return True
        return False


def drawer_scroll(inner, min_width=0):
    """A scroll area for a parameter drawer: scrollbar always visible, and the
    fields inside take the wheel only once clicked."""
    sa = QScrollArea(); sa.setWidgetResizable(True); sa.setWidget(inner)
    sa.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOn)
    sa.verticalScrollBar().setStyleSheet(SCROLLBAR_QSS)
    if min_width:
        # the pinned bar takes layout space; keep the content's minimum width clear
        sa.setMinimumWidth(max(min_width, inner.minimumSizeHint().width() + 14))
    guard = WheelOnClick(sa)
    for cls in (QAbstractSpinBox, QComboBox, QSlider):
        for w in inner.findChildren(cls):
            w.setFocusPolicy(Qt.StrongFocus)
            w.installEventFilter(guard)
    return sa


class CmdEcho(QLabel):
    """The command-line echo. QLabel's own word wrap follows the Unicode line-break
    rules, which allow a break after a hyphen — splitting '--option' right after the
    dashes. This label keeps the pristine command in .command (what Copy copies) and
    wraps the display itself, with hard breaks only between options."""

    def __init__(self):
        super().__init__()
        self.command = ''
        f = QFont('Menlo')                            # set as the widget font, not per
        f.setStyleHint(QFont.Monospace)               # stylesheet, so fontMetrics()
        f.setPixelSize(11)                            # measures what is rendered
        self.setFont(f)
        self.setWordWrap(True)                        # fallback: a token wider than the box
        self.setTextFormat(Qt.PlainText)
        self.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.setAlignment(Qt.AlignTop | Qt.AlignLeft)
        self.setStyleSheet('background: palette(base); border: 1px solid palette(mid); '
                           'border-radius: 3px; padding: 3px')
        # the copy control lives inside the box, in its lower right corner
        self.copy_btn = QToolButton(self)
        self.copy_btn.setText('⧉')
        self.copy_btn.setToolTip('Copy the command line')
        self.copy_btn.setCursor(Qt.PointingHandCursor)
        self.copy_btn.setFixedSize(22, 22)
        self.copy_btn.setStyleSheet('QToolButton { border: none; padding: 0; font-size: 18px; '
                                    'color: palette(dark); background: palette(base); }'
                                    'QToolButton:hover { color: palette(text); }')
        self.copy_btn.clicked.connect(lambda: QApplication.clipboard().setText(self.command))
        self.setMinimumHeight(30)                     # one text line still clears the icon

    def set_command(self, text):
        self.command = text
        self._rewrap()

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        self.copy_btn.move(self.width() - self.copy_btn.width() - 4,
                           self.height() - self.copy_btn.height() - 4)
        self._rewrap()

    def _rewrap(self):
        fm = self.fontMetrics()
        avail = max(40, self.width() - 10)            # border (1) + padding (3) per side
        lines, cur = [], ''
        for tok in self.command.split(' '):
            cand = tok if not cur else cur + ' ' + tok
            if cur and fm.horizontalAdvance(cand) > avail:
                lines.append(cur)
                cur = tok
            else:
                cur = cand
        lines.append(cur)
        # the last line must stay clear of the copy icon in the corner
        reserve = self.copy_btn.width() + 6
        while fm.horizontalAdvance(lines[-1]) > avail - reserve and ' ' in lines[-1]:
            head, tail = lines[-1].rsplit(' ', 1)
            lines[-1] = head
            lines.append(tail)
        txt = '\n'.join(lines)
        if txt != self.text():                        # no relayout churn on resize
            self.setText(txt)


class SnugSpin(QSpinBox):
    """A spin box whose preferred width follows its current text (plus arrows), not
    its widest possible value: two of these share one drawer row, and the one that
    holds the long number is the one that gets the width."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMinimumWidth(48)
        self.valueChanged.connect(self.updateGeometry)

    def sizeHint(self):
        s = super().sizeHint()
        s.setWidth(self.fontMetrics().horizontalAdvance(self.text()) + 38)
        return s


def preset_field(w, items_fn):
    """The field w with a small pull-down button of typical values (the menu is
    built when opened). items_fn() -> [(label, value, enabled, tooltip)]. The
    system's own pull-down button, like Show (no style sheet, which would
    switch native drawing off)."""
    if isinstance(w, QComboBox):                     # already a choice list
        return w
    box = QWidget(); h = QHBoxLayout(box); h.setContentsMargins(0, 0, 0, 0); h.setSpacing(2)
    h.addWidget(w, 1)
    from PySide6.QtWidgets import QMenu
    btn = QPushButton(); menu = QMenu(btn); btn.setMenu(menu)
    btn.setFixedWidth(max(28, btn.sizeHint().height()))
    btn.setToolTip('Choose a value'); btn.preset_menu = menu

    def fill():
        menu.clear()
        menu.setToolTipsVisible(True)
        cur = w.value()
        for label, value, enabled, tip in items_fn():
            a = menu.addAction(label)
            a.setCheckable(True); a.setChecked(abs(cur - value) < 1e-9)
            a.setEnabled(enabled)
            if tip:
                a.setToolTip(tip)
            a.triggered.connect(lambda _=False, v=value: w.setValue(v))
    menu.aboutToShow.connect(fill)
    h.addWidget(btn)
    w.preset_button = btn; w.preset_box = box
    return box


class JkrDialog(QDialog):
    """Compute the JKR equilibrium-overlap parameter d0 from material data.

    d0 is the equilibrium overlap of an equal pair of unit-radius grains:
        d0 = (3/2)^(1/3) (pi gamma / (E* a_u))^(2/3),
        E* = E / (2 (1 - nu^2))  (identical materials),
    with a_u the physical radius of one code unit. Every pair contact then
    sits at r_i + r_j - d0 (2 R_ij)^(1/3) with R_ij the reduced radius.
    """

    PRESETS = {                      # gamma [erg/cm^2], E [GPa], nu
        'silicate (quartz)': (25.0, 54.0, 0.17),
        'water ice': (37.0, 7.0, 0.25),
    }

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle('JKR equilibrium overlap d₀')
        self.d0 = 0.0
        form = QFormLayout(self)
        self.w_preset = QComboBox()
        self.w_preset.addItems(list(self.PRESETS) + ['custom'])
        self.w_au = QDoubleSpinBox(minimum=1e-3, maximum=1e4, value=0.1, decimals=4)
        self.w_au.setSingleStep(0.1)
        self.w_gamma = QDoubleSpinBox(minimum=0.1, maximum=1e4, value=25.0, decimals=1)
        self.w_E = QDoubleSpinBox(minimum=0.01, maximum=1e4, value=54.0, decimals=2)
        self.w_nu = QDoubleSpinBox(minimum=0.0, maximum=0.49, value=0.17, decimals=3,
                                   singleStep=0.01)
        self.out = QLabel('')
        self.out.setWordWrap(True)
        form.addRow('material preset', self.w_preset)
        form.addRow('unit radius a_u [µm]', self.w_au)
        form.addRow('γ (per surface) [erg/cm² = mJ/m²]', self.w_gamma)
        form.addRow('E (Young) [GPa]', self.w_E)
        form.addRow('ν (Poisson)', self.w_nu)
        form.addRow(self.out)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        form.addRow(bb)
        self.w_preset.currentTextChanged.connect(self._preset)
        for w in (self.w_au, self.w_gamma, self.w_E, self.w_nu):
            w.valueChanged.connect(self._update)
        self._update()

    def _preset(self, name):
        if name in self.PRESETS:
            g, e, nu = self.PRESETS[name]
            for w, v in ((self.w_gamma, g), (self.w_E, e), (self.w_nu, nu)):
                w.blockSignals(True)
                w.setValue(v)
                w.blockSignals(False)
        self._update()

    def _update(self):
        estar = self.w_E.value() * 1e10 / (2.0 * (1.0 - self.w_nu.value() ** 2))  # dyn/cm^2
        ell = np.pi * self.w_gamma.value() / estar                                # cm
        au = self.w_au.value() * 1e-4                                             # cm
        self.d0 = 1.5 ** (1.0 / 3.0) * (ell / au) ** (2.0 / 3.0)
        self.out.setText(f'E* = {estar / 1e10:.1f} GPa,  adhesion length πγ/E* = '
                         f'{ell * 1e7:.3g} nm\n'
                         f'd₀ = {self.d0:.3e}  (equal unit pair: overlap '
                         f'{self.d0 * self.w_au.value() * 1e3:.3g} nm)')

    def material(self):
        """(gamma [erg/cm²], E [GPa], nu, a_u [µm]) for --jkr-material."""
        return (self.w_gamma.value(), self.w_E.value(), self.w_nu.value(), self.w_au.value())


class BuildPanel(QWidget):
    build = Signal(list, str)            # args, name hint

    def __init__(self, parent=None):
        super().__init__(parent)
        outer = QVBoxLayout(self)
        outer.addWidget(section_title('Build'))
        lay = QVBoxLayout()
        lay.setContentsMargins(4, 4, 4, 4)
        lay.setSpacing(5)
        mrow = QHBoxLayout()
        self.cca = QRadioButton('Cluster–cluster'); self.pc = QRadioButton('Particle–cluster')
        self.cca.setChecked(True)
        grp = QButtonGroup(self); grp.addButton(self.cca); grp.addButton(self.pc)
        mrow.addWidget(self.cca); mrow.addWidget(self.pc)
        lay.addLayout(mrow)
        self.n = SnugSpin(); self.n.setRange(1, 2_000_000_000); self.n.setValue(10000); self.n.setGroupSeparatorShown(True)
        self.n.setToolTip('Number of monomers')
        self.seed = SnugSpin(); self.seed.setRange(0, 2_147_483_647); self.seed.setValue(0)
        self.seed.setSpecialValueText('auto')           # 0: a new random seed for every build
        self.seed.setToolTip('Random seed. auto: a new random seed for every build (recorded in the run, so the '
                             'aggregate can be rebuilt by entering it here). A fixed seed always '
                             'gives the same aggregate.')
        nrow = QHBoxLayout(); nrow.setSpacing(5)
        for lab, w, stretch in (('N', self.n, 3), ('Seed', self.seed, 2)):
            l = QLabel(lab); l.setToolTip(w.toolTip())
            nrow.addWidget(l); nrow.addWidget(self._with_presets(w), stretch)
        lay.addLayout(nrow)
        form = compact_form(QFormLayout())
        form.setContentsMargins(0, 0, 0, 0)          # bare layout in the column, no box inset
        self.df = QDoubleSpinBox(); self.df.setRange(1.0, 3.0); self.df.setSingleStep(0.05); self.df.setDecimals(2); self.df.setValue(1.8)
        self.kf = QDoubleSpinBox(); self.kf.setRange(0.0, 10.0); self.kf.setDecimals(3); self.kf.setSingleStep(0.05)
        self.kf.setSpecialValueText('auto'); self.kf.setValue(0.0)
        self.ns = QSpinBox(); self.ns.setRange(1, 100000); self.ns.setSpecialValueText('auto'); self.ns.setValue(1)
        self.att = QSpinBox(); self.att.setRange(0, 100_000_000); self.att.setSpecialValueText('auto'); self.att.setValue(0)
        self.ratio_mode = QComboBox()
        self.ratio_mode.addItems(['schedule', 'largest', 'fixed'])
        self.ratio_mode.setToolTip('Size ratio N_B/N_A of every merge above Df 2.3.\n'
                                   'schedule (default): log10 x = −8 (Df − 2.3), smooth in Df and the same for every N\n'
                                   'largest: the largest of 1, 0.5, …, 0.001 that keeps every merge exact (about two builds)\n'
                                   'fixed: the value given')
        self.ratio = QDoubleSpinBox(); self.ratio.setRange(0.001, 1.0); self.ratio.setDecimals(3); self.ratio.setSingleStep(0.001)
        self.ratio.setValue(0.01); self.ratio.setEnabled(False)
        self.ratio_label = QLabel('Fixed ratio x')
        self.ratio_label.setToolTip('Size ratio N_B/N_A used for every merge')
        self.sigma = QDoubleSpinBox(); self.sigma.setRange(1.0, 3.5); self.sigma.setSingleStep(0.05)
        self.sigma.setDecimals(2); self.sigma.setValue(1.0)
        self.sigma.setToolTip('Geometric standard deviation of the monomer radii (1 = equal monomers).\n'
                              'Log-normal, truncated to [1/σg², σg²]. k_f must lie in a workable range.')
        form.setRowWrapPolicy(QFormLayout.WrapLongRows)      # narrow panel: labels above fields
        form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        rows = [('D<sub>f</sub>', self.df, 'Fractal dimension'), ('k<sub>f</sub>', self.kf, 'Prefactor (auto: from Df)'),
                ('Subclusters', self.ns, 'Subcluster size (auto: max(4, min(32, round(N^0.4))))'),
                ('Attempts', self.att, 'Contact attempts per merge at the exact Γ (auto: max(5000, N_A + N_B, 20 min(N_A, N_B)))'),
                ('Size ratio', self.ratio_mode, self.ratio_mode.toolTip()),
                (None, self.ratio, None),
                ('σ<sub>g</sub>', self.sigma, self.sigma.toolTip())]
        for lab, w, tip in rows:
            if lab is None:
                form.addRow(self.ratio_label, self._with_presets(w))
                continue
            l = QLabel(lab); l.setTextFormat(Qt.RichText)
            if tip:
                l.setToolTip(tip); w.setToolTip(tip)
            form.addRow(l, self._with_presets(w))
        self.ratio_mode.currentIndexChanged.connect(self._ratio_visible)
        self._ratio_visible()
        lay.addLayout(form)
        self.force = QCheckBox('Force equal-size merges above Df 2.3')
        self.force.setToolTip('Equal-size merges instead of the size-ratio schedule. Exact up to about Df 2.45 at\n'
                              'moderate N, but slower, and they keep the elongated shape of cluster-cluster\n'
                              'aggregates (N 3e4, Df 2.4: R1/R3 about 1.95 against 1.48 with the size ratio).\n'
                              'Above about 2.5 many merges fail (Df 2.6, N 3000: 63 of 119 exact); the run warns.')
        lay.addWidget(self.force)
        lay.addLayout(jkr_field(self))
        self.note = QLabel(''); self.note.setWordWrap(True); self.note.setStyleSheet('color: #8A3A08')
        lay.addWidget(self.note)
        self.kf_hint = QLabel(''); self.kf_hint.setWordWrap(True)
        self.kf_use = QPushButton(''); self.kf_use.setVisible(False)
        self.kf_use.clicked.connect(lambda: self.kf.setValue(self._kf_suggest))
        lay.addWidget(self.kf_hint); lay.addWidget(self.kf_use)
        lay.addStretch(1)
        self._kf_suggest = 0.0
        self._kf_cache = {}
        outer.addLayout(lay)
        # the exact command line of the next build (the CLI is the reproducibility contract);
        # the copy control sits inside the box, so the command gets the full drawer width
        self.cmd = CmdEcho()
        self.cmd.setToolTip('The command line of the next build — copy it to reproduce the run in a shell\n'
                            'or a script. With seed auto the actual seed is drawn at build time and\n'
                            'recorded in run.txt.')
        self.cmd_copy = self.cmd.copy_btn
        outer.addWidget(self.cmd)
        self.measure_after = QCheckBox('Measure after building'); self.measure_after.setChecked(True)
        outer.addWidget(self.measure_after)
        row = QHBoxLayout()
        self.go = QPushButton('Build'); self.go.setDefault(True)
        self.cancel = QPushButton('Cancel'); self.cancel.setEnabled(False)
        self.save = QPushButton('Save run'); self.save.setEnabled(False)
        self.save.setToolTip('Builds are temporary: they are deleted when the viewer quits.\n'
                             'Save run moves the run on display into the workspace folder.\n'
                             'File > Keep every build saves all builds as they are made.')
        row.addWidget(self.go); row.addWidget(self.cancel); row.addWidget(self.save)
        outer.addLayout(row)
        self.bar = QProgressBar(); self.bar.setRange(0, 100); self.bar.setValue(0)
        self.msg = QLabel(''); self.msg.setWordWrap(True)
        self.clock = QLabel(''); self.clock.setStyleSheet('color: palette(dark)')
        outer.addWidget(self.bar); outer.addWidget(self.msg); outer.addWidget(self.clock)
        self.go.clicked.connect(self._go)
        for w in (self.df, self.cca, self.pc, self.force, self.ratio, self.sigma, self.kf, self.n):
            (w.valueChanged if hasattr(w, 'valueChanged') else w.toggled).connect(self._check)
        self.ratio_mode.currentIndexChanged.connect(self._check)
        for w in (self.seed, self.ns, self.att, self.jkr):
            w.valueChanged.connect(self._update_cmd)
        self._check()

    def _jkr_calc(self):
        jkr_calc(self)
        self._update_cmd()

    def _ratio_visible(self, *_):
        fixed = self.ratio_mode.currentIndex() == 2
        getattr(self.ratio, 'preset_box', self.ratio).setVisible(fixed); self.ratio_label.setVisible(fixed)

    def _check(self, *_):
        cca = self.cca.isChecked()
        self.force.setEnabled(cca)
        mode = self.ratio_mode.currentIndex()
        self.ratio_mode.setEnabled(cca and not self.force.isChecked())
        self.ratio.setEnabled(cca and not self.force.isChecked())
        if cca and self.df.value() > 2.3:
            if self.force.isChecked():
                self.note.setText('Forced plain cluster–cluster above Df 2.3: most merges cannot reach the required '
                                  'distance; expect a fitted Df of about 2.1–2.2 and N/(kf Rg^Df) well below 1.')
            elif mode == 2:
                x, df, n = self.ratio.value(), self.df.value(), self.n.value()
                lim = self.ratio_limit(df, n)
                if self.sigma.value() <= 1.0 and x > 2.0 * lim:
                    self.note.setText(f'Size ratio fixed at {x:g}: above the largest ratio that worked at D_f {df:g}, '
                                      f'N {n:,} (measured, about {lim:.2g}). Many merges will not be exact and the '
                                      f'law will fail; choose a smaller ratio or the schedule.')
                else:
                    self.note.setText(f'Size ratio fixed at {x:g}. If a merge cannot meet the law, it is relaxed and '
                                      'the run reports a warning.')
            elif mode == 1:
                self.note.setText('Df > 2.3: the largest size ratio that keeps every merge exact (about two '
                                  'builds; depends on N).')
            else:
                x = 10 ** (-8 * (self.df.value() - 2.3))
                self.note.setText(f'Df > 2.3: size ratio from the schedule, x = {x:.3g} (same for every N)'
                                  + ('; below 1e-4: particle–cluster.' if x < 1e-4 else '.'))
        else:
            self.note.setText('')
        self._check_kf()
        self._update_cmd()

    # ------------------------------------------------------------- preset menus
    DF_PRESETS = [(1.1, 'chain-like (nearly straight with k_f close to 1.73)'), (1.4, ''),
                  (1.8, '≈ diffusion-limited cluster–cluster (DLCA, about 1.8)'),
                  (1.9, '≈ ballistic cluster–cluster (BCCA, about 1.9–2.0)'), (2.0, ''),
                  (2.1, '≈ reaction-limited cluster–cluster (RLCA, about 2.1)'),
                  (2.3, 'largest D_f of equal-size merges'),
                  (2.5, '≈ diffusion-limited particle–cluster (DLA, about 2.5)'),
                  (2.8, 'particle–cluster from here'), (3.0, 'compact')]
    DF_NOTE = ('Values of physical aggregation processes are approximate; see e.g. Meakin (1983) and Kolb, '
               'Botet & Jullien (1983) for DLCA, Lin et al. (1989) for RLCA, Witten & Sander (1981) for DLA.')

    def _with_presets(self, w):
        """The field w with a small pull-down of preset values (built when opened, so that
        values outside the workable range are greyed out for the current settings)."""
        return preset_field(w, lambda w=w: self._preset_items(w))

    def _preset_items(self, w):
        """[(label, value, enabled, tooltip)] for field w."""
        fmt_n = lambda v: f'{v:,}'
        if w is self.n:
            return [(fmt_n(v), v, True, '') for v in (1000, 3000, 10000, 30000, 100000, 300000, 1000000,
                                                       3000000, 10000000, 100000000)]
        if w is self.seed:
            return [('auto (a new random seed for every build)', 0, True, '')] + [(str(v), v, True, '') for v in (1, 2, 3, 42)]
        if w is self.sigma:
            return [('1 (equal monomers)', 1.0, True, '')] + [(f'{v:g}', v, True, '') for v in (1.45, 2.0, 2.5, 3.0)]
        if w is self.ns:
            return [('auto', 1, True, '')] + [(str(v), v, True, '') for v in (8, 16, 32, 64)]
        if w is self.att:
            return [('auto', 0, True, '')] + [(fmt_n(v), v, True, '') for v in (1000, 5000, 20000, 100000)]
        if w is self.ratio:
            return self._ratio_items()
        sg, df, kf = self.sigma.value(), self.df.value(), self.kf.value()
        if w is self.kf:
            win = self.kf_window(df, sg)
            items = []
            if win:
                lo, hi, kauto, ok = win
                auto_ok = ok or sg <= 1.0
                items.append((f'auto ({kauto:.2f})', 0.0, auto_ok,
                              '' if auto_ok else f'auto not possible here: workable k_f about {lo:.2f}–{hi:.2f}'))
            else:
                lo, hi = 0.0, 1e9
                items.append(('auto', 0.0, True, ''))
            for v in (0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1.0, 1.3, 1.6, 2.0, 3.0):
                ok = lo * 0.999 <= v <= hi * 1.001
                items.append((f'{v:g}', v, ok, '' if ok else f'outside the workable range (about {lo:.2f}–{hi:.2f}) '
                              f'for D_f {df:g}, σ_g {sg:g}, {"cluster–cluster" if self.cca.isChecked() else "particle–cluster"}'))
            return items
        if w is self.df:
            items = []
            for v, note in self.DF_PRESETS:
                ok, tip = True, (self.DF_NOTE if note.startswith('≈') else '')
                if note.startswith('chain'):
                    tip = ('D_f = 1 itself is a singular limit: equal merges would need perfectly collinear placement, '
                           'and more than a third of them fail. From about 1.05 on all merges are exact. A straight '
                           'chain has k_f = sqrt(3) N / sqrt(N^2 - 1), no constant value; k_f close to sqrt(3) = 1.73 '
                           'gives nearly straight chains.')
                if kf > 0:                                   # fixed k_f: grey out D_f where it is not workable
                    win = self.kf_window(v, sg)
                    if win and not (win[0] * 0.999 <= kf <= win[1] * 1.001):
                        ok, tip = False, f'k_f {kf:g} is outside the workable range (about {win[0]:.2f}–{win[1]:.2f}) at this D_f'
                items.append((f'{v:.1f}' + (f'   {note}' if note else ''), v, ok, tip))
            return items
        return []

    # Largest size ratio x with every merge exact, equal monomers, one aggregate per point
    # (keys: log10 N). 1e7: 0.025 at 2.5 is the scheduled value that worked (a lower bound);
    # at 2.8 no ratio >= 0.001 worked (an upper bound). Measured with seed 1.
    XMAX = {4: {2.35: 1, 2.40: 1, 2.45: 1, 2.50: 0.2, 2.55: 0.08, 2.60: 0.04, 2.70: 0.01, 2.80: 0.003},
            5: {2.35: 1, 2.40: 1, 2.45: 0.5, 2.50: 0.1, 2.55: 0.05, 2.60: 0.02, 2.70: 0.005, 2.80: 0.001},
            6: {2.35: 1, 2.40: 1, 2.45: 0.3, 2.50: 0.05, 2.55: 0.03, 2.60: 0.02, 2.70: 0.003, 2.80: 0.0005},
            7: {2.50: 0.025, 2.60: 0.01, 2.70: 0.003, 2.80: 0.001}}

    @classmethod
    def ratio_limit(cls, df, n):
        """Estimated largest working size ratio for equal monomers at (D_f, N): log-linear in D_f
        between measured points (beyond the last one with the slope of the last two points, at most
        the schedule's -8 per unit D_f; below 2.35: 1), then log-linear in log10 N between the
        measured sizes (clamped)."""
        import math

        def at(level):
            pts = sorted(cls.XMAX[level].items())
            if df <= pts[0][0]:
                if level == 7 and df > 2.3:                # 1e7: not measured below 2.5; use 1e6 shape
                    return min(1.0, at(6) * pts[0][1] / cls.ratio_limit_level6(pts[0][0]))
                return 1.0 if df <= 2.35 else pts[0][1]
            for (d0, x0), (d1, x1) in zip(pts, pts[1:]):
                if d0 <= df <= d1:
                    t = (df - d0) / (d1 - d0)
                    return 10 ** ((1 - t) * math.log10(x0) + t * math.log10(x1))
            (d0, x0), (d1, x1) = pts[-2], pts[-1]                 # beyond: slope of the last two points
            slope = max(-8.0, min(0.0, (math.log10(x1) - math.log10(x0)) / (d1 - d0)))
            return x1 * 10 ** (slope * (df - d1))
        if df <= 2.3:
            return 1.0
        lg = min(max(math.log10(max(n, 1)), 4.0), 7.0)
        lo = int(math.floor(lg)); hi = min(lo + 1, 7)
        caps = {}                                 # the limit never grows with N (as in every measurement)
        for level in (4, 5, 6, 7):
            caps[level] = min(at(level), caps.get(level - 1, 1.0))
        xa, xb = caps[lo], caps[hi]
        t = lg - lo if hi > lo else 0.0
        return min(1.0, 10 ** ((1 - t) * math.log10(xa) + t * math.log10(xb)))

    @classmethod
    def ratio_limit_level6(cls, df):
        pts = sorted(cls.XMAX[6].items())
        import math
        for (d0, x0), (d1, x1) in zip(pts, pts[1:]):
            if d0 <= df <= d1:
                t = (df - d0) / (d1 - d0)
                return 10 ** ((1 - t) * math.log10(x0) + t * math.log10(x1))
        return pts[-1][1] * 10 ** (-8 * (df - pts[-1][0]))

    def _ratio_items(self):
        """Size-ratio presets: the schedule's value first; values more than twice the estimated
        largest working ratio greyed out (equal monomers only; not measured for sigma_g > 1)."""
        df, n, sg = self.df.value(), self.n.value(), self.sigma.value()
        items = []
        sched = 10 ** (-8 * (df - 2.3)) if df > 2.3 else 1.0
        small = 'Smaller ratios always work, only more slowly; below 1e-4 the builder uses particle–cluster growth.'
        if df > 2.3:
            if sched >= 0.001:
                items.append((f'{sched:.3g}   (schedule for D_f {df:g})', round(sched, 6), True, small))
            else:
                items.append((f'{sched:.1g}   (schedule for D_f {df:g}: particle–cluster)', round(sched, 6), False,
                              'Below 1e-3 a fixed ratio is not offered; at this D_f the schedule uses particle–cluster '
                              'growth (choose "schedule" in the size-ratio list).'))
        values = (1.0, 0.5, 0.2, 0.1, 0.05, 0.025, 0.01, 0.003, 0.001)
        if sg > 1.0:
            note = 'Largest working ratio not measured for polydisperse monomers; the schedule halves x if a merge fails.'
            return items + [(f'{v:g}' + ('   (equal-size merges)' if v == 1.0 else ''), v, True, note) for v in values]
        lim = self.ratio_limit(df, n)
        for v in values:
            ok = v <= 2.0 * lim
            tip = (small if ok else f'above the largest ratio that worked at D_f {df:g}, N {n:,} '
                   f'(measured, about {lim:.2g}): merges would fail')
            items.append((f'{v:g}' + ('   (equal-size merges)' if v == 1.0 else ''), v, ok, tip))
        return items

    def kf_window(self, df, sigma, method=None):
        """Workable k_f range from the builder (one source for both): (lo, hi, auto_kf, auto_ok)."""
        method = method or ('cca' if self.cca.isChecked() else 'pc')
        key = (round(df, 4), round(sigma, 4), method)
        if key not in self._kf_cache:
            from .runner import find_builder
            import subprocess
            b = find_builder()
            try:
                out = subprocess.run([b, '--kf-window', f'--method={method}', f'--df={df:.4f}', f'--sigma-g={sigma:.4f}'],
                                     capture_output=True, text=True, timeout=5).stdout.split()
                self._kf_cache[key] = (float(out[1]), float(out[3]), float(out[5]), out[7] == 'yes')
            except Exception:                     # noqa: BLE001 - no builder: no hint
                self._kf_cache[key] = None
        return self._kf_cache[key]

    def _check_kf(self):
        """Polydisperse: show the workable k_f range, offer a value, block Build when k_f is auto
        and the builder cannot choose it."""
        sg, df = self.sigma.value(), self.df.value()
        self.kf_use.setVisible(False)
        self.go.setEnabled(True)
        if sg <= 1.0:                                     # equal monomers: warn only, never block
            kf = self.kf.value()
            w = self.kf_window(df, 1.0) if kf > 0 else None
            if w and not (w[0] * 0.999 <= kf <= w[1] * 1.001):
                self.kf_hint.setStyleSheet('color: #8A3A08')
                self.kf_hint.setText(f'k_f {kf:.2f} is outside the measured workable range ≈ {w[0]:.2f}–{w[1]:.2f}: '
                                     'many merges or placements will not be exact.')
            else:
                self.kf_hint.setStyleSheet(''); self.kf_hint.setText('')
            return
        w = self.kf_window(df, sg)
        if w is None:
            self.kf_hint.setText('')
            return
        lo, hi, kauto, auto_ok = w
        self._kf_suggest = round(min(max(kauto, 1.15 * lo), hi / 1.15), 2)
        kf = self.kf.value()
        if kf <= 0 and auto_ok:
            self.kf_hint.setStyleSheet('')
            self.kf_hint.setText(f'Polydisperse: workable k_f ≈ {lo:.2f}–{hi:.2f}; auto uses {kauto:.2f}.')
        elif kf <= 0:
            self.kf_hint.setStyleSheet('color: #8A3A08')
            self.kf_hint.setText(f'Polydisperse: k_f must be set here. Workable k_f ≈ {lo:.2f}–{hi:.2f} '
                                 '(larger σg and Df leave less room: large particles cannot be packed densely).')
            self.kf_use.setText(f'Use k_f = {self._kf_suggest:.2f}'); self.kf_use.setVisible(True)
            self.go.setEnabled(False)
        elif kf < lo or kf > hi:
            self.kf_hint.setStyleSheet('color: #8A3A08')
            self.kf_hint.setText(f'k_f {kf:.2f} is outside the workable range ≈ {lo:.2f}–{hi:.2f}: many merges will '
                                 'not be exact and subclusters will deviate from the law.')
            self.kf_use.setText(f'Use k_f = {self._kf_suggest:.2f}'); self.kf_use.setVisible(True)
        else:
            self.kf_hint.setStyleSheet('')
            self.kf_hint.setText(f'Polydisperse: k_f {kf:.2f} is in the workable range ≈ {lo:.2f}–{hi:.2f}.')

    def _update_cmd(self, *_):
        seed = self.seed.value()
        stxt = f'--seed={seed}' if seed > 0 else '--seed=auto'
        self.cmd.set_command('fastfrac ' + ' '.join(a for a in self.args() if a != '--text=auto') + ' ' + stxt)

    def args(self, n=None):
        a = [f'--method={"cca" if self.cca.isChecked() else "pc"}', f'--n={n or self.n.value()}',
             f'--df={self.df.value():.4f}', '--text=auto']
        if self.kf.value() > 0:
            a.append(f'--kf={self.kf.value():.6f}')
        if self.ns.value() >= 2:
            a.append(f'--ns={self.ns.value()}')
        if self.att.value() > 0:
            a.append(f'--attempts={self.att.value()}')
        if self.sigma.value() > 1.0:
            a.append(f'--sigma-g={self.sigma.value():.4f}')
        if self.cca.isChecked() and self.force.isChecked():
            a.append('--force-cca')
        elif self.cca.isChecked() and self.ratio_mode.currentIndex() == 2:
            a.append(f'--ratio={self.ratio.value():.6g}')
        elif self.cca.isChecked() and self.ratio_mode.currentIndex() == 1 and self.df.value() > 2.3:
            a.append('--ratio=auto')
        a += jkr_args(self)
        return a

    def name(self, seed=None):
        jk = f'_jkr{self.jkr.value():g}' if self.jkr.value() > 0 else ''
        sg = f'_sg{self.sigma.value():.2f}' if self.sigma.value() > 1.0 else ''
        s = self.seed.value() if seed is None else seed
        return f'{"cca" if self.cca.isChecked() else "pc"}_N{self.n.value()}_df{self.df.value():.2f}{sg}{jk}_s{s}'

    def build_seed(self):
        """The seed for the next build: the one set, or with 'auto' a new random one."""
        fixed = self.seed.value()
        if fixed > 0:
            return fixed
        import random
        return random.SystemRandom().randint(1, 2_147_483_647)

    def _go(self):
        seed = self.build_seed()
        self.build.emit(self.args() + [f'--seed={seed}'], self.name(seed))


class SelectionCard(QFrame):
    """The selected cluster: info, hierarchy navigation, isolate, measure, export."""
    navigate = Signal(int)
    isolate = Signal(bool)
    measure_cluster = Signal()
    export_cluster = Signal()
    clear = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName('card'); self.setStyleSheet(CARD_STYLE)
        lay = QVBoxLayout(self)
        lay.addWidget(section_title('Selected cluster'))
        self.info = QLabel('Click a monomer in the view to select<br>its cluster at the current level.')
        self.info.setTextFormat(Qt.RichText)            # no word wrap: Qt mis-sizes wrapped rich text
        self.info.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Minimum)
        lay.addWidget(self.info)
        nav = QHBoxLayout()
        self.up = QPushButton('Parent'); self.ca = QPushButton('Child A'); self.cb = QPushButton('Child B')
        for b in (self.up, self.ca, self.cb):
            nav.addWidget(b); b.setEnabled(False)
        lay.addLayout(nav)
        row = QGridLayout()
        self.iso = QPushButton('Isolate'); self.iso.setCheckable(True); self.iso.setEnabled(False)
        self.meas = QPushButton('Measure cluster'); self.meas.setEnabled(False)
        self.exp = QPushButton('Export…'); self.exp.setEnabled(False)
        self.clr = QPushButton('Clear'); self.clr.setEnabled(False)
        for i, b in enumerate((self.iso, self.meas, self.exp, self.clr)):
            row.addWidget(b, i // 2, i % 2)
        lay.addLayout(row)
        self.iso.toggled.connect(self.isolate)
        self.meas.clicked.connect(self.measure_cluster)
        self.exp.clicked.connect(self.export_cluster)
        self.clr.clicked.connect(self.clear)
        self.up.clicked.connect(lambda: self.navigate.emit(self._p))
        self.ca.clicked.connect(lambda: self.navigate.emit(self._c[0]))
        self.cb.clicked.connect(lambda: self.navigate.emit(self._c[1]))
        self._p, self._c = -1, None

    def show_node(self, hier, k, kf, df):
        if k is None:
            self.info.setText('Click a monomer in the view to select<br>its cluster at the current level.')
            for b in (self.up, self.ca, self.cb, self.iso, self.meas, self.exp, self.clr):
                b.setEnabled(False)
            self.iso.setChecked(False)
            return
        d = hier.info(k)
        oc = {-1: 'subcluster (leaf)', 0: 'exact',
              1: 'not exact (Γ clamped or relaxed)', 2: 'ballistic fallback',
              3: 'grown by single monomers'}.get(int(d['outcome']), '?')
        n, rg = int(d['count']), d['rg']
        rows = [('cluster', f'#{k + 1}, formed in round {int(d["round"])}'), ('N', f'{n:,}'), ('R<sub>g</sub>', f'{rg:.4g} a')]
        if isinstance(kf, float) and isinstance(df, float) and rg > 0:
            rows += [('N / (k<sub>f</sub> R<sub>g</sub><sup>D<sub>f</sub></sup>)', f'{n / (kf * rg ** df):.6f}')]
        rows += [('merge', oc)]
        if d['child_a'] > 0:
            rows += [('Γ target / used', f'{d["gamma_target"]:.4g} / {d["gamma_used"]:.4g} a')]
            if 'attempts' in d:
                rows += [('attempts', f'{int(d["attempts"]):,}')]
        self.info.setText('<table>' + ''.join(f'<tr><td style="color: gray; padding-right: 10px">{a}</td><td>{b}</td></tr>' for a, b in rows) + '</table>')
        self._p, self._c = d['parent'], d['children']
        self.up.setEnabled(self._p >= 0)
        self.ca.setEnabled(self._c is not None); self.cb.setEnabled(self._c is not None and self._c[1] >= 0)
        for b in (self.iso, self.meas, self.exp, self.clr):
            b.setEnabled(True)


class MeasurePanel(QWidget):
    measure = Signal()
    open_analysis = Signal()
    open_compare = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        lay = QVBoxLayout(self)
        self.sel = SelectionCard()
        lay.addWidget(self.sel)
        top = QHBoxLayout(); top.addWidget(section_title('Measurements')); top.addStretch(1)
        self.go = QPushButton('Measure'); self.go.clicked.connect(self.measure)
        top.addWidget(self.go)
        lay.addLayout(top)
        self.status = QLabel(''); self.status.setStyleSheet('color: palette(dark)'); self.status.setWordWrap(True)
        lay.addWidget(self.status)
        self.bar = QProgressBar(); self.bar.setRange(0, 1000); self.bar.setVisible(False)
        self.bar.setFormat('%p %')
        lay.addWidget(self.bar)
        self.table = QLabel(''); self.table.setTextFormat(Qt.RichText); self.table.setWordWrap(True)
        lay.addWidget(self.table)
        self.card_mr = PlotCard('mass_radius', 'Mass–radius')
        self.card_sq = PlotCard('structure_factor', 'Structure factor')
        for c in (self.card_mr, self.card_sq):
            c.canvas.setMinimumHeight(170)
            lay.addWidget(c)
        links = QHBoxLayout()
        a = QPushButton('All measurements'); a.clicked.connect(self.open_analysis)
        b = QPushButton('Compare runs'); b.clicked.connect(self.open_compare)
        links.addWidget(a); links.addWidget(b)
        lay.addLayout(links)
        lay.addStretch(1)

    def show_results(self, entry):
        r = entry.run
        res = entry.results
        if not res:
            self.table.setText('<span style="color: gray">Not measured yet.</span>')
            for c in (self.card_mr, self.card_sq):
                c.draw({}, {})
            return
        S, T = res
        rows = [('N', f'{r.n:,}'), ('D<sub>f</sub> · k<sub>f</sub> (target)', f'{fnum(r.df, "{:.3f}")} · {fnum(r.kf, "{:.3f}")}')]
        if 'ratio' in r.info:
            try:
                xtxt = f'{float(r.info["ratio"]):g}'
            except ValueError:                      # distribution: logflat/flat in [ratio_min, 1]
                xtxt = f'{r.info["ratio"]} [{r.info.get("ratio_min", "?")}, 1]'
            rows.append(('size ratio x', xtxt))
        rows += [
                ('R<sub>g</sub>', f'{fnum(S.get("rg"))} a'), ('R<sub>out</sub>', f'{fnum(S.get("r_out"))} a'),
                ('R<sub>1</sub> : R<sub>2</sub> : R<sub>3</sub>', f'{fnum(S.get("r1"))} : {fnum(S.get("r2"))} : {fnum(S.get("r3"))}'),
                ('anisotropy R<sub>1</sub>/R<sub>3</sub>', fnum(S.get('aniso'), '{:.3f}')),
                ('filling factor φ', fnum(S.get('phi'), '{:.4g}')),
                ('contacts per monomer', fnum(S.get('contacts_mean'), '{:.4f}')),
                ('mass–radius slope', f'{fnum(S.get("mr_slope"), "{:.3f}")} ± {fnum(S.get("mr_slope_err"), "{:.3f}")}')]
        if 'tree_df_fit' in S:
            rows.append(('tree fit D<sub>f</sub> · k<sub>f</sub>', f'{fnum(S["tree_df_fit"], "{:.4f}")} · {fnum(S.get("tree_kf_fit"), "{:.3f}")}'))
        if 'prefix_df_fit' in S:
            rows.append(('prefix fit D<sub>f</sub> · k<sub>f</sub>', f'{fnum(S["prefix_df_fit"], "{:.4f}")} · {fnum(S.get("prefix_kf_fit"), "{:.3f}")}'))
        if isinstance(S.get('rh'), float) and math.isfinite(S['rh']):
            e = S.get('rh_err', 0.0)
            err = f' ± {fnum(e)}' if isinstance(e, float) and math.isfinite(e) and e > 0 else ''
            rows.append(('<span title="Kirkwood approximation (about 10-20 % for fractal aggregates); '
                         'equal monomers only">hydrodynamic radius R<sub>h</sub></span>',
                         f'{fnum(S["rh"])}{err} a · R<sub>h</sub>/R<sub>g</sub> {fnum(S.get("rh_rg"), "{:.3f}")}'))
        rows += [('S(q) slope (indicative)', fnum(S.get('sq_slope'), '{:.2f}')),
                 ('projected-area exponent D<sub>p</sub>', fnum(S.get('proj_dp'), '{:.3f}'))]
        self.table.setText('<table width="100%">' + ''.join(
            f'<tr><td style="color: gray">{a}</td><td align="right" style="font-family: {mono_family()}">{b}</td></tr>' for a, b in rows) + '</table>')
        self.card_mr.draw(S, T); self.card_sq.draw(S, T)


# ====================================================================== tabs
class AnalysisTab(QWidget):
    recompute = Signal(dict)

    def __init__(self, main, parent=None):
        super().__init__(parent)
        self.main = main
        lay = QHBoxLayout(self)
        side = QWidget(); side.setMaximumWidth(300); sl = QVBoxLayout(side)
        sl.addWidget(section_title('Settings'))
        form = QFormLayout()
        self.centres = QSpinBox(); self.centres.setRange(0, 10_000_000); self.centres.setSpecialValueText('auto'); self.centres.setValue(0)
        self.centres.setToolTip('Centre monomers for pair distances: auto = all up to N = 20000, else ~2e8/N')
        self.rmin = QDoubleSpinBox(); self.rmin.setRange(1, 1e6); self.rmin.setValue(3.0); self.rmin.setSuffix(' a')
        self.rmax = QDoubleSpinBox(); self.rmax.setRange(0.05, 10); self.rmax.setValue(0.7); self.rmax.setSuffix(' Rg')
        self.qlo = QDoubleSpinBox(); self.qlo.setRange(0.1, 1e4); self.qlo.setValue(3.0); self.qlo.setSuffix(' / Rg')
        self.qhi = QDoubleSpinBox(); self.qhi.setRange(0.001, 50); self.qhi.setDecimals(3); self.qhi.setValue(0.5); self.qhi.setSuffix(' / a')
        self.orient = QSpinBox(); self.orient.setRange(0, 1000); self.orient.setSpecialValueText('auto'); self.orient.setValue(0)
        self.px = QDoubleSpinBox(); self.px.setRange(0.02, 2); self.px.setDecimals(2); self.px.setValue(0.4); self.px.setSuffix(' a')
        form.addRow('Centres', self.centres); form.addRow('Mass–radius fit from', self.rmin); form.addRow('to', self.rmax)
        form.addRow('S(q) fit from', self.qlo); form.addRow('to', self.qhi)
        form.addRow('Orientations', self.orient); form.addRow('Pixel size', self.px)
        sl.addLayout(form)
        b = QPushButton('Recompute'); b.clicked.connect(lambda: self.recompute.emit(self.params()))
        sl.addWidget(b)
        e1 = QPushButton('Export CSV…'); e1.clicked.connect(self.export_csv); sl.addWidget(e1)
        e2 = QPushButton('Export PDF…'); e2.clicked.connect(self.export_pdf); sl.addWidget(e2)
        note = QLabel('Results are saved with the run in measure/ (same as python3 -m fastfrac.measure).')
        note.setWordWrap(True); note.setStyleSheet('color: palette(dark)'); sl.addWidget(note)
        sl.addStretch(1)
        lay.addWidget(side)
        body = QWidget(); bl = QVBoxLayout(body)
        self.head = QLabel(''); bl.addWidget(self.head)
        self.grid = FlowGrid(400)
        self.cards = {}
        for key, title, *_ in plotting.PLOTS:
            c = PlotCard(key, title); c.clicked.connect(self.detail)
            self.cards[key] = c; self.grid.add(c)
        bl.addWidget(self.grid)
        self.rounds = QTableWidget(); self.rounds.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.rounds.setMinimumHeight(260)
        bl.addWidget(Collapsible('Merge rounds', self.rounds))
        bl.addStretch(1)
        self.scroll = drawer_scroll(body)
        lay.addWidget(self.scroll, 1)

    def params(self):
        return dict(centres=self.centres.value() or None, orientations=self.orient.value() or None, px=self.px.value(),
                    mr_window=(self.rmin.value(), self.rmax.value()), sq_window=(self.qlo.value(), self.qhi.value()))

    def show_results(self, entry):
        self.entry = entry
        r = entry.run
        self.head.setText(f'<b>{entry.label}</b> &nbsp; <span style="color: gray">{entry.path}</span>')
        S, T = entry.results or ({}, {})
        for c in self.cards.values():
            c.draw(S, T)
        rows = T.get('tree_rounds', [])
        keys = ['round', 'nodes', 'mean_n', 'exact', 'relaxed', 'ballistic', 'attempts_mean', 'attempts_max']
        self.rounds.setColumnCount(len(keys)); self.rounds.setRowCount(len(rows))
        self.rounds.setHorizontalHeaderLabels(['round', 'clusters', 'mean N', 'exact', 'relaxed', 'ballistic', 'attempts mean', 'attempts max'])
        for i, row in enumerate(rows):
            for j, k in enumerate(keys):
                v = row.get(k)
                self.rounds.setItem(i, j, QTableWidgetItem('' if v is None else (f'{v:,.0f}' if k != 'attempts_mean' else f'{v:.1f}')))
        self.rounds.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)

    def detail(self, key):
        e = getattr(self, 'entry', None)
        if not e or not e.results:
            return
        S, T = e.results
        win = S.get('mr_window') if key == 'mass_radius' else S.get('sq_window') if key == 'structure_factor' else None
        d = PlotDetail(key, S, T, tuple(win) if isinstance(win, tuple) else None, self)
        d.window_changed.connect(self._use_window)
        d.show()

    def _use_window(self, key, lo, hi):
        rg = self.entry.results[0].get('rg', 1.0)
        if key == 'mass_radius':
            self.rmin.setValue(lo); self.rmax.setValue(hi / rg)
        elif key == 'structure_factor':
            self.qlo.setValue(lo * rg); self.qhi.setValue(hi)
        self.main.statusBar().showMessage('Fit window set; press Recompute to apply it', 6000)

    def export_csv(self):
        e = getattr(self, 'entry', None)
        if e and e.results:
            d = QFileDialog.getExistingDirectory(self, 'Export measurements to folder')
            if d:
                M.write_results(d, *e.results)

    def export_pdf(self):
        e = getattr(self, 'entry', None)
        if e and e.results:
            p, _ = QFileDialog.getSaveFileName(self, 'Export plots', 'measure.pdf', 'PDF (*.pdf);;PNG (*.png);;SVG (*.svg)')
            if p:
                M.plot_results(p, *e.results)


class EnsembleEntry:
    """An ensemble (aggregates differing only in the seed) as one row of the comparison:
    mean and standard error of each measure, mean curves with the spread over the seeds."""

    def __init__(self, path, entries):
        self.path = path
        self.members = [e for e in entries if e.results]
        self.compare = True
        S0 = self.members[0].results[0] if self.members else {}
        info = self.members[0].run.info if self.members and self.members[0].run else {}
        self.n = int(S0.get('n', 0) or (self.members[0].run.n if self.members else 0))
        self.df = float(info.get('df', S0.get('df', float('nan'))))
        self.kf = float(info.get('kf', float('nan')))
        self.sigma_g = float(info.get('sigma_g', 1.0) or 1.0)
        self.method = info.get('method', '')
        seeds = sorted(int(e.run.info.get('seed', 0)) for e in self.members if e.run)
        self.seeds = (seeds[0], seeds[-1]) if seeds else (0, 0)
        sg = f' · σg {self.sigma_g:g}' if self.sigma_g > 1 else ''
        self.label = (f'ensemble · {self.method} · Df {self.df:.2f}{sg} · seeds {self.seeds[0]}–{self.seeds[1]} · '
                      f'N {self.n:,}')
        self.stats = {}
        keys = {k for e in self.members for k, v in e.results[0].items() if isinstance(v, (int, float))}
        for k in keys:
            v = np.array([e.results[0][k] for e in self.members if isinstance(e.results[0].get(k), (int, float))
                          and math.isfinite(e.results[0][k])], float)
            if len(v):
                sd = float(v.std(ddof=1)) if len(v) > 1 else 0.0
                self.stats[k] = (float(v.mean()), sd / math.sqrt(len(v)), sd)
        self.curves = {}
        for name, xc, yc in (('mass_radius', 0, 1), ('structure_factor', 0, 2)):
            cs = [e.results[1][name] for e in self.members if name in e.results[1]]
            cs = [c[(c[:, xc] > 0) & (c[:, yc] > 0)] for c in cs]
            cs = [c for c in cs if len(c) > 1]
            if not cs:
                continue
            lo = max(c[:, xc].min() for c in cs); hi = min(c[:, xc].max() for c in cs)
            if not hi > lo:
                continue
            x = np.geomspace(lo, hi, 200)
            ys = np.array([np.exp(np.interp(np.log(x), np.log(c[:, xc]), np.log(c[:, yc]))) for c in cs])
            self.curves[name] = (x, ys.mean(0), ys.std(0, ddof=1) if len(ys) > 1 else np.zeros_like(x))

    def value(self, k):
        return self.stats.get(k, (float('nan'), 0.0, 0.0))


class CompareTab(QWidget):
    COLS = [('run', None), ('N', 'n'), ('target Df', 'df'), ('mass–radius slope', 'mr_slope'), ('tree/prefix Df', None),
            ('S(q) slope', 'sq_slope'), ('R1/R3', 'aniso'), ('φ', 'phi'), ('contacts', 'contacts_mean'), ('Dp', 'proj_dp')]

    def __init__(self, main, parent=None):
        super().__init__(parent)
        self.main = main
        lay = QHBoxLayout(self)
        left = QWidget(); ll = QVBoxLayout(left)
        top = QHBoxLayout(); top.addWidget(section_title('Runs')); top.addStretch(1)
        mall = QPushButton('Measure unmeasured'); mall.clicked.connect(self.main.measure_unmeasured)
        exp = QPushButton('Export table…'); exp.clicked.connect(self.export)
        top.addWidget(mall); top.addWidget(exp)
        ll.addLayout(top)
        self.table = QTableWidget(); self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.itemChanged.connect(lambda *_: self.draw())
        ll.addWidget(self.table, 1)
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure
        self.fig = Figure(figsize=(10, 3.6), dpi=100, layout='constrained')
        self.canvas = FigureCanvasQTAgg(self.fig); self.canvas.setMinimumHeight(320)
        ll.addWidget(self.canvas, 1)
        lay.addWidget(left, 1)
        lay.addWidget(self._ensemble_panel())
        self.ensembles = []
        self._rows = []

    def add_ensemble(self, ens):
        """Show an ensemble as a row of the table (replacing an earlier one of the same folder)."""
        self.ensembles = [x for x in self.ensembles if x.path != ens.path] + [ens]
        self.refresh()

    # --- runs table and overlays
    def refresh(self):
        runs = self.main.entries
        self._rows = list(runs) + list(self.ensembles)
        self.table.blockSignals(True)
        self.table.setColumnCount(len(self.COLS)); self.table.setRowCount(len(self._rows))
        self.table.setHorizontalHeaderLabels([c[0] for c in self.COLS])
        for i, e in enumerate(runs):
            if e._run is None:                   # still loading
                self.table.setItem(i, 0, QTableWidgetItem(os.path.basename(e.path) + ' (loading)'))
                continue
            S = e.results[0] if e.results else {}
            it = QTableWidgetItem(e.label + (UNSAVED_MARK if e.unsaved else ''))
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Checked if getattr(e, 'compare', True) else Qt.Unchecked)
            it.setToolTip(e.path + (UNSAVED_TIP if e.unsaved else ''))
            self.table.setItem(i, 0, it)
            vals = [f'{e.run.n:,}', fnum(e.run.df, '{:.3f}'),
                    f'{fnum(S.get("mr_slope"), "{:.3f}")} ± {fnum(S.get("mr_slope_err"), "{:.3f}")}' if S else '–',
                    fnum(S.get('tree_df_fit', S.get('prefix_df_fit')), '{:.4f}'), fnum(S.get('sq_slope'), '{:.2f}'),
                    fnum(S.get('aniso'), '{:.3f}'), fnum(S.get('phi'), '{:.3g}'), fnum(S.get('contacts_mean'), '{:.4f}'),
                    fnum(S.get('proj_dp'), '{:.3f}')]
            for j, v in enumerate(vals, 1):
                self.table.setItem(i, j, QTableWidgetItem(v))
        for i, ens in enumerate(self.ensembles, len(runs)):
            it = QTableWidgetItem(ens.label); it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Checked if ens.compare else Qt.Unchecked)
            f = it.font(); f.setItalic(True); it.setFont(f)
            it.setToolTip(f'{len(ens.members)} aggregates in {ens.path}; values: mean ± standard error of the mean')
            self.table.setItem(i, 0, it)

            def pm(k, fmt):
                m, se, _ = ens.value(k)
                if not math.isfinite(m):
                    return '–'
                if se <= 1e-9 * max(abs(m), 1e-300):     # the same in every aggregate (e.g. exact by construction)
                    return fnum(m, fmt)
                return f'{fnum(m, fmt)} ± {fnum(se, fmt)}'
            tree = 'tree_df_fit' if 'tree_df_fit' in ens.stats else 'prefix_df_fit'
            vals = [f'{ens.n:,} ×{len(ens.members)}', fnum(ens.df, '{:.3f}'), pm('mr_slope', '{:.3f}'),
                    pm(tree, '{:.4f}'), pm('sq_slope', '{:.2f}'), pm('aniso', '{:.3f}'), pm('phi', '{:.3g}'),
                    pm('contacts_mean', '{:.4f}'), pm('proj_dp', '{:.3f}')]
            for j, v in enumerate(vals, 1):
                self.table.setItem(i, j, QTableWidgetItem(v))
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self.table.blockSignals(False)
        self.draw()

    def draw(self):
        self.fig.clear()
        a1 = self.fig.add_subplot(121); a2 = self.fig.add_subplot(122)
        styles = ['-', '--', ':', '-.']
        k = 0
        for i, e in enumerate(self._rows):
            it = self.table.item(i, 0)
            if it is None or it.checkState() != Qt.Checked:
                continue
            if isinstance(e, EnsembleEntry):
                e.compare = True
                ls = styles[k % 4]; k += 1
                for ax, name in ((a1, 'mass_radius'), (a2, 'structure_factor')):
                    if name in e.curves:
                        x, m, sd = e.curves[name]
                        ln, = ax.loglog(x, m, ls, lw=2.6, label=e.label)
                        ax.fill_between(x, np.maximum(m - sd, m * 1e-3), m + sd, color=ln.get_color(), alpha=0.15, lw=0)
                continue
            if e._run is None or not e.results:
                continue
            S, T = e.results
            ls = styles[k % 4]; k += 1
            a1.loglog(T['mass_radius'][:, 0], T['mass_radius'][:, 1], ls, lw=1.5, label=e.label)
            a2.loglog(T['structure_factor'][:, 0], T['structure_factor'][:, 2], ls, lw=1.5, label=e.label)
        for i, e in enumerate(self._rows):                     # remember unticked ensembles
            it = self.table.item(i, 0)
            if isinstance(e, EnsembleEntry) and it is not None:
                e.compare = it.checkState() == Qt.Checked
        a1.set(xlabel='r / a', ylabel='⟨N(r)⟩', title='Mass–radius')
        a2.set(xlabel='q a', ylabel='S(q) / N', title='Structure factor')
        if k:                                             # axis limit only with curves (empty: no warning)
            a1.set_xlim(left=1)
            a1.legend(fontsize=8)
        self.canvas.draw_idle()

    def _ask_unsaved(self, n):
        """The table names each run by its folder: ask what to do about runs that are not saved.
        Returns 'save', 'export' or None (cancel)."""
        box = QMessageBox(QMessageBox.Question, 'Export table',
                          f'{n} run{"s are" if n > 1 else " is"} not saved: the folder named in the table '
                          'is deleted when the viewer quits.', parent=self)
        save = box.addButton(f'Save {"them" if n > 1 else "it"} first', QMessageBox.AcceptRole)
        anyway = box.addButton('Export anyway', QMessageBox.DestructiveRole)
        box.addButton(QMessageBox.Cancel)
        box.exec()
        return 'save' if box.clickedButton() is save else 'export' if box.clickedButton() is anyway else None

    def export(self):
        unsaved = [e for e in self.main.entries if e.unsaved]
        if unsaved:
            r = self._ask_unsaved(len(unsaved))
            if r is None or (r == 'save' and not all([self.main.save_entry(e) for e in unsaved])):
                return
        p, _ = QFileDialog.getSaveFileName(self, 'Export table', 'runs.csv', 'CSV (*.csv)')
        if not p:
            return
        keys = ['n', 'df', 'kf', 'rg', 'rh', 'rh_rg', 'aniso', 'phi', 'contacts_mean', 'mr_slope', 'mr_slope_err', 'tree_df_fit',
                'prefix_df_fit', 'sq_slope', 'proj_dp']
        with open(p, 'w') as f:
            f.write('path,aggregates,' + ','.join(keys) + ',' + ','.join(k + '_sem' for k in keys) + '\n')
            for e in self.main.entries:
                S = e.results[0] if e.results else {}
                f.write(e.path + ',1,' + ','.join(str(S.get(k, '')) for k in keys) + ',' * len(keys) + '\n')
            for ens in self.ensembles:
                f.write(ens.path + f',{len(ens.members)},' + ','.join(str(ens.value(k)[0]) for k in keys) + ','
                        + ','.join(str(ens.value(k)[1]) for k in keys) + '\n')

    # --- ensembles
    def _ensemble_panel(self):
        w = QWidget(); w.setMaximumWidth(340); l = QVBoxLayout(w)
        l.addWidget(section_title('Ensemble'))
        t = QLabel('Many aggregates with the settings of the Build panel (N below), differing only in the seed. '
                   'Shows the mean (± its error) and the spread over the seeds, and adds the ensemble to the '
                   'table and plots on the left.')
        t.setWordWrap(True); t.setStyleSheet('color: palette(dark)'); l.addWidget(t)
        form = QFormLayout()
        self.s0 = QSpinBox(); self.s0.setRange(0, 2_147_483_647); self.s0.setValue(1)
        self.s1 = QSpinBox(); self.s1.setRange(0, 2_147_483_647); self.s1.setValue(20)
        self.en = QSpinBox(); self.en.setRange(1, 2_000_000_000); self.en.setValue(5000); self.en.setGroupSeparatorShown(True)
        form.addRow('First seed', self.s0); form.addRow('Last seed', self.s1); form.addRow('Monomers N', self.en)
        l.addLayout(form)
        row = QHBoxLayout()
        b = QPushButton('Build ensemble'); b.clicked.connect(self.main.build_ensemble)
        o = QPushButton('Open ensemble…'); o.clicked.connect(self.main.open_ensemble)
        row.addWidget(b); row.addWidget(o); l.addLayout(row)
        self.ens_bar = QProgressBar(); self.ens_msg = QLabel(''); self.ens_msg.setWordWrap(True)
        l.addWidget(self.ens_bar); l.addWidget(self.ens_msg)
        self.ens_table = QLabel('<span style="color: gray">No ensemble yet.</span>'); self.ens_table.setTextFormat(Qt.RichText)
        self.ens_table.setWordWrap(True)
        l.addWidget(self.ens_table)
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure
        self.ens_fig = Figure(figsize=(3.2, 2.4), dpi=100, layout='constrained')
        self.ens_canvas = FigureCanvasQTAgg(self.ens_fig); self.ens_canvas.setMinimumHeight(200)
        l.addWidget(self.ens_canvas)
        l.addStretch(1)
        return w

    def show_ensemble(self, name, rows, ens=None):
        keys = [('mr_slope', 'mass–radius slope'), ('tree_df_fit', 'tree Df'), ('prefix_df_fit', 'prefix Df'),
                ('aniso', 'R1/R3'), ('phi', 'φ'), ('contacts_mean', 'contacts'), ('rh_rg', 'R_h/R_g'),
                ('sq_slope', 'S(q) slope'),
                ('proj_dp', 'Dp')]
        html = f'<b>{name}</b> · {len(rows)} aggregates'
        if ens is not None:
            sg = f', σ<sub>g</sub> {ens.sigma_g:g}' if ens.sigma_g > 1 else ''
            html += (f'<br><span style="color: gray">{ens.method}, N {ens.n:,}, D<sub>f</sub> {ens.df:g}, '
                     f'k<sub>f</sub> {ens.kf:.3g}{sg}, seeds {ens.seeds[0]}–{ens.seeds[1]}</span>')
        html += ('<table width="100%"><tr><td></td><td align="right" style="color: gray">mean ± error</td>'
                 '<td align="right" style="color: gray">spread</td></tr>')
        for k, lab in keys:
            v = np.array([r[k] for r in rows if k in r and isinstance(r[k], float) and math.isfinite(r[k])])
            if len(v):
                sd = v.std(ddof=1) if len(v) > 1 else 0.0
                same = sd <= 1e-9 * max(abs(v.mean()), 1e-300)
                html += (f'<tr><td style="color: gray">{lab}</td><td align="right" style="font-family: {mono_family()}">'
                         + (f'{v.mean():.4g}' if same else f'{v.mean():.4g} ± {sd / math.sqrt(len(v)):.2g}') + '</td>'
                         f'<td align="right" style="font-family: {mono_family()}">{"–" if same else f"{sd:.2g}"}</td></tr>')
        self.ens_table.setText(html + '</table>')
        self.ens_fig.clear()
        ax = self.ens_fig.add_subplot(111)
        an = [r['aniso'] for r in rows if 'aniso' in r and isinstance(r['aniso'], (int, float)) and math.isfinite(r['aniso'])]
        nbad = sum(1 for r in rows if not (isinstance(r.get('aniso'), (int, float)) and math.isfinite(r['aniso'])
                                            and math.isfinite(r.get('rg', float('nan')))))
        if nbad:
            self.ens_table.setText(self.ens_table.text() + f'<p style="color: #8A3A08"><b>{nbad} aggregate(s) with invalid '
                                   'geometry</b> (non-finite coordinates or R<sub>g</sub>): check one with '
                                   'tests/check_run.py</p>')
        if an:
            ax.hist(an, bins=max(5, int(len(an) ** 0.5)), color='#2459C9')
        ax.set(xlabel='R1/R3', ylabel='aggregates', title='Anisotropy distribution')
        self.ens_canvas.draw_idle()


# ====================================================================== main window
class MainWindow(QMainWindow):
    def __init__(self, paths=()):
        super().__init__()
        self.setWindowTitle('FastFrac')
        self.settings = QSettings('FastFrac', 'viewer')
        self.workspace = self.settings.value('workspace', os.path.join(os.path.expanduser('~'), 'fastfrac-runs'))
        self.entries, self.current, self.job, self._threads = [], None, None, []
        self._sessions = {}                       # this session's scratch folders: path -> QLockFile
        self._clean_scratch()
        self._build_ui()
        scr = QApplication.primaryScreen().availableGeometry() if QApplication.primaryScreen() else None
        if scr is not None:
            self.resize(int(min(1600, 0.92 * scr.width())), int(min(1000, 0.9 * scr.height())))
            if scr.width() < 1300:
                self.act_right.setChecked(False)        # small screen: measurements panel starts hidden
        else:
            self.resize(1280, 800)
        if not find_builder():
            self.statusBar().showMessage('bin/fastfrac not found: run make in the repository, or set FASTFRAC_BIN', 0)
        # load command-line runs only once the event loop runs: loading during
        # construction leaves the window dead on macOS (never activatable, no
        # title-bar buttons; File -> Open after startup was always fine)
        if paths:
            QTimer.singleShot(0, lambda: [self.add_run(p, select=True) for p in paths])

    # ------------------------------------------------------------ layout
    def _build_ui(self):
        tb = self.addToolBar('Main'); tb.setMovable(False)
        # own look for toolbar buttons: platform styles draw checked buttons as dark blocks
        tb.setStyleSheet(
            'QToolBar { spacing: 4px; }'
            'QToolBar::separator { width: 1px; background: palette(mid); margin: 4px 7px; }'
            'QToolButton { padding: 3px 9px; border: 1px solid transparent; border-radius: 5px; }'
            'QToolButton:hover { background: rgba(128, 128, 128, 0.14); }'
            'QToolButton:checked { background: rgba(36, 89, 201, 0.16); border: 1px solid rgba(36, 89, 201, 0.55); }'
            'QToolButton:checked:hover { background: rgba(36, 89, 201, 0.24); }'
            'QToolButton:pressed { background: rgba(36, 89, 201, 0.30); }')
        a = QAction('Open run…', self); a.setShortcut(QKeySequence.Open); a.triggered.connect(self.open_run); tb.addAction(a)
        a = QAction('Open folder of runs…', self); a.triggered.connect(self.open_folder); tb.addAction(a)
        tb.addSeparator()
        self.act_left = QAction('Parameters panel', self, checkable=True, checked=True); self.act_left.setShortcut('Ctrl+[')
        self.act_right = QAction('Measurements panel', self, checkable=True, checked=True); self.act_right.setShortcut('Ctrl+]')
        self.act_left.setToolTip('Show or hide the parameters drawer (Ctrl+[)')
        self.act_right.setToolTip('Show or hide the measurements drawer (Ctrl+])')
        tb.addAction(self.act_left); tb.addAction(self.act_right)
        self.act_dark = QAction('Dark background', self, checkable=True, checked=self.settings.value('dark', 'true') == 'true')
        tb.addAction(self.act_dark)
        tb.addSeparator()
        tb.addWidget(QLabel(' Threads '))
        self.threads = QSpinBox(); self.threads.setRange(0, 4096)
        n, why = auto_threads()
        self.auto_n = n
        self.threads.setSpecialValueText(f'Auto · {n}'); self.threads.setValue(0); self.threads.setMinimumWidth(90)
        self.threads.setToolTip(f'Auto = {n} ({why}). Results do not depend on the number of threads.')
        tb.addWidget(self.threads)
        tb.addSeparator()
        tb.addWidget(QLabel(' Workspace '))
        self.ws_label = QPushButton(self.workspace); self.ws_label.setFlat(True); self.ws_label.clicked.connect(self.choose_workspace)
        tb.addWidget(self.ws_label)

        self.tabs = QTabWidget(); self.setCentralWidget(self.tabs)
        # tab 1
        t1 = QWidget(); l1 = QHBoxLayout(t1); l1.setContentsMargins(4, 4, 4, 4)
        self.split = QSplitter(Qt.Horizontal)
        left = QWidget(); ll = QVBoxLayout(left); ll.setContentsMargins(0, 0, 0, 0)
        self.build = BuildPanel(); ll.addWidget(self.build)
        self.build.save.clicked.connect(self.save_current)
        rl = QHBoxLayout(); rl.addWidget(section_title('Runs')); rl.addStretch(1); ll.addLayout(rl)
        self.runs = QListWidget(); self.runs.currentRowChanged.connect(self._select_row)
        ll.addWidget(self.runs, 1)
        lscroll = drawer_scroll(left, 300)
        lscroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.view = ViewPanel()
        self.meas = MeasurePanel()
        rscroll = drawer_scroll(self.meas, 320)
        rscroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.split.addWidget(lscroll); self.split.addWidget(self.view); self.split.addWidget(rscroll)
        self.split.setStretchFactor(1, 1); self.split.setSizes([330, 660, 340])
        l1.addWidget(self.split)
        self.tabs.addTab(t1, 'Build && view')
        self.analysis = AnalysisTab(self); self.tabs.addTab(self.analysis, 'Analysis')
        self.compare = CompareTab(self); self.tabs.addTab(self.compare, 'Compare runs')
        self.lscroll, self.rscroll = lscroll, rscroll

        self.act_left.toggled.connect(lscroll.setVisible)
        self.act_right.toggled.connect(rscroll.setVisible)
        # edge buttons: arrow shows what a click does (hide when open, show when closed)
        sc_l = self.act_left.shortcut().toString(QKeySequence.NativeText)
        sc_r = self.act_right.shortcut().toString(QKeySequence.NativeText)

        def arrows(*_):
            l, r = self.act_left.isChecked(), self.act_right.isChecked()
            self.view.left_btn.setText('◀' if l else '▶')
            self.view.left_btn.setToolTip(('Hide' if l else 'Show') + f' the parameters panel ({sc_l})')
            self.view.right_btn.setText('▶' if r else '◀')
            self.view.right_btn.setToolTip(('Hide' if r else 'Show') + f' the measurements panel ({sc_r})')
        self.view.left_btn.clicked.connect(self.act_left.toggle)
        self.view.right_btn.clicked.connect(self.act_right.toggle)
        self.act_left.toggled.connect(arrows); self.act_right.toggled.connect(arrows)
        arrows()
        # dragging a divider to the edge collapses the panel; keep the actions in step
        self.split.setChildrenCollapsible(True)
        self.split.setCollapsible(1, False)
        self.split.splitterMoved.connect(self._splitter_moved)
        self._menus()
        self.act_dark.toggled.connect(self._theme)
        self._theme(self.act_dark.isChecked())
        self.build.build.connect(self.start_build)
        self.build.cancel.clicked.connect(lambda: self.job and self.job.cancel())
        self.view.picked.connect(self._picked)
        self.view.message.connect(lambda m: self.statusBar().showMessage(m, 6000))
        s = self.meas.sel
        s.navigate.connect(self._select_node); s.isolate.connect(lambda on: self.view._do(lambda: self.view.scene.set_isolated(on)))
        s.clear.connect(lambda: self._select_node(None)); s.measure_cluster.connect(self.measure_cluster)
        s.export_cluster.connect(self.export_cluster)
        self.meas.measure.connect(lambda: self.measure([self.current], self.analysis.params()))
        self.meas.open_analysis.connect(lambda: self.tabs.setCurrentWidget(self.analysis))
        self.meas.open_compare.connect(lambda: self.tabs.setCurrentWidget(self.compare))
        for c in (self.meas.card_mr, self.meas.card_sq):
            c.clicked.connect(self.analysis.detail)
        self.analysis.recompute.connect(lambda p: self.current and self.measure([self.current], p))

    def _splitter_moved(self, *_):
        s = self.split.sizes()
        for act, size in ((self.act_left, s[0]), (self.act_right, s[2])):
            if size == 0 and act.isChecked():
                act.blockSignals(True); act.setChecked(False); act.blockSignals(False)
            elif size > 0 and not act.isChecked():
                act.blockSignals(True); act.setChecked(True); act.blockSignals(False)
        l, r = self.act_left.isChecked(), self.act_right.isChecked()
        self.view.left_btn.setText('◀' if l else '▶'); self.view.right_btn.setText('▶' if r else '◀')

    def _menus(self):
        mb = self.menuBar()
        f = mb.addMenu('&File')
        a = QAction('Open run…', self); a.setShortcut(QKeySequence.Open); a.triggered.connect(self.open_run); f.addAction(a)
        a = QAction('Open folder of runs…', self); a.triggered.connect(self.open_folder); f.addAction(a)
        a = QAction('Open ensemble…', self); a.triggered.connect(lambda: self.open_ensemble()); f.addAction(a)
        f.addSeparator()
        self.act_save = QAction('Save run to workspace', self); self.act_save.setShortcut(QKeySequence.Save)
        self.act_save.triggered.connect(self.save_current); self.act_save.setEnabled(False); f.addAction(self.act_save)
        self.act_keep = QAction('Keep every build', self, checkable=True,
                                checked=self.settings.value('keep_builds', 'false') == 'true')
        self.act_keep.setToolTip('Write every build into the workspace. Off: builds are temporary until saved.')
        self.act_keep.toggled.connect(lambda on: self.settings.setValue('keep_builds', 'true' if on else 'false'))
        f.addAction(self.act_keep); f.setToolTipsVisible(True)
        f.addSeparator()
        a = QAction('Workspace for new runs…', self); a.triggered.connect(self.choose_workspace); f.addAction(a)
        f.addSeparator()
        a = QAction('Quit', self); a.setShortcut(QKeySequence.Quit); a.triggered.connect(self.close); f.addAction(a)
        v = mb.addMenu('&View')
        v.addAction(self.act_left); v.addAction(self.act_right)
        v.addSeparator()
        v.addAction(self.act_dark)
        for a in (self.view.cb_rg, self.view.cb_com, self.view.cb_ax, self.view.cb_sb, self.view.cb_par):
            v.addAction(a)
        v.addSeparator()
        for k, text in ((0, 'Reset view'), (1, 'Look along principal axis 1'), (2, 'Look along principal axis 2'),
                        (3, 'Look along principal axis 3')):
            a = QAction(text, self); a.setShortcut(f'Alt+{k}')
            a.triggered.connect((lambda kk: lambda: self.view._do(self.view.scene.reset_view if kk == 0 else
                                                                   (lambda: self.view.scene.view_axis(kk))))(k))
            v.addAction(a)
        t = mb.addMenu('&Tabs')
        for i, name in enumerate(('Build && view', 'Analysis', 'Compare runs')):
            a = QAction(name.replace('&&', '&&'), self); a.setShortcut(f'Ctrl+{i + 1}')
            a.triggered.connect((lambda ii: lambda: self.tabs.setCurrentIndex(ii))(i)); t.addAction(a)

    def _theme(self, dark):
        self.settings.setValue('dark', 'true' if dark else 'false')
        self.view._do(lambda: self.view.scene.set_theme('dark' if dark else 'light'))

    def thread_count(self):
        return self.threads.value() or self.auto_n

    # ------------------------------------------------------------ runs
    def add_run(self, path, select=False, measure=False):
        """Add a run to the session. Reading only run.txt here; the data is loaded in a
        worker thread when the run is shown."""
        path = os.path.abspath(path)
        for i, e in enumerate(self.entries):
            if e.path == path:
                if select:
                    self.runs.setCurrentRow(i)
                return e
        try:
            e = RunEntry(path)
            from .io import read_kv
            info = read_kv(os.path.join(path, 'run.txt'))
        except Exception as ex:              # noqa: BLE001
            QMessageBox.warning(self, 'Open run', f'Cannot read {path}:\n{ex}')
            return None
        e.measure_when_loaded = measure
        e.unsaved = self._scratch_top(path) is not None
        self.entries.append(e)
        df = float(info.get('df', 'nan')); n = int(info.get('n', 0))
        e.list_text = f'{info.get("method", "?")} · Df {df:.2f} · seed {info.get("seed", "?")} · N {n:,}'
        self.runs.addItem(QListWidgetItem())
        self._mark(e)
        if select:
            self.runs.setCurrentRow(len(self.entries) - 1)
        else:
            self._load(e, show=False)
        return e

    def _load(self, e, show=True):
        """Prepare a run in a worker thread; show it when done (if still selected)."""
        if getattr(e, 'loading', False):
            return
        e.loading = True
        try:
            from .io import read_kv
            n = int(read_kv(os.path.join(e.path, 'run.txt')).get('n', 0))
        except OSError:
            n = 0
        if show:
            self.view.status.setText(f'loading {n:,} monomers…')
            self.statusBar().showMessage(f'loading {e.path} …')
            QApplication.setOverrideCursor(Qt.BusyCursor)
        e.show_when_loaded = show
        th = QThread(self); w = LoadWorker(e, self.view.level.value()); w.moveToThread(th)
        th.started.connect(w.run)
        # bound methods of the window: Qt delivers them in the main thread (a lambda would
        # run in the worker thread, and VTK / Qt widgets must not be touched there)
        w.done.connect(self._loaded)
        w.done.connect(th.quit)
        job = (th, w)
        th.finished.connect(lambda: self._threads.remove(job))
        self._threads.append(job)
        th.start()

    def _loaded(self, e, err):
        show = getattr(e, 'show_when_loaded', False)
        e.loading = False
        if show:
            QApplication.restoreOverrideCursor()
        if err is not None:
            self.statusBar().showMessage(f'cannot load {e.path}: {err}', 0)
            return
        self.compare.refresh()
        if show and e is self.current:
            self._show(e)
        if getattr(e, 'measure_when_loaded', False):
            e.measure_when_loaded = False
            self.measure([e], self.analysis.params())

    def _show(self, e):
        self.statusBar().showMessage('creating the 3-D view…')
        QApplication.processEvents()
        self.view.set_entry(e)
        self.meas.sel.show_node(None, None, 1, 1)
        self.meas.show_results(e)
        self.analysis.show_results(e)
        self.setWindowTitle(f'FastFrac – {e.label}')
        self.statusBar().clearMessage()
        self._update_save()

    def _select_row(self, i):
        if 0 <= i < len(self.entries):
            self.current = self.entries[i]
            e = self.current
            self._update_save()
            if e._run is not None and hasattr(e, 'gyr'):
                self._show(e)
            else:
                self._load(e, show=True)

    def open_run(self):
        d = QFileDialog.getExistingDirectory(self, 'Open run directory', self.workspace)
        if d:
            if os.path.exists(os.path.join(d, 'batch.txt')):
                self.open_ensemble(d)
            else:
                self.add_run(d, select=True)

    def open_folder(self):
        d = QFileDialog.getExistingDirectory(self, 'Open all runs in folder', self.workspace)
        if d:
            for sub in sorted(os.listdir(d)):
                if os.path.exists(os.path.join(d, sub, 'run.txt')):
                    self.add_run(os.path.join(d, sub))

    def choose_workspace(self):
        d = QFileDialog.getExistingDirectory(self, 'Workspace for new runs', self.workspace)
        if d:
            self.workspace = d; self.ws_label.setText(d); self.settings.setValue('workspace', d)

    def _memory_ok(self, n, what):
        """Ask before a build whose estimated peak memory exceeds 80 % of the available memory."""
        from .threads import available_memory, BYTES_PER_MONOMER
        mem = available_memory()
        need = BYTES_PER_MONOMER * n * (1.6 if self.build.sigma.value() > 1.0 else 1.0)
        if not mem or need <= 0.8 * mem:
            return True
        r = QMessageBox.question(self, 'Not enough memory?',
                                 f'Building {what} (N = {n:,}) needs an estimated {need / 1e9:.0f} GB; '
                                 f'{mem / 1e9:.0f} GB are available. The build may swap heavily or be stopped '
                                 'by the system. Build anyway?')
        return r == QMessageBox.Yes

    def _measure_memory_ok(self, entries):
        """Ask before measuring when the largest aggregate's estimated extra memory exceeds 80 % of
        the available memory (measurements run one aggregate at a time)."""
        from .threads import available_memory, MEASURE_BYTES_PER_MONOMER
        sizes = []
        for e in entries:                         # N from run.txt: do not load positions just for this
            n = 0
            try:
                for line in open(os.path.join(e.path, 'run.txt')):
                    if line.startswith('n ='):
                        n = int(float(line.split('=', 1)[1])); break
            except (OSError, ValueError, AttributeError):
                run = getattr(e, '_run', None)
                n = len(run.rad) if run is not None else 0
            sizes.append(n)
        n = max(sizes) if sizes else 0
        mem = available_memory()
        need = MEASURE_BYTES_PER_MONOMER * n
        if not mem or not n or need <= 0.8 * mem:
            return True
        r = QMessageBox.question(self, 'Not enough memory?',
                                 f'Measuring an aggregate of N = {n:,} needs an estimated {need / 1e9:.0f} GB in '
                                 f'addition to the viewer; {mem / 1e9:.0f} GB are available. The measurement may swap '
                                 'heavily and take very long. For large aggregates, measuring from the command line '
                                 '(python3 -m fastfrac.measure RUNDIR) avoids the viewer\'s own memory. Measure anyway?')
        return r == QMessageBox.Yes

    def _new_dir(self, name):
        os.makedirs(self.workspace, exist_ok=True)
        p = os.path.join(self.workspace, name); k = 2
        while os.path.exists(p):
            p = os.path.join(self.workspace, f'{name}_{k}'); k += 1
        return p

    # ------------------------------------------------------------ unsaved builds
    # A build goes to <workspace>/unsaved/session_<pid>/<name> unless File > Keep every build is
    # on. Save run moves it into the workspace; what is left is deleted when the viewer quits. A
    # session folder is locked while its viewer runs, so the folders of a crashed viewer (and
    # only those) are removed at the next start.
    SCRATCH = 'unsaved'

    def _scratch_roots(self):
        v = self.settings.value('scratch_roots', [])
        return [v] if isinstance(v, str) else list(v or [])

    def _session_dir(self):
        """This session's scratch folder in the current workspace, created and locked on first use."""
        root = os.path.join(os.path.abspath(self.workspace), self.SCRATCH)
        d = os.path.join(root, f'session_{os.getpid()}')
        if d not in self._sessions:
            os.makedirs(d, exist_ok=True)
            lock = QLockFile(os.path.join(d, 'lock')); lock.setStaleLockTime(0); lock.tryLock(0)
            self._sessions[d] = lock
            roots = self._scratch_roots()
            if root not in roots:                # remembered: cleaned at the next start even if the workspace changes
                self.settings.setValue('scratch_roots', roots + [root])
        return d

    def _clean_scratch(self):
        """Remove the scratch folders of sessions that no longer run (a crash left them behind)."""
        roots = self._scratch_roots()
        here = os.path.join(os.path.abspath(self.workspace), self.SCRATCH)
        keep = []
        for root in dict.fromkeys(roots + [here]):
            try:
                subs = os.listdir(root)
            except OSError:
                continue
            for sub in subs:
                d = os.path.join(root, sub)
                if not (sub.startswith('session_') and sub[8:].isdigit() and os.path.isdir(d)) or d in self._sessions:
                    continue
                lock = QLockFile(os.path.join(d, 'lock')); lock.setStaleLockTime(0)
                if lock.tryLock(0):               # not held by a running viewer
                    lock.unlock()
                    shutil.rmtree(d, ignore_errors=True)
            try:
                os.rmdir(root)                    # only if empty
            except OSError:
                keep.append(root)
        if keep != roots:
            self.settings.setValue('scratch_roots', keep)

    def _drop_scratch(self):
        """Delete this session's scratch folders (on quit)."""
        for d, lock in list(self._sessions.items()):
            lock.unlock()
            shutil.rmtree(d, ignore_errors=True)
            try:
                os.rmdir(os.path.dirname(d))
            except OSError:
                pass
        self._sessions.clear()

    def _scratch_top(self, path):
        """The scratch run folder that holds path (itself, or the parent run of a cluster), or None."""
        for d in self._sessions:
            if path.startswith(d + os.sep):
                return os.path.join(d, path[len(d) + 1:].split(os.sep)[0])
        return None

    def _mark(self, e):
        """Text of a run in the Runs list: unsaved runs are marked."""
        it = self.runs.item(self.entries.index(e))
        it.setText(e.list_text + (UNSAVED_MARK if e.unsaved else ''))
        it.setToolTip(e.path + (UNSAVED_TIP if e.unsaved else ''))
        f = it.font(); f.setItalic(e.unsaved); it.setFont(f)

    def _update_save(self):
        on = bool(self.current and self.current.unsaved)
        self.build.save.setEnabled(on); self.act_save.setEnabled(on)

    def _measuring(self):
        return [e for _, w in self._threads if isinstance(w, MeasureWorker) for e in w.entries]

    def save_current(self):
        if self.current:
            self.save_entry(self.current)

    def save_entry(self, e):
        """Move an unsaved run into the workspace (a cluster: with the run it was cut from).
        Returns True if the run is saved afterwards."""
        if not e.unsaved:
            return True
        top = self._scratch_top(e.path)
        inside = [x for x in self.entries if x.path == top or x.path.startswith(top + os.sep)]
        busy = self._measuring()
        if any(getattr(x, 'loading', False) or x in busy for x in inside):
            self.statusBar().showMessage('Not saved yet: the run is still being loaded or measured. Save it again '
                                         'when that has finished.', 8000)
            return False
        new = self._new_dir(os.path.basename(top))
        try:
            shutil.move(top, new)
        except OSError as ex:
            QMessageBox.warning(self, 'Save run', f'Cannot move the run to {new}:\n{ex}')
            return False
        for x in inside:
            x.path = new + x.path[len(top):]
            if x._run is not None:
                x._run.path = x.path             # files read later (growth.npy) are found there
            x.unsaved = False
            self._mark(x)
        if self.current in inside and self.current._run is not None:
            self.analysis.show_results(self.current)
        self._update_save()
        self.compare.refresh()
        self.statusBar().showMessage(f'Saved in {new}', 6000)
        return True

    # ------------------------------------------------------------ building
    def start_build(self, args, name):
        if self.job:
            return
        nn = next((int(float(a.split('=', 1)[1])) for a in args if a.startswith('--n=')), 0)
        if nn and not self._memory_ok(nn, 'this aggregate'):
            return
        if self.act_keep.isChecked():
            out = self._new_dir(name)
        else:
            d = self._session_dir()
            out = os.path.join(d, name); k = 2
            while os.path.exists(out):
                out = os.path.join(d, f'{name}_{k}'); k += 1
        self.job = BuildJob(args, out, self.thread_count(), self)
        b = self.build
        b.go.setEnabled(False); b.cancel.setEnabled(True); b.bar.setRange(0, 1000); b.bar.setValue(0)
        b.msg.setText('starting…')
        self._t0 = time.time()
        self._tick = QTimer(self)
        self._tick.timeout.connect(lambda: b.clock.setText(f'elapsed {self._elapsed()}'))
        self._tick.start(1000)
        b.clock.setText('elapsed 0:00')

        def prog(a, n, text):
            b.bar.setRange(0, max(n, 1)); b.bar.setValue(a)
            b.msg.setText(text or f'{a:,} / {n:,}')
        self.job.progress.connect(prog)
        self.job.stage.connect(b.msg.setText)
        self.job.finished.connect(self._build_done)
        self.job.start()

    def _elapsed(self):
        s = int(time.time() - self._t0)
        return f'{s // 3600}:{s // 60 % 60:02d}:{s % 60:02d}' if s >= 3600 else f'{s // 60}:{s % 60:02d}'

    AUTO_MEASURE_MAX = 2_000_000

    def _build_done(self, ok, msg, out):
        b = self.build
        b.go.setEnabled(True); b.cancel.setEnabled(False); self.job = None
        if hasattr(self, '_tick'):
            self._tick.stop()
        b.clock.setText(f'elapsed {self._elapsed()}')
        if not ok:
            b.msg.setText(f'Failed: {msg}' if msg != 'cancelled' else 'Cancelled')
            b.bar.setValue(0)
            if self._scratch_top(out):
                shutil.rmtree(out, ignore_errors=True)
            return
        info = {}
        try:
            from .io import read_kv
            info = read_kv(os.path.join(out, 'run.txt'))
        except OSError:
            pass
        ex = info.get('exact_merges')
        law = float(info.get('law_ratio', 1.0))
        n = int(info.get('n', 0))
        xtxt = ''
        if 'ratio' in info:
            try:
                xtxt = f' · size ratio x = {float(info["ratio"]):g}'
            except ValueError:
                xtxt = f' · size ratio x = {info["ratio"]} [{info.get("ratio_min", "?")}, 1]'
        b.bar.setValue(b.bar.maximum())
        b.msg.setText(f'Done in {float(info.get("build_seconds", 0)):.3g} s'
                      + (f' · {ex} of {info.get("merges")} merges exact' if ex else '')
                      + xtxt
                      + (f' · WARNING: {info["warning"]}' if 'warning' in info else '')
                      + (f' · N/(kf Rg^Df) = {law:.3g}' if abs(law - 1) > 1e-3 else '')
                      + (f' · {info["note"]}' if 'note' in info else ''))
        auto = b.measure_after.isChecked() and n <= self.AUTO_MEASURE_MAX
        if b.measure_after.isChecked() and not auto:
            self.meas.status.setText(f'Not measured automatically above {self.AUTO_MEASURE_MAX:,} monomers '
                                     '(takes minutes and several GB): press Measure.')
        self.add_run(out, select=True, measure=auto)

    # ------------------------------------------------------------ measuring
    def measure(self, entries, params, on_done=None, progress=None):
        entries = [e for e in entries if e]
        if not entries:
            return
        if not self._measure_memory_ok(entries):
            self.meas.status.setText('measurement not started')
            return
        self.meas.status.setText('measuring…')
        th = QThread(self); w = MeasureWorker(entries, params); w.moveToThread(th)
        th.started.connect(w.run)
        w.done.connect(self._measured)
        self._measure_t0 = time.time()
        self._measure_text = 'starting'
        w.progress.connect(self._measure_progress)
        self._extra_progress = progress          # called from _measure_progress (main thread)
        self.meas.bar.setValue(0); self.meas.bar.setVisible(True)
        if not hasattr(self, '_mclock'):
            self._mclock = QTimer(self); self._mclock.timeout.connect(self._measure_clock)
        self._mclock.start(1000)
        self._measure_clock()
        w.finished.connect(self._measure_finished)
        if on_done:
            w.finished.connect(on_done)
        w.finished.connect(th.quit); w.finished.connect(w.deleteLater)
        job = (th, w)                        # keep both alive until the thread has finished
        th.finished.connect(lambda: self._threads.remove(job))
        self._threads.append(job)
        th.start()

    def _measure_progress(self, pm, text):
        if getattr(self, '_extra_progress', None):
            self._extra_progress(pm, text)
        self.meas.bar.setValue(pm)
        self._measure_text = text
        self._measure_clock()

    def _measure_clock(self):
        s = int(time.time() - self._measure_t0)
        self.meas.status.setText(f'measuring: {self._measure_text} · elapsed {s // 60}:{s % 60:02d}')

    def _measure_finished(self):
        if hasattr(self, '_mclock'):
            self._mclock.stop()
        self.meas.bar.setVisible(False)

    def _measured(self, e, res):
        if isinstance(res, Exception):
            self.meas.status.setText(f'measurement failed: {res}')
            return
        e.results = res
        self.meas.status.setText(f'measured in {res[0].get("measure_seconds", 0):.1f} s')
        if e is self.current:
            self.meas.show_results(e); self.analysis.show_results(e)
        self.compare.refresh()

    def measure_unmeasured(self):
        self.measure([e for e in self.entries if not e.results], self.analysis.params())

    # ------------------------------------------------------------ selection
    def _picked(self, i):
        e = self.current
        if not e or e.hier is None:
            self.statusBar().showMessage('Selecting clusters needs the merge tree (cluster–cluster runs)', 5000)
            return
        lev = self.view.level.value()
        k = e.hier.node_of(i, lev)
        self._select_node(k)
        self.statusBar().showMessage(f'monomer {i + 1:,} -> cluster #{k + 1} at level {lev} '
                                     f'({int(e.hier.count[k]):,} monomers)', 6000)

    def _select_node(self, k):
        e = self.current
        self.view._do(lambda: self.view.scene.select(k))
        if k is None:
            self.meas.sel.iso.setChecked(False)
        self.meas.sel.show_node(e.hier if e else None, k, e.run.kf if e else 1, e.run.df if e else 1)

    def _cluster(self):
        e, k = self.current, self.view.scene.selected
        return (e, k, e.hier.node_slice(k)) if e and k is not None else (None, None, None)

    def measure_cluster(self):
        e, k, sl = self._cluster()
        if e is None:
            return
        out = os.path.join(e.path, 'clusters', f'node_{k + 1}')
        info = dict(e.run.info, note=f'cluster #{k + 1} of {e.path}')
        save_run(out, info, np.asarray(e.run.pos)[sl], np.asarray(e.run.rad)[sl], e.hier.subtree(k))
        self.add_run(out, measure=True)
        self.statusBar().showMessage(f'Cluster #{k + 1} saved as a run in {out}; measuring', 6000)

    def export_cluster(self):
        e, k, sl = self._cluster()
        if e is None:
            return
        p, _ = QFileDialog.getSaveFileName(self, 'Export cluster coordinates', f'cluster_{k + 1}.txt', 'Text (*.txt)')
        if p:
            write_coords(p, np.asarray(e.run.pos)[sl], np.asarray(e.run.rad)[sl],
                         [f'cluster #{k + 1} of {e.path}', f'N = {sl.stop - sl.start}'])

    # ------------------------------------------------------------ ensembles
    def build_ensemble(self):
        if self.job:
            return
        c = self.compare
        n, s0, s1 = c.en.value(), c.s0.value(), c.s1.value()
        if s1 < s0:
            return
        if not self.build.go.isEnabled():
            c.ens_msg.setText('Not started: the Build panel cannot build with these settings '
                              '(see its note, e.g. set k_f for polydisperse monomers).')
            return
        if not self._memory_ok(n, 'each aggregate of this ensemble'):
            return
        par = batch_parallel(n, self.thread_count())
        sg = f'_sg{self.build.sigma.value():.2f}' if self.build.sigma.value() > 1.0 else ''
        name = f'ens_{"cca" if self.build.cca.isChecked() else "pc"}_N{n}_df{self.build.df.value():.2f}{sg}_s{s0}-{s1}'
        out = self._new_dir(name)
        self.job = BuildJob(self.build.args(n) + [f'--seeds={s0}:{s1}'], out, par, self)
        c.ens_msg.setText(f'building {s1 - s0 + 1} aggregates, {par} at a time…')
        self.job.progress.connect(lambda a, t, text='': (c.ens_bar.setValue(int(100 * a / max(t, 1))), c.ens_msg.setText(text)))
        self.job.finished.connect(self._ensemble_built)
        self.job.start()

    def _ensemble_built(self, ok, msg, out):
        self.job = None
        if not ok:
            self.compare.ens_msg.setText(f'Failed: {msg}')
            return
        self.open_ensemble(out)

    def open_ensemble(self, d=None):
        d = d or QFileDialog.getExistingDirectory(self, 'Open ensemble (folder with batch.txt)', self.workspace)
        if not d:
            return
        subs = sorted((s for s in os.listdir(d) if os.path.exists(os.path.join(d, s, 'run.txt'))),
                      key=lambda s: int(s.split('_')[-1]) if s.split('_')[-1].isdigit() else s)
        entries = [RunEntry(os.path.join(d, s)) for s in subs]
        todo = [e for e in entries if not (e.run and e.results)]
        c = self.compare
        c.ens_msg.setText(f'{len(entries)} aggregates; measuring {len(todo)}…' if todo else f'{len(entries)} aggregates')
        self._ens = (d, entries)
        if todo:
            c.ens_bar.setValue(0)

            def prog(pm, text, c=c):
                c.ens_bar.setValue(pm // 10)
                c.ens_msg.setText(f'{len(entries)} aggregates; measuring {text}')
            self.measure(todo, self.analysis.params(), on_done=self._ensemble_measured, progress=prog)
        else:
            self._ensemble_measured()

    def _ensemble_measured(self):
        d, entries = self._ens
        rows = [e.results[0] for e in entries if e.results]
        keys = sorted({k for r in rows for k, v in r.items() if isinstance(v, (int, float))})
        with open(os.path.join(d, 'ensemble.csv'), 'w') as f:
            f.write('run,' + ','.join(keys) + '\n')
            for e in entries:
                if e.results:
                    f.write(os.path.basename(e.path) + ',' + ','.join(str(e.results[0].get(k, '')) for k in keys) + '\n')
        self.compare.ens_msg.setText(f'{len(rows)} aggregates measured · table: {os.path.join(d, "ensemble.csv")}')
        self.compare.ens_bar.setValue(100)
        ens = EnsembleEntry(d, entries)
        self.compare.show_ensemble(os.path.basename(d), rows, ens)
        if ens.members:
            self.compare.add_ensemble(ens)

    def closeEvent(self, e):
        if self.job:
            self.job.cancel()
        for th, _ in list(self._threads):
            th.quit(); th.wait(2000)
        self._drop_scratch()
        super().closeEvent(e)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    app = QApplication.instance() or QApplication(sys.argv[:1])
    app.setApplicationName('FastFrac')
    w = MainWindow([a for a in argv if os.path.isdir(a)])
    w.show()
    return app.exec()


if __name__ == '__main__':
    sys.exit(main())
