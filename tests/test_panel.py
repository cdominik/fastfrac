#!/usr/bin/env python3
# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Headless test of the build drawer (Qt offscreen, no 3D): every configuration of the
panel produces a command line the builder accepts, the command echo stays live and
wraps cleanly, and the drawers stay narrow and scroll correctly.
Skipped if PySide6 is not installed. Usage: python3 tests/test_panel.py"""
import os
import subprocess
import sys
import tempfile

try:
    import PySide6  # noqa: F401
except ImportError:
    print('panel test skipped (PySide6 not installed)')
    sys.exit(0)
os.environ['QT_QPA_PLATFORM'] = 'offscreen'
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'python'))
BIN = os.path.join(ROOT, 'bin', 'fastfrac')

from PySide6.QtWidgets import QApplication   # noqa: E402

app = QApplication([])
from fastfrac.gui import BuildPanel   # noqa: E402

bad = 0


def check(name, ok, info=''):
    global bad
    bad += not ok
    print(f'  {"ok  " if ok else "FAIL"} {name}  {info}')


b = BuildPanel()

a = b.args(500)
check('args', a[0].startswith('--method=') and any(x.startswith('--df=') for x in a), ' '.join(a))
check('command echo', b.cmd.command.startswith('fastfrac --method='), b.cmd.command)

# every configuration builds: the command line must be accepted and complete a tiny run
tmp = tempfile.mkdtemp(prefix='fastfrac_panel_')


def builds(name):
    args = b.args(200)
    r = subprocess.run([BIN, *args, '--seed=3', '--quiet', f'--out={os.path.join(tmp, "p")}'],
                       capture_output=True, text=True)
    check(f'builds: {name}', r.returncode == 0,
          ' '.join(args) + ('' if r.returncode == 0 else ' | ' + (r.stderr or r.stdout).strip().splitlines()[0]))


builds('cluster-cluster, defaults')
b.df.setValue(2.6); builds('cluster-cluster, D_f 2.6 (size-ratio schedule)')
b.ratio_mode.setCurrentIndex(2); b.ratio.setValue(0.05)
check('fixed ratio in args', '--ratio=0.05' in b.args(), ' '.join(b.args()))
builds('fixed size ratio')
b.ratio_mode.setCurrentIndex(1)
check('largest ratio in args', '--ratio=auto' in b.args(), ' '.join(b.args()))
b.ratio_mode.setCurrentIndex(0); b.df.setValue(2.4); b.force.setChecked(True)
check('force equal-size merges in args', '--force-cca' in b.args(), ' '.join(b.args()))
builds('forced equal-size merges')
b.force.setChecked(False); b.df.setValue(1.8)
b.pc.setChecked(True)
check('particle-cluster in args', '--method=pc' in b.args(), ' '.join(b.args()))
check('size ratio off for particle-cluster', not b.ratio_mode.isEnabled())
builds('particle-cluster')
b.cca.setChecked(True)
b.sigma.setValue(1.5)
check('sigma-g in args', '--sigma-g=1.5000' in b.args(), ' '.join(b.args()))
builds('polydisperse')
b.sigma.setValue(1.0)
b.jkr.setValue(0.004)
check('JKR d0 in args', '--jkr-d0=0.004' in b.args(), ' '.join(b.args()))
builds('JKR contacts')
b.jkr.setValue(0.0)
check('no JKR arg at 0', '--jkr' not in ' '.join(b.args()), ' '.join(b.args()))
check('run name', b.name(7).startswith('cca_N') and b.name(7).endswith('_s7'), b.name(7))

# command echo follows the seed field
b.seed.setValue(7)
check('command echo shows the seed', b.cmd.command.endswith('--seed=7'), b.cmd.command)
# the echo wraps only between options: rejoining the displayed lines restores the
# command (QLabel's own wrap could break '--option' right after the dashes)
from fastfrac.gui import CmdEcho   # noqa: E402

echo = CmdEcho()                                     # standalone: the layout cannot
echo.resize(180, 60)                                 # fight the forced narrow width
echo.set_command(b.cmd.command)
check('echo wraps only between options', '\n' in echo.text()
      and echo.text().replace('\n', ' ') == echo.command
      and all(not ln.endswith('-') for ln in echo.text().split('\n')), repr(echo.text()))
echo.copy_btn.click()
check('corner icon copies the pristine command',
      QApplication.clipboard().text() == echo.command, QApplication.clipboard().text())
last = echo.text().split('\n')[-1]
check('last echo line clears the copy icon',
      echo.fontMetrics().horizontalAdvance(last) <= echo.width() - 10 - echo.copy_btn.width() - 6, last)

# the drawers must stay narrow
from fastfrac.gui import MeasurePanel   # noqa: E402

wb = BuildPanel().minimumSizeHint().width()
check('build drawer stays narrow', wb <= 330, f'min width {wb}')

# compactness: N and Seed share one row
b2 = BuildPanel()
b2.setFixedWidth(310); b2.show(); app.processEvents()
check('N and Seed share a row',
      b2.n.preset_box.y() == b2.seed.preset_box.y(),
      f'{b2.n.preset_box.y()} vs {b2.seed.preset_box.y()}')
wm = MeasurePanel().minimumSizeHint().width()
check('measurements drawer stays narrow', wm <= 310, f'min width {wm}')

# drawer scrolling: the scrollbar is pinned (styled, never a transient overlay), and
# a field takes the wheel only once it has been clicked (focused) — an unfocused
# field passes the wheel on to the scroll area
from PySide6.QtCore import QPoint, QPointF, Qt   # noqa: E402
from PySide6.QtGui import QWheelEvent   # noqa: E402

from fastfrac.gui import drawer_scroll   # noqa: E402

b3 = BuildPanel()
sa = drawer_scroll(b3, 300)
sa.show(); sa.activateWindow(); app.processEvents()
check('scrollbar always on', sa.verticalScrollBarPolicy() == Qt.ScrollBarAlwaysOn)
check('scrollbar styled, not transient', bool(sa.verticalScrollBar().styleSheet()))
check('scroll area keeps the content width clear',
      sa.minimumWidth() >= b3.minimumSizeHint().width() + 11, str(sa.minimumWidth()))


def wheel(w):
    g = QPointF(w.mapToGlobal(QPoint(5, 5)))
    QApplication.sendEvent(w, QWheelEvent(QPointF(5, 5), g, QPoint(), QPoint(0, 120),
                                          Qt.NoButton, Qt.NoModifier, Qt.NoScrollPhase, False))


v0 = b3.df.value()
wheel(b3.df)
check('wheel ignored without focus', b3.df.value() == v0, str(b3.df.value()))
b3.df.setFocus(Qt.MouseFocusReason); app.processEvents()
if b3.df.hasFocus():
    wheel(b3.df)
    check('wheel works once clicked', b3.df.value() != v0, str(b3.df.value()))
else:
    print('  skip wheel-after-focus (offscreen window not focusable)')

print('all panel checks passed' if bad == 0 else f'{bad} panel check(s) FAILED')
sys.exit(1 if bad else 0)
