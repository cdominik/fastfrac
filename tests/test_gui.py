#!/usr/bin/env python3
# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Headless smoke test of the viewer (Qt offscreen, VTK off-screen fallback):
load runs, colour by level, select a cluster by clicking, build and measure a run,
Analysis and Compare tabs, an ensemble, and measuring a selected cluster.
Skipped if PySide6 / PyVista are not installed. Usage: python3 tests/test_gui.py"""
import os
import shutil
import subprocess
import sys
import tempfile
import time

try:
    import PySide6  # noqa: F401
    import pyvista  # noqa: F401
except ImportError:
    print('viewer test skipped (PySide6 or pyvista not installed)')
    sys.exit(0)
os.environ['QT_QPA_PLATFORM'] = 'offscreen'
os.environ['FASTFRAC_NO_GL'] = '1'
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'python'))
from PySide6.QtWidgets import QApplication   # noqa: E402
from PySide6.QtCore import qInstallMessageHandler   # noqa: E402

# The offscreen platform used for these headless tests prints two harmless messages (it cannot
# pass size hints to a window system, and asks once for a generic "Sans Serif" font). Filter
# exactly these; every other Qt message is passed on.
_QUIET = ('does not support propagateSizeHints', 'Populating font family aliases')


def _qt_messages(mode, context, message):
    if not any(q in message for q in _QUIET):
        sys.stderr.write(message + '\n')


qInstallMessageHandler(_qt_messages)
from fastfrac.gui import MainWindow          # noqa: E402

tmp = tempfile.mkdtemp(prefix='ff_gui_')
BIN = os.path.join(ROOT, 'bin', 'fastfrac')
subprocess.run([BIN, '--n=4000', '--df=1.8', '--seed=4', f'--out={tmp}/r1', '--quiet', '--text=no'], check=True)
subprocess.run([BIN, '--method=pc', '--n=3000', '--df=2.6', f'--out={tmp}/r2', '--quiet', '--text=no'], check=True)
app = QApplication([])
w = MainWindow([f'{tmp}/r1', f'{tmp}/r2']); w.workspace = os.path.join(tmp, 'ws'); w.show()
w.act_keep.blockSignals(True); w.act_keep.setChecked(False)      # signals blocked: the user's setting stays as it is
fails = 0


def wait(cond, t=120):
    t0 = time.time()
    while not cond() and time.time() - t0 < t:
        app.processEvents(); time.sleep(0.02)
    return cond()


def check(name, ok):
    global fails
    fails += not ok
    print(f'  {"ok  " if ok else "FAIL"} {name}')


print('viewer checks (headless)')
wait(lambda: len(w.entries) == 2, 30)        # command-line runs load once the event loop runs
w.runs.setCurrentRow(0); wait(lambda: w.view.scene.run is not None and w.view.scene.run.path.endswith('r1'), 30)
check('cluster-cluster run opens coloured by hierarchy level', w.view.scene.mode == 'level')
w.act_left.setChecked(True); w.act_right.setChecked(True); app.processEvents()   # small test screen: right starts hidden
w.view.left_btn.click(); w.view.right_btn.click(); app.processEvents()
hidden = not w.lscroll.isVisible() and not w.rscroll.isVisible() and w.view.left_btn.text() == '▶'
w.view.left_btn.click(); w.view.right_btn.click(); app.processEvents()
check('edge buttons hide and show both panels', hidden and w.lscroll.isVisible() and w.rscroll.isVisible()
      and w.view.left_btn.text() == '◀')
check('View menu has the panel toggles', any(a.text() == 'Parameters panel' for m in w.menuBar().actions()
      for a in (m.menu().actions() if m.menu() else [])))
w.view.level.setValue(3); app.processEvents()
sc = w.view.scene; ren = sc.p.renderer
ren.SetWorldPoint(*sc.pos[1234], 1.0); ren.WorldToDisplay(); x, y, _ = ren.GetDisplayPoint()
w.view._click(x, y); wait(lambda: sc.selected is not None, 3)
k = sc.selected
check('click selects the cluster containing the monomer', k is not None and k == w.current.hier.node_of(1234, 3))
w.meas.sel.up.click(); app.processEvents()
check('Parent goes up one level', sc.selected == w.current.hier.parent[k])
# double-click centres the view on the monomer (and does not change the selection)
sel = sc.selected
front = sc.pick(x, y)                     # the monomer under the cursor (nearest to the camera)
w.view._click(x, y); w.view._click(x, y); app.processEvents()
fp = sc.p.camera.GetFocalPoint()
check('double-click centres the view on the monomer', max(abs(a - b) for a, b in zip(fp, sc.pos[front])) < 1e-9
      and sc.selected == sel)
# wheel zoom: no limit (perspective narrows the view angle)
u0 = sc.units_per_pixel()
for _ in range(60):
    sc.zoom(1.15)
check('wheel zoom has no limit (4000x)', sc.units_per_pixel() < u0 / 4000)
w.view.scene.reset_view()
w.build.n.setValue(2000); w.build.seed.setValue(9); w.build.go.click()
check('build from the GUI', wait(lambda: w.job is None and len(w.entries) == 3))
check('build progress shows phase text and elapsed time', 'elapsed' in w.build.clock.text())
check('measured after building', wait(lambda: w.entries[-1].results is not None))
# unsaved builds: a build is temporary (session folder under workspace/unsaved) until Save run
_e = w.entries[-1]; _ses = w._session_dir(); _old = _e.path
check('build is unsaved: in the session folder, marked in the list, Save run enabled',
      _e.unsaved and os.path.dirname(_old) == _ses and _ses.startswith(os.path.join(tmp, 'ws', 'unsaved'))
      and w.runs.item(2).text().endswith('unsaved') and w.build.save.isEnabled()
      and not [d for d in os.listdir(os.path.join(tmp, 'ws')) if d != 'unsaved'])
wait(lambda: _e._run is not None and hasattr(_e, 'gyr') and w.view.scene.run is not None, 30)
w.view.scene.selected = _e.hier.node_of(0, 1); w.measure_cluster()          # a cluster lives inside its run's folder
_c = w.entries[-1]
check('cluster of an unsaved run is unsaved too', _c is not _e and _c.unsaved and _c.path.startswith(_old + os.sep))
wait(lambda: _c.results is not None and not w._measuring(), 60)
from PySide6.QtWidgets import QFileDialog as _QFD
_asked = []; _orig_fd = _QFD.getSaveFileName; _orig_ask = w.compare._ask_unsaved
_QFD.getSaveFileName = lambda *a, **k: (_asked.append('file'), ('', ''))[1]
w.compare._ask_unsaved = lambda n: (_asked.append(n), None)[1]
w.compare.export()
check('table export asks about unsaved runs; cancel exports nothing', _asked == [2])
w.compare._ask_unsaved = lambda n: 'save'
w.compare.export()
_new = os.path.join(tmp, 'ws', os.path.basename(_old))
check('Save (here from the export question) moves the run and its cluster into the workspace',
      _asked == [2, 'file'] and not _e.unsaved and not _c.unsaved and _e.path == _new and _e.run.path == _new
      and _c.path.startswith(_new + os.sep) and os.path.exists(os.path.join(_c.path, 'measure', 'summary.txt'))
      and os.path.exists(os.path.join(_new, 'measure', 'summary.txt')) and not os.path.exists(_old)
      and 'unsaved' not in w.runs.item(2).text() and not w.build.save.isEnabled()
      and _new in w.analysis.head.text())
_asked.clear(); w.compare._ask_unsaved = _orig_ask; w.compare.export()
check('no question once everything is saved', _asked == ['file'])
_QFD.getSaveFileName = _orig_fd
# a crashed viewer's session folder is removed at the next start; a running viewer's is kept
from PySide6.QtCore import QLockFile as _QLF
_dead = os.path.join(tmp, 'ws', 'unsaved', 'session_999999'); _live = os.path.join(tmp, 'ws', 'unsaved', 'session_1')
os.makedirs(os.path.join(_dead, 'x')); os.makedirs(os.path.join(_live, 'x'))
_lk = _QLF(os.path.join(_live, 'lock')); _lk.setStaleLockTime(0); _lk.tryLock(0)
w._clean_scratch()
check('start-up cleanup: dead session removed, live sessions kept',
      not os.path.exists(_dead) and os.path.exists(os.path.join(_live, 'x')) and os.path.isdir(_ses))
_lk.unlock(); shutil.rmtree(_live)
w.act_keep.setChecked(True); w.build.seed.setValue(10); w.build.go.click()
check('Keep every build: straight into the workspace, not marked',
      wait(lambda: w.job is None and len(w.entries) == 5) and not w.entries[-1].unsaved
      and os.path.dirname(w.entries[-1].path) == os.path.join(tmp, 'ws'))
w.act_keep.setChecked(False); wait(lambda: w.entries[-1].results is not None)
w.entries.pop(); w.entries.pop(); w.runs.takeItem(4); w.runs.takeItem(3); w.runs.setCurrentRow(2)   # back to 3 runs
w.build.df.setValue(2.6); w.build.force.setChecked(True); w.build.n.setValue(1500); w.build.go.click()
check('forced cluster-cluster above Df 2.3', wait(lambda: w.job is None and len(w.entries) == 4)
      and w.entries[-1].run.method == 'cca' and 'N/(kf Rg^Df)' in w.build.msg.text())
w.build.force.setChecked(False); w.build.df.setValue(2.6); w.build.n.setValue(2000); w.build.go.click()
check('above Df 2.3: scheduled size ratio, law exact', wait(lambda: w.job is None and len(w.entries) == 5)
      and 'size ratio x' in w.build.msg.text() and 'N/(kf' not in w.build.msg.text()
      and 'schedule' in w.entries[-1].run.info.get('ratio_mode', ''))
w.build.ratio_mode.setCurrentIndex(1); w.build.go.click()
check('largest size ratio: search recorded', wait(lambda: w.job is None and len(w.entries) == 6)
      and 'size ratio x' in w.build.msg.text() and 'largest' in w.entries[-1].run.info.get('ratio_mode', ''))
w.build.ratio_mode.setCurrentIndex(0); w.build.df.setValue(1.8)
wait(lambda: w.entries[-1].results is not None)
w.tabs.setCurrentIndex(1); app.processEvents(); w.tabs.setCurrentIndex(2); w.compare.refresh(); app.processEvents()
check('compare table lists all runs', w.compare.table.rowCount() == 6)
w.compare.s0.setValue(1); w.compare.s1.setValue(4); w.compare.en.setValue(1500); w.build_ensemble()
check('ensemble built and measured', wait(lambda: '4 aggregates measured' in w.compare.ens_msg.text(), 200))
w.tabs.setCurrentIndex(0); w.runs.setCurrentRow(0); wait(lambda: w.view.scene.run.path.endswith('r1'), 30)
w.view._click(x, y); wait(lambda: w.view.scene.selected is not None, 3); w.measure_cluster()
check('selected cluster saved and measured as a run', wait(lambda: w.entries[-1].results is not None)
      and os.path.exists(os.path.join(w.entries[-1].path, 'tree.npy')))
_dirs = list(w._sessions)
w.close()
check('quit deletes the unsaved builds and keeps the saved ones',
      len(_dirs) >= 1 and not any(os.path.exists(d) for d in _dirs) and os.path.exists(_new))
b = w.build
b.df.setValue(2.3); b.sigma.setValue(2.0); b.kf.setValue(0); app.processEvents()
blocked = not b.go.isEnabled() and not b.kf_use.isHidden()
b.kf_use.click(); app.processEvents()
check('polydisperse: k_f required where auto is unsafe; suggested value unblocks Build',
      blocked and b.go.isEnabled() and 0.1 <= b.kf.value() <= 0.6 and '--sigma-g=2.0000' in ' '.join(b.args()))
b.sigma.setValue(1.0); b.kf.setValue(0); b.df.setValue(1.8); app.processEvents()
# ensemble: appears as a row of the comparison table with mean curves
import tempfile as _tf
w.workspace = _tf.mkdtemp(); c = w.compare
w.build.df.setValue(1.8); w.build.sigma.setValue(1.0); w.build.kf.setValue(0)
c.en.setValue(1500); c.s0.setValue(1); c.s1.setValue(3); app.processEvents()
w.build_ensemble(); _t = time.time()
while time.time() - _t < 120 and not (w.job is None and 'measured' in c.ens_msg.text()):
    app.processEvents(); time.sleep(0.03)
_rows = [c.table.item(i, 0).text() for i in range(c.table.rowCount())]
check('ensemble: row in the comparison table and mean curves',
      any(r.startswith('ensemble · ') for r in _rows) and c.ensembles and 'mass_radius' in c.ensembles[-1].curves)
# seed 'auto': a new random seed for every build, recorded in the run; a fixed seed repeats
b = w.build
b.seed.setValue(0)
s1, s2 = b.build_seed(), b.build_seed()
b.seed.setValue(42)
check("seed 'auto' gives a new seed per build, a fixed seed is kept",
      b.seed.text() == '42' and s1 != s2 and b.build_seed() == 42 and b.name(7).endswith('_s7'))
b.seed.setValue(0)
check("seed field shows 'auto'", b.seed.text() == 'auto')
# preset menus: auto first, greying by the workable k_f window, choosing sets the field
b = w.build
b.cca.setChecked(True); b.df.setValue(2.3); b.sigma.setValue(2.0); b.kf.setValue(0); app.processEvents()
it = b._preset_items(b.kf)
grey_ok = (it[0][0].startswith('auto') and not it[0][2]
           and all(en for lab, v, en, tip in it[1:] if v <= 0.5) and not any(en for lab, v, en, tip in it[1:] if v >= 1.0))
b.kf.preset_button.preset_menu.aboutToShow.emit()   # the menu is built when opened
[a for a in b.kf.preset_button.preset_menu.actions() if a.text() == '0.3'][0].trigger(); app.processEvents()
check('preset menus: auto first, k_f greyed outside the window, choosing sets the value', grey_ok and abs(b.kf.value() - 0.3) < 1e-9)
b.kf.setValue(0); b.sigma.setValue(1.0); b.df.setValue(1.8); app.processEvents()
# size-ratio menu: schedule first; ratios clearly above the measured limit greyed (equal monomers)
b = w.build
b.sigma.setValue(1.0); b.df.setValue(2.6); b.n.setValue(1000000); app.processEvents()
it = b._ratio_items()
en = {v: e for lab, v, e, tip in it[1:]}
ok1 = it[0][0].endswith('(schedule for D_f 2.6)') and abs(it[0][1] - 10 ** (-2.4)) < 1e-6
ok2 = not en[0.1] and not en[1.0] and en[0.025] and en[0.001]
b.sigma.setValue(2.0); app.processEvents()
ok3 = all(e for lab, v, e, tip in b._ratio_items())
check('size-ratio menu: schedule first, greyed above the measured limit, nothing greyed for sigma_g > 1', ok1 and ok2 and ok3)
b.sigma.setValue(1.0); b.df.setValue(1.8); b.n.setValue(10000); app.processEvents()
# memory warning before measuring: silent for normal sizes, asks (and can stop) when the estimate is too large
from fastfrac import threads as _threads
from PySide6.QtWidgets import QMessageBox as _QMB
_asked = []; _orig_q = _QMB.question; _orig_b = _threads.MEASURE_BYTES_PER_MONOMER
_QMB.question = lambda *a, **k: (_asked.append(1), _QMB.No)[1]
_e = [e for e in w.entries if e._run is not None][:1]
_normal = w._measure_memory_ok(_e) and not _asked
_threads.MEASURE_BYTES_PER_MONOMER = 10 ** 12
_stopped = (not w._measure_memory_ok(_e)) and len(_asked) == 1
_QMB.question = _orig_q; _threads.MEASURE_BYTES_PER_MONOMER = _orig_b
check('measurement memory warning: silent for normal sizes, asks when too large', bool(_e) and _normal and _stopped)
# flight: F starts outside, moving never enters a monomer, drag turns the view with a level horizon,
# Esc restores the previous view; recording gives a flight movie
from PySide6.QtGui import QKeyEvent as _QKE
from PySide6.QtCore import Qt
import numpy as np
from PySide6.QtCore import QEvent as _QE
_v = w.view; _f = _v.flight; _cam = _v.scene.p.camera
_t0 = time.time()
while _v.scene.run is None and time.time() - _t0 < 20:
    app.processEvents(); time.sleep(0.05)
_before = (_cam.GetPosition(), _cam.GetFocalPoint(), _cam.GetViewUp())
app.sendEvent(_v.widget, _QKE(_QE.KeyPress, Qt.Key_F, Qt.NoModifier)); app.processEvents()
_ok = _f.active and _f._blocking(_f.cam_pos) is None
_defaults = (not _f.collision and 'collision off (C)' in _f.hud()
             and not _v.cb_rg.isChecked() and not _v.cb_com.isChecked())
app.sendEvent(_v.widget, _QKE(_QE.KeyPress, Qt.Key_C, Qt.NoModifier)); app.processEvents()
_defaults = _defaults and _f.collision and 'collision on (C)' in _f.hud()
_f.toggle_recording()
_inside = 0
for _ in range(300):
    _f.step(0.05, {'w'}); _inside += _f._blocking(_f.cam_pos) is not None
_dk = _f.dir.copy()
for _k in ('right', 'up'):
    for _ in range(int(60 * 60 / _f.TURN_DEG_PER_S)):
        _f.step(1 / 60, {_k})                     # held for 60 deg worth of turning
    for _ in range(120):
        _f.step(1 / 60, set())                    # coast: the full 60 deg
_arrows = 50 < np.degrees(np.arccos(np.clip(np.dot(_dk, _f.dir), -1, 1))) < 100
_dl = _f.dir.copy()
for _ in range(int(60 * 360 / _f.TURN_DEG_PER_S)):
    _f.step(1 / 60, {'up'})                       # free mode: held for 360 deg, then coast: a full loop
for _ in range(240):
    _f.step(1 / 60, set())
_loop = np.allclose(_f.dir, _dl, atol=1e-3)
_f.toggle_level()
for _ in range(100):
    _f.step(0.05, {'up'}, fast=True)
import math as _m
_lev = abs(_m.degrees(_m.asin(np.dot(_f.dir, _f.world_up))) - 89.0) < 0.01 and np.allclose(_f.up, _f.world_up)
_f.toggle_level()
_d0 = _f.dir.copy(); _f.look(60, -20)
_turned = np.degrees(np.arccos(np.clip(np.dot(_d0, _f.dir), -1, 1))) > 5 and np.allclose(_f.up, _cam.GetViewUp())
_f.toggle_recording()
import tempfile as _tf2
_mov = _v.write_flight_movie(os.path.join(_tf2.mkdtemp(), 'flight.mp4'), _f.movie_states(fps=5))
from PySide6.QtGui import QWheelEvent as _QWE
from PySide6.QtCore import QPointF as _QPF, QPoint as _QP
_s0 = _f.speed_factor
for _ in range(40):
    app.sendEvent(_v.widget, _QWE(_QPF(100, 100), _QPF(100, 100), _QP(0, 0), _QP(0, 6), Qt.NoButton, Qt.NoModifier, Qt.ScrollUpdate, False))
app.sendEvent(_v.widget, _QKE(_QE.KeyPress, Qt.Key_BracketRight, Qt.NoModifier)); app.processEvents()
_adj = abs(_f.speed_factor / _s0 - 1.25 ** 2) < 1e-6 and abs(_f.turn_factor - 1.25) < 1e-9
app.sendEvent(_v.widget, _QKE(_QE.KeyPress, Qt.Key_Escape, Qt.NoModifier)); app.processEvents()
_restored = all(np.allclose(a, b) for a, b in zip(_before, (_cam.GetPosition(), _cam.GetFocalPoint(), _cam.GetViewUp())))
_restored = _restored and _v.cb_rg.isChecked() and _v.cb_com.isChecked()   # overlays back after the flight
check('flight: F starts (collision off, overlays hidden), C on: no monomer entered, arrows and drag turn, free loop,'
      ' level stops at 89, swipe/keys adjust, movie, Esc restores view and overlays',
      _ok and _defaults and _inside == 0 and _arrows and _loop and _lev and _turned and _adj and os.path.exists(_mov) and not _f.active and _restored)
# ---------------------------------------------------------------- growth replay
_n0 = len(w.entries)
w.build.cca.setChecked(True); w.build.df.setValue(1.8); w.build.sigma.setValue(1.0)
w.build.n.setValue(3000); w.build.seed.setValue(5)
check('command echo', '--method=cca' in w.build.cmd.text() and w.build.cmd.text().endswith('--seed=5'))
w.build.go.click()
check('cluster-cluster build from the GUI', wait(lambda: w.job is None and len(w.entries) == _n0 + 1))
wait(lambda: w.view.scene.run is not None and w.view.scene.run.path == w.entries[-1].run.path, 30)
_e = w.entries[-1]
sc = w.view.scene

# growth replay: a mid-slider position shows a prefix of the merge history
w.view.replay.setValue(w.view.replay.maximum() // 2); app.processEvents()
check('growth replay shows a prefix of the root lineage', sc.prefix is not None and 1 < sc.prefix < _e.run.n
      and sc.prefix in set(w.view._replay_pts))
w.view.replay.setValue(w.view.replay.maximum()); app.processEvents()
check('replay full right shows everything again', sc.prefix is None and w.view.replay_label.text() == 'all')

# arrow keys on the focused view: left/right walk the level, up/down the growth replay
from PySide6.QtGui import QKeyEvent as _KE          # noqa: E402
from PySide6.QtCore import QEvent as _EV            # noqa: E402
w.view.level.setValue(1); app.processEvents()
app.sendEvent(w.view.widget, _KE(_EV.KeyPress, Qt.Key_Right, Qt.NoModifier)); app.processEvents()
_lv = w.view.level.value() == 2
app.sendEvent(w.view.widget, _KE(_EV.KeyPress, Qt.Key_Left, Qt.NoModifier)); app.processEvents()
_lv = _lv and w.view.level.value() == 1
_r0 = w.view.replay.value()
app.sendEvent(w.view.widget, _KE(_EV.KeyPress, Qt.Key_Down, Qt.NoModifier)); app.processEvents()
_dn = w.view.replay.value() == _r0 - max(1, w.view.replay.maximum() // 100) and sc.prefix is not None
app.sendEvent(w.view.widget, _KE(_EV.KeyPress, Qt.Key_Up, Qt.ShiftModifier)); app.processEvents()
_up = w.view.replay.value() == _r0 - max(1, w.view.replay.maximum() // 100) + 1
w.view.replay.setValue(w.view.replay.maximum()); app.processEvents()
check('arrow keys: left/right level, up/down growth (Shift: fine)', _lv and _dn and _up)

check('right drawer stays narrow with live content', w.meas.minimumSizeHint().width() <= 310)
w.build.seed.setValue(0)

# JKR equilibrium contacts: the d0 field is emitted only when > 0; the material
# calculator reproduces the worked numbers (silicate at a_u = 0.1 um: d0 = 1.06e-3;
# water ice 5.0x that).
from fastfrac.gui import JkrDialog           # noqa: E402
b = w.build
_had = '--jkr-d0' in ' '.join(b.args())
b.jkr.setValue(0.004); app.processEvents()
_on = '--jkr-d0=0.004' in b.args() and '--jkr-d0=0.004' in b.cmd.text() and 'jkr0.004' in b.name(1)
b.jkr.setValue(0.0); app.processEvents()
_off = '--jkr-d0' not in ' '.join(b.args())
check('JKR d0 field: emitted only when > 0', not _had and _on and _off)
# a calculator-produced value is emitted as --jkr-material (the run records the intent);
# editing the number by hand falls back to the bare --jkr-d0
b._jkr_setting = True; b.jkr.setValue(0.001062); b._jkr_setting = False
b.jkr_mat = (25.0, 54.0, 0.17, 0.1); b._update_cmd(); app.processEvents()
_mat = '--jkr-material=25:54:0.17:0.1' in b.args() and '--jkr-material' in b.cmd.text()
b.jkr.setValue(0.002); app.processEvents()          # hand edit: material no longer matches
_hand = b.jkr_mat is None and '--jkr-d0=0.002' in b.args()
b.jkr.setValue(0.0); app.processEvents()
check('JKR material intent: calculator emits --jkr-material, hand edit falls back', _mat and _hand)
dlg = JkrDialog(b)
dlg.w_preset.setCurrentText('silicate (quartz)'); app.processEvents()
_sil = dlg.d0
dlg.w_preset.setCurrentText('water ice'); app.processEvents()
_ice = dlg.d0
check('JKR calculator: silicate 1.06e-3 at 0.1 um, ice 5.0x',
      abs(_sil - 1.06e-3) < 0.01e-3 and abs(_ice / _sil - 5.0) < 0.1)
dlg.deleteLater()

# let the load and measure threads of the last build finish before the interpreter exits
wait(lambda: w.job is None and not w._threads, 120); w.close(); app.processEvents()

print('all viewer checks passed' if fails == 0 else f'{fails} check(s) FAILED')
sys.exit(1 if fails else 0)
