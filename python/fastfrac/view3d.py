# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""3-D view of an aggregate (PyVista / VTK).

Scene works on any PyVista plotter (the Qt widget in the GUI, or an off-screen
Plotter for tests and image export). Monomers are drawn as sphere splats with
their true radius (fast for 1e6 monomers) or as sphere meshes (exports).
Colours: uniform, growth order (particle-cluster), hierarchy level, merge
outcome (cluster-cluster), monomer radius. Overlays: R_g sphere, centre of mass,
principal axes. Selection of a cluster: highlight (others dimmed) and isolate.
"""
import colorsys
import math

import numpy as np
import pyvista as pv

from .measure import gyration


def _hex(c):
    return '#' + ''.join(f'{int(round(v)):02x}' for v in c)


def _hsl(h, s, l):
    r, g, b = colorsys.hls_to_rgb(h / 360.0, l / 100.0, s / 100.0)
    return np.array([r, g, b]) * 255


# 24 hues 15 degrees apart; group g gets hue index (7 g) mod 24.
GROUP_PAL = np.array([_hsl((k * 15) % 360, 68, 52) for k in range(24)])
_RAMP = np.array([[68, 1, 84], [59, 82, 139], [33, 145, 140], [94, 201, 98], [253, 231, 37]], float)
OUTCOME_COL = {-1: (150, 156, 166), 0: (70, 120, 220), 1: (235, 140, 40), 2: (215, 60, 60)}

THEMES = {
    'dark': dict(bg='#171A1F', uniform=(91, 155, 255), overlay='#E8EAED', dim=0.78),
    'light': dict(bg='#FAFAF7', uniform=(36, 89, 201), overlay='#1B1F24', dim=0.80),
}


def ramp(t):
    """Purple (0) -> yellow (1), the growth-order ramp."""
    t = np.clip(np.asarray(t, float), 0, 1) * (len(_RAMP) - 1)
    i = np.minimum(t.astype(int), len(_RAMP) - 2)
    u = (t - i)[:, None]
    return _RAMP[i] * (1 - u) + _RAMP[i + 1] * u


class Scene:
    """Everything drawn for one aggregate. plotter: a pyvista Plotter or QtInteractor."""

    def __init__(self, plotter):
        self.p = plotter
        self.run = None
        self.hier = None
        self.theme = 'dark'
        self.mode = None              # first run: hierarchy level (cca) or growth order (pc)
        self.level = 0
        self.quality = 'splats'
        self.show = dict(rg=True, com=True, axes=False, scalebar=True)
        self.selected = None          # node index (cluster-cluster) or None
        self.isolated = False
        self.actor = None
        self.overlay_actors = []
        self.groups = None
        self.prefix = None            # growth replay: show only the first k monomers
        self.p.set_background(THEMES[self.theme]['bg'])
        self._init_scalebar()

    # ---------------------------------------------------------------- data
    def set_run(self, run, hier=None, gyr=None):
        self.run, self.hier = run, hier
        self.pos = np.asarray(run.pos, dtype=float)
        self.rad = np.asarray(run.rad, dtype=float)
        self.gyr = gyr if gyr is not None else gyration(self.pos, self.rad)
        self.selected, self.isolated = None, False
        self.prefix = None
        if self.mode is None or (hier is None and self.mode in ('level', 'outcome')):
            self.mode = 'level' if hier is not None else 'order'
        if hier is not None and self.mode == 'order':
            self.mode = 'level'
        self.level = min(self.level, hier.max_level) if hier else 0
        self._rebuild(reset_camera=True)

    def modes(self):
        """Colour modes available for the current run: (key, label)."""
        if self.hier is not None:
            return [('uniform', 'Uniform'), ('level', 'Hierarchy level'), ('outcome', 'Merge outcome'),
                    ('radius', 'Monomer radius')]
        return [('uniform', 'Uniform'), ('order', 'Growth order'), ('radius', 'Monomer radius')]

    # ---------------------------------------------------------------- colours
    def colors(self):
        n = len(self.pos)
        th = THEMES[self.theme]
        if self.mode == 'order':
            c = ramp(np.arange(n) / max(1, n - 1))
        elif self.mode == 'level' and self.hier is not None:
            g, act = self.hier.groups(self.level)
            self.groups = (g, act)
            c = GROUP_PAL[(g * 7) % 24]
        elif self.mode == 'outcome' and self.hier is not None:
            g, act = self.hier.groups(self.level)
            oc = self.hier.run.tcol('outcome').astype(int)[act]
            lut = np.array([OUTCOME_COL[int(o)] for o in oc], float)
            c = lut[g]
        elif self.mode == 'radius':
            r = self.rad
            span = r.max() - r.min()
            c = ramp((r - r.min()) / span) if span > 1e-9 else np.tile(th['uniform'], (n, 1)).astype(float)
        else:
            c = np.tile(th['uniform'], (n, 1)).astype(float)
        if self.selected is not None and not self.isolated:
            sl = self.hier.node_slice(self.selected)
            bg = np.array([int(th['bg'][i:i + 2], 16) for i in (1, 3, 5)], float)
            keep = c[sl].copy()
            c = c * (1 - th['dim']) + bg * th['dim']
            c[sl] = keep
        return np.clip(c, 0, 255).astype(np.uint8)

    # ---------------------------------------------------------------- drawing
    def _visible(self):
        if self.isolated and self.selected is not None:
            return self.hier.node_slice(self.selected)
        if self.prefix is not None:
            return slice(0, min(self.prefix, len(self.pos)))
        return slice(0, len(self.pos))

    def _rebuild(self, reset_camera=False):
        if self.run is None:
            return
        if self.actor is not None:
            self.p.remove_actor(self.actor, render=False)
            self.actor = None
        sl = self._visible()
        pts, rad, col = self.pos[sl], self.rad[sl], self.colors()[sl]
        cloud = pv.PolyData(pts)
        cloud['radius'] = rad
        cloud['rgb'] = col
        if self.quality == 'spheres':
            geom = pv.Sphere(radius=1.0, theta_resolution=16, phi_resolution=12)
            glyphs = cloud.glyph(geom=geom, scale='radius', orient=False)
            self.actor = self.p.add_mesh(glyphs, scalars='rgb', rgb=True, smooth_shading=True,
                                         specular=0.3, render=False, show_scalar_bar=False)
        else:
            self.actor = self.p.add_mesh(cloud, style='points_gaussian', render_points_as_spheres=True,
                                         emissive=False, scalars='rgb', rgb=True, render=False,
                                         show_scalar_bar=False)
            m = self.actor.mapper
            m.SetScaleArray('radius')
            m.SetScaleFactor(1.0)
            m.SetEmissive(False)
        self._overlays()
        if reset_camera:
            self.reset_view()
        self.p.render()

    def recolor(self):
        self._rebuild()

    def _overlays(self):
        for a in self.overlay_actors:
            self.p.remove_actor(a, render=False)
        self.overlay_actors = []
        if self.run is None:
            return
        sl = self._visible()
        g = gyration(self.pos[sl], self.rad[sl]) if self.isolated else self.gyr
        col = THEMES[self.theme]['overlay']
        com, rg = g['com'], g['rg']
        if self.show['rg']:
            # a circle of radius R_g around the centre of mass that always faces the camera
            import vtk
            src = vtk.vtkRegularPolygonSource()
            src.SetNumberOfSides(160); src.SetRadius(rg); src.SetCenter(0, 0, 0); src.GeneratePolygonOff()
            mp = vtk.vtkPolyDataMapper(); mp.SetInputConnection(src.GetOutputPort())
            f = vtk.vtkFollower(); f.SetMapper(mp); f.SetPosition(*com)
            f.SetCamera(self.p.renderer.GetActiveCamera())
            pr = f.GetProperty()
            pr.SetColor(*[int(col[i:i + 2], 16) / 255 for i in (1, 3, 5)]); pr.SetLineWidth(1.5)
            pr.SetOpacity(0.75); pr.LightingOff()
            f.PickableOff()
            self.p.renderer.AddActor(f)
            self.overlay_actors.append(f)
        if self.show['com']:
            L = max(3.0, 0.06 * rg)
            for ax in np.eye(3):
                ln = pv.Line(com - L * ax, com + L * ax)
                self.overlay_actors.append(self.p.add_mesh(ln, color=col, line_width=2, render=False, pickable=False))
        if self.show['axes']:
            for i, c in enumerate(('#E8603C', '#3CB878', '#4C8DFF')):
                v = g['axes'][:, i] * 2 * g['radii'][i]
                ln = pv.Line(com - v, com + v)
                self.overlay_actors.append(self.p.add_mesh(ln, color=c, line_width=3, render=False, pickable=False))

    # ---------------------------------------------------------------- replay
    def set_prefix(self, k):
        """Growth replay: show only the first k monomers (None: all)."""
        self.prefix = k
        self._rebuild()

    # ---------------------------------------------------------------- scale bar
    def _init_scalebar(self):
        """A bar of a round length (1, 2 or 5 x 10^k a, about 120 px) in the lower right corner,
        updated before every render. With perspective it is exact at the depth of the rotation
        centre (focal point); with parallel projection everywhere."""
        import vtk
        self._sb_pts = vtk.vtkPoints()
        self._sb_pts.SetNumberOfPoints(6)
        lines = vtk.vtkCellArray()
        for a, b in ((0, 1), (2, 3), (4, 5)):
            lines.InsertNextCell(2); lines.InsertCellPoint(a); lines.InsertCellPoint(b)
        poly = vtk.vtkPolyData(); poly.SetPoints(self._sb_pts); poly.SetLines(lines)
        self._sb_poly = poly
        mp = vtk.vtkPolyDataMapper2D(); mp.SetInputData(poly)
        self._sb_bar = vtk.vtkActor2D(); self._sb_bar.SetMapper(mp)
        self._sb_bar.GetProperty().SetLineWidth(2)
        self._sb_text = vtk.vtkTextActor()
        tp = self._sb_text.GetTextProperty()
        tp.SetFontSize(14); tp.SetJustificationToCentered(); tp.SetVerticalJustificationToBottom()
        ren = self.p.renderer
        ren.AddViewProp(self._sb_bar); ren.AddViewProp(self._sb_text)
        ren.AddObserver('StartEvent', lambda *_: self._update_scalebar())

    def units_per_pixel(self):
        """World length (units of a) per screen pixel at the focal point."""
        ren = self.p.renderer
        h = max(1, ren.GetSize()[1])
        cam = ren.GetActiveCamera()
        if cam.GetParallelProjection():
            return 2.0 * cam.GetParallelScale() / h
        d = cam.GetDistance()
        return 2.0 * d * math.tan(math.radians(cam.GetViewAngle()) / 2.0) / h

    def _update_scalebar(self):
        on = self.show['scalebar'] and self.run is not None
        self._sb_bar.SetVisibility(on); self._sb_text.SetVisibility(on)
        if not on:
            return
        upp = self.units_per_pixel()
        if not (upp > 0 and math.isfinite(upp)):
            return
        target = 120 * upp
        e = math.floor(math.log10(target))
        best = min((m * 10.0 ** k for k in (e - 1, e, e + 1) for m in (1, 2, 5)),
                   key=lambda L: abs(math.log(L / target)))
        px = best / upp
        w, _ = self.p.renderer.GetSize()
        x1, y = w - 30, 28
        x0 = x1 - px
        for i, (x, yy) in enumerate(((x0, y), (x1, y), (x0, y - 5), (x0, y + 5), (x1, y - 5), (x1, y + 5))):
            self._sb_pts.SetPoint(i, x, yy, 0)
        self._sb_pts.Modified(); self._sb_poly.Modified()
        col = [int(THEMES[self.theme]['overlay'][i:i + 2], 16) / 255 for i in (1, 3, 5)]
        self._sb_bar.GetProperty().SetColor(*col)
        self._sb_text.GetTextProperty().SetColor(*col)
        label = f'{best:g} a' if best >= 1e-3 else f'{best:.0e} a'
        self._sb_text.SetInput(label)
        self._sb_text.SetPosition((x0 + x1) / 2, y + 8)

    def set_parallel(self, on):
        """Parallel projection (no perspective; the scale bar then holds everywhere).
        Keeps the apparent size at the focal point when switching."""
        cam = self.p.camera
        if on and not cam.GetParallelProjection():
            cam.SetParallelScale(cam.GetDistance() * math.tan(math.radians(cam.GetViewAngle()) / 2.0))
        elif not on and cam.GetParallelProjection():
            # move the camera so the focal plane keeps its size
            d = cam.GetParallelScale() / math.tan(math.radians(cam.GetViewAngle()) / 2.0)
            cam.SetDistance(d)
        cam.SetParallelProjection(bool(on))
        self.p.render()

    # ---------------------------------------------------------------- settings
    def set_theme(self, theme):
        self.theme = theme
        self.p.set_background(THEMES[theme]['bg'])
        self._rebuild()

    def set_mode(self, mode, level=None):
        self.mode = mode
        if level is not None:
            self.level = level
        self._rebuild()

    def set_level(self, level):
        self.level = level
        if self.selected is not None and self.hier is not None:
            pass                      # keep the selection; the caller decides
        self._rebuild()

    def set_overlay(self, key, on):
        self.show[key] = on
        if key != 'scalebar':
            self._overlays()
        self.p.render()

    def set_quality(self, q):
        self.quality = q
        self._rebuild()

    # ---------------------------------------------------------------- selection
    def select(self, node):
        self.selected = node
        if node is None:
            self.isolated = False
        self._rebuild(reset_camera=self.isolated)

    def set_isolated(self, on):
        self.isolated = bool(on) and self.selected is not None
        self._rebuild(reset_camera=True)

    def pick(self, x, y, tol_px=6.0):
        """Monomer under display position (x, y) (VTK display pixels, origin bottom left).
        A monomer counts if the click ray passes within its radius plus tol_px screen pixels
        (monomers are often only a few pixels wide); of those whose sphere the ray actually
        hits, the one nearest to the camera, else the one closest to the ray. None if none."""
        ren = self.p.renderer
        ren.SetDisplayPoint(x, y, 0.0); ren.DisplayToWorld()
        a = np.array(ren.GetWorldPoint()[:3]) / ren.GetWorldPoint()[3]
        ren.SetDisplayPoint(x, y, 1.0); ren.DisplayToWorld()
        b = np.array(ren.GetWorldPoint()[:3]) / ren.GetWorldPoint()[3]
        d = b - a
        d /= np.linalg.norm(d)
        sl = self._visible()
        q = self.pos[sl] - a
        t = q @ d
        perp = np.sqrt(np.maximum((q * q).sum(1) - t * t, 0.0))
        rad = self.rad[sl]
        tol = tol_px * self.units_per_pixel()
        near = np.nonzero(perp <= rad + tol)[0]
        if len(near) == 0:
            return None
        hit = near[perp[near] <= rad[near]]
        i = hit[np.argmin(t[hit])] if len(hit) else near[np.argmin(perp[near] - rad[near])]
        return int(i + sl.start)

    # ---------------------------------------------------------------- camera
    def reset_view(self):
        """Look along the smallest principal axis (the largest extent faces the viewer)."""
        self.view_axis(3)

    def view_axis(self, k):
        """k = 1, 2, 3: look along principal axis k (others in the screen plane)."""
        sl = self._visible()
        g = gyration(self.pos[sl], self.rad[sl]) if self.isolated else self.gyr
        ax = g['axes']
        look = ax[:, k - 1]
        up = ax[:, 1] if k != 2 else ax[:, 2]
        if k == 1:
            up = ax[:, 1]
        cam = self.p.camera
        cam.SetViewAngle(30.0)                 # undo telephoto zoom
        cam.focal_point = g['com']
        cam.position = g['com'] + look * 10 * max(g['rg'], 1)
        cam.up = up
        self.p.reset_camera(render=False)
        self.p.render()

    def zoom(self, factor):
        """Magnify by factor around the focal point, without moving the camera: perspective
        narrows the view angle (telephoto), parallel projection shrinks the scale. No limit,
        and no near-plane clipping as when the camera itself moves in."""
        cam = self.p.camera
        if cam.GetParallelProjection():
            cam.SetParallelScale(max(1e-6, cam.GetParallelScale() / factor))
        else:
            cam.SetViewAngle(min(120.0, max(1e-4, cam.GetViewAngle() / factor)))
        self.p.renderer.ResetCameraClippingRange()
        self.p.render()

    def center_on(self, i):
        """Make monomer i the rotation and zoom centre (camera shifted, direction kept)."""
        cam = self.p.camera
        target = self.pos[i]
        shift = target - np.array(cam.GetFocalPoint())
        cam.SetFocalPoint(*target)
        cam.SetPosition(*(np.array(cam.GetPosition()) + shift))
        self.p.renderer.ResetCameraClippingRange()
        self.p.render()

    def spin(self, degrees):
        self.p.camera.Azimuth(degrees)
        self.p.render()

    def screenshot(self, path, scale=2):
        self.p.screenshot(path, scale=scale)
