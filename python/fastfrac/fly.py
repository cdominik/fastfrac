# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Fly through an aggregate: a first-person camera for the 3-D view (independent of Qt).

Controls (wired up in gui.ViewPanel): W/S forward/back, A/D sideways, E/Q up/down, Shift faster,
arrow keys turn (left/right) and look up/down, mouse drag also looks around, wheel changes the speed, R starts/stops recording, Esc ends the flight and
restores the previous view. Two modes (L switches): free (default) - looking up/down is unlimited
and 'up' turns with the camera, so loops are possible, as in a spaceship; level - the horizon stays
level (up = the view's up at the start) and looking up/down stops at the vertical; switching to
level also straightens the view up again.

Collision (off by default; C switches it): the camera is then a small sphere that cannot enter a
monomer; when a move would enter one, the camera slides along it, and stops if that is blocked too.
"""
import math
import numpy as np


def _unit(v):
    v = np.asarray(v, dtype=float)
    n = np.linalg.norm(v)
    return v / n if n > 0 else v


class Flight:
    LOOK_DEG_PER_PX = 0.15        # mouse sensitivity
    CROSS_SECONDS = 40.0          # default: crossing the aggregate (2 R_out) takes this long
    FAST = 4.0                    # Shift multiplies the speed
    TURN_DEG_PER_S = 30.0         # arrow keys: turning rate (Shift: twice as fast)
    TAU = 0.3                     # inertia: velocity and turning rates follow the keys with this
                                  # time constant (63 % after TAU; coasting distance v TAU)

    def __init__(self, scene):
        self.scene = scene
        self.active = False
        self.collision = False    # C switches it on: the camera then cannot enter a monomer
        self.recording = False
        self.path = []            # recorded camera states: (time, position, direction, up)
        self.speed_factor = 1.0
        self.turn_factor = 1.0    # multiplies TURN_DEG_PER_S
        self.blocked = False      # the last move was blocked by a monomer
        self.level = False        # level mode (horizon kept level); default: free
        self.vel = np.zeros(3)    # current velocity (world frame)
        self.rates = np.zeros(2)  # current turning rates, yaw and pitch (degrees per second)

    # ------------------------------------------------------------------ start / end
    def start(self, node=None):
        """Begin a flight. Without node: outside the aggregate, looking at its centre along
        the current view direction. With a node of the merge tree: at that cluster's edge,
        looking at its centre."""
        sc = self.scene
        cam = sc.p.camera
        self._saved = (tuple(cam.GetPosition()), tuple(cam.GetFocalPoint()), tuple(cam.GetViewUp()),
                       cam.GetViewAngle(), bool(cam.GetParallelProjection()))
        sl = sc._visible()
        pos, rad = np.asarray(sc.pos[sl], float), np.asarray(sc.rad[sl], float)
        from scipy.spatial import cKDTree
        self.tree = cKDTree(pos)
        self.pos_all, self.rad_all = pos, rad
        self.rmax = float(rad.max())
        self.margin = 0.15 * float(np.median(rad))          # radius of the camera "sphere"
        w = rad ** 3
        self.com = (w[:, None] * pos).sum(0) / w.sum()
        self.rout = float(np.max(np.linalg.norm(pos - self.com, axis=1) + rad))
        self.rg = float(math.sqrt((w * ((pos - self.com) ** 2).sum(1)).sum() / w.sum()))
        self.up = _unit(cam.GetViewUp())
        self.world_up = self.up.copy()
        view = _unit(np.array(cam.GetFocalPoint()) - np.array(cam.GetPosition()))
        if node is not None and sc.hier is not None:
            ns = sc.hier.node_slice(node)
            p, r = np.asarray(sc.pos[ns], float), np.asarray(sc.rad[ns], float)
            wc = r ** 3
            target = (wc[:, None] * p).sum(0) / wc.sum()
            reach = float(np.max(np.linalg.norm(p - target, axis=1) + r))
        else:
            target, reach = self.com, self.rout
        self.dir = view
        self.cam_pos = target - view * (reach + 3 * self.rmax)
        self.cam_pos = self._free_position(self.cam_pos, view)
        self.speed0 = 2 * self.rout / self.CROSS_SECONDS
        self.speed_factor = 1.0; self.turn_factor = 1.0
        self.vel = np.zeros(3); self.rates = np.zeros(2)
        self.path = []; self.recording = False
        if cam.GetParallelProjection():
            sc.set_parallel(False)
        cam.SetViewAngle(70.0)
        self.active = True
        self._apply()

    def stop(self):
        """End the flight and restore the view from before it."""
        if not self.active:
            return
        sc = self.scene; cam = sc.p.camera
        p, f, u, ang, par = self._saved
        cam.SetPosition(*p); cam.SetFocalPoint(*f); cam.SetViewUp(*u); cam.SetViewAngle(ang)
        if par:
            sc.set_parallel(True)
        sc.p.renderer.ResetCameraClippingRange()
        sc.p.render()
        self.active = False
        self.recording = False

    # ------------------------------------------------------------------ movement
    def speed(self, fast=False):
        return self.speed0 * self.speed_factor * (self.FAST if fast else 1.0)

    def change_speed(self, steps):
        """Each step multiplies the moving speed by 1.25 (or divides)."""
        self.speed_factor = float(min(100.0, max(0.01, self.speed_factor * 1.25 ** steps)))

    def change_turn(self, steps):
        """Each step multiplies the turning rate by 1.25 (or divides)."""
        self.turn_factor = float(min(10.0, max(0.1, self.turn_factor * 1.25 ** steps)))

    def look(self, dx, dy):
        """Mouse drag by (dx, dy) pixels: yaw about 'up', pitch about the right axis. Free mode:
        up turns with the pitch (no limit). Level mode: up is the world's up, and the view stops
        just short of the vertical."""
        if not self.active:
            return
        yaw = -math.radians(dx * self.LOOK_DEG_PER_PX)
        pitch = -math.radians(dy * self.LOOK_DEG_PER_PX)
        d = self._rotate(self.dir, self.up, yaw)
        right = _unit(np.cross(d, self.up))
        d2 = self._rotate(d, right, pitch)
        if self.level:                                # clamp the elevation to +-89 degrees
            u = self.world_up
            h = _unit(d - np.dot(d, u) * u)
            el = math.asin(max(-1.0, min(1.0, float(np.dot(_unit(d), u))))) + pitch
            el = max(-math.radians(89.0), min(math.radians(89.0), el))
            d = h * math.cos(el) + u * math.sin(el)
            self.up = u.copy()
        else:
            self.up = _unit(self._rotate(self.up, right, pitch))
            d = d2
        self.dir = _unit(d)
        if not self.level:                            # free: keep up orthogonal to the view
            self.up = _unit(self.up - np.dot(self.up, self.dir) * self.dir)
        self._apply()

    def toggle_level(self):
        """Switch between free and level mode; switching to level straightens the view up
        (up = the world's up; the direction keeps its heading, tilted at most 80 degrees)."""
        self.level = not self.level
        if self.level:
            u = self.world_up
            h = self.dir - np.dot(self.dir, u) * u
            if np.linalg.norm(h) < 1e-6:                     # looking straight up or down
                h = np.cross(u, _unit(np.cross(u, self.up + 1e-3)))
            h = _unit(h)
            el = math.asin(max(-1.0, min(1.0, float(np.dot(self.dir, u)))))
            el = max(-math.radians(80), min(math.radians(80), el))
            self.dir = _unit(h * math.cos(el) + u * math.sin(el))
            self.up = u.copy()
        else:                                         # free: the view's own up, perpendicular to it
            up = self.up - np.dot(self.up, self.dir) * self.dir
            if np.linalg.norm(up) < 1e-6:
                up = np.cross(_unit(np.cross(self.dir, self.world_up + 1e-3)), self.dir)
            self.up = _unit(up)
        self._apply()
        return self.level

    def turn(self, yaw_deg, pitch_deg):
        """Turn by the given angles (positive: right, up), as with the arrow keys."""
        self.look(yaw_deg / self.LOOK_DEG_PER_PX, -pitch_deg / self.LOOK_DEG_PER_PX)

    def step(self, dt, keys, fast=False):
        """Advance by dt seconds with the held keys: 'w', 'a', 's', 'd', 'q', 'e' set the target
        velocity, 'left', 'right', 'up', 'down' the target turning rates; the actual velocity and
        rates follow with the time constant TAU (inertia), so the camera also coasts after the
        keys are released. Returns True if the view changed."""
        if not self.active:
            return False
        a = 1.0 - math.exp(-dt / self.TAU)
        # turning
        rate = self.TURN_DEG_PER_S * self.turn_factor * (2.0 if fast else 1.0)
        target = np.array([rate * (('right' in keys) - ('left' in keys)),
                           rate * (('up' in keys) - ('down' in keys))], float)
        self.rates += (target - self.rates) * a
        if not target.any() and np.abs(self.rates).max() < 0.05:
            self.rates[:] = 0.0                               # settled: stop exactly
        turned = bool(self.rates.any())
        if turned:
            self.turn(self.rates[0] * dt, self.rates[1] * dt)
        # moving
        right = _unit(np.cross(self.dir, self.up))
        v = (self.dir * (('w' in keys) - ('s' in keys)) + right * (('d' in keys) - ('a' in keys))
             + self.up * (('e' in keys) - ('q' in keys)))
        vt = _unit(v) * self.speed(fast) if v.any() else np.zeros(3)
        self.vel += (vt - self.vel) * a
        if not vt.any() and np.linalg.norm(self.vel) < 1e-3 * self.speed0:
            self.vel[:] = 0.0                                 # settled: stop exactly
        moved = self._move(dt) if self.vel.any() else False
        return moved or turned

    def _move(self, dt):
        move = self.vel * dt
        new = self.cam_pos + move
        if self.collision:
            hit = self._blocking(new)
            if hit is not None:                           # glide along the monomer that blocks
                n = _unit(new - self.pos_all[hit])
                into = min(0.0, float(np.dot(move, n)))
                move_t = move - into * n
                self.vel = self.vel - min(0.0, float(np.dot(self.vel, n))) * n
                new = self.cam_pos + move_t
                if self._blocking(new) is not None:
                    self.blocked = True
                    self.vel[:] = 0.0
                    return False                           # blocked: stay
        self.blocked = False
        self.cam_pos = new
        self._apply()
        return True

    # ------------------------------------------------------------------ recording
    def toggle_recording(self):
        self.recording = not self.recording
        if self.recording:
            self.path = [self._state()]
        return self.recording

    def _state(self):
        import time
        return (time.monotonic(), self.cam_pos.copy(), self.dir.copy(), self.up.copy())

    def set_state(self, state):
        """Put the camera into a state (position, direction, up), e.g. one frame of a flight movie."""
        self.cam_pos, self.dir, self.up = (np.array(v, float) for v in state[-3:])
        self._apply()

    def movie_states(self, fps=30, max_gap=0.5, smooth_s=0.2):
        """Camera states at exactly 1/fps intervals: the recorded states (time-stamped, but rendered
        at an uneven rate during the flight) are interpolated in time - positions linearly, view
        directions and up vectors along great circles - then smoothed with a Gaussian of smooth_s
        seconds (like a steadicam). Pauses longer than max_gap seconds are shortened to max_gap."""
        if len(self.path) < 2:
            return []
        t = np.array([p[0] for p in self.path], float)
        dt = np.diff(t)
        t = np.concatenate([[0.0], np.cumsum(np.minimum(dt, max_gap))])
        P = np.array([p[1] for p in self.path], float)
        D = np.array([p[2] for p in self.path], float)
        U = np.array([p[3] for p in self.path], float)
        keep = np.concatenate([[True], np.diff(t) > 1e-6])            # drop duplicate time stamps
        t, P, D, U = t[keep], P[keep], D[keep], U[keep]
        if len(t) < 2:
            return []
        tf = np.arange(0.0, t[-1] + 1e-9, 1.0 / fps)
        Pf = np.stack([np.interp(tf, t, P[:, k]) for k in range(3)], 1)

        def sphere_interp(V):
            out = np.empty((len(tf), 3))
            j = np.clip(np.searchsorted(t, tf, side='right') - 1, 0, len(t) - 2)
            w = (tf - t[j]) / (t[j + 1] - t[j])
            for i, (a, b, x) in enumerate(zip(V[j], V[j + 1], w)):
                c = float(np.clip(np.dot(a, b), -1, 1)); om = math.acos(c)
                out[i] = a if om < 1e-9 else (math.sin((1 - x) * om) * a + math.sin(x * om) * b) / math.sin(om)
            return out
        Df, Uf = sphere_interp(D), sphere_interp(U)
        sig = smooth_s * fps
        if sig > 0.5 and len(tf) > 3:
            r = int(3 * sig); k = np.exp(-0.5 * (np.arange(-r, r + 1) / sig) ** 2); k /= k.sum()

            def smooth(A):
                pad = np.concatenate([np.repeat(A[:1], r, 0), A, np.repeat(A[-1:], r, 0)])
                return np.stack([np.convolve(pad[:, c], k, mode='valid') for c in range(3)], 1)
            Pf, Df, Uf = smooth(Pf), smooth(Df), smooth(Uf)
        states = []
        for p, d, u in zip(Pf, Df, Uf):
            d = _unit(d); u = _unit(u - np.dot(u, d) * d)
            states.append((p, d, u))
        return states

    # ------------------------------------------------------------------ status
    def hud(self):
        if not self.active:
            return ''
        r = np.linalg.norm(self.cam_pos - self.com) / max(self.rg, 1e-300)
        rec = '   ● recording' if self.recording else ''
        blk = ' (blocked by a monomer)' if self.blocked and self.collision else ''
        return (f'Fly ({"level" if self.level else "free"}, L switches) · {r:.2f} R_g from the centre · '
                f'speed x{self.speed_factor:.2g} (+/-), turning x{self.turn_factor:.2g} ([/])'
                f' · collision {"on" if self.collision else "off"} (C){blk}{rec} · arrows turn, W/S/A/D move · Esc ends')

    # ------------------------------------------------------------------ internals
    def _blocking(self, p):
        """Index of a monomer the camera sphere at p would enter, or None."""
        idx = self.tree.query_ball_point(p, self.rmax + self.margin)
        if not idx:
            return None
        idx = np.asarray(idx)
        d = np.linalg.norm(self.pos_all[idx] - p, axis=1) - self.rad_all[idx]
        k = int(np.argmin(d))
        return int(idx[k]) if d[k] < self.margin else None

    def _free_position(self, p, back):
        """Move p backwards (against back) until it is outside every monomer."""
        for _ in range(200):
            if self._blocking(p) is None:
                return p
            p = p - back * self.rmax
        return p

    @staticmethod
    def _rotate(v, axis, ang):
        a = _unit(axis)
        return v * math.cos(ang) + np.cross(a, v) * math.sin(ang) + a * np.dot(a, v) * (1 - math.cos(ang))

    def _apply(self):
        sc = self.scene; cam = sc.p.camera
        cam.SetPosition(*self.cam_pos)
        cam.SetFocalPoint(*(self.cam_pos + self.dir * max(self.rg, 1.0)))
        cam.SetViewUp(*self.up)
        far = float(np.linalg.norm(self.cam_pos - self.com) + 2 * self.rout)
        near = max(0.02 * float(self.rad_all.min()), far * 1e-5)
        cam.SetClippingRange(near, far)
        if self.recording:
            self.path.append(self._state())
        sc.p.render()
