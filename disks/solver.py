"""Numerical proposal engine for certified single-frequency decisions.

All claims go through replay.py. Failure to find a certificate is a normal,
explicit outcome. The search uses NumPy for small dense arrays. No SDP
server, external solver process, randomness or optimization package is needed.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path
from fractions import Fraction as F

import numpy as np

import replay as ex

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "Reciprocal"))
import reciprocal as rp

I = np.eye(2, dtype=complex)
J = np.array([[[1, 0], [0, 0]], [[0, 1], [1, 0]], [[0, 0], [0, 1]]], complex)
E = np.stack([J, 1j * J], axis=1).reshape(6, 2, 2)


def arr(s):
    v = lambda z: complex(float(z.r), float(z.i))
    return (
        np.asarray(list(map(v, s.S)), dtype=complex).reshape(2, 2),
        float(s.delta),
        v(s.g),
        math.sqrt(float(s.tau2)),
    )


def record(S, d, g, t=ex.LIMIT):
    def cz(x):
        return [str(F(float(x.real))), str(F(float(x.imag)))]

    return dict(
        S=[cz(z) for z in np.asarray(S).reshape(-1)],
        delta=str(d),
        g=cz(g) if isinstance(g, complex) else [str(g), 0],
        tau2=str(t),
    )


def adj(X):
    return X.conj().swapaxes(-2, -1)


def mat(v):
    a, b, d = v[::2] + 1j * v[1::2]
    return np.array([[a, b], [b, d]], complex)


def vec(Y):
    return np.ascontiguousarray(Y[(0, 0, 1), (0, 1, 1)], dtype=np.complex128).view(
        float
    )


def pack(Y):
    return [int(round(float(x) * ex.UNIT)) for x in vec(Y)]


def feedback(X, g):
    # X(I-GX)^-1
    return X + g / (1 - g * X[1, 1]) * np.outer(X[:, 1], X[1, :])


def original(Y, g):
    # Y(I+GY)^-1
    return feedback(Y, -g)


def response(X, g):
    return X[0, 0] + g * X[0, 1] * X[1, 0] / (1 - g * X[1, 1])


def weights(W):
    """Round a PSD prediction outwards on a common scale. Validated exactly."""
    s = float(np.trace(W, axis1=-2, axis2=-1).real.sum())
    if not (0 < s < math.inf):
        raise ArithmeticError("invalid inverse trace")
    whole = []
    for M in W:
        a, b, c, d = (
            int(round(float(x) / s * 10**14))
            for x in (M[0, 0].real, M[0, 1].real, M[0, 1].imag, M[1, 1].real)
        )
        a, d = max(a, 0) + 2, max(d, 0) + 2
        if a * d < b * b + c * c:
            if a >= d:
                d = (b * b + c * c) // a + 1
            else:
                a = (b * b + c * c) // d + 1
        whole += [a, b, c, d]
    return whole


def slacks(X, S, delta, g):
    Y = feedback(X, g)
    B = I + np.diag([0, g]) @ Y
    R = Y - S @ B
    return np.stack((adj(B) @ B - adj(Y) @ Y, delta**2 * (adj(B) @ B) - adj(R) @ R))


class Barrier:
    """One linear support query or the minimum modulus in feedback coordinates.

    If 'phase' is a unit complex number, minimize -Re(conj(phase)*y).
    Otherwise minimize |y|^2/(2 tau), with the same minimizer as |y|.
    Each strictly feasible iterate can yield a PSD trace cut. There is no
    requirement to trust stationarity, residual tolerances or optimality.
    """

    def __init__(self, S, delta, g, tau):
        self.S, self.d, self.g, self.tau = S, delta, g, tau
        self.G = np.diag([0, g])
        # -M_j(Y) = A_j(Y)^*A_j(Y) - B_j(Y)^*B_j(Y)
        self.da = np.stack((self.G @ E, delta * (self.G @ E)))
        self.db = np.stack((E, E - S @ (self.G @ E)))
        p = (
            adj(self.db)[:, :, None] @ self.db[:, None]
            - adj(self.da)[:, :, None] @ self.da[:, None]
        )
        self.second = p + adj(p)
        self.hmin = np.diag([1 / tau, 1 / tau, 0, 0, 0, 0])
        self.steps = 0
        self.lines = 0

    def state(self, Y, derivatives=False):
        A = I + self.G @ Y
        B = Y - self.S @ A
        aa = adj(A) @ A
        L = np.stack((aa - adj(Y) @ Y, self.d**2 * aa - adj(B) @ B))
        r = L[:, 0, 0].real
        s = L[:, 1, 1].real
        z = L[:, 0, 1]
        det = r * s - z.real**2 - z.imag**2
        if np.any((r <= 0) | (s <= 0) | (det <= 0)) or not np.isfinite(det).all():
            return None
        value = float(np.log(det).sum())
        if not derivatives:
            return value
        U = np.empty_like(L)
        U[:, 0, 0] = s / det
        U[:, 1, 1] = r / det
        U[:, 0, 1] = -z / det
        U[:, 1, 0] = U[:, 0, 1].conj()
        # D is the derivative of M (= minus the derivative of L)
        p = (
            adj(self.db) @ np.stack((Y, B))[:, None]
            - adj(self.da) @ np.stack((A, self.d * A))[:, None]
        )
        D = p + adj(p)
        U_D = U[:, None] @ D
        g = np.einsum("niuu->i", U_D).real
        H = np.einsum("nuv,nijvu->ij", U, self.second).real
        H += np.einsum("niuv,njvu->ij", U_D, U_D).real
        return value, U, g, H

    def follow(self, Y, phase=None, stages=10):
        y = vec(Y).copy()
        force = np.zeros(6)
        if phase is not None:
            force[0:2] = (-phase.real, -phase.imag)
        base = max(self.d, 1e-8)
        for k in range(stages):
            mu = base * (0.2 * 0.1**k)
            for _ in range(32):
                self.steps += 1
                info = self.state(mat(y), True)
                if info is None:
                    return
                v, U, g, H = info
                if phase is None:
                    force[:2] = y[:2] / self.tau
                    H += self.hmin / mu
                g += force / mu
                H = (H + H.T) * 0.5
                try:
                    step = np.linalg.solve(H, -g)
                except np.linalg.LinAlgError:
                    break
                gain = -float(g @ step)
                if not math.isfinite(gain) or gain <= 1e-10:
                    break
                alpha = 1.0
                advanced = False
                for _ in range(36):
                    self.lines += 1
                    step1 = alpha * step
                    trial = y + step1
                    val = self.state(mat(trial))
                    if val is not None:
                        diff = force @ step1
                        if phase is None:
                            diff += step1[:2] @ step1[:2] / (2 * self.tau)
                        if diff / mu + (v - val) <= -0.01 * alpha * gain:
                            y = trial
                            advanced = True
                            break
                    alpha *= 0.5
                if not advanced:
                    break
            Y = mat(y)
            info = self.state(Y, True)
            if info is None:
                return
            yield Y, info[1] * mu


def next_phase(disks, tau, avoid):
    """Locate a midpoint of a surviving arc by angles. Only guides searches."""
    ends = [0.0, math.tau]
    planes = []
    for a, b, c in disks:
        A = 2 * float(b.r) * tau
        B = 2 * float(b.i) * tau
        C = -float(c) - float(a) * tau * tau
        length = math.hypot(A, B)
        if length == 0:
            continue
        angle = math.atan2(B, A)
        norm = C / length
        width = math.acos(min(1.0, max(-1.0, norm)))
        ends.extend([(angle + width) % math.tau, (angle - width) % math.tau])
        planes.append((A / length, B / length, norm))
    ends.sort()
    candidates = []
    for u, v in zip(ends, ends[1:]):
        if v - u < 1e-13:
            continue
        middle = (u + v) / 2
        phase = complex(math.cos(middle), math.sin(middle))
        room = min(
            (z - x * phase.real - y * phase.imag for x, y, z in planes), default=1.0
        )
        if room >= -1e-12:
            distance = min((abs(phase - f) for f in avoid), default=2.0)
            candidates.append(((v - u) * min(1.0, distance * 1e5), middle, phase))
    return max(candidates, key=lambda x: x[:2])[2] if candidates else None


class Evidence:
    """Only rational checks can change an open decision to a resolved one."""

    def __init__(self, rec):
        self.rec = rec
        self.s = ex.Instance.from_record(rec)
        self.q = ex.quadratics(self.s) if self.s.convex() else None
        self.S, self.delta, self.g, self.tau = arr(self.s)
        self.anchor = {}
        self.cuts = []
        self.ds = []
        self.complete = False
        self.closed = False
        self.stats = dict(support=0, steps=0, trials=0, rational_disks=0, rejected=0)
        self.route = "open"
        self.traces = []

    def add_point(self, X):
        p = pack(X)
        try:
            label = ex.witness(self.s, p)
        except (ex.Invalid, OverflowError):
            self.stats["rejected"] += 1
            return
        if label not in self.anchor:
            self.anchor[label] = p
        if len(self.anchor) == 2:
            if self.closed:
                raise RuntimeError("opposite witnesses conflict with a disk")
            self.complete = True

    def add_cut(self, candidate):
        if self.q is None or candidate in self.cuts or not self.anchor:
            return
        d = ex.cut(self.s, self.q, candidate)
        self.stats["rational_disks"] += 1
        self.cuts.append(candidate)
        self.ds.append(d)
        if ex.excluded([d], self.s.tau2):
            self.cuts, self.ds = [candidate], [d]
            self.closed = True
        elif len(self.ds) > 1 and ex.excluded(self.ds, self.s.tau2):
            self.closed = True
        if self.closed:
            if len(self.anchor) > 1:
                raise RuntimeError("disk conflicts with a pair")
            self.complete = True

    def finish(self, route):
        if len(self.anchor) == 2:
            p = ex.package(self.rec, "both", [self.anchor[k] for k in ex.POINTS], [])
        elif self.closed:
            p = ex.package(
                self.rec, next(iter(self.anchor)), list(self.anchor.values()), self.cuts
            )
        elif ex.closed_evidence(self.s):
            p = ex.package(self.rec, "empty", [], [])
        else:
            p = ex.package(self.rec, "open", [], [])
        ex.check(self.rec, p)
        self.route = route if p["label"] != "open" else "open"
        return p, dict(**self.stats, route=self.route, cuts=len(p["cuts"]))

    def solve(self, max_support=7, stages=10):
        if not 1 <= max_support <= 8 or not 1 <= stages <= 14:
            raise ValueError("solver effort outside supported range")
        s, d, g, tau = self.S, self.delta, self.g, self.tau
        if ex.closed_evidence(self.s):
            return self.finish("norm")
        if not self.s.convex() or d <= 0:
            return self.finish("domain")
        X, dist, _ = rp.nearest(s)
        room = d - float(dist)
        if room <= 1.0e-13:
            return self.finish("interior")
        # Scale the closest solution slightly toward zero. This preserves a
        # strictly feasible error margin by the triangle inequality.
        X0 = X * (1 - min(0.15, room * 0.38))
        self.add_point(X0)
        self.add_point(X * (1 - min(1e-9, room * 0.05)))
        if self.complete or not self.anchor:
            return self.finish("initial")
        try:
            self.add_cut("reciprocal")
        except ex.Invalid:
            if (
                self.s.convex()
                and (ex.ONE - self.s.g * self.s.S[3]).sq()
                > self.s.delta**2 * self.s.g.sq()
            ):
                raise
        if self.complete:
            return self.finish("symmetry")
        minimum = "short" in self.anchor
        if self.ds:
            _, b, _ = self.ds[0]
            axis = complex(-float(b.r), -float(b.i))
        else:
            axis = response(X0, g)
        Y = feedback(X0, g)
        B = Barrier(s, d, g, tau)
        tried = []
        for j in range(max_support):
            self.stats["support"] += 1
            if minimum:
                phase = None
            elif not j:
                phase = axis / abs(axis) if abs(axis) > 1e-15 else complex(1.0)
            else:
                phase = next_phase(self.ds, tau, tried)
                if phase is None:
                    break
            if phase is not None:
                tried.append(phase)
            last = None
            for k, (trial, W) in enumerate(B.follow(Y, phase, stages)):
                last = (trial, W)
                X1 = original(trial, g)
                self.traces.append((k, trial[0, 0], phase))
                if minimum == (abs(trial[0, 0]) < tau):
                    self.add_point(X1)
                if self.complete:
                    break
                # Check early then at increasing precision. Reuse earlier
                # cuts to guide later directions.
                if k + 1 == stages or k in (3, 6):
                    self.add_cut(weights(W))
                    if self.complete:
                        break
            self.stats.update(steps=B.steps, trials=B.lines)
            if self.complete or last is None:
                break
            if minimum:
                break
        return self.finish("dual" if self.closed else "barrier")


def solve(rec, **kwargs):
    return Evidence(rec).solve(**kwargs)
