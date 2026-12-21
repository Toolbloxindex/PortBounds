"""Independent nonlinear reference in the original coordinates.

The solver controls analytic derivatives of each principal minor. Its exit
flag is never evidence. Only strict rational witnesses survive. This route
can find disagreements but cannot certify a stable decision.
"""

import numpy as np
from scipy.optimize import minimize

import replay as ex
from solver import E, I, adj, arr, mat, vec, pack, response, rp


class Direct:
    def __init__(self, s):
        self.s = s
        S, d, g, tau = arr(s)
        self.S, self.d, self.g, self.tau = S, d, g, tau
        X, dist, _ = rp.nearest(S)
        self.room = d - float(dist)
        self.X0 = X * (1 - min(0.15, max(0.0, self.room) * 0.38))
        self.factor = 1 if abs(response(self.X0, g)) >= tau else -1
        self.scale = max(1.0, np.trace(I - adj(self.X0) @ self.X0).real / d)
        self.iterations = 0

    def matrix(self, u):
        return self.X0 + self.d * mat(u)

    def loss(self, u):
        X = self.matrix(u)
        w = response(X, self.g)
        beta = self.g * X[0, 1] / (1 - self.g * X[1, 1])
        slope = np.array([1.0, 2 * beta, beta**2]) * np.conj(w)
        q = self.factor / self.tau
        j = np.column_stack([slope.real, -slope.imag]).reshape(6) * q
        return float(q * abs(w) ** 2 / (2 * self.d)), j

    def constraints(self, u, grad=False):
        X = self.matrix(u)
        Z = (X - self.S) / self.d
        r = [(I - adj(X) @ X) / self.d, I - adj(Z) @ Z]
        result = []
        for i, H in enumerate(r):
            v = H[0, 0].real
            w = H[1, 1].real
            z = H[0, 1]
            scale = self.scale if i == 0 else 1.0
            if not grad:
                result.extend((v, w, (v * w - abs(z) ** 2) / scale))
            else:
                F = adj(E) @ (X if i == 0 else Z)
                R = -(F + adj(F))
                a, b, c = R[:, 0, 0].real, R[:, 1, 1].real, R[:, 0, 1]
                result.extend(
                    (a, b, (w * a + v * b - 2 * (z.conjugate() * c).real) / scale)
                )
        return np.asarray(result)

    def gradient(self, u):
        return self.constraints(u, True)

    def candidate(self, X):
        anchor = pack(self.X0)
        first = ex.witness(self.s, anchor)
        for f in (0.0, 1e-10, 1e-8, 1e-6, 1e-4, 0.01, 0.1):
            p = pack((1 - f) * X + f * self.X0)
            try:
                second = ex.witness(self.s, p)
            except ex.Invalid:
                continue
            if second != first:
                return [anchor, p] if first == "clear" else [p, anchor]
        return None

    def run(self):
        if self.room <= 1e-13:
            return None
        a = np.zeros(6)
        g = self.loss(a)[1]
        ascent = -g / max(np.linalg.norm(g), 1e-14)
        # Feasible center, radial move and two deterministic rotated starts.
        tangent = np.column_stack([-ascent[1::2], ascent[0::2]]).ravel()
        starts = [
            a,
            0.55 * ascent,
            0.55 * ascent + 0.45 * tangent,
            0.55 * ascent - 0.45 * tangent,
        ]
        cons = {"type": "ineq", "fun": self.constraints, "jac": self.gradient}
        for v in starts:
            res = minimize(
                self.loss,
                v,
                method="SLSQP",
                jac=True,
                constraints=[cons],
                bounds=[(-2.01, 2.01)] * 6,
                options=dict(ftol=5.0e-12, maxiter=180, disp=False),
            )
            self.iterations += int(res.nit)
            if np.isfinite(res.x).all():
                p = self.candidate(self.matrix(res.x))
                if p is not None:
                    return p
        return None


def solve(rec):
    d = Direct(ex.Instance.from_record(rec))
    points = d.run()
    if points is None:
        return None, d.iterations
    proof = ex.package(rec, "both", points, [])
    ex.check(rec, proof)
    return proof, d.iterations
