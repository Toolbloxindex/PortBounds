"""Projection with a numerical lower Gram split and a feasible primal check.

Requires NumPy and SciPy. A compact nonlinear solve locates a candidate split.
The reported objective interval is recomputed from feasible matrices and is
independent of convergence of the equation solver. Finite precision only.
"""

import numpy as np
from scipy.optimize import least_squares, brentq


def star(x):
    return x.conj().T


def herm(x):
    return (x + star(x)) * 0.5


def spectrum(x):
    return np.linalg.eigh(herm(x))


def recompose(u, d):
    return herm((u * d) @ star(u))


def root(x):
    d, u = spectrum(x)
    return recompose(u, np.sqrt(np.maximum(0, d)))


def vnorm(x):
    return float(np.linalg.svd(x, compute_uv=False).sum())


def rank(s):
    return int(np.count_nonzero(s > 3.0e-12 * max(1.0, float(s[0])))) if len(s) else 0


def encode(m):
    i, j = np.triu_indices(len(m))
    a = m[i, j]
    if np.iscomplexobj(m):
        return np.r_[a.real, a[i < j].imag]
    return a


def decode(y, k, c):
    z = np.zeros((k, k), "c16" if c else "f8")
    i, j = np.triu_indices(k)
    z[i, j] = y[: len(i)]
    if c:
        z[i[i < j], j[i < j]] += 1j * y[len(i) :]
    z[j, i] = z[i, j].conj()
    return z


def mat_inv_root(a):
    s, u = spectrum(a)
    d = np.sqrt(np.clip(s, 1.0e-19, None))
    return recompose(u, d), recompose(u, 1 / d), float(d.sum())


class Problem:
    """Fixed A and T, with work in the joint row space. Reuse across budgets."""

    def __init__(self, a, b):
        self.c = np.iscomplexobj(a) or np.iscomplexobj(b)
        ty = "c16" if self.c else "f8"
        A = np.asarray(a, dtype=ty)
        T = np.asarray(b, dtype=ty)
        if (
            A.ndim != 2
            or T.ndim != 2
            or A.shape[1] != T.shape[1]
            or not min(A.shape + T.shape)
        ):
            raise ValueError("incompatible matrices")
        if not (np.all(np.isfinite(A)) and np.all(np.isfinite(T))):
            raise ValueError("invalid coefficients")
        self.original = (A, T)
        total = np.vstack((A, T))
        _, s, v = np.linalg.svd(total, full_matrices=False)
        self.n = n = rank(s)
        self.domain = star(v[:n])
        self.a = A @ self.domain
        self.d2 = herm(star(self.a) @ self.a)
        self.d = vnorm(A)
        self.base = sum(s)
        low = T @ self.domain
        _, sig, v = np.linalg.svd(low, full_matrices=low.shape[0] < low.shape[1])
        self.p = p = rank(sig)
        self.J = star(v[:p])
        self.sig = sig[:p]
        self.Z = self.J * self.sig
        self.scale = max(0.1, float(sig[0]) if len(sig) else 1.0)
        self.h = s[:n]
        # SVD coordinates diagonalize the full polar factor.
        if n > p:
            k = star(v[p:])
            hk = self.h[:, None] * k
            self.G = herm(hk @ np.linalg.solve(star(k) @ hk, star(hk)))
        else:
            self.G = np.zeros((n, n), dtype=ty)
        self.gamma = float(np.trace(self.G).real)
        self.calls = 0

    def _calc(self, y, h, fixed=None):
        self.calls += 1
        L, inv, u = mat_inv_root(self.d2 + self.Z @ y @ star(self.Z))
        rr = self.sig[:, None] * (np.eye(self.p) - y) * self.sig
        R, r_inv, v = mat_inv_root(rr)
        alpha = v / max(1.0e-14, u - h) if fixed is None else fixed
        grad = herm(
            star(self.Z) @ inv @ self.Z - alpha * (self.sig[:, None] * r_inv * self.sig)
        )
        C = herm(L - (self.J @ R @ star(self.J)) / alpha)
        return grad, self.a @ inv @ C, float(np.trace(C).real), alpha

    def _cert(self, h, y, b, kind, alpha=None):
        A, T = self.original
        # The right singular factors from the original T, including any
        # roundoff-level directions, remain fixed in these recoveries.
        z = star(self.Z @ root(y)) @ star(self.domain)
        w = star(self.Z @ root(np.eye(self.p) - y)) @ star(self.domain)
        lower = float(np.hypot(max(0.0, vnorm(np.vstack([A, z])) - h), vnorm(w)))
        b = b @ star(self.domain)
        mass = vnorm(b)
        if mass > h:
            b *= h / mass
        upper = vnorm(np.vstack([A - b, T]))
        return dict(
            B=b,
            X=herm(star(z) @ z),
            lower=lower,
            upper=upper,
            budget=h,
            normalized_gap=(upper - lower) / max(1.0, self.base),
            mass=vnorm(b),
            method=kind,
            alpha=alpha,
            calls=self.calls,
            gamma=self.gamma,
        )

    def _warm(self, h, fixed, loops=45):
        """Projected ascent with a monotone line search avoids starting a
        complementarity solve on a singular boundary. Only a warm start."""
        p = self.p
        ident = np.eye(p, dtype="c16" if self.c else "f8")

        def obj(y):
            u = np.sqrt(
                np.clip(
                    np.linalg.eigvalsh(herm(self.d2 + self.Z @ y @ star(self.Z))),
                    0,
                    None,
                )
            ).sum()
            v = np.sqrt(
                np.clip(
                    np.linalg.eigvalsh(
                        herm(self.sig[:, None] * (ident - y) * self.sig)
                    ),
                    0,
                    None,
                )
            ).sum()
            if fixed is not None:
                return u + fixed * v
            return float(np.hypot(u - h, v))

        y = ident * 0.36
        f = obj(y)
        step = 0.35
        for j in range(loops):
            grad, _, _, alpha = self._calc(y, h, fixed)
            scale = 1 if fixed is not None else np.hypot(1.0, alpha)
            grad = grad / (self.scale * scale)
            t = step
            for k in range(40):
                s, u = spectrum(y + t * grad)
                over = max(0.0, s[-1] - 1)
                v = recompose(u, np.clip(s, 0.0, 1.0))
                diff = v - y
                if np.linalg.norm(diff) < 1.0e-13:
                    break
                w = 0.72 if over > 0.0 or s[0] < 0 else 1.0
                z = herm(y + w * diff)
                new = obj(z)
                if new >= f + 1.0e-4 * w * self.scale * float(np.vdot(grad, diff).real):
                    f = new
                    y = z
                    break
                t *= 0.5
            step = max(0.0001, min(1000.0, t * 1.75))
            if np.linalg.norm(diff) < 1.0e-9:
                break
        return y

    def _root(self, h, init, fixed=None):
        p = self.p
        ident = np.eye(p, dtype="c16" if self.c else "f8")
        if p == 1:

            def grad(x):
                return self._calc(ident * x, h, fixed)[0][0, 0].real

            hi = 1 - 2e-14
            f0 = grad(0.0)
            f1 = grad(hi)
            if f0 <= 0:
                return ident * 0.0
            if f1 >= 0:
                return ident * hi
            return ident * brentq(grad, 0.0, hi, xtol=1.0e-14)

        def unpack(a):
            q = decode(a, p, self.c)
            e, u = spectrum(q)
            return q, recompose(u, np.clip(e, 0.0, 1.0 - 1.0e-12))

        def fun(a):
            q, y = unpack(a)
            g = self._calc(y, h, fixed)[0]
            return encode(q - y - g / self.scale)

        if init <= 0:
            init_y = self._warm(h, fixed, 80 if init == 0 else 240)
            e, u = spectrum(init_y)
            if init == -1 and e[-1] > 0.8:
                low = np.where(e < e[-1] * 0.70, 0.0, e)
                trial = recompose(u, low)
                L2 = herm(self.d2 + self.Z @ trial @ star(self.Z))
                if np.linalg.eigvalsh(L2)[0] > 1.0e-10:
                    init_y = trial
                    e = low
            init_g = self._calc(init_y, h, fixed)[0]
            clip = recompose(u, (e < 1.0e-7).astype(float))
            x = encode(init_y + clip @ init_g @ clip / self.scale)
        else:
            x = encode(ident * init)
        fit = least_squares(
            fun, x, max_nfev=50, gtol=4.0e-12, xtol=4.0e-12, ftol=1.0e-13, x_scale="jac"
        )
        return unpack(fit.x)[1]

    def weighted(self, alpha):
        if not np.isfinite(alpha) or alpha <= 0 or self.p == 0:
            raise ValueError("need nonzero lower block and positive finite weight")
        self.calls = 0
        y = self._root(0.0, 0, alpha)
        _, b, h, _ = self._calc(y, 0.0, alpha)
        return self._cert(max(0.0, h), y, b, "weighted", alpha)

    def solve(self, h=1.0):
        if not np.isfinite(h) or h < 0:
            raise ValueError("budget must be finite and nonnegative")
        self.calls = 0
        I = np.eye(self.p, dtype="c16" if self.c else "f8")
        if h >= self.d:
            return self._cert(h, 0 * I, self.a.copy(), "inside")
        if h == 0:
            return self._cert(h, I, self.a * 0, "zero")
        if self.gamma >= h or not self.p:
            b = self.a @ (self.G / self.h[:, None]) * (h / self.gamma)
            return self._cert(h, I, b, "short")
        if self.n and self.p:
            d, U = spectrum(self.d2)
            if d[0] > 1.0e-12:
                # The zero split is attainable iff D-(||A||_*-h)|T|/||T||_* is PSD.
                alpha = float(self.sig.sum()) / (self.d - h)
                C = herm(recompose(U, np.sqrt(d)) - (self.Z @ star(self.J)) / alpha)
                if np.linalg.eigvalsh(C)[0] >= -1.0e-10:
                    b = self.a @ recompose(U, 1 / np.sqrt(d)) @ C
                    return self._cert(h, I * 0, b, "stack", alpha)
        best = None
        for guess in (0, -1, 0.014):
            y = self._root(h, guess)
            _, b, _, alpha = self._calc(y, h)
            z = self._cert(h, y, b, "scalar" if self.p == 1 else "split", alpha)
            if best is None or z["normalized_gap"] < best["normalized_gap"]:
                best = z
            if best["normalized_gap"] <= 2.0e-8 or self.p == 1:
                break
        best["calls"] = self.calls
        return best
