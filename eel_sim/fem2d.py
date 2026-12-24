"""Full-vector modes of a waveguide cross-section by the finite-element method.

The mode travels along y (the laser axis) as exp(i n_eff k0 y - i w t); x is lateral, z is up. With the scaled field
e_t = n_eff E_t and e_y (E_y = -+ i e_y), and lengths in units of 1/k0, Maxwell's equations for E become [1, 2]

    curl_t curl_t e_t - eps e_t + n_eff^2 (e_t + grad_t e_y) = 0,     div_t (e_t + grad_t e_y) + eps_y e_y = 0,

a linear eigenproblem A v = n_eff^2 B v with symmetric matrices. e_t uses edge elements, whose tangential part is
continuous while the normal part may jump, as it does at a material interface; e_y uses the matching continuous elements.
That pairing keeps false modes away from the real ones.

The mesh is a grid of rows and columns whose lines may tilt, so that material interfaces, tilted ridge walls included, lie
on cell edges and never cut a cell. Complex node coordinates make a layer that absorbs outgoing waves without reflecting
them (a perfectly matched layer) [3]. Im eps > 0 is loss.

[1] J.-F. Lee, D.-K. Sun, Z. J. Cendes, IEEE Trans. Microwave Theory Tech. 39, 1262 (1991).
[2] J. Jin, The Finite Element Method in Electromagnetics, 3rd ed., Wiley (2014).
[3] W. C. Chew, W. H. Weedon, Microwave Opt. Technol. Lett. 7, 599 (1994).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

ORDER = 3


def _basis(p, t):
    """Values of the 1D functions at points t in 0..1: V (continuous, degree p: two end functions, then bubbles),
    dV/dt, and W (discontinuous, degree p - 1), which contains every dV/dt."""
    s = 2 * t - 1
    P = [np.ones_like(s), s]
    for k in range(1, p + 1):
        P.append(((2 * k + 1) * s * P[k] - k * P[k - 1]) / (k + 1))
    V, dV = [1 - t, t], [-np.ones_like(t), np.ones_like(t)]
    for k in range(1, p):                                  # integral of P_k, zero at both ends
        V.append((P[k + 1] - P[k - 1]) / (2 * (2 * k + 1)))
        dV.append(P[k])
    return np.array(V), np.array(dV), np.array(P[:p])


def _dofs(n, p):
    """Global numbers of the 1D functions in each of n cells: (V, W)."""
    c = np.arange(n)[:, None]
    bub = n + 1 + c * (p - 1) + np.arange(p - 1)[None, :]
    return np.hstack([c, c + 1, bub]), c * p + np.arange(p)[None, :]


@dataclass
class Mode2D:
    n_eff: complex
    v: np.ndarray            # all unknowns (e_t lateral, e_t vertical, e_y)
    weight: np.ndarray       # per cell and direction (x, z, y): d(n_eff^2)/d(eps)
    energy: np.ndarray       # per cell and direction: integral of |E|^2, cells of the absorbing layer set to 0
    power: float             # power through the cross-section, same units
    eps: np.ndarray = None   # (cells, 3) if it differs from the cross-section's


class CrossSection:
    """x, z: node coordinates in nm, arrays (rows + 1, columns + 1), complex in an absorbing layer. eps: (rows, columns, 3),
    the permittivity for E along x, z and y. wall: "electric" or "magnetic", the condition on the left edge (a symmetry
    plane); the other edges are electric walls. radius (nm): the guide is bent with its center of curvature at x = -radius; x is then
    radius ln(r / radius). That map leaves the equations unchanged if eps_z and mu_z are multiplied by J = exp(2 x / radius)."""

    def __init__(self, x, z, eps, wavelength_nm, wall="electric", order=ORDER, radius=None):
        self.k0, self.p = 2 * np.pi / wavelength_nm, order
        self.x, self.z = np.asarray(x, complex) * self.k0, np.asarray(z, complex) * self.k0
        nr, nc = self.nr, self.nc = np.array(self.x.shape) - 1
        self.eps = np.asarray(eps, complex).reshape(nr * nc, 3)
        corners = np.stack([a[i:nr + i, j:nc + j].ravel() for a in (self.x, self.z) for i in (0, 1) for j in (0, 1)])
        self.physical = np.all(corners.imag == 0, axis=0)                # cells outside the absorbing layer
        p = order
        gp, gw = np.polynomial.legendre.leggauss(p + 1)
        gp, gw = (gp + 1) / 2, gw / 2
        V, dV, W = _basis(p, gp)
        dA = self._geometry(gp, gw)
        # reference values at the points (function, point); points are (column direction, row direction)
        ten = lambda a, b: np.einsum("iq,jr->jiqr", a, b).reshape(len(a) * len(b), -1)
        ex, ez, ey = ten(W, V), ten(V, W), ten(V, V)
        curl = np.vstack([-ten(W, dV), ten(dV, W)])
        gx, gz = ten(dV, V), ten(V, dV)
        nt, ny = len(ex) + len(ez), len(ey)
        ref = np.zeros((2, nt, ex.shape[1]))
        ref[0, :len(ex)], ref[1, len(ex):] = ex, ez
        self._T = np.einsum("abeq,bfq->eafq", self._Jit, ref)            # e_t basis in x and z
        self._G = np.einsum("abeq,bfq->eafq", self._Jit, np.stack([gx, gz]))
        self._Y, self._dA = ey, dA
        w = dA
        S = np.einsum("fq,gq,eq->efg", curl, curl, self._gw / self._det, optimize=True)
        T, G = self._T, self._G
        J = 1.0
        if radius:
            q, r = [a.ravel() for a in np.meshgrid(gp, gp, indexing="ij")]
            cx = [np.asarray(x, complex)[i:nr + i, j:nc + j].ravel()[:, None] for i in (0, 1) for j in (0, 1)]
            J = np.exp(2 / radius * (cx[0] * (1 - q) * (1 - r) + cx[1] * q * (1 - r) + cx[2] * (1 - q) * r + cx[3] * q * r))
        self._Mx = np.einsum("efq,egq,eq->efg", T[:, 0], T[:, 0], w, optimize=True)
        self._Mz = np.einsum("efq,egq,eq->efg", T[:, 1], T[:, 1], w * J, optimize=True)
        self._My = np.einsum("fq,gq,eq->efg", ey, ey, w, optimize=True)
        m = np.stack([np.broadcast_to(w / J, w.shape), w], 1)             # 1 / mu for the x and z part
        C = np.einsum("eafq,eagq,eaq->efg", T, G, m, optimize=True)
        K = np.einsum("eafq,eagq,eaq->efg", G, G, m, optimize=True)
        N = np.einsum("eafq,eagq,eaq->efg", T, T, m, optimize=True)
        e = self.eps[:, :, None, None]
        Att = e[:, 0] * self._Mx + e[:, 1] * self._Mz - S
        Bn = np.concatenate([np.concatenate([N, C], 2),
                             np.concatenate([C.transpose(0, 2, 1), K - e[:, 2] * self._My], 2)], 1)
        An = np.zeros_like(Bn)
        An[:, :nt, :nt] = Att
        self._A, self._B, self._C, self._nt = An, Bn, C, nt
        self._number(wall)

    def _number(self, wall):
        """Unknowns are kept in three groups: inside a cell; on the upright cell edges of one row ("sides"); on one row line
        ("levels"). Each group couples only to its neighbors, which solve() uses."""
        nr, nc, p = self.nr, self.nc, self.p
        Vc, Wc = _dofs(nc, p)
        ni, self.ns, self.nl = 2 * p * (p - 1) + (p - 1) ** 2, 2 * p - 1, 2 * nc * p + 1
        n0, n1 = nr * nc * ni, nr * nc * ni + nr * (nc + 1) * self.ns
        self.parts = (n0, n1)
        self.ndof = n1 + (nr + 1) * self.nl
        r, c = np.divmod(np.arange(nr * nc), nc)
        cols, group, inside = [], [], 0

        def level(up, local):
            cols.append(n1 + (r + up) * self.nl + local), group.append(up)

        def side(right, k):
            cols.append(n0 + (r * (nc + 1) + c + right) * self.ns + k), group.append(2 + right)

        def interior():
            nonlocal inside
            cols.append(np.arange(nr * nc) * ni + inside), group.append(4)
            inside += 1
        for j in range(p + 1):                                     # e along x: V in the row, W in the column direction
            for i in range(p):
                level(j, Wc[c, i]) if j < 2 else interior()
        for j in range(p):                                         # e along z
            for i in range(p + 1):
                side(i, j) if i < 2 else interior()
        for j in range(p + 1):                                     # e along y
            for i in range(p + 1):
                if j < 2:
                    level(j, nc * p + Vc[c, i])
                elif i < 2:
                    side(i, p + j - 2)
                else:
                    interior()
        self.dof = np.stack(cols, 1)
        group = np.array(group)
        self._g = [np.flatnonzero(group == k) for k in range(5)]
        fixed = np.zeros(self.ndof, bool)                          # tangential E = 0 on electric walls
        lev = fixed[n1:].reshape(nr + 1, self.nl)
        sid = fixed[n0:n1].reshape(nr, nc + 1, self.ns)
        lev[[0, nr]] = True
        for w in [nc] + ([0] if wall == "electric" else []):
            sid[:, w], lev[:, nc * p + w] = True, True
        self.fixed = fixed

    def _apply(self, M, u):
        L = np.einsum("efg,eg->ef", M, u[self.dof], optimize=True).ravel()
        d = self.dof.ravel()
        out = np.bincount(d, L.real, self.ndof) + 1j * np.bincount(d, L.imag, self.ndof)
        out[self.fixed] = 0
        return out

    def _factor(self, s):
        """Direct factorization of A - s B: the cell interiors are eliminated first, then the sides of each row, column by
        column, then the levels, row by row. Only small dense blocks appear, so numpy is enough."""
        nr, nc, n, ns = self.nr, self.nc, self.nl, self.ns
        M = self._A - s * self._B
        f = self.fixed[self.dof]
        M = M * ~(f[:, :, None] | f[:, None, :])
        g = self._g
        b, i = np.concatenate(g[:4]), g[4]
        Mib = M[:, i[:, None], b]
        Mii = np.linalg.inv(M[:, i[:, None], i])
        S = (M[:, b[:, None], b] - Mib.transpose(0, 2, 1) @ (Mii @ Mib)).reshape(nr, nc, len(b), len(b))
        k = len(g[0])
        lv, sl, sr = np.arange(2 * k), np.arange(2 * k, 2 * k + ns), np.arange(2 * k + ns, 2 * k + 2 * ns)
        first = self.dof[:nc][:, np.concatenate(g[:2])] - self.parts[1]       # the first row's level unknowns: numbers 0..2n
        fs = self.fixed[self.parts[0]:self.parts[1]].reshape(nr, nc + 1, ns)
        T = np.zeros((nr, nc + 1, ns, ns), complex)
        T[:, :-1] += S[:, :, sl[:, None], sl]
        T[:, 1:] += S[:, :, sr[:, None], sr]
        T += np.eye(ns) * fs[:, :, :, None]
        Tu = S[:, :, sl[:, None], sr]
        F = np.zeros((nr, 2 * n, 2 * n), complex)
        R = np.zeros((nr, nc + 1, ns, 2 * n), complex)
        for c in range(nc):
            q = first[c]
            F[:, q[:, None], q] += S[:, c][:, lv[:, None], lv]
            R[:, c][:, :, q] += S[:, c][:, sl[:, None], lv]
            R[:, c + 1][:, :, q] += S[:, c][:, sr[:, None], lv]
        Q, touch = R.copy(), []
        Ti = np.zeros_like(T)
        for c in range(nc + 1):
            if c:
                G = Tu[:, c - 1].transpose(0, 2, 1) @ Ti[:, c - 1]
                T[:, c] -= G @ Tu[:, c - 1]
                Q[:, c] -= G @ Q[:, c - 1]
            Ti[:, c] = np.linalg.inv(T[:, c])
        for c in range(nc, -1, -1):
            Q[:, c] = Ti[:, c] @ (Q[:, c] - (Tu[:, c] @ Q[:, c + 1] if c < nc else 0))
            q = np.unique(np.concatenate([first[j] for j in (c - 1, c) if 0 <= j < nc]))
            F[:, q] -= R[:, c][:, :, q].transpose(0, 2, 1) @ Q[:, c]
        D = np.zeros((nr + 1, n, n), complex)
        D[:-1] += F[:, :n, :n]
        D[1:] += F[:, n:, n:]
        D += np.eye(n) * self.fixed[self.parts[1]:].reshape(nr + 1, n)[:, :, None]
        U = F[:, :n, n:]
        W = np.zeros_like(U)
        D[0] = np.linalg.inv(D[0])
        for r in range(nr):
            W[r] = D[r] @ U[r]
            D[r + 1] = np.linalg.inv(D[r + 1] - U[r].T @ W[r])
        return dict(b=b, i=i, Mib=Mib, Mii=Mii, Q=Q, Ti=Ti, Tu=Tu, D=D, W=W)

    def _solve(self, f, y):
        """Solution of (A - s B) u = y with the factors f."""
        nr, nc, n, ns = self.nr, self.nc, self.nl, self.ns
        n0, n1 = self.parts
        mv = lambda M, v: (M @ v[..., None])[..., 0]
        y = y.copy()
        yi = mv(f["Mii"], y[:n0].reshape(nr * nc, -1))
        L, d = -mv(f["Mib"].transpose(0, 2, 1), yi).ravel(), self.dof[:, f["b"]].ravel()
        y += np.bincount(d, L.real, self.ndof) + 1j * np.bincount(d, L.imag, self.ndof)
        y[self.fixed] = 0
        ys, yl = y[n0:n1].reshape(nr, nc + 1, ns), y[n1:].reshape(nr + 1, n)
        lev = np.einsum("rcsk,rcs->rk", f["Q"], ys, optimize=True)            # sides eliminated (the matrix is symmetric)
        yl[:-1] -= lev[:, :n]
        yl[1:] -= lev[:, n:]
        for r in range(nr):
            yl[r + 1] -= f["W"][r].T @ yl[r]
        yl[nr] = f["D"][nr] @ yl[nr]
        for r in range(nr - 1, -1, -1):
            yl[r] = f["D"][r] @ yl[r] - f["W"][r] @ yl[r + 1]
        Ti, Tu = f["Ti"], f["Tu"]
        for c in range(1, nc + 1):
            ys[:, c] -= mv(Tu[:, c - 1].transpose(0, 2, 1), mv(Ti[:, c - 1], ys[:, c - 1]))
        for c in range(nc, -1, -1):
            ys[:, c] = mv(Ti[:, c], ys[:, c] - (mv(Tu[:, c], ys[:, c + 1]) if c < nc else 0))
        ys -= np.einsum("rcsk,rk->rcs", f["Q"], np.concatenate([yl[:-1], yl[1:]], 1), optimize=True)
        y[self.fixed] = 0
        y[:n0] = (yi - mv(f["Mii"], mv(f["Mib"], y[self.dof[:, f["b"]]]))).ravel()
        return y

    def _geometry(self, gp, gw):
        nr, nc = self.nr, self.nc
        q, r = [a.ravel() for a in np.meshgrid(gp, gp, indexing="ij")]
        w = np.outer(gw, gw).ravel()
        Nq, Nr = [-(1 - r), 1 - r, -r, r], [-(1 - q), -q, 1 - q, q]
        cor = lambda a: [a[:-1, :-1].ravel(), a[:-1, 1:].ravel(), a[1:, :-1].ravel(), a[1:, 1:].ravel()]
        f = lambda a, B: sum(np.outer(c, b) for c, b in zip(cor(a), B))
        xq, xr, zq, zr = f(self.x, Nq), f(self.x, Nr), f(self.z, Nq), f(self.z, Nr)
        det = xq * zr - xr * zq
        re = lambda a: a.real                                    # the complex stretch may turn det itself, never the cells
        if not np.all(re(xq) * re(zr) - re(xr) * re(zq) > 0):
            raise ValueError("The cross-section folds over itself: check the wall angles, the etch depth and the width.")
        self._det, self._gw = det, np.broadcast_to(w, det.shape)
        self._Jit = np.array([[zr, -zq], [-xr, xq]]) / det               # inverse transpose of the Jacobian
        return det * w

    def solve(self, target, count=6, tol=1e-6, keep=False, most=120, need=None):
        """The `count` modes with n_eff nearest to `target`: Arnoldi iteration with the inverse of A - target^2 B.
        The matrices are symmetric, so the error of n_eff is of the order of tol squared. keep: hold on to the factors.
        need: function of n_eff that says which modes must have converged; only converged ones are returned then."""
        s = complex(target) ** 2
        f = self._factor(s)
        self._last = (s, f) if keep else None                     # for Follow
        op = lambda u: self._solve(f, self._apply(self._B, u))
        v = op(op(np.random.default_rng(1).standard_normal(self.ndof) * ~self.fixed + 0j))
        most = min(most, self.ndof - 1)
        Q, H = np.zeros((most + 1, self.ndof), complex), np.zeros((most + 1, most), complex)
        Q[0] = v / np.linalg.norm(v)
        for m in range(1, most + 1):
            w = op(Q[m - 1])
            for _ in range(2):
                h = (Q[:m] @ w.conj()).conj()
                w = w - h @ Q[:m]
                H[:m, m - 1] += h
            H[m, m - 1] = np.linalg.norm(w)
            Q[m] = w / H[m, m - 1]
            if m >= 2 * count + 4 and m % 4 == 0 or m == most:
                mu, y = np.linalg.eig(H[:m, :m])
                top = np.argsort(-np.abs(mu))[:count]
                done = abs(H[m, m - 1] * y[m - 1, top]) < tol * np.abs(mu[top])
                if np.all(done | ~need(np.sqrt(s + 1 / mu[top])) if need else done):
                    top = top[done] if need else top
                    break
        else:
            raise ValueError("The two-dimensional mode solver did not converge.")
        return [self._mode(s + 1 / mu[i], y[:, i] @ Q[:m]) for i in top]

    def _mode(self, lam, v, eps=None):
        ne = np.sqrt(lam)
        ne = ne if ne.real > 0 else -ne
        L = v[self.dof]
        t, y = L[:, :self._nt], L[:, self._nt:]
        quad = lambda a, M, b: np.einsum("ef,efg,eg->e", a, M, b, optimize=True)
        norm = v @ self._apply(self._B, v)
        if eps is not None:                                       # B holds -eps_y
            norm = norm - np.sum((eps[:, 2] - self.eps[:, 2]) * quad(y, self._My, y))
        weight = np.stack([quad(t, self._Mx, t), quad(t, self._Mz, t), lam * quad(y, self._My, y)], 1) / norm
        ok = self.physical
        en = np.stack([quad(t.conj(), self._Mx, t).real, quad(t.conj(), self._Mz, t).real,
                       abs(ne) ** 2 * quad(y.conj(), self._My, y).real], 1) / abs(ne) ** 2 * ok[:, None]
        pw = float(np.sum(((quad(t.conj(), self._Mx + self._Mz, t) + quad(t, self._C, y.conj())) * ok / ne).real))
        return Mode2D(complex(ne), v, weight, en, pw, eps)

    def absorbed(self, m):
        """Share of the modal loss (Im part of 2 n_eff, times k0 = loss per nm) from each cell, by Poynting's theorem."""
        return np.sum((self.eps if m.eps is None else m.eps).imag * m.energy, axis=1) / m.power

    def sample(self, m, xs, zs):
        """E on a rectangular grid of points (nm): array (3, len(zs), len(xs)), components x, z, y. Rows of the mesh must be
        level (z constant along each row line), as they are in a ridge cross-section."""
        Xr, Zr = self.x.real / self.k0, self.z[:, 0].real / self.k0
        L = m.v[self.dof].reshape(self.nr, self.nc, -1)
        p, n1 = self.p, (self.p + 1) * self.p
        out = np.zeros((3, len(zs), len(xs)), complex)
        for i, z in enumerate(zs):
            r = int(np.clip(np.searchsorted(Zr, z, "right") - 1, 0, self.nr - 1))
            eta = float(np.clip((z - Zr[r]) / (Zr[r + 1] - Zr[r]), 0, 1))
            line = (1 - eta) * Xr[r] + eta * Xr[r + 1]
            c = np.clip(np.searchsorted(line, xs, "right") - 1, 0, self.nc - 1)
            q = np.clip((xs - line[c]) / (line[c + 1] - line[c]), 0, 1)
            Vq, _, Wq = _basis(p, q)
            Ve, _, We = _basis(p, np.array([eta]))
            v = L[r, c]                                              # (points, unknowns); row function first
            a = np.einsum("ijk,j,ki->i", v[:, :n1].reshape(-1, p + 1, p), Ve[:, 0], Wq)
            b = np.einsum("ijk,j,ki->i", v[:, n1:2 * n1].reshape(-1, p, p + 1), We[:, 0], Vq)
            y = np.einsum("ijk,j,ki->i", v[:, 2 * n1:].reshape(-1, p + 1, p + 1), Ve[:, 0], Vq)
            xl = (1 - eta) * self.x[r] + eta * self.x[r + 1]
            xq, xr = xl[c + 1] - xl[c], (1 - q) * (self.x[r + 1, c] - self.x[r, c]) + q * (self.x[r + 1, c + 1] - self.x[r, c + 1])
            zr = self.z[r + 1, 0] - self.z[r, 0]
            Ex = a / xq
            out[:, i] = Ex / m.n_eff, (b - xr * Ex) / zr / m.n_eff, y
        return out


class Follow:
    """One mode of a solved cross-section, followed while the permittivity of a few regions changes.

    regions: lists of cell numbers; the change of eps in region r is d[r], the same in all directions. The changed mode is
    sought in a small space of vectors, which grows by one correction, (A - s B)^-1 times the residual, until the residual is
    small (Davidson's method, E. R. Davidson, J. Comput. Phys. 17, 87 (1975)). The factors of the last solve(keep=True) are used
    again, so a step costs far less than a new solution and has the same accuracy."""

    def __init__(self, cs, mode, regions):
        self.cs, self.regions = cs, [np.asarray(r, int) for r in regions]
        self.s, self._f = cs._last
        self.lam, self.d = mode.n_eff ** 2, np.zeros(len(regions), complex)
        nt = cs._nt
        self._part = []                                            # per region: its unknowns, and the parts of A and -B that d scales
        for r in self.regions:
            u, k = np.unique(cs.dof[r], return_inverse=True)
            k = k.reshape(len(r), -1)
            self._part.append((u, ~cs.fixed[u], [(cs._Mx[r] + cs._Mz[r], k[:, :nt]), (cs._My[r], k[:, nt:])]))
        self._t = np.zeros((3, 70, cs.ndof), complex)                        # v, A v and B v for each vector v of the space
        self._p = [np.zeros((2, 70, len(u)), complex) for u, _, _ in self._part]
        self._m = np.zeros((2 + 2 * len(regions), 0, 0), complex)            # the matrices between the vectors
        self._recent = []
        self.y = self._grow(mode.v) * np.linalg.norm(mode.v)

    def _grow(self, v):
        """Add v to the space. Returns the coefficients of the unit vector that was added."""
        cs, m = self.cs, self._m.shape[1]
        V = self._t[0, :m]
        for _ in range(2):
            v = v - (V @ v.conj()).conj() @ V
        v = v / np.linalg.norm(v)
        self._t[:, m] = v, cs._apply(cs._A, v), cs._apply(cs._B, v)
        rows = [self._t[k, :m + 1] @ v for k in (1, 2)]
        for p, (u, free, terms) in zip(self._p, self._part):
            for q, (M, k) in zip(p, terms):
                L = np.einsum("efg,eg->ef", M, v[u][k], optimize=True).ravel()
                q[m] = (np.bincount(k.ravel(), L.real, len(u)) + 1j * np.bincount(k.ravel(), L.imag, len(u))) * free
                rows.append(q[:m + 1] @ v[u])
        M = np.zeros((len(self._m), m + 1, m + 1), complex)
        M[:, :m, :m] = self._m
        M[:, m] = M[:, :, m] = np.array(rows)                                # the matrices are symmetric: no conjugate
        self._m = M
        return np.eye(m + 1)[m] + 0j

    def _compact(self):
        """Keep only the last few solutions."""
        n = self._m.shape[1]
        Y = np.zeros((len(self._recent) + 1, n), complex)
        for a, y in zip(Y, [self.y] + self._recent[::-1]):
            a[:len(y)] = y
        U, S, _ = np.linalg.svd(Y.T, full_matrices=False)
        U = U[:, S > 1e-6 * S[0]].T
        for x in [self._t] + self._p:
            for q in x:
                q[:len(U)] = U @ q[:n]
        self._m = U @ self._m @ U.T
        self.y, self._recent = U.conj() @ Y[0], []

    def to(self, d, tol=1e-4, most=16):
        """Move to the changes d (one per region). Returns n_eff, or None (and stays) when the mode changes too much to be
        recognized: try a smaller step. tol: error of the field; that of n_eff goes as its square."""
        d = np.asarray(d, complex)
        if self._m.shape[1] > 50:
            self._compact()
        ka, kb = np.zeros(len(self._m), complex), np.zeros(len(self._m), complex)
        ka[0], kb[1], ka[2::2], kb[3::2] = 1, 1, d, -d
        for _ in range(most):
            A, B = np.tensordot(ka, self._m, 1), np.tensordot(kb, self._m, 1)
            lam, Y = np.linalg.eig(np.linalg.solve(B, A))
            like = np.abs(self.y.conj() @ Y[:len(self.y)]) / np.linalg.norm(Y, axis=0)
            i = int(np.argmax(like))
            if like[i] < 0.9 * np.linalg.norm(self.y):
                return None
            y = Y[:, i] / np.linalg.norm(Y[:, i])
            res = y @ (self._t[1, :len(y)] - lam[i] * self._t[2, :len(y)])
            for x, (P, Q), (u, _, _) in zip(d, self._p, self._part):
                res[u] += x * (y @ (P[:len(y)] + lam[i] * Q[:len(y)]))
            step = self.cs._solve(self._f, res)
            if np.linalg.norm(step) < tol:                         # about the error of the vector
                break
            self._grow(step)
        else:
            return None
        self.y, self.lam, self.d = y, lam[i], d
        self._recent = (self._recent + [y])[-8:]
        return self.n_eff

    @property
    def n_eff(self):
        return complex(np.sqrt(self.lam))

    def state(self):
        return self.y @ self._t[0, :len(self.y)], self.lam, self.d

    def back(self, state):
        v, self.lam, self.d = state
        V = self._t[0]
        if np.linalg.norm(v - (V[:self._m.shape[1]] @ v.conj()).conj() @ V[:self._m.shape[1]]) > 1e-9 * np.linalg.norm(v):
            self._grow(v)
        self.y = (V[:self._m.shape[1]] @ v.conj()).conj()

    def mode(self):
        eps = self.cs.eps.copy()
        for x, r in zip(self.d, self.regions):
            eps[r] += x
        return self.cs._mode(self.lam, self.state()[0], eps)
