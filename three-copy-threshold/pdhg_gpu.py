"""GPU (CuPy) PDHG with restarts for the dual of the level-(2,2) certificate SDP (see pdhg22.py).

Same problem as pdhg22.py.  Differences: arrays live on the GPU, blocks are grouped by size and
eigen-decomposed in batches, and the iteration restarts from the running average every `restart` steps
when that lowers the KKT error (restarted PDHG, as in PDLP).

usage: python pdhg_gpu.py n a iters gammas [restart] [tag]
"""
import sys
import time
import itertools
import numpy as np
import cupy as cp
import algebra4 as A4

GAMMAS = {'A': [0], 'B': [2], 'AA': [0, 1], 'AB': [0, 2]}
NB = A4.NB


class GProblem:
    def __init__(self, n, a, which):
        self.n, self.a, self.which = n, a, which
        self.shape = (NB,) * n
        grids = np.meshgrid(*[np.arange(NB)] * n, indexing='ij')

        def prodsign(v):
            out = np.ones(self.shape)
            for g in grids:
                out = out * v[g]
            return out
        rA, rB, cA, cB = (prodsign(v) for v in (A4.ROW_A, A4.ROW_B, A4.COL_A, A4.COL_B))
        masks = {
            'Z': (rA == 1) & (rB == 1) & (cA == 1) & (cB == 1),
            'A': (rB == 1) & (cB == 1),
            'B': (rA == 1) & (cA == 1),
            'AA': (rA == 1) & (rB == 1) & (cA == 1) & (cB == 1),
            'AB': np.ones(self.shape, dtype=bool),
        }
        self.mask = {k: cp.asarray(v, dtype=cp.float64) for k, v in masks.items()}
        rowcond = {'Z': ('A', 'B'), 'A': ('B',), 'B': ('A',), 'AA': ('A', 'B'), 'AB': ()}
        self.G = {X: cp.asarray(A4.gamma_matrix(GAMMAS[X])) for X in which}
        self.GT = {X: self.G[X].T.copy() for X in which}
        kv = lambda v: self._kron(np.asarray(v))
        self.C = cp.asarray(kv(A4.choi_coords(a))) * self.mask['Z']
        self.W = cp.asarray(kv(A4.WEIGHT))
        # blocks grouped by (key, size)
        self.groups = {k: {} for k in rowcond}
        for beta in itertools.product(A4.SPINS, repeat=n):
            ms = [A4.MULT[j] for j in beta]
            rows = list(itertools.product(*[range(x) for x in ms]))
            b = len(rows)
            idx = np.zeros((b, b), dtype=np.int64)
            for R, rr in enumerate(rows):
                for C_, cc in enumerate(rows):
                    f = 0
                    for s in range(n):
                        f = f * NB + A4.CIDX[(beta[s], rr[s], cc[s])]
                    idx[R, C_] = f
            d = float(np.prod([2 * j + 1 for j in beta]))
            sa = np.array([np.prod([A4.SGN_A[beta[s]][rr[s]] for s in range(n)]) for rr in rows])
            sb = np.array([np.prod([A4.SGN_B[beta[s]][rr[s]] for s in range(n)]) for rr in rows])
            for key, conds in rowcond.items():
                ok = np.ones(b, dtype=bool)
                if 'A' in conds:
                    ok &= sa == 1
                if 'B' in conds:
                    ok &= sb == 1
                r = np.where(ok)[0]
                if len(r) == 0:
                    continue
                sub = idx[np.ix_(r, r)]
                g = self.groups[key].setdefault(len(r), dict(idx=[], d=[]))
                g['idx'].append(sub)
                g['d'].append(d)
        for key in self.groups:
            for k, g in self.groups[key].items():
                g['idx'] = cp.asarray(np.array(g['idx']))
                g['d'] = cp.asarray(np.array(g['d']))

    def _kron(self, v):
        T = v
        for _ in range(self.n - 1):
            T = np.multiply.outer(T, v)
        return T

    def gamma(self, X, T, transpose=False):
        G = self.GT[X] if transpose else self.G[X]
        for ax in range(self.n):
            T = cp.moveaxis(cp.tensordot(G, T, axes=([1], [ax])), 0, ax)
        return T

    def K(self, X, rho):
        return self.gamma(X, rho) * self.mask[X]

    def Kt(self, X, y):
        # partial transposes are HS-self-adjoint: K^* = M_Z Gamma_X M_X
        return self.gamma(X, y * self.mask[X]) * self.mask['Z']

    def inner(self, X, Y):
        return float((self.W * X * Y).sum())

    def eig_groups(self, key, T):
        flat = T.reshape(-1)
        out = []
        for k, g in self.groups[key].items():
            M = flat[g['idx']]
            M = (M + cp.swapaxes(M, 1, 2)) / 2
            w, v = cp.linalg.eigh(M)
            out.append((g, w, v))
        return out

    def proj_psd(self, key, T):
        out = cp.zeros(self.shape).reshape(-1)
        for g, w, v in self.eig_groups(key, T):
            out[g['idx']] = cp.matmul(v * cp.maximum(w, 0)[:, None, :], cp.swapaxes(v, 1, 2))
        return out.reshape(self.shape)

    def min_eig(self, key, T):
        return float(min(w.min() for g, w, v in self.eig_groups(key, T)))

    def proj_spectraplex(self, T):
        eg = self.eig_groups('Z', T)
        lam = cp.concatenate([w.reshape(-1) for g, w, v in eg])
        dd = cp.concatenate([cp.repeat(g['d'], w.shape[1]) for g, w, v in eg])
        lo, hi = float(lam.min()) - 1.0, float(lam.max())
        for _ in range(100):
            mid = (lo + hi) / 2
            if float((dd * cp.maximum(lam - mid, 0)).sum()) > 1:
                lo = mid
            else:
                hi = mid
        theta = (lo + hi) / 2
        out = cp.zeros(self.shape).reshape(-1)
        for g, w, v in eg:
            out[g['idx']] = cp.matmul(v * cp.maximum(w - theta, 0)[:, None, :], cp.swapaxes(v, 1, 2))
        return out.reshape(self.shape), theta


def kkt(P, rho, y):
    """(objective, certified lower bound on t, infeasibility of rho)"""
    obj = P.inner(P.C, rho)
    S = P.C + sum(P.Kt(X, y[X]) for X in P.which)
    cert = P.min_eig('Z', S)
    infeas = max(max(0.0, -P.min_eig(X, P.K(X, rho))) for X in P.which)
    return obj, cert, infeas


def solve(n, a, iters, which, restart=500, tau=0.45, sigma=0.45, log=print, state=None):
    P = GProblem(n, a, which)
    if state is None:
        I = cp.asarray(P._kron(A4.PHI[:, A4.INDEX[A4.IDENT]])) * P.mask['Z']
        rho = P.proj_spectraplex(I)[0]
        y = {X: cp.zeros(P.shape) for X in which}
    else:
        rho, y = state
    rho_bar = rho.copy()
    avg_rho, avg_y, navg = cp.zeros_like(rho), {X: cp.zeros(P.shape) for X in which}, 0
    best_gap = np.inf
    t0 = time.time()
    for it in range(1, iters + 1):
        for X in which:
            v = y[X] + sigma * P.K(X, rho_bar)
            y[X] = v - P.proj_psd(X, v)
        g = P.C + sum(P.Kt(X, y[X]) for X in which)
        new, theta = P.proj_spectraplex(rho - tau * g)
        rho_bar = 2 * new - rho
        rho = new
        avg_rho += rho
        for X in which:
            avg_y[X] += y[X]
        navg += 1
        if it % restart == 0 or it == iters:
            o1, c1, f1 = kkt(P, rho, y)
            ar, ay = avg_rho / navg, {X: avg_y[X] / navg for X in which}
            o2, c2, f2 = kkt(P, ar, ay)
            gap1, gap2 = abs(o1 - c1) + f1, abs(o2 - c2) + f2
            if gap2 < gap1:
                rho, y, rho_bar = ar, ay, ar.copy()
                tag, (o, c, f) = 'avg', (o2, c2, f2)
            else:
                tag, (o, c, f) = 'cur', (o1, c1, f1)
            avg_rho, avg_y, navg = cp.zeros_like(rho), {X: cp.zeros(P.shape) for X in which}, 0
            log(f'it {it:6d} [{tag}] <C,rho> {o:+.10e}  cert t {c:+.10e}  infeas {f:.2e}  gap {abs(o-c):.2e}  [{time.time()-t0:.0f}s]')
    return P, rho, y


if __name__ == '__main__':
    n, a, iters = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
    which = tuple(sys.argv[4].split(','))
    restart = int(sys.argv[5]) if len(sys.argv) > 5 else 500
    tag = sys.argv[6] if len(sys.argv) > 6 else None
    P, rho, y = solve(n, a, iters, which, restart, log=lambda s: print(s, flush=True))
    if tag:
        np.savez(f'state_{tag}.npz', rho=cp.asnumpy(rho), **{f'y_{X}': cp.asnumpy(y[X]) for X in which})
