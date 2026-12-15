"""Matrix-free PDHG for the dual of the level-(2,2) certificate SDP (see level22.py).

Dual problem (its optimum t* is the best t of the certificate):
    minimise <C, rho>  over invariant rho supported on Sym(AA') (x) Sym(BB'),
    subject to rho >= 0, Tr rho = 1, and S_X Gamma_X(rho) S_X >= 0 for X in GAMMAS.
Operators are stored as block-coordinate tensors of shape (91,)*n.  Inner products are Hilbert--Schmidt:
<X, Y> = sum_beta d_beta Tr(X_beta Y_beta), d_beta = prod (2 j_s + 1).  Partial transposes are self-adjoint
isometries for this inner product, so K_X^* = M_Z Gamma_X S_X.

usage: python pdhg22.py n a [iters] [gammas]
"""
import sys
import time
import itertools
import numpy as np
import algebra4 as A4

GAMMAS = {'A': [0], 'B': [2], 'AA': [0, 1], 'AB': [0, 2]}
NB = A4.NB


class Problem:
    def __init__(self, n, a, which=('A', 'B', 'AA', 'AB')):
        self.n, self.a, self.which = n, a, which
        sh = (NB,) * n
        self.shape = sh
        grids = np.meshgrid(*[np.arange(NB)] * n, indexing='ij')
        def prodsign(v):
            out = np.ones(sh)
            for g in grids:
                out = out * v[g]
            return out
        rA, rB, cA, cB = (prodsign(v) for v in (A4.ROW_A, A4.ROW_B, A4.COL_A, A4.COL_B))
        self.mask = {
            'Z': (rA == 1) & (rB == 1) & (cA == 1) & (cB == 1),
            'A': (rB == 1) & (cB == 1),
            'B': (rA == 1) & (cA == 1),
            'AA': (rA == 1) & (rB == 1) & (cA == 1) & (cB == 1),
            'AB': np.ones(sh, dtype=bool),
        }
        # row-allowed predicates per mask, used to cut blocks
        self.rowcond = {'Z': ('A', 'B'), 'A': ('B',), 'B': ('A',), 'AA': ('A', 'B'), 'AB': ()}
        self.G = {X: A4.gamma_matrix(GAMMAS[X]) for X in which}
        c1 = A4.choi_coords(a)
        i1 = A4.PHI[:, A4.INDEX[A4.IDENT]]
        self.C = self.kron_vec(c1)
        self.I = self.kron_vec(i1)
        self.blocks = self.make_blocks()

    def kron_vec(self, v):
        T = v
        for _ in range(self.n - 1):
            T = np.multiply.outer(T, v)
        return T

    def make_blocks(self):
        n = self.n
        blocks = []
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
            sel = {}
            for key, conds in self.rowcond.items():
                ok = np.ones(b, dtype=bool)
                if 'A' in conds:
                    ok &= sa == 1
                if 'B' in conds:
                    ok &= sb == 1
                r = np.where(ok)[0]
                sel[key] = idx[np.ix_(r, r)]
            blocks.append(dict(beta=beta, d=d, sel=sel))
        return blocks

    def gamma(self, X, T):
        G = self.G[X]
        for ax in range(self.n):
            T = np.moveaxis(np.tensordot(G, T, axes=([1], [ax])), 0, ax)
        return T

    def inner(self, X, Y):
        # HS inner product: weight d_beta for each coordinate
        return float((self.W * X * Y).sum())

    @property
    def W(self):
        if not hasattr(self, '_W'):
            self._W = self.kron_vec(A4.WEIGHT)
        return self._W

    def proj_psd(self, key, T):
        """HS projection onto {X supported on mask key, X >= 0}"""
        out = np.zeros(self.shape)
        flat_in, flat_out = T.reshape(-1), out.reshape(-1)
        for B in self.blocks:
            ix = B['sel'][key]
            if ix.size == 0:
                continue
            M = flat_in[ix]
            M = (M + M.T) / 2
            w, v = np.linalg.eigh(M)
            flat_out[ix] = (v * np.maximum(w, 0)) @ v.T
        return out

    def proj_spectraplex(self, T):
        """HS projection onto {rho on mask Z, rho >= 0, Tr rho = 1}"""
        flat = T.reshape(-1)
        eig = []
        for B in self.blocks:
            ix = B['sel']['Z']
            if ix.size == 0:
                eig.append(None)
                continue
            M = flat[ix]
            M = (M + M.T) / 2
            w, v = np.linalg.eigh(M)
            eig.append((w, v))
        lam = np.concatenate([e[0] for e in eig if e is not None])
        dd = np.concatenate([np.full(len(e[0]), B['d']) for e, B in zip(eig, self.blocks) if e is not None])
        # find theta with sum d max(lam - theta, 0) = 1
        lo, hi = lam.min() - 1.0, lam.max()
        for _ in range(200):
            mid = (lo + hi) / 2
            if (dd * np.maximum(lam - mid, 0)).sum() > 1:
                lo = mid
            else:
                hi = mid
        theta = (lo + hi) / 2
        out = np.zeros(self.shape)
        fo = out.reshape(-1)
        for e, B in zip(eig, self.blocks):
            if e is None:
                continue
            w, v = e
            fo[B['sel']['Z']] = (v * np.maximum(w - theta, 0)) @ v.T
        return out, theta

    def K(self, X, rho):
        return self.gamma(X, rho) * self.mask[X]

    def Kt(self, X, y):
        return self.gamma(X, y * self.mask[X]) * self.mask['Z']


def solve(n, a, iters=5000, which=('A', 'B', 'AA', 'AB'), tau=0.45, sigma=0.45, log_every=200, verbose=True,
          rho0=None, y0=None):
    P = Problem(n, a, which)
    Cz = P.C * P.mask['Z']
    rho = P.proj_spectraplex(P.I * P.mask['Z'])[0] if rho0 is None else rho0
    y = {X: np.zeros(P.shape) for X in which} if y0 is None else y0
    rho_bar = rho.copy()
    t0 = time.time()
    hist = []
    for it in range(1, iters + 1):
        for X in which:
            v = y[X] + sigma * P.K(X, rho_bar)
            y[X] = v - P.proj_psd(X, v)                 # y_X <= 0 on its mask
        g = Cz + sum(P.Kt(X, y[X]) for X in which)
        new, theta = P.proj_spectraplex(rho - tau * g)
        rho_bar = 2 * new - rho
        rho = new
        if it % log_every == 0 or it == iters:
            obj = P.inner(Cz, rho)
            # dual (certificate) bound: t <= lambda_min of (C + sum K^* y) restricted to Z, since -y_X = Q_X >= 0
            S = Cz + sum(P.Kt(X, y[X]) for X in which)
            lmin = min_eig(P, S)
            # feasibility of rho for the K_X constraints
            infeas = max(-min_eig_mask(P, X, P.K(X, rho)) for X in which)
            hist.append((it, obj, lmin, infeas))
            if verbose:
                print(f'it {it:6d}  <C,rho> {obj:+.9e}  cert t {lmin:+.9e}  K-infeas {infeas:.2e}  [{time.time()-t0:.0f}s]',
                      flush=True)
    return P, rho, y, hist


def min_eig(P, T):
    flat = T.reshape(-1)
    m = np.inf
    for B in P.blocks:
        ix = B['sel']['Z']
        if ix.size:
            M = flat[ix]
            m = min(m, np.linalg.eigvalsh((M + M.T) / 2)[0])
    return m


def min_eig_mask(P, key, T):
    flat = T.reshape(-1)
    m = np.inf
    for B in P.blocks:
        ix = B['sel'][key]
        if ix.size:
            M = flat[ix]
            m = min(m, np.linalg.eigvalsh((M + M.T) / 2)[0])
    return m


if __name__ == '__main__':
    n, a = int(sys.argv[1]), float(sys.argv[2])
    iters = int(sys.argv[3]) if len(sys.argv) > 3 else 5000
    which = tuple(sys.argv[4].split(',')) if len(sys.argv) > 4 else ('A', 'B', 'AA', 'AB')
    solve(n, a, iters, which)
