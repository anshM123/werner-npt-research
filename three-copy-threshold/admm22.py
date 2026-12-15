"""ADMM (Douglas--Rachford) for the level-(2,2) certificate SDP, primal form.

    maximise t  subject to  Z + sum_X K_X^*(Q_X) + t I_Z = C_Z,   Z in PSD(Z-mask),  Q_X in PSD(X-mask),

where K_X = M_X Gamma_X M_Z.  On the Z-space every K_X is an isometry (Gamma_X preserves the relevant
symmetric subspaces and is a Hilbert--Schmidt isometry), so for L(Z, Q, t) = Z + sum K_X^* Q_X + t I_Z we have
L L^* = (1 + m) Id + I_Z I_Z^T / s^2, inverted by Sherman--Morrison.  Projection onto {L u = C} is explicit.

Any iterate gives a rigorous (up to floating point) lower bound: with Q_X >= 0 taken from the cone iterate,
    t_cert = lambda_min( C_Z - sum K_X^*(Q_X) )   restricted to the Z-mask.

usage: python admm22.py n a iters gammas [rho] [backend] [tag]
"""
import sys
import time
import itertools
import numpy as np
import os
import algebra4 as A4

DT = np.float32 if os.environ.get('ADMM_DTYPE') == 'float32' else np.float64

GAMMAS = {'A': [0], 'B': [2], 'AA': [0, 1], 'AB': [0, 2]}
NB = A4.NB


def get_xp(backend):
    if backend == 'gpu':
        import cupy
        return cupy
    return np


class Prob:
    def __init__(self, n, a, which, xp):
        self.n, self.a, self.which, self.xp = n, a, which, xp
        self.shape = (NB,) * n
        grids = np.meshgrid(*[np.arange(NB)] * n, indexing='ij')

        def prodsign(v):
            out = np.ones(self.shape)
            for g in grids:
                out = out * v[g]
            return out
        rA, rB, cA, cB = (prodsign(v) for v in (A4.ROW_A, A4.ROW_B, A4.COL_A, A4.COL_B))
        mk = {
            'Z': lambda: (rA == 1) & (rB == 1) & (cA == 1) & (cB == 1),
            'A': lambda: (rB == 1) & (cB == 1),
            'B': lambda: (rA == 1) & (cA == 1),
            'AA': lambda: (rA == 1) & (rB == 1) & (cA == 1) & (cB == 1),
            'AB': lambda: np.ones(self.shape, dtype=bool),
        }
        keys_needed = ['Z'] + [X for X in which if X != 'Z']
        self.mask = {k: xp.asarray(mk[k]().astype(DT)) for k in keys_needed}
        del rA, rB, cA, cB
        rowcond = {k: v for k, v in {'Z': ('A', 'B'), 'A': ('B',), 'B': ('A',), 'AA': ('A', 'B'), 'AB': ()}.items()
                   if k in keys_needed}
        self.G = {X: xp.asarray(A4.gamma_matrix(GAMMAS[X]).astype(DT)) for X in which}
        self.W = xp.asarray(self.kron(A4.WEIGHT).astype(DT))
        self.C = xp.asarray(self.kron(A4.choi_coords(a)).astype(DT)) * self.mask['Z']
        self.I = xp.asarray(self.kron(A4.PHI[:, A4.INDEX[A4.IDENT]]).astype(DT)) * self.mask['Z']
        self.groups = {k: {} for k in rowcond}
        for beta in itertools.product(A4.SPINS, repeat=n):
            # vectorised block index: idx[(r_1..r_n), (s_1..s_n)] = sum_k CIDX[(j_k, r_k, s_k)] NB^(n-1-k)
            idx = np.zeros((1, 1), dtype=np.int64)
            sa = np.ones(1, dtype=np.int64)
            sb = np.ones(1, dtype=np.int64)
            for j in beta:
                m_ = A4.MULT[j]
                cm = np.array([[A4.CIDX[(j, r_, s_)] for s_ in range(m_)] for r_ in range(m_)], dtype=np.int64)
                p_, q_ = idx.shape
                idx = (idx[:, None, :, None] * NB + cm[None, :, None, :]).reshape(p_ * m_, q_ * m_)
                sa = (sa[:, None] * np.array(A4.SGN_A[j])[None, :]).reshape(-1)
                sb = (sb[:, None] * np.array(A4.SGN_B[j])[None, :]).reshape(-1)
            b = idx.shape[0]
            d = float(np.prod([2 * j + 1 for j in beta]))
            for key, conds in rowcond.items():
                ok = np.ones(b, dtype=bool)
                if 'A' in conds:
                    ok &= sa == 1
                if 'B' in conds:
                    ok &= sb == 1
                r = np.where(ok)[0]
                if len(r) == 0:
                    continue
                g = self.groups[key].setdefault(len(r), dict(idx=[], d=[]))
                g['idx'].append(idx[np.ix_(r, r)])
                g['d'].append(d)
        for key in self.groups:
            for k, g in self.groups[key].items():
                g['idx'] = xp.asarray(np.array(g['idx']))
        self.nI2 = self.inner(self.I, self.I)          # ||I_Z||^2 = dim of the Z space

    def kron(self, v):
        T = np.asarray(v)
        for _ in range(self.n - 1):
            T = np.multiply.outer(T, v)
        return T

    def inner(self, X, Y):
        return float((self.W * X * Y).sum())

    def gamma(self, X, T):
        xp = self.xp
        G = self.G[X]
        for ax in range(self.n):
            T = xp.moveaxis(xp.tensordot(G, T, axes=([1], [ax])), 0, ax)
        return T

    def K(self, X, r):           # Z-space -> X-space
        return self.gamma(X, r) * self.mask[X]

    def Kt(self, X, q):          # X-space -> Z-space
        return self.gamma(X, q * self.mask[X]) * self.mask['Z']

    def eig_groups(self, key, T):
        xp = self.xp
        flat = T.reshape(-1)
        out = []
        for k, g in self.groups[key].items():
            M = flat[g['idx']]
            M = (M + xp.swapaxes(M, 1, 2)) / 2
            w, v = xp.linalg.eigh(M)
            out.append((g, w, v))
        return out

    def proj_psd(self, key, T):
        xp = self.xp
        out = xp.zeros(self.shape).reshape(-1)
        for g, w, v in self.eig_groups(key, T):
            out[g['idx']] = xp.matmul(v * xp.maximum(w, 0)[:, None, :], xp.swapaxes(v, 1, 2))
        return out.reshape(self.shape)

    def min_eig(self, key, T):
        return float(min(float(w.min()) for g, w, v in self.eig_groups(key, T)))


def solve(n, a, iters, which, rho_pen=1.0, backend='cpu', log=print, every=100, state=None, alpha=1.6, objw=1.0,
          save=None, save_every=1000):
    xp = get_xp(backend)
    P = Prob(n, a, which, xp)
    m = len(which)
    s = 1.0 / np.sqrt(P.nI2)                 # t is stored as tt = t / s, so the t-column of L is s I_Z (unit norm)
    sI = s * P.I

    def L(Z, Q, tt):
        return Z + sum(P.Kt(X, Q[X]) for X in which) + tt * sI

    def Lt(r):
        return r, {X: P.K(X, r) for X in which}, P.inner(sI, r)

    def solve_LLt(r):
        # (1 + m) x + sI <sI, x> = r ; ||sI|| = 1
        x = r / (1 + m)
        return x - sI * (P.inner(sI, x) / (1 + m + 1.0))

    if state is None:
        vZ, vQ, vt = xp.zeros(P.shape), {X: xp.zeros(P.shape) for X in which}, 0.0
        wZ, wQ, wt = xp.zeros(P.shape), {X: xp.zeros(P.shape) for X in which}, 0.0
    else:
        (vZ, vQ, vt), (wZ, wQ, wt) = state
    t0 = time.time()
    hist = []
    for it in range(1, iters + 1):
        # u-update: project (v - w) + objective step onto the affine set
        zZ, zQ, zt = vZ - wZ, {X: vQ[X] - wQ[X] for X in which}, vt - wt + objw / rho_pen
        res = L(zZ, zQ, zt) - P.C
        lam = solve_LLt(res)
        dZ, dQ, dt = Lt(lam)
        uZ, uQ, ut = zZ - dZ, {X: zQ[X] - dQ[X] for X in which}, zt - dt
        # over-relaxation
        hZ = alpha * uZ + (1 - alpha) * vZ
        hQ = {X: alpha * uQ[X] + (1 - alpha) * vQ[X] for X in which}
        ht = alpha * ut + (1 - alpha) * vt
        # v-update: cones (t free)
        vZ = P.proj_psd('Z', hZ + wZ)
        vQ = {X: P.proj_psd(X, hQ[X] + wQ[X]) for X in which}
        vt = ht + wt
        # w-update
        wZ = wZ + hZ - vZ
        wQ = {X: wQ[X] + hQ[X] - vQ[X] for X in which}
        wt = wt + ht - vt
        if save and it % save_every == 0:
            save(((vZ, vQ, vt), (wZ, wQ, wt)))
        if it % every == 0 or it == iters:
            S = P.C - sum(P.Kt(X, vQ[X]) for X in which)
            cert = P.min_eig('Z', S)                       # rigorous-ish lower bound for t*
            tval = s * ut
            prim = np.sqrt(P.inner(uZ - vZ, uZ - vZ) + sum(P.inner(uQ[X] - vQ[X], uQ[X] - vQ[X]) for X in which))
            # dual state estimate: rho ~ -rho_pen * wZ (a PSD-ish operator), normalised to trace 1
            yZ = -rho_pen * wZ
            tr = P.inner(P.I, yZ)
            obj = P.inner(P.C, yZ) / tr if tr > 0 else float('nan')
            hist.append((it, tval, cert, obj, prim))
            log(f'it {it:6d}  t(u) {tval:+.10e}  cert {cert:+.10e}  dual {obj:+.10e}  prim-res {prim:.2e}  [{time.time()-t0:.0f}s]')
    return P, ((vZ, vQ, vt), (wZ, wQ, wt)), hist


if __name__ == '__main__':
    import os
    n, a, iters = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
    which = tuple(sys.argv[4].split(','))
    rho_pen = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
    backend = sys.argv[6] if len(sys.argv) > 6 else 'cpu'
    tag = sys.argv[7] if len(sys.argv) > 7 else None
    alpha = float(os.environ.get('ADMM_ALPHA', '1.6'))
    objw = float(os.environ.get('ADMM_OBJW', '1.0'))
    warm = os.environ.get('ADMM_WARM')
    every = 100 if n >= 3 else 200
    xp = get_xp(backend)
    to = (lambda x: x.get()) if backend == 'gpu' else (lambda x: x)

    def save_state(st, name=None):
        (vZ, vQ, vt), (wZ, wQ, wt) = st
        np.savez(name or f'state_{tag}.npz', vZ=to(vZ), wZ=to(wZ), vt=vt, wt=wt,
                 **{f'vQ_{X}': to(vQ[X]) for X in which}, **{f'wQ_{X}': to(wQ[X]) for X in which})
    state = None
    if warm:
        f = np.load(warm)
        state = ((xp.asarray(f['vZ']), {X: xp.asarray(f[f'vQ_{X}']) for X in which}, float(f['vt'])),
                 (xp.asarray(f['wZ']), {X: xp.asarray(f[f'wQ_{X}']) for X in which}, float(f['wt'])))
    P, st, hist = solve(n, a, iters, which, rho_pen, backend, log=lambda s: print(s, flush=True), every=every,
                        state=state, alpha=alpha, objw=objw, save=save_state if tag else None)
    if tag:
        save_state(st)
