"""Facially reduced level-(2,2) certificate at a = a_n, with an interior margin.

At a = a_n the GHZ zeros force every cone of a certificate (with t = 0) to annihilate the orbit span K of
psi0 = x0 (x) x0 (x) y0 (x) y0 (range of the O(3)^n twirl, computed by zeros.py).  We solve

    maximise lam  subject to  Z' + sum_X K_X^*(Q'_X) + lam V = C_Z,
    Z' in Face_Z = {Z >= 0, Z K = 0},  Q'_X in Face_X,  V = Pi_perp^Z + sum_X K_X^*(Pi_perp^X),

so that Z = Z' + lam Pi_perp^Z and Q_X = Q'_X + lam Pi_perp^X are certificates that are >= lam on the
complement of K.  lam > 0 means the face is strictly feasible, which is what exact rounding needs.

usage: python face22.py n a iters gammas rho backend tag
"""
import os
import sys
import time
import numpy as np
import admm22 as AD


class FaceProb(AD.Prob):
    def __init__(self, n, a, which, xp, twirl):
        super().__init__(n, a, which, xp)
        tw = np.asarray(twirl)
        self.comp = {}            # key -> {size: complement bases (nblk, b, b-k)} grouped by (size, k)
        self.Pperp = {}
        for key in ['Z'] + list(which):
            groups = {}
            Pp = np.zeros(self.shape).reshape(-1)
            for b, g in self.groups[key].items():
                idx = g['idx'] if xp is np else g['idx'].get()
                for i in range(idx.shape[0]):
                    M = tw.reshape(-1)[idx[i]]
                    w, v = np.linalg.eigh((M + M.T) / 2)
                    ker = w > 1e-10 * max(1.0, w.max())
                    W = v[:, ~ker]                         # orthonormal complement of the kernel
                    k = int(ker.sum())
                    gg = groups.setdefault((b, k), dict(idx=[], W=[]))
                    gg['idx'].append(idx[i])
                    gg['W'].append(W)
                    Pp[idx[i]] += (W @ W.T).reshape(-1) if False else 0
                    Pp[idx[i].reshape(-1)] = (W @ W.T).reshape(-1)
            self.comp[key] = {kk: dict(idx=xp.asarray(np.array(v['idx'])), W=xp.asarray(np.array(v['W']).astype(AD.DT)))
                              for kk, v in groups.items()}
            self.Pperp[key] = xp.asarray(Pp.reshape(self.shape).astype(AD.DT))
        # free what the face solver does not use
        if os.environ.get('FACE_LEAN'):
            self.groups = None
            self.I = None
            for key in self.comp:
                for kk, g in self.comp[key].items():
                    g['idx'] = g['idx'].astype(xp.int32)
            if xp is not np:
                xp.get_default_memory_pool().free_all_blocks()

    def proj_face(self, key, T):
        xp = self.xp
        flat = T.reshape(-1)
        out = xp.zeros(self.shape).reshape(-1)
        for (b, k), g in self.comp[key].items():
            M = flat[g['idx']]
            M = (M + xp.swapaxes(M, 1, 2)) / 2
            W = g['W']
            Mr = xp.matmul(xp.swapaxes(W, 1, 2), xp.matmul(M, W))
            w, v = xp.linalg.eigh(Mr)
            Mr = xp.matmul(v * xp.maximum(w, 0)[:, None, :], xp.swapaxes(v, 1, 2))
            out[g['idx']] = xp.matmul(W, xp.matmul(Mr, xp.swapaxes(W, 1, 2)))
        return out.reshape(self.shape)

    def face_min_eig(self, key, T):
        xp = self.xp
        flat = T.reshape(-1)
        m = np.inf
        for (b, k), g in self.comp[key].items():
            if g['W'].shape[2] == 0:
                continue
            M = flat[g['idx']]
            M = (M + xp.swapaxes(M, 1, 2)) / 2
            W = g['W']
            Mr = xp.matmul(xp.swapaxes(W, 1, 2), xp.matmul(M, W))
            m = min(m, float(xp.linalg.eigvalsh(Mr).min()))
        return m

    def kernel_residual(self, key, T):
        """largest |M w| over kernel directions w (should be 0 for a face element)"""
        xp = self.xp
        flat = T.reshape(-1)
        r = 0.0
        for (b, k), g in self.comp[key].items():
            if k == 0:
                continue
            M = flat[g['idx']]
            M = (M + xp.swapaxes(M, 1, 2)) / 2
            W = g['W']
            Pk = xp.eye(b)[None] - xp.matmul(W, xp.swapaxes(W, 1, 2))
            r = max(r, float(xp.abs(xp.matmul(M, Pk)).max()))
        return r


def solve(n, a, iters, which, rho_pen, backend, log, every=100, alpha=1.6, objw=0.3, save=None, warm=None):
    xp = AD.get_xp(backend)
    tw = np.load(f'twirl_ghz_n{n}.npy')
    P = FaceProb(n, a, which, xp, tw)
    m = len(which)
    V = P.Pperp['Z'] + sum(P.Kt(X, P.Pperp[X]) for X in which)
    nV = np.sqrt(P.inner(V, V))
    v = V / nV                                    # unit direction; lam = s * ll with s = 1 / nV

    def L(Z, Q, ll):
        return Z + sum(P.Kt(X, Q[X]) for X in which) + ll * v

    def Lt(r):
        return r, {X: P.K(X, r) for X in which}, P.inner(v, r)

    # L L^* = Id + sum K^* K + v v^T.  K_X^* K_X = M_Z on the Z space (isometry), so L L^* = (1+m) Id + v v^T
    def solve_LLt(r):
        x = r / (1 + m)
        return x - v * (P.inner(v, x) / (1 + m + 1.0))

    if warm is not None:
        (vZ, vQ, vt), (wZ, wQ, wt) = warm
    else:
        vZ, vQ, vt = xp.zeros(P.shape, dtype=AD.DT), {X: xp.zeros(P.shape, dtype=AD.DT) for X in which}, 0.0
        wZ, wQ, wt = xp.zeros(P.shape, dtype=AD.DT), {X: xp.zeros(P.shape, dtype=AD.DT) for X in which}, 0.0
    t0 = time.time()
    for it in range(1, iters + 1):
        zZ, zQ, zt = vZ - wZ, {X: vQ[X] - wQ[X] for X in which}, vt - wt + objw / rho_pen
        lam_ = solve_LLt(L(zZ, zQ, zt) - P.C)
        dZ, dQ, dt = Lt(lam_)
        uZ, uQ, ut = zZ - dZ, {X: zQ[X] - dQ[X] for X in which}, zt - dt
        hZ = alpha * uZ + (1 - alpha) * vZ
        hQ = {X: alpha * uQ[X] + (1 - alpha) * vQ[X] for X in which}
        ht = alpha * ut + (1 - alpha) * vt
        vZ = P.proj_face('Z', hZ + wZ)
        vQ = {X: P.proj_face(X, hQ[X] + wQ[X]) for X in which}
        vt = ht + wt
        wZ = wZ + hZ - vZ
        wQ = {X: wQ[X] + hQ[X] - vQ[X] for X in which}
        wt = wt + ht - vt
        if save and it % int(os.environ.get('FACE_SAVE_EVERY', '1000')) == 0:
            save(((vZ, vQ, vt), (wZ, wQ, wt)))
        if it % every == 0 or it == iters:
            lam_val = vt / nV
            # certified quantities from the cone iterate: Q_X = vQ + lam Pi_perp, Z = C - sum K^* Q_X
            QX = {X: vQ[X] + lam_val * P.Pperp[X] for X in which}
            Zc = P.C - sum(P.Kt(X, QX[X]) for X in which)
            zmin = P.face_min_eig('Z', Zc)
            qmin = min(P.face_min_eig(X, QX[X]) for X in which)
            kres = P.kernel_residual('Z', Zc)
            prim = np.sqrt(P.inner(uZ - vZ, uZ - vZ) + sum(P.inner(uQ[X] - vQ[X], uQ[X] - vQ[X]) for X in which))
            log(f'it {it:6d}  lam {lam_val:+.6e}  min eig Z on face {zmin:+.6e}  min eig Q {qmin:+.6e}  '
                f'|Z K| {kres:.2e}  res {prim:.2e}  [{time.time()-t0:.0f}s]')
    return P, ((vZ, vQ, vt), (wZ, wQ, wt))


if __name__ == '__main__':
    n, a, iters = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
    which = tuple(sys.argv[4].split(','))
    rho_pen = float(sys.argv[5])
    backend = sys.argv[6]
    tag = sys.argv[7] if len(sys.argv) > 7 else None
    objw = float(os.environ.get('ADMM_OBJW', '0.3'))
    to = (lambda x: x.get()) if backend == 'gpu' else (lambda x: x)

    def save_state(st):
        (vZ, vQ, vt), (wZ, wQ, wt) = st
        np.savez(f'face_{tag}.npz', vZ=to(vZ), wZ=to(wZ), vt=vt, wt=wt,
                 **{f'vQ_{X}': to(vQ[X]) for X in which}, **{f'wQ_{X}': to(wQ[X]) for X in which})
    every = int(os.environ.get('FACE_EVERY', '100'))
    P, st = solve(n, a, iters, which, rho_pen, backend, log=lambda s: print(s, flush=True), objw=objw, every=every,
                  save=save_state if tag else None)
    if tag:
        save_state(st)
