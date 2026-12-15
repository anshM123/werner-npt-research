"""Memory-lean GPU (CuPy, float32 by default; FACE_DTYPE=float64 for double) version of face22.py for n = 4 (91^4 coordinates).

Same problem and same ADMM as face22.py (maximise the uniform margin lam on the face of the GHZ kernel), written
with a fixed set of preallocated buffers and in-place updates, boolean masks, int32 block indices and chunked
batched eigen-decompositions, so that it fits in ~8 GB of GPU memory.  The problem data are built once on the CPU
by face22.FaceProb and then moved to the GPU.  Numerical exploration only (float32): nothing here is a proof.

usage: python face_gpu_lean.py n a iters [rho] [objw] [tag]
"""
import os
import sys
import time
import numpy as np
import cupy as cp

os.environ.setdefault('ADMM_DTYPE', 'float32')
os.environ.setdefault('FACE_LEAN', '1')
import admm22 as AD
import face22 as F2

T0 = time.time()


def log(*x):
    print(*x, f'[{time.time() - T0:.0f}s]', flush=True)


def main():
    n, a, iters = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
    rho = float(sys.argv[4]) if len(sys.argv) > 4 else 3.0
    objw = float(sys.argv[5]) if len(sys.argv) > 5 else 1.5
    tag = sys.argv[6] if len(sys.argv) > 6 else None
    which = ('A', 'B')
    tw = np.load(f'twirl_ghz_n{n}.npy')
    if os.environ.get('FACE_NOKERNEL'):
        tw = np.zeros_like(tw)            # no forced kernel: plain uniform-margin certificate at this a
    P = F2.FaceProb(n, a, which, np, tw)
    del tw
    log('problem built on CPU')
    sh = P.shape
    f32 = cp.float64 if os.environ.get('FACE_DTYPE') == 'float64' else cp.float32   # float64 needs ~17 GB at n = 4
    G = {X: cp.asarray(P.G[X], dtype=f32) for X in which}
    mask = {k: cp.asarray(P.mask[k] > 0.5) for k in ['Z'] + list(which)}
    Wt = cp.asarray(P.W, dtype=f32)
    C = cp.asarray(P.C, dtype=f32)
    Pp = {k: cp.asarray(P.Pperp[k], dtype=f32) for k in ['Z'] + list(which)}
    comp = {}
    for key in ['Z'] + list(which):
        comp[key] = [(cp.asarray(g['idx'].astype(np.int32)), cp.asarray(g['W'], dtype=f32))
                     for (bk, kk), g in P.comp[key].items()]
    del P
    log('data on GPU; used', cp.get_default_memory_pool().used_bytes() / 2 ** 30, 'GB')

    def gamma_inplace(X, T, buf):
        """returns Gamma_X(T) (uses buf as scratch; result may be T or buf)"""
        src, dst = T, buf
        for ax in range(n):
            moved = cp.moveaxis(src, ax, 0)
            sh0 = moved.shape
            res = cp.matmul(G[X], moved.reshape(sh0[0], -1)).reshape(sh0)
            dst[...] = cp.moveaxis(res, 0, ax)
            del res, moved
            src, dst = dst, src
        return src

    def inner(X, Y):
        return float(cp.sum(Wt * X * Y))

    def proj_face(key, T, out):
        flat = T.reshape(-1)
        out[...] = 0
        of = out.reshape(-1)
        for idx, Wb in comp[key]:
            if Wb.shape[2] == 0:
                continue
            nb = idx.shape[0]
            step = max(1, int(2e8 // (idx.shape[1] * idx.shape[2] * 4 + 1)))
            for s0 in range(0, nb, step):
                ii = idx[s0:s0 + step]
                W_ = Wb[s0:s0 + step]
                M = flat[ii]
                M = (M + cp.swapaxes(M, 1, 2)) * 0.5
                Mr = cp.matmul(cp.swapaxes(W_, 1, 2), cp.matmul(M, W_))
                w, v = cp.linalg.eigh(Mr)
                Mr = cp.matmul(v * cp.maximum(w, 0)[:, None, :], cp.swapaxes(v, 1, 2))
                of[ii] = cp.matmul(W_, cp.matmul(Mr, cp.swapaxes(W_, 1, 2)))
                del M, Mr, w, v
        return out

    def face_min(key, T):
        flat = T.reshape(-1)
        m = np.inf
        for idx, Wb in comp[key]:
            if Wb.shape[2] == 0:
                continue
            nb = idx.shape[0]
            step = max(1, int(2e8 // (idx.shape[1] * idx.shape[2] * 4 + 1)))
            for s0 in range(0, nb, step):
                M = flat[idx[s0:s0 + step]]
                M = (M + cp.swapaxes(M, 1, 2)) * 0.5
                W_ = Wb[s0:s0 + step]
                Mr = cp.matmul(cp.swapaxes(W_, 1, 2), cp.matmul(M, W_))
                m = min(m, float(cp.linalg.eigvalsh(Mr).min()))
        return m

    buf = cp.empty(sh, dtype=f32)
    buf2 = cp.empty(sh, dtype=f32)

    def K(X, r, out):            # Z-space -> X-space
        res = gamma_inplace(X, r.copy(), buf)
        out[...] = res * mask[X]
        return out

    def Kt(X, q, out):           # X-space -> Z-space
        tmp = q * mask[X]
        res = gamma_inplace(X, tmp, buf)
        out[...] = res * mask['Z']
        del tmp
        return out

    m_ = len(which)
    Vd = Pp['Z'].copy()
    for X in which:
        Kt(X, Pp[X], buf2)
        Vd += buf2
    nV = np.sqrt(inner(Vd, Vd))
    Vd /= nV
    log(f'|V| = {nV:.4e}')
    vZ = cp.zeros(sh, f32); wZ = cp.zeros(sh, f32)
    vQ = {X: cp.zeros(sh, f32) for X in which}
    wQ = {X: cp.zeros(sh, f32) for X in which}
    vt = wt = 0.0
    warm = os.environ.get('FACE_WARM')
    if warm:
        st = np.load(warm)
        vZ[...] = cp.asarray(st['vZ']); wZ[...] = cp.asarray(st['wZ'])
        for X in which:
            vQ[X][...] = cp.asarray(st[f'vQ_{X}']); wQ[X][...] = cp.asarray(st[f'wQ_{X}'])
        vt, wt = float(st['vt']), float(st['wt'])
        log('warm start from', warm)
    zZ = cp.empty(sh, f32)
    zQ = {X: cp.empty(sh, f32) for X in which}
    lam = cp.empty(sh, f32)
    tmp = cp.empty(sh, f32)
    alpha = 1.6
    best_score = -np.inf
    log('buffers allocated; used', cp.get_default_memory_pool().used_bytes() / 2 ** 30, 'GB')
    for it in range(1, iters + 1):
        cp.subtract(vZ, wZ, out=zZ)
        for X in which:
            cp.subtract(vQ[X], wQ[X], out=zQ[X])
        zt = vt - wt + objw / rho
        # res = zZ + sum Kt(zQ) + zt v - C  -> lam (in place)
        lam[...] = zZ
        for X in which:
            Kt(X, zQ[X], tmp)
            lam += tmp
        lam += zt * Vd
        lam -= C
        lam /= (1 + m_)
        lam -= Vd * (inner(Vd, lam) / (1 + m_ + 1.0))
        # u = z - Lt(lam);  h = alpha u + (1 - alpha) v;  v_new = proj(h + w);  w += h - v_new
        # Z part: zZ <- uZ = zZ - lam
        zZ -= lam
        ut = zt - inner(Vd, lam)
        zZ *= alpha
        zZ += (1 - alpha) * vZ                 # hZ
        tmp[...] = zZ + wZ
        proj_face('Z', tmp, vZ)                # vZ new
        wZ += zZ
        wZ -= vZ
        for X in which:
            K(X, lam, tmp)
            zQ[X] -= tmp                       # uQ
            zQ[X] *= alpha
            zQ[X] += (1 - alpha) * vQ[X]       # hQ
            tmp[...] = zQ[X] + wQ[X]
            proj_face(X, tmp, vQ[X])
            wQ[X] += zQ[X]
            wQ[X] -= vQ[X]
        ht = alpha * ut + (1 - alpha) * vt
        vt = ht + wt
        wt = wt + ht - vt
        if it % 10 == 0 or it == iters:
            lv = vt / nV
            QX = {}
            zm = None
            # Z = C - sum Kt(vQ + lam Pperp)
            tmp[...] = C
            for X in which:
                lam[...] = vQ[X] + lv * Pp[X]
                Kt(X, lam, buf2)
                tmp -= buf2
            zmin = face_min('Z', tmp)
            qmin = min(face_min(X, vQ[X] + lv * Pp[X]) for X in which)
            log(f'it {it:6d}  lam {lv:+.6e}  min eig Z on face {zmin:+.6e}  min eig Q {qmin:+.6e}')
            score = min(zmin, qmin)
            if tag and score > best_score:
                best_score = score
                np.savez(f'face_gpu_{tag}_best.npz', vQ_A=vQ['A'].get(), vQ_B=vQ['B'].get(), lam=lv, it=it,
                         zmin=zmin, qmin=qmin)
                log(f'  saved best iterate (min eig {score:+.3e})')
        if tag and it % 100 == 0:
            np.savez(f'face_gpu_{tag}.npz', vZ=vZ.get(), wZ=wZ.get(), vt=vt, wt=wt,
                     **{f'vQ_{X}': vQ[X].get() for X in which}, **{f'wQ_{X}': wQ[X].get() for X in which})


if __name__ == '__main__':
    main()
