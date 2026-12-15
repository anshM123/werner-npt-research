"""Float64 CPU check of a saved face iterate (face_gpu_lean.py *_best.npz): rebuilds
Q_X = vQ_X + lam * Pperp_X and Z = C - sum_X Kt_X(Q_X), and reports the least face eigenvalues of Z and Q_X and the
kernel residuals max |M w| over kernel directions w (zero for an exact face certificate).  Numerical only.

usage: python zk_check.py n a state_best.npz
"""
import os
import sys
import time
import numpy as np

os.environ.setdefault('ADMM_DTYPE', 'float64')
os.environ.setdefault('FACE_LEAN', '1')
import face22 as F2

T0 = time.time()


def log(*x):
    print(*x, f'[{time.time() - T0:.0f}s]', flush=True)


def main(n, a, path):
    which = ('A', 'B')
    st = np.load(path)
    lam = float(st['lam'])
    P = F2.FaceProb(n, a, which, np, np.load(f'twirl_ghz_n{n}.npy'))
    log('problem built')
    Q = {X: st[f'vQ_{X}'].astype(np.float64) + lam * P.Pperp[X] for X in which}
    Z = P.C.astype(np.float64).copy()
    for X in which:
        Z -= P.Kt(X, Q[X])
    log(f'it {int(st["it"])}  lam {lam:+.4e}')
    log(f'Z: least face eigenvalue {P.face_min_eig("Z", Z):+.4e}  kernel residual {P.kernel_residual("Z", Z):.3e}')
    for X in which:
        log(f'Q_{X}: least face eigenvalue {P.face_min_eig(X, Q[X]):+.4e}  kernel residual {P.kernel_residual(X, Q[X]):.3e}')


if __name__ == '__main__':
    main(int(sys.argv[1]), float(sys.argv[2]), sys.argv[3])
