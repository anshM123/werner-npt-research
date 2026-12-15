"""Inspect a saved ADMM state: spectra of Z and Q_X per block versus the kernel forced by the GHZ zeros.

usage: python analyze.py state.npz n a gammas
"""
import sys
import numpy as np
import admm22 as AD


def spectra(P, key, T):
    flat = T.reshape(-1)
    out = []
    for k, g in P.groups[key].items():
        M = flat[g['idx']]
        M = (M + np.swapaxes(M, 1, 2)) / 2
        for i in range(M.shape[0]):
            out.append(np.linalg.eigvalsh(M[i]))
    return out


def main(path, n, a, which):
    P = AD.Prob(n, a, which, np)
    f = np.load(path)
    Q = {X: f[f'vQ_{X}'] for X in which}
    Z = P.C - sum(P.Kt(X, Q[X]) for X in which)
    t = min(float(e[0]) for e in spectra(P, 'Z', Z))
    Zs = Z - t * P.I
    tw = np.load(f'twirl_ghz_n{n}.npy')
    forced = {}
    for key, T in [('Z', tw)] + [(X, tw) for X in which]:
        r = 0
        for e in spectra(P, key, T):
            r += int((e > 1e-10 * max(1.0, e.max())).sum())
        forced[key] = r
    print(f'certified t = {t:+.3e}')
    for key, T in [('Z', Zs)] + [(X, Q[X]) for X in which]:
        ev = np.sort(np.concatenate(spectra(P, key, T)))
        tot = len(ev)
        print(f'{key:3s}: dim {tot:6d}  forced kernel {forced[key]:4d}  smallest eigenvalues:',
              ' '.join(f'{x:.1e}' for x in ev[:forced[key] + 12][-24:]))
        for thr in (1e-9, 1e-7, 1e-5, 1e-4):
            print(f'      #eig < {thr:.0e}: {(ev < thr).sum()}')


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), tuple(sys.argv[4].split(',')))
