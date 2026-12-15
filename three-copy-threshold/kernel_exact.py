"""Exact rational bases of the GHZ-orbit kernel in rational block coordinates.

For a block beta = (j_1, ..., j_n), rational block coordinates are taken w.r.t. the product of the integer
m = 0 bases of exact4 (b = U M per spin, M = MCHG[j]).  A vector v in orthonormal block coordinates corresponds
to vhat = (M_1 (x) ... (x) M_n)^{-1} v in rational coordinates, and Xhat vhat = (x)M^T X v, so kernels match.

We compute the range of the twirl tau_beta (numerically), map it to rational coordinates, put it in reduced
row echelon form and recognise the entries as rationals with small denominators; then we check the recognised
basis against the numerical range to 1e-10.

The output is a dict beta -> list of integer kernel vectors (rational coords, restricted to nothing: full block).
"""
import sys
import itertools
import pickle
from fractions import Fraction
import numpy as np
import algebra4 as A4
import exact4 as E4


def block_rows(beta):
    return list(itertools.product(*[range(A4.MULT[j]) for j in beta]))


def kron_list(mats):
    out = np.array([[1.0]])
    for M in mats:
        out = np.kron(out, M)
    return out


def rref_rational(V, maxden=10 ** 6, tol=1e-9):
    """V: (dim, k) numerical basis of a subspace that should be rational. Returns integer basis (k vectors)."""
    # reduced row echelon form of V^T
    A = V.T.copy()
    k, dim = A.shape
    piv = []
    r = 0
    for c in range(dim):
        if r == k:
            break
        p = np.argmax(np.abs(A[r:, c])) + r
        if abs(A[p, c]) < tol:
            continue
        A[[r, p]] = A[[p, r]]
        A[r] /= A[r, c]
        for i in range(k):
            if i != r:
                A[i] -= A[i, c] * A[r]
        piv.append(c)
        r += 1
    assert r == k
    out = []
    for i in range(k):
        fr = [Fraction(float(x)).limit_denominator(maxden) for x in A[i]]
        den = 1
        for f in fr:
            den = den * f.denominator // np.gcd(den, f.denominator)
        vec = [int(f * den) for f in fr]
        err = np.max(np.abs(np.array(vec, dtype=float) / den - A[i]))
        assert err < 1e-8, ('not rational?', err)
        out.append(vec)
    return out


def main(n):
    tw = np.load(f'twirl_ghz_n{n}.npy')
    res = {}
    total = 0
    for beta in itertools.product(A4.SPINS, repeat=n):
        rows = block_rows(beta)
        b = len(rows)
        idx = np.zeros((b, b), dtype=np.int64)
        for R, rr in enumerate(rows):
            for C_, cc in enumerate(rows):
                f = 0
                for s in range(n):
                    f = f * A4.NB + A4.CIDX[(beta[s], rr[s], cc[s])]
                idx[R, C_] = f
        T = tw.reshape(-1)[idx]
        w, v = np.linalg.eigh((T + T.T) / 2)
        keep = w > 1e-10 * max(1.0, w.max())
        if not keep.any():
            continue
        V = v[:, keep]
        Minv = np.linalg.inv(kron_list([E4.MCHG[j] for j in beta]))
        Vh = Minv @ V
        basis = rref_rational(Vh)
        # check: span(basis) == span(Vh)
        Bm = np.array(basis, dtype=float).T
        Q1, _ = np.linalg.qr(Bm)
        Q2, _ = np.linalg.qr(Vh)
        assert np.linalg.norm(Q1 @ Q1.T - Q2 @ Q2.T) < 1e-8
        res[tuple(int(j) for j in beta)] = basis
        total += len(basis)
    print(f'n={n}: kernel blocks {len(res)}, total dim {total}')
    maxent = max(max(abs(x) for x in vec) for B in res.values() for vec in B)
    print('largest integer entry', maxent)
    with open(f'kernel_exact_n{n}.pkl', 'wb') as f:
        pickle.dump(res, f)


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
