"""Exact tests of the per-copy conventions used by the certificate (exact4), against explicit 81 x 81 operators.

1. each rational basis vector b_{j r} satisfies L_z b = 0 and J^2 b = j(j+1) b, and is a joint eigenvector of the
   swaps (A A') and (B B') with the recorded signs;
2. for random integer invariant operators X (integer combinations of Brauer diagrams), the rational block
   coordinates of the explicit partial transpose Gamma_A(X), Gamma_B(X) equal GHAT_X applied to those of X;
3. the exact Choi coordinates (one, fo) are the block coordinates of 1 and of (F_AB + |Omega><Omega|_AB)/4 (x) 1_{A'B'}.
All arithmetic is exact (Python integers / Fractions).
"""
import itertools
from fractions import Fraction
import numpy as np
import algebra4 as A4
import exact4 as E4


def ptrans(X, strands):
    T = X.reshape([3] * 8)
    perm = list(range(8))
    for s in strands:
        perm[s], perm[s + 4] = perm[s + 4], perm[s]
    return T.transpose(perm).reshape(81, 81)


def blk(X):
    """exact rational block coordinates b_jr^T X b_js (X integer/object array)"""
    out = []
    for (j, r, s) in E4.COORDS:
        br, bs = E4.BRI[j][:, r].astype(object), E4.BRI[j][:, s].astype(object)
        out.append(int(br.dot(X).dot(bs)))
    return out


def main():
    L = [np.rint(M).astype(np.int64) for M in A4.so3_total()]
    J2 = -(L[0] @ L[0] + L[1] @ L[1] + L[2] @ L[2])
    sA = A4.swap_matrix(0, 1).astype(np.int64)
    sB = A4.swap_matrix(2, 3).astype(np.int64)
    for j in E4.BR:
        Bj = E4.BRI[j]
        assert (L[2] @ Bj == 0).all()
        assert (J2 @ Bj == j * (j + 1) * Bj).all()
        assert (sA @ Bj == Bj * E4.SGNA_R[j][None, :]).all()
        assert (sB @ Bj == Bj * E4.SGNB_R[j][None, :]).all()
    print('1. rational spin bases: exact m=0, spin-j, swap eigenvectors')
    rng = np.random.default_rng(7)
    D = A4.DMAT.astype(np.int64)
    for trial in range(4):
        c = rng.integers(-5, 6, size=A4.NDIAG)
        X = np.einsum('a,aij->ij', c, D).astype(object)
        xh = blk(X)
        for name, st in (('A', [0]), ('B', [2])):
            G = E4.ghat(st).to_Matrix()
            lhs = blk(ptrans(np.array(X), st).astype(object))
            rhs = [sum(G[i, k] * xh[k] for k in range(E4.NB)) for i in range(E4.NB)]
            assert all(Fraction(int(l)) == Fraction(int(r.p), int(r.q)) for l, r in zip(lhs, rhs)), (trial, name)
    print('2. GHAT_A, GHAT_B agree exactly with explicit partial transposes (4 random invariant operators)')
    one, fo = E4.choi_parts()
    one = one.to_Matrix()
    fo = fo.to_Matrix()
    I81 = np.eye(81, dtype=np.int64).astype(object)
    Om = np.zeros(9, dtype=np.int64); Om[[0, 4, 8]] = 1
    E = lambda i, j: np.outer(np.eye(3, dtype=np.int64)[i], np.eye(3, dtype=np.int64)[j])
    F9 = sum(np.kron(E(i, j), E(j, i)) for i in range(3) for j in range(3))
    G9 = F9 + np.outer(Om, Om)                     # 4 * (F + Omega Omega^T)/4, rows (A B), cols (A B)
    T = np.einsum('abcd,ef,gh->aebgcfdh', G9.reshape(3, 3, 3, 3), np.eye(3, dtype=np.int64),
                  np.eye(3, dtype=np.int64)).reshape(81, 81).astype(object)
    assert all(Fraction(int(x)) == Fraction(int(y.p), int(y.q)) for x, y in zip(blk(I81), one))
    assert all(Fraction(int(x), 4) == Fraction(int(y.p), int(y.q)) for x, y in zip(blk(T), fo))
    print('3. exact Choi coordinates agree with the explicit operators')
    print('ALL EXACT CONVENTION TESTS PASSED')


if __name__ == '__main__':
    main()
