"""Exact (rational) per-copy algebra for four strands, for verifying certificates.

Rational block coordinates: for each spin j choose a rational basis b_{j r} (not orthonormal) of the m = 0
vectors of spin j.  For an invariant operator X, Xhat_j[r, s] = b_{j r}^T X b_{j s}.  This is congruent to the
orthonormal block X_j (Xhat_j = M_j^T X_j M_j with M_j invertible), so X >= 0 iff every Xhat_j >= 0, and the map
X -> (Xhat_j)_j is injective on the commutant.

Partial transposes act on rational block coordinates by exact rational 91 x 91 matrices GHAT_X; the Choi
operator and the identity have exact coordinates.  All arithmetic is in Fraction / sympy Rational.
"""
import itertools
from fractions import Fraction
import numpy as np
import sympy as sp
import algebra4 as A4

D, NS, N1 = 3, 4, 81


def rational_spin_bases():
    L = A4.so3_total()
    Lr = [sp.Matrix(np.rint(M).astype(int)) for M in L]
    Lz = Lr[2]
    K = Lr[0] ** 2 + Lr[1] ** 2 + Lr[2] ** 2
    N = sp.Matrix.hstack(*Lz.nullspace())
    k = (N.T * N).inv() * N.T * K * N
    assert K * N == N * k
    sA = sp.Matrix(A4.swap_matrix(0, 1).astype(int))
    sB = sp.Matrix(A4.swap_matrix(2, 3).astype(int))
    out, signs = {}, {}
    for j in range(0, NS + 1):
        ns = (k + j * (j + 1) * sp.eye(k.shape[0])).nullspace()
        if not ns:
            continue
        Vj = N * sp.Matrix.hstack(*ns)                       # 81 x m_j, rational, spans spin-j m=0 vectors
        cols, sg = [], []
        for a_ in (1, -1):
            for b_ in (1, -1):
                # joint eigenspace inside span(Vj): solve (sA - a) Vj c = 0 and (sB - b) Vj c = 0
                M = sp.Matrix.vstack((sA - a_ * sp.eye(81)) * Vj, (sB - b_ * sp.eye(81)) * Vj)
                for c in M.nullspace():
                    v = Vj * c
                    den = sp.ilcm(*[sp.fraction(x)[1] for x in v])
                    g = sp.igcd(*[int(x * den) for x in v if x != 0])
                    cols.append(v * den / g)
                    sg.append((a_, b_))
        assert len(cols) == Vj.shape[1], j
        out[j] = sp.Matrix.hstack(*cols)
        signs[j] = sg
    return out, signs


BR, BSIGN = rational_spin_bases()
assert {j: BR[j].shape[1] for j in BR} == {int(j): m for j, m in A4.MULT.items()}
BRI = {j: np.array(BR[j].tolist(), dtype=np.int64) for j in BR}          # integer bases
SGNA_R = {j: np.array([s[0] for s in BSIGN[j]]) for j in BR}
SGNB_R = {j: np.array([s[1] for s in BSIGN[j]]) for j in BR}
# change of basis to the orthonormal float bases of algebra4: b_{j} = U_j M_j
MCHG = {j: A4.U[j].T @ BRI[j].astype(float) for j in BR}
COORDS = [(j, r, s) for j in sorted(BR) for r in range(BR[j].shape[1]) for s in range(BR[j].shape[1])]
NB = len(COORDS)
CIDX = {c: i for i, c in enumerate(COORDS)}
DMI = A4.DMAT.astype(np.int64)

# rational (here integer) block coordinates of the 105 diagrams: PHIHAT[(j,r,s), a] = b_jr^T D_a b_js
PHIHAT = np.zeros((NB, A4.NDIAG), dtype=object)
for i, (j, r, s) in enumerate(COORDS):
    br, bs = BRI[j][:, r], BRI[j][:, s]
    vals = np.einsum('i,aij,j->a', br, DMI, bs)
    for a in range(A4.NDIAG):
        PHIHAT[i, a] = int(vals[a])

from sympy.polys.matrices import DomainMatrix
from sympy import QQ


def dm(M):
    rows, cols = M.shape
    return DomainMatrix([[QQ(int(M[r, c])) for c in range(cols)] for r in range(rows)], (rows, cols), QQ)


PH = dm(PHIHAT)
PHR = PH.transpose() * (PH * PH.transpose()).inv()        # exact right inverse


def perm_dm(n, pairs):
    rows = [[QQ(0)] * n for _ in range(n)]
    for r, c in pairs:
        rows[r][c] = QQ(1)
    return DomainMatrix(rows, (n, n), QQ)


def ghat(strands):
    """exact 91x91 matrix (DomainMatrix over QQ) of the partial transpose on rational block coordinates"""
    perm = A4.pt_perm(strands)
    Pm = perm_dm(A4.NDIAG, [(int(perm[a]), a) for a in range(A4.NDIAG)])
    return PH * Pm * PHR


def unit(idx, n):
    rows = [[QQ(0)] for _ in range(n)]
    for i, v in idx:
        rows[i][0] = QQ(v)
    return DomainMatrix(rows, (n, 1), QQ)


def ident_coords():
    return PH * unit([(A4.INDEX[A4.IDENT], 1)], A4.NDIAG)


def choi_parts():
    """coordinates of 1 and of (F_AB + Omega_AB)/4 (x) 1, so that C_a = a * one - fo"""
    one = unit([(A4.INDEX[A4.IDENT], 1)], A4.NDIAG)
    fo = unit([(A4.diag_of([(0, 6), (2, 4)]), QQ(1, 4)), (A4.diag_of([(0, 2), (4, 6)]), QQ(1, 4))], A4.NDIAG)
    return PH * one, PH * fo


if __name__ == '__main__':
    import time
    t = time.time()
    print('rational spin bases', {j: BR[j].shape for j in BR})
    print('rank PHIHAT', PH.rank(), NB)
    I = DomainMatrix.eye(NB, QQ)
    print('PHIHAT * right inverse = I:', (PH * PHR - I.to_dense()).is_zero_matrix)
    for st in ([0], [2], [0, 1], [0, 2]):
        G = ghat(st)
        print('Gamma', st, 'involution:', (G * G - I.to_dense()).is_zero_matrix)
    print(f'{time.time()-t:.1f}s')
