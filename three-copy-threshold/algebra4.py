"""Per-copy algebra for the bi-extended (x (x) x (x) y (x) y) certificate.

One copy carries four qutrit strands: A = 0, A' = 1, B = 2, B' = 3.
The commutant of O -> O^{(x)4} (O in O(3)) on (R^3)^{(x)4} has dimension 91 (spin multiplicities
m_j = 3, 6, 6, 3, 1 for j = 0..4) and is spanned by the 105 Brauer diagrams on 8 points.

Block coordinates: an invariant operator X is (+)_j X_j (x) 1_{2j+1}; X_j[r, s] = u_{j r}^T X u_{j s} for an
orthonormal basis u_{j r} of the m = 0 vectors of spin j.  Inside each spin space the basis is chosen to
diagonalise the swaps sigma_A = (A A') and sigma_B = (B B') (they commute with O(3) and with each other).

Everything here is floating point; exact versions are built later for certificates.
"""
import itertools
import numpy as np

D = 3
NS = 4
N1 = D ** NS            # 81


def _matchings(points):
    if not points:
        yield []
        return
    a = points[0]
    for i in range(1, len(points)):
        rest = points[1:i] + points[i + 1:]
        for m in _matchings(rest):
            yield [(a, points[i])] + m


def canon(m):
    return tuple(sorted(tuple(sorted(p)) for p in m))


IDENT = canon([(s, s + NS) for s in range(NS)])
_ALL = sorted(set(canon(m) for m in _matchings(list(range(2 * NS)))))
DIAGRAMS = [IDENT] + [m for m in _ALL if m != IDENT]
NDIAG = len(DIAGRAMS)                     # 105
INDEX = {m: i for i, m in enumerate(DIAGRAMS)}


def diagram_matrix(m):
    M = np.zeros((N1, N1))
    for idx in itertools.product(range(D), repeat=2 * NS):
        if all(idx[p] == idx[q] for p, q in m):
            r = c = 0
            for s in range(NS):
                r = r * D + idx[s]
                c = c * D + idx[NS + s]
            M[r, c] = 1.0
    return M


DMAT = np.array([diagram_matrix(m) for m in DIAGRAMS])      # (105, 81, 81)


def transpose_strands(m, strands):
    sw = {}
    for s in strands:
        sw[s] = s + NS
        sw[s + NS] = s
    return canon([(sw.get(p, p), sw.get(q, q)) for p, q in m])


def pt_perm(strands):
    return np.array([INDEX[transpose_strands(m, strands)] for m in DIAGRAMS])


def diag_of(pairs):
    """diagram from a list of pairs (top points 0..3, bottom 4..7); unspecified strands get identity lines"""
    used = set(p for pr in pairs for p in pr)
    full = list(pairs)
    for s in range(NS):
        if s not in used and s + NS not in used:
            full.append((s, s + NS))
    return INDEX[canon(full)]


def swap_matrix(s1, s2):
    """permutation operator exchanging strands s1 and s2"""
    P = np.zeros((N1, N1))
    for idx in itertools.product(range(D), repeat=NS):
        j = list(idx)
        j[s1], j[s2] = j[s2], j[s1]
        r = c = 0
        for s in range(NS):
            r = r * D + idx[s]
            c = c * D + j[s]
        P[r, c] = 1.0
    return P


def so3_total():
    eps = np.zeros((3, 3, 3))
    for (i, j, k), s in [((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1),
                         ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)]:
        eps[i, j, k] = s
    I = np.eye(D)
    out = []
    for k in range(3):
        Lk = -eps[k]
        tot = np.zeros((N1, N1))
        for s in range(NS):
            f = [I] * NS
            f[s] = Lk
            m = f[0]
            for x in f[1:]:
                m = np.kron(m, x)
            tot += m
        out.append(tot)
    return out


def build():
    L = so3_total()
    # m = 0 subspace: kernel of the real antisymmetric generator L_z
    u, s, vt = np.linalg.svd(L[2])
    ker = vt[s < 1e-9].T                                   # (81, 19)
    K = sum(Lk @ Lk for Lk in L)                           # = -J^2
    kk = ker.T @ K @ ker
    w, v = np.linalg.eigh((kk + kk.T) / 2)
    js = np.rint((-1 + np.sqrt(1 - 4 * w)) / 2).astype(int)   # -j(j+1) = w
    assert np.allclose(-js * (js + 1), w, atol=1e-8)
    sA, sB = swap_matrix(0, 1), swap_matrix(2, 3)
    U, sgnA, sgnB = {}, {}, {}
    for j in sorted(set(js)):
        Vj = ker @ v[:, js == j]
        # joint eigenbasis of the two commuting swaps restricted to this space
        H = Vj.T @ (sA + 3 * sB) @ Vj
        ww, vv = np.linalg.eigh((H + H.T) / 2)
        Uj = Vj @ vv
        a_ = np.array([round(float(x)) for x in np.einsum('ir,ij,jr->r', Uj, sA, Uj)])
        b_ = np.array([round(float(x)) for x in np.einsum('ir,ij,jr->r', Uj, sB, Uj)])
        assert set(a_) <= {1, -1} and set(b_) <= {1, -1}
        assert np.allclose(Uj.T @ sA @ Uj, np.diag(a_), atol=1e-9)
        assert np.allclose(Uj.T @ sB @ Uj, np.diag(b_), atol=1e-9)
        U[j], sgnA[j], sgnB[j] = Uj, a_, b_
    return U, sgnA, sgnB


U, SGN_A, SGN_B = build()
SPINS = sorted(U)
MULT = {j: U[j].shape[1] for j in SPINS}
COORDS = [(j, r, s) for j in SPINS for r in range(MULT[j]) for s in range(MULT[j])]
NB = len(COORDS)                                           # 91
CIDX = {c: i for i, c in enumerate(COORDS)}
JOF = np.array([c[0] for c in COORDS])
WEIGHT = np.array([2 * c[0] + 1 for c in COORDS], dtype=float)    # HS weight of a coordinate
TAU = np.array([CIDX[(j, s, r)] for (j, r, s) in COORDS])        # transpose of a coordinate
ROW_A = np.array([SGN_A[j][r] for (j, r, s) in COORDS])
ROW_B = np.array([SGN_B[j][r] for (j, r, s) in COORDS])
COL_A = np.array([SGN_A[j][s] for (j, r, s) in COORDS])
COL_B = np.array([SGN_B[j][s] for (j, r, s) in COORDS])

# diagram -> block coordinates
PHI = np.zeros((NB, NDIAG))
for i, (j, r, s) in enumerate(COORDS):
    PHI[i] = np.einsum('i,aij,j->a', U[j][:, r], DMAT, U[j][:, s])
assert np.linalg.matrix_rank(PHI) == NB
PHIP = np.linalg.pinv(PHI)
assert np.allclose(PHI @ PHIP, np.eye(NB), atol=1e-9)


def blk_of_op(X):
    """block coordinates of an invariant 81x81 operator"""
    return np.array([U[j][:, r] @ X @ U[j][:, s] for (j, r, s) in COORDS])


def op_of_blk(x):
    """81x81 operator of block coordinates (via diagrams)"""
    return np.einsum('a,aij->ij', PHIP @ x, DMAT)


def gamma_matrix(strands):
    """block-coordinate matrix of the partial transpose on the given strands"""
    return PHI[:, pt_perm(strands)] @ PHIP if strands else np.eye(NB)


def choi_coords(a):
    """C_a on strands (A, B) tensored with identity on (A', B')"""
    c = np.zeros(NDIAG)
    c[INDEX[IDENT]] += a
    c[diag_of([(0, 6), (2, 4)])] -= 0.25        # F_AB: top A - bottom B, top B - bottom A
    c[diag_of([(0, 2), (4, 6)])] -= 0.25        # |Omega><Omega|_AB
    return PHI @ c


if __name__ == '__main__':
    print('diagrams', NDIAG, 'commutant dim', NB, 'multiplicities', MULT)
    rng = np.random.default_rng(0)
    # 1. block coordinates <-> operators
    x = rng.normal(size=NB)
    X = op_of_blk(x)
    assert np.allclose(blk_of_op(X), x, atol=1e-8)
    # 2. partial transposes
    def ptrans(X, strands):
        T = X.reshape([D] * (2 * NS))
        perm = list(range(2 * NS))
        for s in strands:
            perm[s], perm[s + NS] = perm[s + NS], perm[s]
        return T.transpose(perm).reshape(N1, N1)
    for st in ([0], [2], [0, 1], [0, 2], [1, 3]):
        G = gamma_matrix(st)
        assert np.allclose(blk_of_op(ptrans(X, st)), G @ x, atol=1e-8), st
    # 3. Choi matrix
    a = 0.6
    Cop = op_of_blk(choi_coords(a))
    Om = np.zeros(9); Om[[0, 4, 8]] = 1
    E = lambda i, j: np.outer(np.eye(3)[i], np.eye(3)[j])
    F9 = sum(np.kron(E(i, j), E(j, i)) for i in range(3) for j in range(3))
    C9 = a * np.eye(9) - 0.25 * (F9 + np.outer(Om, Om))     # rows (A B), cols (A B)
    # C_AB (x) 1_{A'B'} in strand order rows (A A' B B'), cols (A A' B B')
    T = np.einsum('abcd,ef,gh->aebgcfdh', C9.reshape(3, 3, 3, 3), np.eye(3), np.eye(3)).reshape(81, 81)
    assert np.allclose(Cop, T, atol=1e-9)
    # 4. HS weights and orthogonality of partial transposes in weighted coordinates
    sw = np.sqrt(WEIGHT)
    for st in ([0], [2], [0, 1], [0, 2]):
        G = gamma_matrix(st)
        Gt = sw[:, None] * G / sw[None, :]
        assert np.allclose(Gt.T @ Gt, np.eye(NB), atol=1e-8), st
    print('all per-copy checks passed')
