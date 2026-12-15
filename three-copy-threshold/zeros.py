"""The GHZ zeros at a_n and the kernel they force on any certificate.

x0 = (p^{(x)n} + conj(p)^{(x)n}) / sqrt2, p = (e1 + i e2)/sqrt2, is a real vector with entries in {0, +-1/2, ...};
y0 = x0 (n odd) or (Y (x) 1) x0 (n even).  At a = a_n, <y0| P_a^{(x)n}(x0 x0^T) |y0> = 0.
psi0 = x0 (x) x0 (x) y0 (x) y0 (strands A, A', B, B' at every copy).

The O(3)^n twirl of psi0 psi0^T has block coordinates tau_beta = (1/d_beta) sum_m psi~[j m r] psi~[j m s];
its range in each block is the subspace every certificate operator (Z, and Q_X after Gamma_X) must annihilate.
"""
import itertools
import numpy as np
import algebra4 as A4


def aligned_spin_basis():
    """real orthonormal 81x81 basis V with columns indexed (j, m, r): for each j, the 2j+1 vectors of copy r
    are obtained from u_{j r} by the same polynomials in the generators, so the copies are aligned."""
    L = A4.so3_total()
    cols, labels = [], []
    for j in A4.SPINS:
        Uj = A4.U[j]                                  # (81, m_j) m = 0 vectors
        # candidate vectors: words in L_x, L_y applied to u
        words = [()]
        for length in range(1, 2 * j + 1):
            words += [w for w in itertools.product((0, 1), repeat=length)]
        def apply(w, v):
            for k in w:
                v = L[k] @ v
            return v
        u0 = Uj[:, 0]
        cand = np.array([apply(w, u0) for w in words]).T     # (81, #words)
        # pick 2j+1 independent words greedily
        chosen, basis = [], np.zeros((81, 0))
        for i, w in enumerate(words):
            v = cand[:, i]
            r = v - basis @ (basis.T @ v)
            if np.linalg.norm(r) > 1e-8:
                chosen.append(w)
                basis = np.hstack([basis, (r / np.linalg.norm(r))[:, None]])
            if len(chosen) == 2 * j + 1:
                break
        assert len(chosen) == 2 * j + 1, j
        Wmat = np.array([apply(w, u0) for w in chosen]).T
        Gm = Wmat.T @ Wmat
        ew, ev = np.linalg.eigh(Gm)
        Gis = ev @ np.diag(ew ** -0.5) @ ev.T
        for r in range(A4.MULT[j]):
            Wr = np.array([apply(w, Uj[:, r]) for w in chosen]).T @ Gis
            for mm in range(2 * j + 1):
                cols.append(Wr[:, mm])
                labels.append((j, mm, r))
    V = np.array(cols).T
    assert np.allclose(V.T @ V, np.eye(81), atol=1e-8)
    return V, labels


def ghz(n):
    p = np.array([1, 1j, 0]) / np.sqrt(2)
    pn = p
    for _ in range(n - 1):
        pn = np.kron(pn, p)
    x = ((pn + pn.conj()) / np.sqrt(2)).real
    if n % 2:
        y = x.copy()
    else:
        Y = np.zeros((3, 3)); Y[0, 1], Y[1, 0] = 1, -1
        y = np.kron(Y, np.eye(3 ** (n - 1))) @ x
    return x, y


def psi_tensor(x, y, n):
    """psi = x (x) x (x) y (x) y reordered to per-copy strand order (A A' B B'), shape (81,)*n"""
    X = x.reshape([3] * n)
    Yt = y.reshape([3] * n)
    T = np.einsum(X, list(range(n)), X, list(range(n, 2 * n)), Yt, list(range(2 * n, 3 * n)),
                  Yt, list(range(3 * n, 4 * n)))
    # axes: A_1..A_n, A'_1..A'_n, B_1..B_n, B'_1..B'_n -> copy-major (A_k A'_k B_k B'_k)
    order = []
    for k in range(n):
        order += [k, n + k, 2 * n + k, 3 * n + k]
    T = T.transpose(order)
    return T.reshape([81] * n)


def twirl_blocks(psi, n, V, labels):
    """block coordinates (shape (91,)*n) of the O(3)^n twirl of psi psi^T"""
    T = psi
    for ax in range(n):
        T = np.moveaxis(np.tensordot(V.T, T, axes=([1], [ax])), 0, ax)
    # group indices by (j, m, r)
    lab = {l: i for i, l in enumerate(labels)}
    out = np.zeros((A4.NB,) * n)
    for beta in itertools.product(A4.SPINS, repeat=n):
        d = float(np.prod([2 * j + 1 for j in beta]))
        ms = [A4.MULT[j] for j in beta]
        # tensor psi~[(m_k, r_k)]: gather
        idx = [[[lab[(beta[k], mm, r)] for r in range(ms[k])] for mm in range(2 * beta[k] + 1)] for k in range(n)]
        sub = T[np.ix_(*[np.array(idx[k]).reshape(-1) for k in range(n)])]
        sub = sub.reshape(sum([[2 * beta[k] + 1, ms[k]] for k in range(n)], []))
        # move m axes first, r axes last
        maxes = [2 * k for k in range(n)]
        raxes = [2 * k + 1 for k in range(n)]
        sub = sub.transpose(maxes + raxes).reshape(int(d), -1)
        tau = sub.T @ sub / d                                    # (prod m_j) x (prod m_j)
        rows = list(itertools.product(*[range(x) for x in ms]))
        fo = out.reshape(-1)
        for R, rr in enumerate(rows):
            for C_, cc in enumerate(rows):
                f = 0
                for k in range(n):
                    f = f * A4.NB + A4.CIDX[(beta[k], rr[k], cc[k])]
                fo[f] = tau[R, C_]
    return out


if __name__ == '__main__':
    import sys
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    V, labels = aligned_spin_basis()
    # check alignment: the commutant acts as X_j (x) 1 in the (m, r) labelling
    rng = np.random.default_rng(1)
    xb = rng.normal(size=A4.NB)
    Xop = A4.op_of_blk(xb)
    Xt = V.T @ Xop @ V
    lab = {l: i for i, l in enumerate(labels)}
    for (j, r, s), val in zip(A4.COORDS, xb):
        for mm in range(2 * j + 1):
            assert abs(Xt[lab[(j, mm, r)], lab[(j, mm, s)]] - val) < 1e-8
    print('aligned spin basis ok')
    x, y = ghz(n)
    a = (1 + 2 ** (1 - 1 / n)) / 4
    psi = psi_tensor(x, y, n)
    tw = twirl_blocks(psi, n, V, labels)
    # value check: <C', twirl> = <psi|C'|psi> = f(x0, y0) = 0 at a_n
    W = A4.WEIGHT
    Wn = W
    cn = A4.choi_coords(a)
    Cn = cn
    for _ in range(n - 1):
        Wn = np.multiply.outer(Wn, W)
        Cn = np.multiply.outer(Cn, cn)
    print('trace of twirl', (Wn * tw * np.multiply.reduce([1])).sum() if False else None)
    I1 = A4.PHI[:, A4.INDEX[A4.IDENT]]
    In = I1
    for _ in range(n - 1):
        In = np.multiply.outer(In, I1)
    print('Tr twirl =', (Wn * tw * In).sum(), ' <C,twirl> =', (Wn * tw * Cn).sum())
    np.save(f'twirl_ghz_n{n}.npy', tw)
