"""End-to-end floating-point cross-check of an exact certificate, independent of the exact machinery.

For random real x, y (and the GHZ zero) it computes
    lhs = <y| P_a^{(x)n}(x x^T) |y> |x|^2 |y|^2                (directly from the definition of P_a)
    rhs = <psi|Z|psi> + sum_X <psi|Q_X|psi>,  psi = x (x) x (x) y (x) y,
with Z, Q_X converted from the exact certificate (rational block coordinates) to orthonormal block
coordinates, and <psi|X|psi> = <X, twirl(psi psi^T)>_HS.  It also reports each term (all must be >= 0) and
checks <psi|Gamma_X(Q_X)|psi> = <psi|Q_X|psi>.

usage: python crosscheck.py n
"""
import sys
import pickle
import itertools
import numpy as np
import algebra4 as A4
import exact4 as E4
import zeros as ZE

NB = A4.NB


def P_apply(X, a, n):
    T = X.reshape([3] * (2 * n))
    for k in range(n):
        T = np.moveaxis(T, [k, n + k], [0, 1])
        sh = T.shape
        M = T.reshape(3, 3, -1)
        tr = M[0, 0] + M[1, 1] + M[2, 2]
        out = np.empty_like(M)
        for i in range(3):
            for j in range(3):
                out[i, j] = (a * tr if i == j else 0) - (M[i, j] + M[j, i]) / 4
        T = np.moveaxis(out.reshape(sh), [0, 1], [k, n + k])
    return T.reshape(3 ** n, 3 ** n)


def main(n):
    d = pickle.load(open(f'exact_stage2_n{n}.pkl', 'rb'))
    s1, s2 = d['stage1'], d['stage2']
    which, info, perms = s1['which'], s1['info'], list(itertools.permutations(range(n)))
    theta = 2 ** (1 / n)
    a = (1 + theta ** (n - 1)) / 4
    # final Q_X in rational block coordinates (float), full tensors
    Qhat = {X: np.array(s1['QI'][X], dtype=float) / s1['DENQ'] for X in which}

    def block_rows(beta):
        return list(itertools.product(*[range(A4.MULT[j]) for j in beta]))

    def coord(beta, rr, cc):
        f = 0
        for s in range(n):
            f = f * NB + E4.CIDX[(beta[s], rr[s], cc[s])]
        return f

    def stab(beta):
        return [s for s in perms if tuple(beta[i] for i in s) == tuple(beta)]
    delta = s2['delta']
    for jj, (X, beta, i, j) in enumerate(s2['Jdirs']):
        dv = sum(float(c) * theta ** t for t, c in enumerate(delta[jj]))
        R = info[(X, beta)]['R'].astype(float)
        Eij = np.zeros((R.shape[1], R.shape[1]))
        Eij[i, j] += 1
        if i != j:
            Eij[j, i] += 1
        B = R @ Eij @ R.T / float(info[(X, beta)]['Rden']) ** 2
        rows = info[(X, beta)]['rows']
        full_rows = block_rows(beta)
        ns = len(stab(beta))
        for s in perms:
            beta2 = tuple(beta[s[k]] for k in range(n))
            for ii, r in enumerate(rows):
                for kk, c in enumerate(rows):
                    if B[ii, kk] == 0:
                        continue
                    rr, cc = full_rows[r], full_rows[c]
                    Qhat[X].reshape(-1)[coord(beta2, tuple(rr[s[k]] for k in range(n)), tuple(cc[s[k]] for k in range(n)))] += dv * B[ii, kk] / ns
    # rational -> orthonormal: X_orth = (x)M^{-T} Xhat (x)M^{-1} per spin
    Minv = {j: np.linalg.inv(E4.MCHG[j]) for j in E4.BR}

    def to_orth(T):
        out = np.zeros_like(T)
        for beta in itertools.product(A4.SPINS, repeat=n):
            rows = block_rows(beta)
            idx = np.array([[coord(beta, r, c) for c in rows] for r in rows])
            Mi = np.array([[1.0]])
            for j in beta:
                Mi = np.kron(Mi, Minv[int(j)])
            out.reshape(-1)[idx] = Mi.T @ T.reshape(-1)[idx] @ Mi
        return out
    Q = {X: to_orth(Qhat[X]) for X in which}
    import admm22 as AD
    P = AD.Prob(n, a, which, np)
    Z = P.C - sum(P.Kt(X, Q[X]) for X in which)
    print('min eigenvalue of Z on its blocks (float, includes the kernel):', P.min_eig('Z', Z))
    print('min eigenvalue of Q_X:', {X: P.min_eig(X, Q[X]) for X in which})
    V, labels = ZE.aligned_spin_basis()
    rng = np.random.default_rng(3)
    W = P.W
    tests = [('GHZ', *ZE.ghz(n))] + [(f'rand{i}', rng.normal(size=3 ** n), rng.normal(size=3 ** n)) for i in range(4)]
    for name, x, y in tests:
        lhs = y @ P_apply(np.outer(x, x), a, n) @ y * (x @ x) * (y @ y)
        psi = ZE.psi_tensor(x, y, n)
        tw = ZE.twirl_blocks(psi, n, V, labels)
        tz = float((W * Z * tw).sum())
        tq = {X: float((W * Q[X] * tw).sum()) for X in which}
        tg = {X: float((W * P.gamma(X, Q[X] * P.mask[X]) * tw).sum()) for X in which}
        rhs = tz + sum(tq.values())
        print(f'{name:6s} lhs {lhs:+.12e}  rhs {rhs:+.12e}  diff {lhs - rhs:+.1e}  terms Z {tz:+.3e} '
              + ' '.join(f'Q_{X} {tq[X]:+.3e}' for X in which)
              + '  |<G(Q)> - <Q>| ' + ' '.join(f'{abs(tg[X] - tq[X]):.1e}' for X in which))


if __name__ == '__main__':
    main(int(sys.argv[1]))
