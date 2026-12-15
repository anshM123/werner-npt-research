"""Independent exact verifier for the n-copy certificate (n = 2, 3).  It shares no code with the generator; it reads
only the exported certificate (export_cert.py) and rebuilds every ingredient from definitions.

Claim verified: for a = a_n = (1 + 2^{(n-1)/n})/4 and all real x, y in (R^3)^{(x)n},
    f(x, y) = <x (x) y| C_a^{(x)n} |x (x) y> >= 0,
so P_a^{(x)n} is positive on real inputs, hence (real-reduction lemma) positive.

Method.  psi = x (x) x (x) y (x) y (strands A, A', B, B' per copy).  Q_A, Q_B are O(3)^n-invariant operators given by
their sorted spin blocks in rational block coordinates w.r.t. integer m = 0 bases (supplied, and checked here),
Q_X = Q0_X + sum_J delta_J D_J.  Put Z := P (C_AB^{(x)n} (x) 1) P - P Gamma_A(Q_A) P - P Gamma_B(Q_B) P, P the projector
onto Sym(AA') (x) Sym(BB').  For real psi of the above form Gamma_X(psi psi^T) = psi psi^T and P psi = psi, so
f |x|^2 |y|^2 = <psi|Z|psi> + <psi|Q_A|psi> + <psi|Q_B|psi>, and f >= 0 once Q_A, Q_B, Z >= 0.

Checks:
  0. the bases are exact m = 0 spin-j vectors and joint swap eigenvectors, spanning each multiplicity space;
  1. GammaHat_A, GammaHat_B are derived from explicit partial transposes of the 105 explicit diagram operators;
  2. every Q0 block and every correction direction D_J is exactly stabiliser-symmetric and annihilates the block
     kernel K; each final Q_X block is positive semidefinite (exact rational Q0, interval radius from the
     corrections, congruence + strict diagonal dominance on a complement of K);
  3. the kernel equations Z K = 0 hold exactly (adjoint images by multimodular arithmetic; corrections exactly),
     and Z is positive on a complement of K (floating-point Z with a rigorous entrywise error bound).
Symmetry: all operators are S_n-symmetric by construction (sorted blocks + images), so the sorted blocks suffice.

usage: python verify_cert.py n
"""
import sys
import time
import math
import lzma
import pickle
import itertools
from fractions import Fraction
import numpy as np

T0 = time.time()


def log(*a):
    print(*a, f'[{time.time() - T0:.0f}s]', flush=True)


# ------------------------------------------------------------------ explicit one-copy objects (4 strands)
def matchings(points):
    if not points:
        yield []
        return
    a = points[0]
    for i in range(1, len(points)):
        rest = points[1:i] + points[i + 1:]
        for m in matchings(rest):
            yield [(a, points[i])] + m


def diag_op(m):
    M = np.zeros((81, 81), dtype=np.int64)
    for idx in itertools.product(range(3), repeat=8):
        if all(idx[p] == idx[q] for p, q in m):
            M[idx[0] * 27 + idx[1] * 9 + idx[2] * 3 + idx[3], idx[4] * 27 + idx[5] * 9 + idx[6] * 3 + idx[7]] = 1
    return M


def ptrans(X, strands):
    T = X.reshape([3] * 8)
    perm = list(range(8))
    for s in strands:
        perm[s], perm[s + 4] = perm[s + 4], perm[s]
    return T.transpose(perm).reshape(81, 81)


def frac_rref_solve(A, B):
    n = len(A)
    M = [list(map(Fraction, A[i])) + list(map(Fraction, B[i])) for i in range(n)]
    for k in range(n):
        p = next(i for i in range(k, n) if M[i][k] != 0)
        M[k], M[p] = M[p], M[k]
        inv = 1 / M[k][k]
        M[k] = [x * inv for x in M[k]]
        for i in range(n):
            if i != k and M[i][k] != 0:
                f = M[i][k]
                M[i] = [x - f * y for x, y in zip(M[i], M[k])]
    return [row[n:] for row in M]


def frac_rank(rows):
    M = [list(map(Fraction, r)) for r in rows]
    rank, col = 0, 0
    ncol = len(M[0]) if M else 0
    while rank < len(M) and col < ncol:
        p = next((i for i in range(rank, len(M)) if M[i][col] != 0), None)
        if p is None:
            col += 1
            continue
        M[rank], M[p] = M[p], M[rank]
        for i in range(rank + 1, len(M)):
            if M[i][col] != 0:
                f = M[i][col] / M[rank][col]
                M[i] = [x - f * y for x, y in zip(M[i], M[rank])]
        rank += 1
        col += 1
    return rank


def main(n):
    cert = pickle.load(lzma.open(f'cert_n{n}.pkl.xz', 'rb'))
    which = cert['which']
    B = {int(j): np.array(v, dtype=np.int64) for j, v in cert['bases'].items()}
    SA = {int(j): list(v) for j, v in cert['signsA'].items()}
    SB = {int(j): list(v) for j, v in cert['signsB'].items()}
    spins = sorted(B)
    mult = {j: B[j].shape[1] for j in spins}
    perms = list(itertools.permutations(range(n)))
    # ---- 0. bases
    eps = np.zeros((3, 3, 3), dtype=np.int64)
    for (i, j, k), s in [((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1),
                         ((1, 0, 2), -1)]:
        eps[i, j, k] = s
    I3 = np.eye(3, dtype=np.int64)
    Ltot = []
    for k in range(3):
        tot = np.zeros((81, 81), dtype=np.int64)
        for s in range(4):
            f = [I3] * 4
            f[s] = -eps[k]
            m = f[0]
            for x in f[1:]:
                m = np.kron(m, x)
            tot += m
        Ltot.append(tot)
    J2 = -(Ltot[0] @ Ltot[0] + Ltot[1] @ Ltot[1] + Ltot[2] @ Ltot[2])
    swA = np.zeros((81, 81), dtype=np.int64)
    swB = np.zeros((81, 81), dtype=np.int64)
    for idx in itertools.product(range(3), repeat=4):
        r = idx[0] * 27 + idx[1] * 9 + idx[2] * 3 + idx[3]
        swA[r, idx[1] * 27 + idx[0] * 9 + idx[2] * 3 + idx[3]] = 1
        swB[r, idx[0] * 27 + idx[1] * 9 + idx[3] * 3 + idx[2]] = 1
    for j in spins:
        Bj = B[j]
        assert (Ltot[2] @ Bj == 0).all() and (J2 @ Bj == j * (j + 1) * Bj).all()
        assert (swA @ Bj == Bj * np.array(SA[j])[None, :]).all() and (swB @ Bj == Bj * np.array(SB[j])[None, :]).all()
        assert frac_rank(Bj.T.tolist()) == mult[j]
    assert sum(mult.values()) == 19 and sum(m * m for m in mult.values()) == 91
    log('0. bases verified (exact m = 0, spin j, swap eigenvectors, full multiplicities; commutant dimension 91)')
    coords = [(j, r, s) for j in spins for r in range(mult[j]) for s in range(mult[j])]
    cidx = {c: i for i, c in enumerate(coords)}
    NB = len(coords)

    def blk(X):
        Xo = X.astype(object)
        return [int(B[j][:, r].astype(object).dot(Xo).dot(B[j][:, s].astype(object))) for (j, r, s) in coords]

    # ---- 1. GammaHat from explicit partial transposes
    ms = sorted(set(tuple(sorted(tuple(sorted(p)) for p in m)) for m in matchings(list(range(8)))))
    assert len(ms) == 105
    ops = [diag_op(m) for m in ms]
    V = [blk(X) for X in ops]
    chosen, basis_rows = [], []
    for i, v in enumerate(V):
        if frac_rank(basis_rows + [v]) > len(basis_rows):
            basis_rows.append(v)
            chosen.append(i)
        if len(chosen) == NB:
            break
    assert len(chosen) == NB
    GH = {}
    for X, st in (('A', [0]), ('B', [2])):
        W = [blk(ptrans(ops[i], st)) for i in chosen]
        sol = frac_rref_solve([list(r) for r in basis_rows], [list(w) for w in W])
        G = [[sol[k][i] for k in range(NB)] for i in range(NB)]
        for i in range(len(ops)):
            lhs = blk(ptrans(ops[i], st))
            rhs = [sum(G[r][k] * V[i][k] for k in range(NB)) for r in range(NB)]
            assert all(Fraction(l) == rr for l, rr in zip(lhs, rhs)), ('inconsistent', X, i)
        GH[X] = G
    log('1. GammaHat_A, GammaHat_B derived from explicit partial transposes; consistent on all 105 diagrams')
    DG = 1
    for X in GH:
        for row in GH[X]:
            for x in row:
                DG = DG * x.denominator // math.gcd(DG, x.denominator)
    GI = {X: [[int(x * DG) for x in row] for row in GH[X]] for X in GH}
    one = blk(np.eye(81, dtype=np.int64))
    Om = np.zeros(9, dtype=np.int64); Om[[0, 4, 8]] = 1
    E_ = lambda i, j: np.outer(I3[i], I3[j])
    G9 = sum(np.kron(E_(i, j), E_(j, i)) for i in range(3) for j in range(3)) + np.outer(Om, Om)
    fo4 = blk(np.einsum('abcd,ef,gh->aebgcfdh', G9.reshape(3, 3, 3, 3), I3, I3).reshape(81, 81))
    c1 = []
    for o, f in zip(one, fo4):
        v = [Fraction(0)] * n
        v[0] = Fraction(o, 4) - Fraction(f, 4)
        v[n - 1] += Fraction(o, 4)
        c1.append(v)

    def fmul(x, y):
        out = [Fraction(0)] * n
        for i, a_ in enumerate(x):
            if a_:
                for j, b_ in enumerate(y):
                    if b_:
                        d_ = i + j
                        if d_ >= n:
                            out[d_ - n] += 2 * a_ * b_
                        else:
                            out[d_] += a_ * b_
        return out

    def cvalue(c):
        cc = np.unravel_index(c, (NB,) * n)
        v = c1[cc[0]]
        for k in range(1, n):
            v = fmul(v, c1[cc[k]])
        return v

    def block_rows(beta):
        return list(itertools.product(*[range(mult[j]) for j in beta]))

    def coord(beta, rr, cc):
        f = 0
        for s in range(n):
            f = f * NB + cidx[(beta[s], rr[s], cc[s])]
        return f

    def stab(beta):
        return [s for s in perms if tuple(beta[i] for i in s) == tuple(beta)]

    def row_perm(beta, s, rows):
        full_rows = block_rows(beta)
        pos = {r: i for i, r in enumerate(full_rows)}
        return [rows.index(pos[tuple(full_rows[r][s[i]] for i in range(n))]) for r in rows]

    th_lo, th_hi = Fraction(1), Fraction(2)
    for _ in range(120):
        mid = (th_lo + th_hi) / 2
        if mid ** n < 2:
            th_lo = mid
        else:
            th_hi = mid

    def fabs_upper(x):
        lo = hi = Fraction(0)
        for t, c in enumerate(x):
            a_, b_ = c * th_lo ** t, c * th_hi ** t
            lo += min(a_, b_)
            hi += max(a_, b_)
        return max(abs(lo), abs(hi))
    delta = [[Fraction(p, q) for (p, q) in v] for v in cert['delta']]
    ub = [Fraction(math.ceil(fabs_upper(v) * 2 ** 80), 2 ** 80) for v in delta]
    # ---- 2. Q blocks and correction directions
    Q0 = {key: ([list(r) for r in num], den) for key, (num, den) in cert['Q0'].items()}
    D = []
    for (X, beta, i, j) in cert['dirs']:
        R = np.array(cert['R'][(X, beta)], dtype=object)
        rows = cert['rows'][(X, beta)]
        m_ = R.shape[1]
        Eij = np.zeros((m_, m_), dtype=object)
        Eij[i, j] += 1
        if i != j:
            Eij[j, i] += 1
        Bm = R.dot(Eij).dot(R.T)
        sts = stab(beta)
        acc = np.zeros_like(Bm)
        for s in sts:
            rp = row_perm(beta, s, rows)
            acc = acc + Bm[np.ix_(rp, rp)]
        D.append((X, beta, acc, len(sts) * cert['Rden'][(X, beta)] ** 2))     # D_J = acc / den
    for (X, beta), (num, den) in Q0.items():
        rows = cert['rows'][(X, beta)]
        N = np.array(num, dtype=object)
        assert (N == N.T).all()
        for s in stab(beta):
            rp = row_perm(beta, s, rows)
            assert (N[np.ix_(rp, rp)] == N).all(), ('stabiliser asymmetry', X, beta)
        Kb = np.array(cert['kernels'][(X, beta)], dtype=object)
        if Kb.size and Kb.shape[1]:
            assert all(int(x) == 0 for x in N.dot(Kb).reshape(-1)), ('Q0 does not annihilate kernel', X, beta)
    for (X, beta, acc, den) in D:
        rows = cert['rows'][(X, beta)]
        for s in stab(beta):
            rp = row_perm(beta, s, rows)
            assert (acc[np.ix_(rp, rp)] == acc).all()
        Kb = np.array(cert['kernels'][(X, beta)], dtype=object)
        if Kb.size and Kb.shape[1]:
            assert all(int(x) == 0 for x in acc.dot(Kb).reshape(-1)), ('direction does not annihilate kernel', X, beta)
    log('2a. Q0 blocks and all correction directions: stabiliser-symmetric, annihilate their kernels exactly')

    def pd_certify(Nint, den, rad, Kb):
        """Every symmetric M with |M - Nint/den| <= rad entrywise and M K = 0 is PSD.  Proof: congruence with a
        rational matrix C (rounded eigenvectors on a complement of K, entries in 2^-40 Z), H = C^T (Nint/den) C
        computed as an exact integer product, then strict diagonal dominance including the radius term."""
        m = len(Nint)
        if Kb is not None and len(Kb) and len(Kb[0]):
            Kf = np.array(Kb, dtype=float)
            u, s_, vt = np.linalg.svd(Kf.T)
            comp = vt[Kf.shape[1]:].T
        else:
            comp = np.eye(m)
        if comp.shape[1] == 0:
            return True
        Mf = np.array(Nint, dtype=float) / float(den)
        Rm = comp.T @ Mf @ comp
        w, v = np.linalg.eigh((Rm + Rm.T) / 2)
        if w[0] <= 0:
            return False
        Cm = comp @ v / np.sqrt(w)[None, :]
        S = 2 ** 40
        Ci = np.array([[int(round(float(x) * S)) for x in row] for row in Cm], dtype=object)   # C = Ci / S
        N = np.array(Nint, dtype=object)
        H = Ci.T.dot(N).dot(Ci)                                  # = S^2 den (C^T M C)
        k = H.shape[0]
        colabs = [sum(abs(int(x)) for x in Ci[:, j]) for j in range(k)]        # = S * sum |C_cj|
        scale = den * S * S
        for i in range(k):
            off = sum(abs(int(H[i, j])) for j in range(k) if j != i)
            # radius term: |C^T (M - mid) C|_ij <= rad colabs_i colabs_j / S^2 ; multiplied by scale = den S^2
            r_ = rad * den * colabs[i] * sum(colabs)
            if not Fraction(int(H[i, i]) - off) - r_ > 0:
                return False
        return True
    nq = 0
    for (X, beta), (num, den) in Q0.items():
        rad = Fraction(0)
        for jj, (X2, b2, acc, dden) in enumerate(D):
            if X2 == X and b2 == beta:
                rad += ub[jj] * Fraction(max(abs(int(x)) for x in acc.reshape(-1)), dden)
        if not pd_certify(num, den, rad, cert['kernels'][(X, beta)]):
            log(f'FAIL: Q_{X} block {beta}')
            return
        nq += 1
    log(f'2b. all {nq} sorted Q blocks positive semidefinite')

    # ---- 3a. exact kernel equations for Z via adjoints
    def is_prime(p):
        i = 2
        while i * i <= p:
            if p % i == 0:
                return False
            i += 1
        return p > 1
    primes, p_ = [], 2 ** 25 - 1
    while len(primes) < 14:
        if is_prime(p_):
            primes.append(p_)
        p_ -= 2
    rowsum = max(sum(abs(x) for x in row) for X in GI for row in GI[X])
    GTp = {X: [np.array([[GI[X][c][r] % p for c in range(NB)] for r in range(NB)], dtype=np.int64) for p in primes]
           for X in which}

    def modes(T, G, p):
        for ax in range(n):
            T = np.moveaxis(np.tensordot(G, T, axes=([1], [ax])) % p, 0, ax)
        return T

    def crt(res, ps):
        x = [0] * len(res[0])
        M = 1
        for r, p in zip(res, ps):
            inv = pow(M % p, -1, p)
            x = [xi + M * (((int(ri) - xi) % p) * inv % p) for xi, ri in zip(x, r)]
            M *= p
        return [xi - M if xi > M // 2 else xi for xi in x]
    blocks_of = {X: [beta for (X2, beta) in Q0 if X2 == X] for X in which}
    gidx = {}
    for (X, beta) in Q0:
        rows = cert['rows'][(X, beta)]
        full_rows = block_rows(beta)
        gidx[(X, beta)] = np.array([[coord(beta, full_rows[r], full_rows[c]) for c in rows] for r in rows])
    zblocks = [beta for (key, beta) in cert['rows'] if key == 'Z']
    neq = 0
    for beta in zblocks:
        Kb = cert['kernels'][('Z', beta)]
        if not Kb or not len(Kb[0]):
            continue
        rows = cert['rows'][('Z', beta)]
        full_rows = block_rows(beta)
        for col in range(len(Kb[0])):
            for i_ in range(len(rows)):
                F = {}
                for jr, rj in enumerate(rows):
                    if Kb[jr][col]:
                        F[coord(beta, full_rows[rows[i_]], full_rows[rj])] = Kb[jr][col]
                val = [Fraction(0)] * n
                for c, kv in F.items():
                    v_ = cvalue(c)
                    for t in range(n):
                        val[t] += kv * v_[t]
                bound = max(abs(x) for x in F.values()) * rowsum ** n * math.factorial(n) * 4
                np_, prod_ = 0, 1
                while prod_ < bound:
                    prod_ *= primes[np_]
                    np_ += 1
                for X in which:
                    res = []
                    for pi in range(np_):
                        p = primes[pi]
                        Fp = np.zeros((NB,) * n, dtype=np.int64)
                        for c, kv in F.items():
                            Fp.reshape(-1)[c] = kv % p
                        H = modes(Fp, GTp[X][pi], p)
                        Hs = np.zeros_like(H)
                        for s in perms:
                            Hs = (Hs + np.transpose(H, s)) % p
                        res.append(np.concatenate([Hs.reshape(-1)[gidx[(X, b)]].reshape(-1) for b in blocks_of[X]]))
                    Hq = crt(res, primes[:np_])
                    pos = 0
                    hb = {}
                    for b in blocks_of[X]:
                        sz = gidx[(X, b)].size
                        hb[b] = np.array(Hq[pos:pos + sz], dtype=object).reshape(gidx[(X, b)].shape)
                        pos += sz
                    for b in blocks_of[X]:
                        num, den = Q0[(X, b)]
                        tot = int((hb[b] * np.array(num, dtype=object)).sum())
                        val[0] -= Fraction(tot, DG ** n * den * len(stab(b)))
                    for jj, (X2, b2, acc, dden) in enumerate(D):
                        if X2 != X:
                            continue
                        tot = int((hb[b2] * acc).sum())
                        cJ = Fraction(tot, DG ** n * dden * len(stab(b2)))
                        if cJ:
                            for t in range(n):
                                val[t] -= cJ * delta[jj][t]
                if any(val):
                    log(f'FAIL: kernel equation in Z block {beta}: {[float(x) for x in val]}')
                    return
                neq += 1
    log(f'3a. all {neq} kernel equations Z K = 0 hold exactly')
    # ---- 3b. Z in floating point with a rigorous entrywise error bound, then positivity on a complement of K
    thf = 2 ** (1 / n)
    Zf = np.zeros((NB,) * n)
    Zerr = np.zeros((NB,) * n)
    for X in which:
        Gf = np.array(GI[X], dtype=float) / DG
        Ga = np.abs(Gf)
        Qf = np.zeros((NB,) * n)
        Qa = np.zeros((NB,) * n)
        Qr = np.zeros((NB,) * n)
        contrib = {}
        for b in blocks_of[X]:
            num, den = Q0[(X, b)]
            contrib[b] = [np.array(num, dtype=float) / den, np.zeros((len(num), len(num)))]
        for jj, (X2, b2, acc, dden) in enumerate(D):
            if X2 != X:
                continue
            dv = sum(float(c) * thf ** t for t, c in enumerate(delta[jj]))
            Df = np.array(acc, dtype=float) / dden
            contrib[b2][0] = contrib[b2][0] + dv * Df
            contrib[b2][1] = contrib[b2][1] + float(ub[jj]) * np.abs(Df) * 1e-6
        for b in blocks_of[X]:
            rows = cert['rows'][(X, b)]
            full_rows = block_rows(b)
            for s in perms:
                b2 = tuple(b[s[k]] for k in range(n))
                for ii, r in enumerate(rows):
                    rr = tuple(full_rows[r][s[k]] for k in range(n))
                    for kk, c in enumerate(rows):
                        cc = tuple(full_rows[c][s[k]] for k in range(n))
                        cd = coord(b2, rr, cc)
                        Qf.reshape(-1)[cd] = contrib[b][0][ii, kk]
                        Qa.reshape(-1)[cd] = abs(contrib[b][0][ii, kk])
                        Qr.reshape(-1)[cd] = contrib[b][1][ii, kk]
        T, Ta, Tr = Qf, Qa, Qr
        for ax in range(n):
            T = np.moveaxis(np.tensordot(Gf, T, axes=([1], [ax])), 0, ax)
            Ta = np.moveaxis(np.tensordot(Ga, Ta, axes=([1], [ax])), 0, ax)
            Tr = np.moveaxis(np.tensordot(Ga, Tr, axes=([1], [ax])), 0, ax)
        Zf -= T
        Zerr += Ta * 1e-11 + Tr * 1.001
    nz = 0
    for beta in zblocks:
        rows = cert['rows'][('Z', beta)]
        full_rows = block_rows(beta)
        oc = [[coord(beta, full_rows[r], full_rows[c]) for c in rows] for r in rows]
        SZ = 2 ** 60
        Nz, rad = [], Fraction(0)
        for row in oc:
            nrow = []
            for c in row:
                cv = sum(float(x) * thf ** t for t, x in enumerate(cvalue(c)))
                nrow.append(int(round((cv + Zf.reshape(-1)[c]) * SZ)))        # rounding error <= 2^-61
                rad = max(rad, Fraction(float(Zerr.reshape(-1)[c]) + 1e-12 * abs(cv) + 1e-300) + Fraction(1, 2 ** 60))
            Nz.append(nrow)
        if not pd_certify(Nz, SZ, rad, cert['kernels'][('Z', beta)]):
            log(f'FAIL: Z block {beta}')
            return
        nz += 1
    log(f'3b. all {nz} sorted Z blocks positive semidefinite (kernel exact, complement strictly positive)')
    log(f'VERIFIED: P_a^(x){n} is positive at a = (1 + 2^({n - 1}/{n}))/4')


if __name__ == '__main__':
    main(int(sys.argv[1]))
