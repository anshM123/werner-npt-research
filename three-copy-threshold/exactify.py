"""Turn a numerical face certificate at a = a_n into an exact one, and verify it.

Certificate (level (2,2), cones Gamma_A and Gamma_B), in rational block coordinates (exact4):
    Zhat = Chat - sum_X M_Z GammaHat_X^{(x)n}(Qhat_X),   Qhat_X >= 0,  Zhat >= 0.
For real unit x, y and psi = x (x) x (x) y (x) y this gives f(x, y) = <psi|Z|psi> + sum_X <psi|Q_X|psi> >= 0.

Field: K = Q(theta), theta^n = 2, a_n = (1 + theta^(n-1)) / 4.  Elements are length-n lists of Fractions.

Steps
 1. numerical Q_X (orthonormal coords) -> rational coords on sorted blocks, inside the face
    Qhat = R S R^T (R an integer basis of the complement of the exact GHZ kernel), S rounded to 2^-k;
 2. Qhat_0 expanded S_n-symmetrically;  Zhat_0 computed exactly (modular Kronecker products + CRT);
 3. kernel equations Zhat K = 0 on sorted Z blocks: exact correction Delta = sum_J delta_J D_J with D_J in the
    face, delta solving E[I, J] delta = r[I] exactly; all equations re-checked exactly;
 4. positivity: R^T Qhat R and R_Z^T Zhat R_Z are >= 0, by an exact Cholesky-residual test, with the (tiny)
    correction bounded rigorously.

usage: python exactify.py n state.npz [k_bits]
"""
import sys
import time
import math
import pickle
import itertools
from fractions import Fraction
import numpy as np
import sympy as sp
import algebra4 as A4
import exact4 as E4

T0 = time.time()
NB = A4.NB


def log(*x):
    print(*x, f'[{time.time() - T0:.0f}s]', flush=True)


# ------------------------------------------------------------------ field Q(theta), theta^n = 2
class Field:
    def __init__(self, n):
        self.n = n
        # rigorous rational enclosure of theta = 2^(1/n)
        lo, hi = Fraction(1), Fraction(2)
        for _ in range(200):
            mid = (lo + hi) / 2
            if mid ** n < 2:
                lo = mid
            else:
                hi = mid
        self.lo, self.hi = lo, hi
        self.approx = float(lo)

    def mul(self, x, y):
        n = self.n
        out = [Fraction(0)] * n
        for i, xi in enumerate(x):
            if xi == 0:
                continue
            for j, yj in enumerate(y):
                if yj == 0:
                    continue
                d = i + j
                if d >= n:
                    out[d - n] += 2 * xi * yj
                else:
                    out[d] += xi * yj
        return out

    def to_float(self, x):
        return sum(float(c) * self.approx ** i for i, c in enumerate(x))

    def abs_upper(self, x):
        """rigorous rational upper bound for |x|"""
        lo = hi = Fraction(0)
        for i, c in enumerate(x):
            if c == 0:
                continue
            p_lo, p_hi = self.lo ** i, self.hi ** i
            a, b = c * p_lo, c * p_hi
            lo += min(a, b)
            hi += max(a, b)
        return max(abs(lo), abs(hi))

    def is_positive(self, x):
        lo = Fraction(0)
        for i, c in enumerate(x):
            lo += min(c * self.lo ** i, c * self.hi ** i)
        return lo > 0


# ------------------------------------------------------------------ modular helpers
PRIMES = []
_p = 2 ** 25
while len(PRIMES) < 40:
    _p = sp.prevprime(_p)
    PRIMES.append(int(_p))


def crt_signed(residues, primes):
    """residues: list of int arrays (same shape); returns object array of signed integers"""
    M = 1
    x = np.zeros(residues[0].shape, dtype=object)
    for r, p in zip(residues, primes):
        r = r.astype(object)
        # x' = x + M * ((r - x) * M^{-1} mod p)
        inv = pow(M % p, -1, p)
        t = ((r - x) % p) * inv % p
        x = x + M * t
        M *= p
    half = M // 2
    return np.where(x > half, x - M, x)


def modes_mod(T, G, p, n):
    for ax in range(n):
        T = np.moveaxis(np.tensordot(G, T, axes=([1], [ax])) % p, 0, ax)
    return T


# ------------------------------------------------------------------ main
def main(n, state_path, kbits=40, which=('A', 'B')):
    import face22 as F2
    K = Field(n)
    a_float = (1 + 2 ** ((n - 1) / n)) / 4
    log(f'n = {n}, a_n = {a_float!r}, cones {which}')
    # exact per-copy data
    GH = {X: E4.ghat(F2.AD.GAMMAS[X]).to_Matrix() for X in which}
    DEN_G = 88200
    GI = {}
    for X in which:
        M = np.array([[int(x * DEN_G) for x in GH[X].row(i)] for i in range(NB)], dtype=object)
        assert all((x * DEN_G).q == 1 for x in GH[X])
        GI[X] = M
    one_c, fo_c = E4.choi_parts()
    one_c = [Fraction(int(x.numerator), int(x.denominator)) for x in one_c.to_Matrix()]
    fo_c = [Fraction(int(x.numerator), int(x.denominator)) for x in fo_c.to_Matrix()]
    # per-copy Choi coordinates in the field: c1 = a one - fo,  a = (1 + theta^(n-1))/4
    c1 = []
    for o, f in zip(one_c, fo_c):
        v = [Fraction(0)] * n
        v[0] = o / 4 - f
        v[n - 1] += o / 4
        c1.append(v)
    # exact rational coordinate data
    MCH = {j: E4.MCHG[j] for j in E4.BR}
    sgA = {j: E4.SGNA_R[j] for j in E4.BR}
    sgB = {j: E4.SGNB_R[j] for j in E4.BR}
    kern = pickle.load(open(f'kernel_exact_n{n}.pkl', 'rb'))

    def block_rows(beta):
        return list(itertools.product(*[range(A4.MULT[j]) for j in beta]))

    def coord(beta, rr, cc):
        f = 0
        for s in range(n):
            f = f * NB + E4.CIDX[(beta[s], rr[s], cc[s])]
        return f

    def mask_rows(beta, key):
        rows = block_rows(beta)
        sa = np.array([np.prod([sgA[beta[k]][r[k]] for k in range(n)]) for r in rows])
        sb = np.array([np.prod([sgB[beta[k]][r[k]] for k in range(n)]) for r in rows])
        ok = np.ones(len(rows), dtype=bool)
        if key in ('Z', 'B'):
            ok &= sa == 1
        if key in ('Z', 'A'):
            ok &= sb == 1
        return np.where(ok)[0]

    sorted_blocks = [b for b in itertools.combinations_with_replacement(A4.SPINS, n)]
    sorted_blocks = [tuple(int(j) for j in b) for b in sorted_blocks]
    perms = list(itertools.permutations(range(n)))

    # ---------------- numerical certificate
    xp = np
    tw = np.load(f'twirl_ghz_n{n}.npy')
    P = F2.FaceProb(n, a_float, which, xp, tw)
    st = np.load(state_path)
    lam = float(st['vt']) / np.sqrt(P.inner(P.Pperp['Z'] + sum(P.Kt(X, P.Pperp[X]) for X in which),
                                             P.Pperp['Z'] + sum(P.Kt(X, P.Pperp[X]) for X in which)))
    Qnum = {X: st[f'vQ_{X}'] + lam * P.Pperp[X] for X in which}
    log(f'numerical margin lambda = {lam:.4e}')

    # ---------------- complement bases and rounding, per cone and sorted block
    def int_nullspace(A):
        """integer basis of {v : A v = 0} for an integer matrix A (k x m); returns m x (m - rank) array"""
        Ms = sp.Matrix(A.tolist())
        ns = Ms.nullspace()
        cols = []
        for v in ns:
            den = sp.ilcm(*[sp.fraction(x)[1] for x in v])
            w = [int(x * den) for x in v]
            g = 0
            for x in w:
                g = math.gcd(g, x)
            cols.append([x // g for x in w])
        return np.array(cols, dtype=object).T if cols else np.zeros((A.shape[1], 0), dtype=object)

    def kron_list(mats):
        out = np.array([[1.0]])
        for M in mats:
            out = np.kron(out, M)
        return out

    RB = 2 ** 30
    info = {}
    # (key, beta) -> rows (mask rows), K (integer kernel on rows), R = R_int / Rden (exact basis of the complement
    # {v : K^T v = 0}, close to M^T W), V = V_int / RB (close to M^{-1} W; used only for the positivity test)
    for key in ['Z'] + list(which):
        for beta in sorted_blocks:
            rows = mask_rows(beta, key)
            if len(rows) == 0:
                continue
            full_rows = block_rows(beta)
            b = len(full_rows)
            idxb = np.array([[coord(beta, full_rows[r], full_rows[c]) for c in range(b)] for r in range(b)])
            # orthonormal-coordinate mask rows (algebra4 sign order) -- the twirl lives in those coordinates
            sa_o = np.array([np.prod([A4.SGN_A[beta[k]][r[k]] for k in range(n)]) for r in full_rows])
            sb_o = np.array([np.prod([A4.SGN_B[beta[k]][r[k]] for k in range(n)]) for r in full_rows])
            ok_o = np.ones(b, dtype=bool)
            if key in ('Z', 'B'):
                ok_o &= sa_o == 1
            if key in ('Z', 'A'):
                ok_o &= sb_o == 1
            rows_o = np.where(ok_o)[0]
            assert len(rows_o) == len(rows)
            T = tw.reshape(-1)[idxb][np.ix_(rows_o, rows_o)]
            w_, v_ = np.linalg.eigh((T + T.T) / 2)
            ker = w_ > 1e-10 * max(1.0, w_.max())
            Wfull = np.zeros((b, int((~ker).sum())))
            Wfull[rows_o] = v_[:, ~ker]
            Mb = kron_list([MCH[j] for j in beta])
            MtW = (Mb.T @ Wfull)[rows]
            MiW = np.linalg.solve(Mb, Wfull)[rows]
            assert np.allclose((Mb.T @ Wfull)[np.setdiff1d(np.arange(b), rows)], 0, atol=1e-9)
            kb = kern.get(beta)
            Kr = (np.array(kb, dtype=object).T[rows] if kb is not None
                  else np.zeros((len(rows), 0), dtype=object))
            assert Kr.shape[1] == int(ker.sum()), (key, beta)
            Tint = np.vectorize(lambda x: int(round(x * RB)), otypes=[object])(MtW)
            if Kr.shape[1]:
                G = sp.Matrix((Kr.T.dot(Kr)).tolist())
                det = int(G.det())
                adj = np.array(G.adjugate().tolist(), dtype=object)
                Rint = det * Tint - Kr.dot(adj).dot(Kr.T).dot(Tint)
                Rden = det * RB
            else:
                Rint, Rden = Tint, RB
            Vint = np.vectorize(lambda x: int(round(x * RB)), otypes=[object])(MiW)
            assert np.linalg.svd(np.hstack([Kr.astype(float), Vint.astype(float) / RB]), compute_uv=False)[-1] > 1e-6
            info[(key, beta)] = dict(rows=rows, R=Rint, Rden=Rden, K=Kr, V=Vint, Vden=RB)
    log('well-scaled complement bases built')

    def stab(beta):
        return [s for s in perms if tuple(beta[i] for i in s) == tuple(beta)]

    def row_perm(beta, s):
        """permutation of block rows induced by permuting copies with s (beta fixed by s)"""
        rows = block_rows(beta)
        idx = {r: i for i, r in enumerate(rows)}
        return np.array([idx[tuple(r[s[i]] for i in range(n))] for r in rows])

    SCALE = 2 ** kbits
    S0 = {}              # (X, beta) -> integer matrix S (scaled by SCALE)
    Qhat0 = {}           # (X, beta) -> exact rational block (Fraction object array) on mask rows, stab-symmetrised
    for X in which:
        for beta in sorted_blocks:
            if (X, beta) not in info:
                continue
            d = info[(X, beta)]
            rows, R, Rden = d['rows'], d['R'], d['Rden']
            full_rows = block_rows(beta)
            b = len(full_rows)
            idx = np.array([[coord(beta, full_rows[r], full_rows[c]) for c in range(b)] for r in range(b)])
            Qb = Qnum[X].reshape(-1)[idx]
            Mb = kron_list([MCH[j] for j in beta])
            Qh = (Mb.T @ Qb @ Mb)[np.ix_(rows, rows)]
            Rf = R.astype(float) / Rden
            Rp = np.linalg.pinv(Rf)
            Snum = Rp @ Qh @ Rp.T
            Snum = (Snum + Snum.T) / 2
            Si = np.empty(Snum.shape, dtype=object)                 # Python ints: no overflow
            for a_ in range(Snum.shape[0]):
                for b_ in range(Snum.shape[1]):
                    Si[a_, b_] = int(round(float(Snum[a_, b_]) * SCALE))
            S0[(X, beta)] = Si
            Qi = R.dot(Si).dot(R.T)                  # integer, = SCALE * Rden^2 * Qhat
            # stabiliser symmetrisation (exact): average over copy permutations fixing beta
            sts = stab(beta)
            acc = np.zeros_like(Qi)
            for s in sts:
                rp = row_perm(beta, s)
                full = np.zeros((b, b), dtype=object)
                full[np.ix_(rows, rows)] = Qi
                full = full[np.ix_(rp, rp)]
                acc = acc + full[np.ix_(rows, rows)]
            Qhat0[(X, beta)] = (acc, SCALE * Rden * Rden * len(sts))      # numerator, denominator
    log('rounded face certificate built')

    # ---------------- expand to full integer tensors with common denominator
    DENQ = 1                                # common denominator for all blocks
    for (num_, den_) in Qhat0.values():
        DENQ = DENQ * den_ // math.gcd(DENQ, den_)
    QI = {}
    for X in which:
        T = np.zeros((NB,) * n, dtype=object)
        for beta in sorted_blocks:
            if (X, beta) not in Qhat0:
                continue
            num, den = Qhat0[(X, beta)]
            assert DENQ % den == 0
            num = num * (DENQ // den)
            rows = info[(X, beta)]['rows']
            full_rows = block_rows(beta)
            for s in set(perms):
                beta2 = tuple(beta[s[i]] for i in range(n))
                # coordinate (c_1..c_n) of block beta placed at permuted block: T'[c_{s(1)} ...]
                for ii, r in enumerate(rows):
                    for jj, c in enumerate(rows):
                        rr, cc = full_rows[r], full_rows[c]
                        rr2 = tuple(rr[s[i]] for i in range(n))
                        cc2 = tuple(cc[s[i]] for i in range(n))
                        T.reshape(-1)[coord(beta2, rr2, cc2)] = num[ii, jj]
        QI[X] = T
    log('full integer tensors assembled')

    # ---------------- exact Gamma images modulo primes
    bound_Q = max(max(abs(int(x)) for x in QI[X].reshape(-1)) for X in which)
    rowsum = max(max(sum(abs(int(x)) for x in GI[X][i]) for i in range(NB)) for X in which)
    bound = bound_Q * rowsum ** n * len(which) * 2
    nprimes = 1
    prod = PRIMES[0]
    while prod < 4 * bound:
        prod *= PRIMES[nprimes]
        nprimes += 1
    primes = PRIMES[:nprimes]
    log(f'bound {bound:.3e}, using {nprimes} primes')
    GT = {}               # sum_X Gamma images, integer numerator over DEN_G^n * DENQ
    res_by_p = []
    for p in primes:
        acc = np.zeros((NB,) * n, dtype=np.int64)
        for X in which:
            Gp = np.array([[int(x) % p for x in row] for row in GI[X]], dtype=np.int64)
            Qp = np.vectorize(lambda v: int(v) % p, otypes=[np.int64])(QI[X])
            acc = (acc + modes_mod(Qp, Gp, p, n)) % p
        res_by_p.append(acc)
    log('modular Gamma images done')

    # ---------------- Zhat_0 on sorted Z blocks, exactly (field elements)
    DENT = DEN_G ** n * DENQ
    zinfo = {}
    for beta in sorted_blocks:
        if ('Z', beta) not in info:
            continue
        rows = info[('Z', beta)]['rows']
        full_rows = block_rows(beta)
        cidx = np.array([[coord(beta, full_rows[r], full_rows[c]) for c in rows] for r in rows])
        gam = crt_signed([rp.reshape(-1)[cidx] for rp in res_by_p], primes)
        Zb = np.empty(cidx.shape, dtype=object)
        for i in range(cidx.shape[0]):
            for j in range(cidx.shape[1]):
                cc = np.unravel_index(cidx[i, j], (NB,) * n)
                v = c1[cc[0]]
                for s in range(1, n):
                    v = K.mul(v, c1[cc[s]])
                v = list(v)
                v[0] = v[0] - Fraction(int(gam[i, j]), DENT)
                Zb[i, j] = v
        zinfo[beta] = Zb
    log('exact Zhat_0 on sorted Z blocks')

    # ---------------- kernel equations
    eqs = []      # (beta, row index, kernel column)
    rvec = []     # residual (field element) = (Zhat_0 K)[row, col]
    for beta, Zb in zinfo.items():
        Kr = info[('Z', beta)]['K']
        for col in range(Kr.shape[1]):
            for i in range(Zb.shape[0]):
                v = [Fraction(0)] * n
                for j in range(Zb.shape[1]):
                    kj = Kr[j, col]
                    if kj:
                        for t in range(n):
                            v[t] += Zb[i, j][t] * int(kj)
                eqs.append((beta, i, col))
                rvec.append(v)
    nres = max(float(np.max([abs(K.to_float(v)) for v in rvec]) if rvec else 0.0), 0.0)
    log(f'{len(eqs)} kernel equations, max |residual| = {nres:.3e}')

    # ---------------- equation matrix via the adjoint: E[e, J] = d/d delta_J of (Zhat K)_e
    # changing Qhat_X by D (S_n-symmetric, in the face) changes Zhat by -Gamma_X(D);
    # direction J = (X, beta_J, i, j): D = (1/|Stab|) sum_{s in S_n} s( R (E_ij + E_ji) R^T placed at beta_J ).
    dirs = []
    for X in which:
        for beta in sorted_blocks:
            if (X, beta) not in info:
                continue
            m_ = info[(X, beta)]['R'].shape[1]
            for i in range(m_):
                for j in range(i, m_):
                    dirs.append((X, beta, i, j))
    log(f'{len(dirs)} candidate directions')
    # float adjoint images: for each equation e, H_e^X = Gamma_X^T (F_e), symmetrised over S_n
    Gf = {X: np.array(GI[X], dtype=float) / DEN_G for X in which}
    Ef = np.zeros((len(eqs), len(dirs)))
    dir_index = {}
    for jj, (X, beta, i, j) in enumerate(dirs):
        dir_index.setdefault((X, beta), []).append((jj, i, j))

    def F_of(e):
        beta, i, col = eqs[e]
        rows = info[('Z', beta)]['rows']
        full_rows = block_rows(beta)
        F = np.zeros((NB,) * n)
        Kr = info[('Z', beta)]['K']
        for jcol, rj in enumerate(rows):
            kv = Kr[jcol, col]
            if kv:
                F.reshape(-1)[coord(beta, full_rows[rows[i]], full_rows[rj])] = float(kv)
        return F

    pre = {}
    for X in which:
        for beta in sorted_blocks:
            if (X, beta) not in info or (X, beta) not in dir_index:
                continue
            rows = info[(X, beta)]['rows']
            full_rows = block_rows(beta)
            idx = np.array([[coord(beta, full_rows[r], full_rows[c]) for c in rows] for r in rows])
            lst = dir_index[(X, beta)]
            cols = np.array([t[0] for t in lst])
            ii_ = np.array([t[1] for t in lst])
            jj_ = np.array([t[2] for t in lst])
            pre[(X, beta)] = (idx, info[(X, beta)]['R'].astype(float) / info[(X, beta)]['Rden'], len(stab(beta)),
                              cols, ii_, jj_)
    for e in range(len(eqs)):
        F = F_of(e)
        for X in which:
            H = F
            for ax in range(n):
                H = np.moveaxis(np.tensordot(Gf[X].T, H, axes=([1], [ax])), 0, ax)
            Hs = sum(np.transpose(H, s) for s in perms)
            Hf = Hs.reshape(-1)
            for (XX, beta), (idx, R, ns, cols, ii_, jj_) in pre.items():
                if XX != X:
                    continue
                RH = R.T @ Hf[idx] @ R / ns
                vals = np.where(ii_ != jj_, RH[ii_, jj_] + RH[jj_, ii_], RH[ii_, jj_])
                Ef[e, cols] = -vals
    log('float equation matrix built', Ef.shape)
    # choose independent rows I and well-conditioned columns J
    import scipy.linalg as sl
    q, rr, piv = sl.qr(Ef, pivoting=True, mode='economic')
    diag = np.abs(np.diag(rr))
    rank = int((diag > 1e-9 * diag[0]).sum())
    J = sorted(piv[:rank])
    q2, rr2, piv2 = sl.qr(Ef[:, J].T, pivoting=True, mode='economic')
    I = sorted(piv2[:rank])
    log(f'equation rank {rank}; cond(E[I,J]) = {np.linalg.cond(Ef[np.ix_(I, J)]):.3e}')
    return dict(K=K, eqs=eqs, rvec=rvec, Ef=Ef, I=I, J=J, dirs=dirs, info=info, QI=QI, DENQ=DENQ, zinfo=zinfo, SCALE=SCALE,
                GI=GI, primes=primes, lam=lam, which=which, n=n, S0=S0, sorted_blocks=sorted_blocks)


# ------------------------------------------------------------------ stage 2: exact solve and verification
def bareiss_solve(A, B):
    """exact solve A X = B for square integer A (list of lists) and integer B (list of rows of length m).
    returns (X_num, det) with X = X_num / det (Python ints)."""
    n_ = len(A)
    m = len(B[0])
    M = [list(A[i]) + list(B[i]) for i in range(n_)]
    prev = 1
    for k in range(n_):
        piv = None
        for i in range(k, n_):
            if M[i][k] != 0:
                piv = i
                break
        if piv is None:
            raise ValueError('singular')
        if piv != k:
            M[k], M[piv] = M[piv], M[k]
        akk = M[k][k]
        rowk = M[k]
        for i in range(k + 1, n_):
            aik = M[i][k]
            rowi = M[i]
            for j in range(k + 1, n_ + m):
                rowi[j] = (rowi[j] * akk - aik * rowk[j]) // prev
            rowi[k] = 0
        prev = akk
    det = M[n_ - 1][n_ - 1]
    # back substitution with fractions
    X = [[Fraction(0)] * m for _ in range(n_)]
    for col in range(m):
        for i in range(n_ - 1, -1, -1):
            s_ = Fraction(M[i][n_ + col])
            for j in range(i + 1, n_):
                if M[i][j]:
                    s_ -= M[i][j] * X[j][col]
            X[i][col] = s_ / M[i][i]
    return X


def float_cholesky_certify(A_exact, eps_frac):
    """A_exact: square object array of Fractions (symmetric). Proves A >= eps/2 * I for eps = eps_frac * lambda_min
    (float estimate), via an exact Cholesky residual.  Returns the proven lower bound (Fraction) or None."""
    Af = np.array([[float(x) for x in row] for row in A_exact])
    lmin = np.linalg.eigvalsh((Af + Af.T) / 2)[0]
    if lmin <= 0:
        return None
    eps = Fraction(float(lmin * eps_frac))
    L = np.linalg.cholesky(Af - float(eps) * np.eye(len(Af)))
    Lq = [[Fraction(float(x)) for x in row] for row in L]
    nrm2 = Fraction(0)
    m = len(Af)
    for i in range(m):
        for j in range(i + 1):
            s_ = Fraction(0)
            for k in range(j + 1):
                if Lq[i][k] and Lq[j][k]:
                    s_ += Lq[i][k] * Lq[j][k]
            r = A_exact[i][j] - (eps if i == j else 0) - s_
            nrm2 += r * r * (1 if i == j else 2)
    # A = L L^T + eps I + R,  ||R||_2 <= ||R||_F
    if nrm2 < (eps / 2) ** 2:
        return eps / 2
    return None


def stage2(d):
    K, n, which = d['K'], d['n'], d['which']
    eqs, rvec, Ef, I, J, dirs, info = d['eqs'], d['rvec'], d['Ef'], d['I'], d['J'], d['dirs'], d['info']
    GI, primes = d['GI'], d['primes']
    DEN_G = 88200
    perms = list(itertools.permutations(range(n)))

    def block_rows(beta):
        return list(itertools.product(*[range(A4.MULT[j]) for j in beta]))

    def coord(beta, rr, cc):
        f = 0
        for s in range(n):
            f = f * NB + E4.CIDX[(beta[s], rr[s], cc[s])]
        return f

    def stab(beta):
        return [s for s in perms if tuple(beta[i] for i in s) == tuple(beta)]

    # ---- exact E[:, J] via modular adjoint images
    Jdirs = [dirs[j] for j in J]
    jblocks = sorted(set((X, beta) for (X, beta, i, j) in Jdirs))
    # integer F_e and bound
    rowsum = max(max(sum(abs(int(x)) for x in GI[X][i]) for i in range(NB)) for X in which)
    E_exact = [[None] * len(J) for _ in range(len(eqs))]
    GT = {X: [np.array([[int(GI[X][c][r]) % p for c in range(NB)] for r in range(NB)], dtype=np.int64)
              for p in primes] for X in which}          # transposes mod p
    gathers = {}
    for (X, beta) in jblocks:
        rows = info[(X, beta)]['rows']
        full_rows = block_rows(beta)
        gathers[(X, beta)] = np.array([[coord(beta, full_rows[r], full_rows[c]) for c in rows] for r in rows])
    import os
    resume = os.environ.get('RESUME_PRESOLVE') and os.path.exists(f'stage2_pre_solve_n{n}.pkl')
    if resume:
        saved = pickle.load(open(f'stage2_pre_solve_n{n}.pkl', 'rb'))
        assert list(saved['I']) == list(I) and list(saved['J']) == list(J), 'saved pivots differ'
        assert all(saved['rvec'][e] == rvec[e] for e in range(len(eqs))), 'saved residuals differ'
        E_exact = saved['E_exact']
        log('resumed exact E from stage2_pre_solve')
    for e in (range(0) if resume else range(len(eqs))):
        beta_e, i_e, col = eqs[e]
        rows = info[('Z', beta_e)]['rows']
        full_rows = block_rows(beta_e)
        Kr = info[('Z', beta_e)]['K']
        Fi = np.zeros((NB,) * n, dtype=object)
        for jcol, rj in enumerate(rows):
            kv = int(Kr[jcol, col])
            if kv:
                Fi.reshape(-1)[coord(beta_e, full_rows[rows[i_e]], full_rows[rj])] = kv
        fmax = max(abs(int(x)) for x in Fi.reshape(-1))
        bnd = fmax * rowsum ** n * math.factorial(n) * 4
        np_ = 1
        prod_ = primes[0]
        while prod_ < bnd and np_ < len(primes):
            prod_ *= primes[np_]
            np_ += 1
        assert prod_ >= bnd, 'need more primes'
        for X in which:
            res = []
            for pi, p in enumerate(primes[:np_]):
                Fp = np.vectorize(lambda v: int(v) % p, otypes=[np.int64])(Fi)
                H = modes_mod(Fp, GT[X][pi], p, n)
                Hs = np.zeros_like(H)
                for s in perms:
                    Hs = (Hs + np.transpose(H, s)) % p
                res.append(Hs)
            for (XX, beta) in jblocks:
                if XX != X:
                    continue
                g = gathers[(X, beta)]
                Hb = crt_signed([r_.reshape(-1)[g] for r_ in res], primes[:np_])    # integer, over DEN_G^n
                R = info[(X, beta)]['R']
                RH = R.T.dot(Hb).dot(R)
                ns = len(stab(beta))
                for jj, (X2, b2, i, j) in enumerate(Jdirs):
                    if X2 != X or b2 != beta:
                        continue
                    val = (RH[i, j] + RH[j, i]) if i != j else RH[i, i]
                    E_exact[e][jj] = Fraction(-int(val), DEN_G ** n * ns * info[(X, beta)]['Rden'] ** 2)
        if e % 50 == 0:
            log(f'  exact E row {e}/{len(eqs)}')
    Echeck = np.array([[float(x) for x in row] for row in E_exact])
    log(f'exact E vs float E: max diff {np.abs(Echeck - Ef[:, J]).max():.2e}')
    # ---- solve E[I, J] delta = -r[I] over Q(theta), with per-column and per-row integer scaling
    try:
        with open(f'stage2_pre_solve_n{n}.pkl', 'wb') as f_:
            pickle.dump(dict(E_exact=E_exact, I=I, J=J, rvec=rvec), f_)
    except Exception as ex_:
        log('could not save pre-solve data', ex_)
    colscale = []
    for j in range(len(J)):
        Lc = 1
        for i in range(len(eqs)):
            x = E_exact[i][j]
            if x:
                Lc = Lc * x.denominator // math.gcd(Lc, x.denominator)
        colscale.append(Lc)
    A = []
    B = []
    for i in I:
        row = [E_exact[i][j] * colscale[j] for j in range(len(J))]        # integers (column denominators cleared)
        assert all(x.denominator == 1 for x in row)
        g = 0
        for x in row:
            g = math.gcd(g, int(x))
        rhs = [-rvec[i][t] for t in range(n)]
        Lr = 1
        for x in rhs:
            Lr = Lr * x.denominator // math.gcd(Lr, x.denominator)
        # row i: sum_j row_j y_j = rhs,  y_j = delta_j / colscale_j ; scale the row by Lr (integers on both sides)
        A.append([int(x) * Lr for x in row])
        B.append([int(x * Lr) for x in rhs])
    log(f'solving exact {len(I)}x{len(J)} system (max entry digits {max(len(str(abs(x))) for r_ in A for x in r_)})')
    import modsolve
    if os.environ.get('RESUME_DELTA') and os.path.exists(f'delta_n{n}.pkl'):
        cached = pickle.load(open(f'delta_n{n}.pkl', 'rb'))
        assert list(cached['I']) == list(I) and list(cached['J']) == list(J)
        Y_ = [[cached['delta'][j][t] / colscale[j] for t in range(n)] for j in range(len(J))]
        log('resumed delta from cache')
    else:
        Y_ = modsolve.exact_solve(A, B, log=log)
    delta = [[Y_[j][t] * colscale[j] for t in range(n)] for j in range(len(J))]     # field elements
    with open(f'delta_n{n}.pkl', 'wb') as f_:
        pickle.dump(dict(delta=delta, I=I, J=J), f_)
    log('exact solve done; max |delta| ~ %.3e' % max(abs(K.to_float(v)) for v in delta))
    # ---- verify every kernel equation exactly
    bad = 0
    for e in range(len(eqs)):
        v = list(rvec[e])
        for jj in range(len(J)):
            if E_exact[e][jj]:
                for t in range(n):
                    v[t] += E_exact[e][jj] * delta[jj][t]
        if any(x != 0 for x in v):
            bad += 1
    log(f'kernel equations violated after correction: {bad} of {len(eqs)}')
    return dict(delta=delta, Jdirs=Jdirs, bad=bad, E_exact=E_exact)


def stage3(d, d2):
    """rigorous positivity of every sorted block of Q_X (final) and of Z (final) on the complement of the kernel.

    The corrections delta_J have huge exact denominators, so they enter only through rigorous upper bounds
    ub_J >= |delta_J| (exact comparison in Q(theta)); everything else is exact rational arithmetic."""
    K, n, which, info = d['K'], d['n'], d['which'], d['info']
    perms = list(itertools.permutations(range(n)))
    delta, Jdirs = d2['delta'], d2['Jdirs']
    DEN_G = 88200
    theta_t = Fraction(round(K.approx * 2 ** 60), 2 ** 60)
    theta_err = max(abs(K.lo - theta_t), abs(K.hi - theta_t))
    SAFE = 1.0 + 1e-6

    def block_rows(beta):
        return list(itertools.product(*[range(A4.MULT[j]) for j in beta]))

    def coord(beta, rr, cc):
        f = 0
        for s in range(n):
            f = f * NB + E4.CIDX[(beta[s], rr[s], cc[s])]
        return f

    def stab(beta):
        return [s for s in perms if tuple(beta[i] for i in s) == tuple(beta)]

    def row_perm(beta, s):
        rows = block_rows(beta)
        idx = {r: i for i, r in enumerate(rows)}
        return np.array([idx[tuple(r[s[i]] for i in range(n))] for r in rows])

    # ---- rigorous bounds on |delta_J| (small denominators)
    ub = []
    for v in delta:
        u = K.abs_upper(v)
        ub.append(Fraction(math.ceil(u * 2 ** 80), 2 ** 80))
    log(f'delta bounds: max {float(max(ub)):.3e}')
    # ---- direction matrices D_J on their block (float, entries are small exact rationals)
    Dmat = {}
    for jj, (X, beta, i, j) in enumerate(Jdirs):
        R = info[(X, beta)]['R']
        Rden = info[(X, beta)]['Rden']
        rows = info[(X, beta)]['rows']
        full_rows = block_rows(beta)
        m_ = R.shape[1]
        Eij = np.zeros((m_, m_), dtype=object)
        Eij[i, j] += 1
        if i != j:
            Eij[j, i] += 1
        B = R.dot(Eij).dot(R.T)
        acc = np.zeros(B.shape, dtype=object)
        sts = stab(beta)
        for s in sts:
            rp = row_perm(beta, s)
            full = np.zeros((len(full_rows), len(full_rows)), dtype=object)
            full[np.ix_(rows, rows)] = B
            acc = acc + full[np.ix_(rp, rp)][np.ix_(rows, rows)]
        Dmat[jj] = np.array(acc, dtype=float) / (len(sts) * float(Rden) ** 2)
    # ---- exact structural checks: kernels stabiliser-invariant, R^T K = 0
    for (key, beta), dd in info.items():
        Kb = dd['K']
        if Kb.shape[1] == 0:
            continue
        RtK = dd['R'].T.dot(Kb)
        if any(int(x) != 0 for x in RtK.reshape(-1)):
            log(f'FAILED: complement basis of {key} block {beta} not orthogonal to the kernel')
            return False
        rows = dd['rows']
        full_rows = block_rows(beta)
        Km = sp.Matrix(Kb.tolist())
        for s_ in stab(beta):
            rp = row_perm(beta, s_)
            full = np.zeros((len(full_rows), Kb.shape[1]), dtype=object)
            full[rows] = Kb
            Kp = sp.Matrix(full[rp][rows].tolist())
            if sp.Matrix.hstack(Km, Kp).rank() != Km.rank():
                log(f'FAILED: kernel of {key} block {beta} not stabiliser invariant')
                return False
    log('kernels stabiliser-invariant and R^T K = 0 exactly (so every correction direction annihilates the kernel)')
    # ---- Q cones
    worst, nblk, ratio_q = None, 0, 0.0
    for X in which:
        for beta in d['sorted_blocks']:
            if (X, beta) not in info:
                continue
            dd = info[(X, beta)]
            R, Vt, Vden = dd['R'], dd['V'], dd['Vden']
            if Vt.shape[1] == 0:
                continue
            rows = dd['rows']
            full_rows = block_rows(beta)
            Si = d['S0'][(X, beta)]
            Qi = R.dot(Si).dot(R.T)
            acc = np.zeros_like(Qi)
            sts = stab(beta)
            for s in sts:
                rp = row_perm(beta, s)
                full = np.zeros((len(full_rows), len(full_rows)), dtype=object)
                full[np.ix_(rows, rows)] = Qi
                acc = acc + full[np.ix_(rp, rp)][np.ix_(rows, rows)]
            den = d['SCALE'] * dd['Rden'] ** 2 * len(sts)
            Kb = dd['K']
            if Kb.shape[1] and any(int(x) != 0 for x in acc.dot(Kb).reshape(-1)):
                log(f'FAILED: Qhat_0 of {X} block {beta} does not annihilate the kernel')
                return False
            A0 = Vt.T.dot(acc).dot(Vt)
            A0 = np.array([[Fraction(int(x), den * Vden * Vden) for x in row] for row in A0], dtype=object)
            mu = float_cholesky_certify(A0, 0.5)
            if mu is None:
                log(f'FAILED: Q_{X} block {beta} not certified positive')
                return False
            Vf = Vt.astype(float) / Vden
            pert = 0.0
            for jj, (X2, b2, i, j) in enumerate(Jdirs):
                if X2 == X and b2 == beta:
                    pert += float(ub[jj]) * np.linalg.norm(Vf.T @ Dmat[jj] @ Vf) * SAFE
            if not pert * SAFE < float(mu):
                log(f'FAILED: Q_{X} block {beta}: perturbation {pert:.3e} vs margin {float(mu):.3e}')
                return False
            ratio_q = max(ratio_q, pert / float(mu))
            nblk += 1
            worst = mu if worst is None else min(worst, mu)
    log(f'Q cones: {nblk} sorted blocks certified positive (smallest proven margin {float(worst):.3e}; '
        f'largest perturbation/margin {ratio_q:.2e}); final Q annihilates the kernel exactly')
    # ---- Z: entrywise bound U >= |Delta Z| from |Gamma|^{(x)n} (sum_J ub_J |D_J|) over all S_n images
    U = np.zeros((NB,) * n)
    for X in which:
        G = np.abs(np.array(d['GI'][X], dtype=float)) / DEN_G
        T = np.zeros((NB,) * n)
        for jj, (X2, beta, i, j) in enumerate(Jdirs):
            if X2 != X:
                continue
            rows = info[(X, beta)]['rows']
            full_rows = block_rows(beta)
            Dabs = np.abs(Dmat[jj]) * float(ub[jj]) * SAFE
            for s in set(perms):
                beta2 = tuple(beta[s[k]] for k in range(n))
                for ii, r in enumerate(rows):
                    rr = full_rows[r]
                    rr2 = tuple(rr[s[k]] for k in range(n))
                    for kk, c in enumerate(rows):
                        if Dabs[ii, kk] == 0:
                            continue
                        cc = full_rows[c]
                        T.reshape(-1)[coord(beta2, rr2, tuple(cc[s[k]] for k in range(n)))] += Dabs[ii, kk]
        for ax in range(n):
            T = np.moveaxis(np.tensordot(G, T, axes=([1], [ax])), 0, ax)
        U += T * SAFE
    nz, worstz, ratio_z = 0, None, 0.0
    for beta, Zb in d['zinfo'].items():
        dd = info[('Z', beta)]
        Vt, Vden = dd['V'], dd['Vden']
        if Vt.shape[1] == 0:
            continue
        rows = dd['rows']
        full_rows = block_rows(beta)
        Zt = np.empty(Zb.shape, dtype=object)
        Ae = np.zeros(Zb.shape, dtype=object)
        for i in range(Zb.shape[0]):
            for j in range(Zb.shape[1]):
                v = Zb[i, j]
                Zt[i, j] = sum((c * theta_t ** t for t, c in enumerate(v)), Fraction(0))
                Ae[i, j] = sum((abs(c) * t * K.hi ** max(t - 1, 0) * theta_err for t, c in enumerate(v)), Fraction(0))
        A = Vt.T.dot(Zt).dot(Vt) / (Vden * Vden)
        Va = np.abs(Vt)
        err_theta = np.array(Va.T.dot(Ae).dot(Va) / (Vden * Vden), dtype=float) * SAFE
        idx = np.array([[coord(beta, full_rows[r], full_rows[c]) for c in rows] for r in rows])
        Vf = np.abs(Vt.astype(float)) / Vden
        err_delta = Vf.T @ U.reshape(-1)[idx] @ Vf
        pert = float(np.linalg.norm(err_theta + err_delta)) * SAFE
        mu = float_cholesky_certify(A, 0.5)
        if mu is None or not pert < float(mu):
            log(f'FAILED: Z block {beta}: mu {mu}, perturbation {pert:.3e}')
            return False
        ratio_z = max(ratio_z, pert / float(mu))
        nz += 1
        worstz = mu if worstz is None else min(worstz, mu)
    log(f'Z: {nz} sorted blocks certified positive on the kernel complement (smallest proven margin '
        f'{float(worstz):.3e}; largest perturbation/margin {ratio_z:.2e})')
    return True


if __name__ == '__main__':
    n = int(sys.argv[1])
    out = main(n, sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 40)
    res2 = stage2(out)
    ok = stage3(out, res2) if res2['bad'] == 0 else False
    log('CERTIFICATE VERIFIED' if ok else 'certificate NOT verified')
    with open(f'exact_stage2_n{n}.pkl', 'wb') as f:
        pickle.dump(dict(stage1={k: v for k, v in out.items() if k not in ('K',)}, stage2=res2), f)
