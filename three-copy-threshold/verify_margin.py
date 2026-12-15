"""Rigorous verification of a strictly feasible (kernel-free) certificate: P_a^{(x)n} is positive at a given a.

Input: a numerical certificate Q_A, Q_B (orthonormal block coordinates, e.g. from face_gpu_lean.py with
FACE_NOKERNEL=1) at a dyadic a.  Output: a proof that P_a^{(x)n} is positive at this a (hence for all larger a, given
positivity of the smaller powers), or a failure.

Steps (all in rational block coordinates w.r.t. the integer m = 0 bases of exact4; operators are determined by
their sorted spin blocks and are S_n-symmetric):
  1. Qhat_X = M^T Q_X M on the mask rows of each sorted block, made exactly symmetric under the stabiliser
     permutations, and rounded to the grid 2^-40 (so every entry is an exact float64 dyadic number);
  2. Zhat = Chat - sum_X M_Z GammaHat_X^{(x)n}(Qhat_X) in float64, with GammaHat = GI / 88200 exact rationals; an
     entrywise rigorous bound on |Zhat - fl(Zhat)| from the a priori error bound of floating-point sums
     (gamma_k = k u / (1 - k u)) applied to |GammaHat|^{(x)n} |Qhat| and |Chat|;
  3. every sorted block of Qhat_A, Qhat_B and Zhat is proved positive definite: with C the float eigenvectors scaled
     by w^(-1/2), H = C^T M C is computed in float64 with the a priori bound gamma_{2m} |C|^T |M| |C| (plus the
     radius term |C|^T R |C| for Z), and strict diagonal dominance of H with these bounds proves C^T M C > 0, hence
     M > 0.
The identity f |x|^2 |y|^2 = <psi|Z|psi> + <psi|Q_A|psi> + <psi|Q_B|psi> (psi = x x y y) then gives f >= 0.

usage: python verify_margin.py n a_float state.npz lam
(Q_X := vQ_X + lam * mask_X defines the candidate; any lam may be used, the checks are on the resulting Q and Z)
"""
import sys
import time
import itertools
from fractions import Fraction
import numpy as np
import algebra4 as A4
import exact4 as E4

T0 = time.time()
NB = A4.NB
U = 2.0 ** -53


def log(*x):
    print(*x, f'[{time.time() - T0:.0f}s]', flush=True)


def gamma(k):
    return k * U / (1 - k * U)


def main(n, a_float, path, lam):
    import lzma, pickle
    a = Fraction(a_float)                       # exact dyadic value of the float
    from_cert = path.endswith('.pkl.xz')
    which = ('A', 'B')
    perms = list(itertools.permutations(range(n)))
    spins = sorted(E4.BR)
    mult = {j: E4.BR[j].shape[1] for j in spins}
    st = None if from_cert else np.load(path)
    # orthonormal-coordinate certificate: Q = vQ + lam * mask (no kernel, so Pperp = mask)
    sh = (NB,) * n
    grids = np.meshgrid(*[np.arange(NB)] * n, indexing='ij')

    def prodsign(v):
        out = np.ones(sh, dtype=np.int8)
        for g in grids:
            out = out * v[g].astype(np.int8)
        return out
    # masks in orthonormal coordinates (algebra4 signs)
    rA, rB, cA, cB = (prodsign(v) for v in (A4.ROW_A, A4.ROW_B, A4.COL_A, A4.COL_B)) if not from_cert else (None,) * 4
    mask_o = {'A': (rB == 1) & (cB == 1), 'B': (rA == 1) & (cA == 1)} if not from_cert else None
    del rA, rB, cA, cB
    # lam: vt / |V| as in face_gpu_lean (recomputed there); here only Q >= 0 matters, so use vQ + lam mask with
    # lam read from the log-consistent value stored alongside
    # lam * (identity operator restricted to the mask rows): block coordinates delta_{r s} at every copy
    dg = np.array([1.0 if r_ == s_ else 0.0 for (j_, r_, s_) in A4.COORDS])
    Iden = dg
    for _ in range(n - 1):
        Iden = np.multiply.outer(Iden, dg)
    Qo = {X: (st[f'vQ_{X}'].astype(np.float64) + lam * Iden * mask_o[X]) for X in which} if not from_cert else {}
    # restore exact symmetries lost to float32 drift: average over copy permutations (each permuted Q is >= 0 with
    # the same margin, and Z(average) = average of permuted Z's), and over the transpose r <-> s
    for X in (which if not from_cert else ()):
        acc = np.zeros(sh)
        for s in perms:
            acc += np.transpose(Qo[X], s)
        acc /= len(perms)
        acc = (acc + acc[np.ix_(*([A4.TAU] * n))]) / 2
        Qo[X] = acc
    del grids
    log(f'loaded certificate, lam = {lam:.3e}')

    # ---- rational coordinates per sorted block
    def block_rows(beta):
        return list(itertools.product(*[range(mult[j]) for j in beta]))

    def block_idx(beta, cidx):
        idx = np.zeros((1, 1), dtype=np.int64)
        for j in beta:
            m_ = mult[j]
            cm = np.array([[cidx[(j, r_, s_)] for s_ in range(m_)] for r_ in range(m_)], dtype=np.int64)
            p_, q_ = idx.shape
            idx = (idx[:, None, :, None] * NB + cm[None, :, None, :]).reshape(p_ * m_, q_ * m_)
        return idx
    cidx_o = A4.CIDX
    cidx_r = E4.CIDX

    def rows_mask(beta, key, sgA, sgB):
        sa = np.ones(1, dtype=np.int64)
        sb = np.ones(1, dtype=np.int64)
        for j in beta:
            sa = (sa[:, None] * np.array(sgA[j])[None, :]).reshape(-1)
            sb = (sb[:, None] * np.array(sgB[j])[None, :]).reshape(-1)
        ok = np.ones(len(sa), dtype=bool)
        if key in ('Z', 'B'):
            ok &= sa == 1
        if key in ('Z', 'A'):
            ok &= sb == 1
        return np.where(ok)[0]

    def kron_list(mats):
        out = np.array([[1.0]])
        for M in mats:
            out = np.kron(out, M)
        return out

    sorted_blocks = [tuple(int(j) for j in b) for b in itertools.combinations_with_replacement(spins, n)]
    SCALE = 2.0 ** 40
    Qhat = {}           # (X, beta) -> float64 matrix (exact dyadic entries) on rational mask rows
    if from_cert:
        saved = pickle.load(lzma.open(path, 'rb'))
        assert saved['n'] == n and Fraction(*saved['a']) == a
        Qhat = saved['Qhat']
    for X in (which if not from_cert else ()):
        for beta in sorted_blocks:
            idx_o = block_idx(beta, cidx_o)
            Qb = Qo[X].reshape(-1)[idx_o]
            Mb = kron_list([E4.MCHG[j] for j in beta])
            rows = rows_mask(beta, X, E4.SGNA_R, E4.SGNB_R)
            if len(rows) == 0:
                continue
            Qh = (Mb.T @ Qb @ Mb)[np.ix_(rows, rows)]
            Qh = (Qh + Qh.T) / 2
            Qh = np.round(Qh * SCALE) / SCALE
            # exact stabiliser symmetry: replace each entry by the value of the lexicographically first entry of its
            # orbit under the stabiliser permutations
            full_rows = block_rows(beta)
            pos = {r: i for i, r in enumerate(full_rows)}
            rpos = {int(r): k for k, r in enumerate(rows)}
            sts = [s for s in perms if tuple(beta[i] for i in s) == tuple(beta)]
            if len(sts) > 1:
                maps = []
                for s in sts:
                    maps.append(np.array([rpos[pos[tuple(full_rows[r][s[i]] for i in range(n))]] for r in rows]))
                m_ = len(rows)
                I_, J_ = np.meshgrid(np.arange(m_), np.arange(m_), indexing='ij')
                keys = np.min(np.stack([np.minimum(mp[I_] * m_ + mp[J_], mp[J_] * m_ + mp[I_]) for mp in maps]), axis=0)
                flatQ = Qh.reshape(-1)
                Qh = flatQ[keys.reshape(-1)].reshape(m_, m_)
            Qhat[(X, beta)] = Qh
    log('rational-coordinate certificate built and rounded' if not from_cert else 'certificate loaded')
    if not from_cert:
        with lzma.open(f'margin_cert_n{n}.pkl.xz', 'wb') as f_:
            pickle.dump(dict(n=n, a=(a.numerator, a.denominator), Qhat=Qhat), f_)
        log(f'saved margin_cert_n{n}.pkl.xz')
    # ---- full tensors in rational coordinates (S_n images)
    Qfull = {}
    for X in which:
        T = np.zeros(sh)
        Tf = T.reshape(-1)
        for beta in sorted_blocks:
            if (X, beta) not in Qhat:
                continue
            rows = rows_mask(beta, X, E4.SGNA_R, E4.SGNB_R)
            full_rows = block_rows(beta)
            Qh = Qhat[(X, beta)]
            done = set()
            for s in perms:
                beta2 = tuple(beta[s[i]] for i in range(n))
                if beta2 in done:
                    continue
                done.add(beta2)
                idx2 = block_idx(beta2, cidx_r)
                rows2 = block_rows(beta2)
                pos2 = {r: i for i, r in enumerate(rows2)}
                mp = np.array([pos2[tuple(full_rows[r][s[i]] for i in range(n))] for r in rows])
                Tf[idx2[np.ix_(mp, mp)].reshape(-1)] = Qh.reshape(-1)
        Qfull[X] = T
    log('full tensors assembled')
    # ---- Zhat = Chat - sum_X M_Z Gamma(Q) with a rigorous error bound
    one_c, fo_c = E4.choi_parts()
    c1 = np.array([float(a * Fraction(int(o.numerator), int(o.denominator)) - Fraction(int(f.numerator), int(f.denominator)))
                   for o, f in zip(one_c.to_Matrix(), fo_c.to_Matrix())])
    C = c1
    for _ in range(n - 1):
        C = np.multiply.outer(C, c1)
    Zf = C.copy()
    Zerr = np.abs(C) * (2 * n + 2) * U
    for X in which:
        Gq = np.array([[float(Fraction(int(x.p), int(x.q))) for x in row] for row in E4.ghat({'A': [0], 'B': [2]}[X]).to_Matrix().tolist()])
        Ga = np.abs(Gq)
        T, Ta = Qfull[X], np.abs(Qfull[X])
        for ax in range(n):
            T = np.moveaxis(np.tensordot(Gq, T, axes=([1], [ax])), 0, ax)
            Ta = np.moveaxis(np.tensordot(Ga, Ta, axes=([1], [ax])), 0, ax)
        Zf -= T
        # entry rounding of Gamma (u), n mode products with sums of NB terms (gamma_{NB+1} each)
        Zerr += Ta * (((1 + gamma(NB + 2)) ** n) * (1 + U) ** n - 1) * 1.01
    Zerr += np.abs(Zf) * 2 * U
    log('Z computed with rigorous error bound; max relative error bound %.2e' % float((Zerr / (np.abs(Zf) + 1e-300)).max()))

    def pd_rigorous(M, R):
        """M symmetric float64 (exact values), R entrywise radius. True if every symmetric matrix within R of M is PD."""
        m = M.shape[0]
        w, v = np.linalg.eigh(M)
        if w[0] <= 0:
            return False, w[0]
        Cm = v / np.sqrt(w)[None, :]
        H = Cm.T @ M @ Cm
        Ca = np.abs(Cm)
        E = gamma(2 * m + 2) * (Ca.T @ np.abs(M) @ Ca) + Ca.T @ R @ Ca
        E = E * 1.01 + 1e-300
        d = np.diag(H) - np.diag(E)
        off = np.abs(H).sum(axis=1) - np.abs(np.diag(H)) + (E.sum(axis=1) - np.diag(E))
        ok = bool(np.all(d - off * (1 + 1e-12) > 0))
        return ok, float(np.min(d - off))
    worst = np.inf
    nq = 0
    for (X, beta), Qh in Qhat.items():
        ok, marg = pd_rigorous(Qh, np.zeros_like(Qh))
        if not ok:
            log(f'FAIL: Q_{X} block {beta} (dominance margin {marg:.3e})')
            return
        nq += 1
    log(f'all {nq} sorted Q blocks positive definite')
    nz = 0
    for beta in sorted_blocks:
        rows = rows_mask(beta, 'Z', E4.SGNA_R, E4.SGNB_R)
        if len(rows) == 0:
            continue
        idx = block_idx(beta, cidx_r)[np.ix_(rows, rows)]
        Mz = Zf.reshape(-1)[idx]
        Rz = Zerr.reshape(-1)[idx]
        Mz = (Mz + Mz.T) / 2
        Rz = np.maximum(Rz, Rz.T) + np.abs(Zf.reshape(-1)[idx] - Zf.reshape(-1)[idx].T) / 2
        ok, marg = pd_rigorous(Mz, Rz)
        if not ok:
            log(f'FAIL: Z block {beta} (dominance margin {marg:.3e})')
            return
        nz += 1
    log(f'all {nz} sorted Z blocks positive definite')
    log(f'VERIFIED: P_a^(x){n} is positive at a = {a_float!r} (exact dyadic value {a})')


if __name__ == '__main__':
    main(int(sys.argv[1]), float(sys.argv[2]), sys.argv[3], float(sys.argv[4]))
