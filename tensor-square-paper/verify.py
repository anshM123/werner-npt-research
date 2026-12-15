"""
Independent verification of every computational claim in
"A decomposable qutrit map whose tensor square is positive but not decomposable".

Exact checks use sympy (rational arithmetic, and Q(sqrt 15) for the threshold).
Every Choi matrix and partial transpose is built from the definitions as an explicit
matrix, so the projector bookkeeping of the paper is not used to check itself.
Floating-point checks (marked [num]) are sanity checks only; no proof relies on them.

Run:  python verify.py           (about one to two minutes)
"""
import itertools
import numpy as np
import sympy as sp
from scipy.optimize import minimize

R = sp.Rational
a = sp.symbols('a', real=True)
d = 3
ok_count = 0


def ok(cond, msg):
    global ok_count
    if not cond:
        raise SystemExit("FAILED: " + msg)
    ok_count += 1
    print("  ok  ", msg)


def E(i, j, n=d):
    M = sp.zeros(n, n)
    M[i, j] = 1
    return M


# ---------------------------------------------------------------- the map
def P(X, aa=a):
    return aa * X.trace() * sp.eye(d) - (X + X.T) / 4


def choi(Phi, n_in):
    """Choi matrix sum_{ij} E_ij (x) Phi(E_ij), input factor first."""
    blocks = [[Phi(E(i, j, n_in)) for j in range(n_in)] for i in range(n_in)]
    return sp.Matrix(sp.BlockMatrix(blocks))


def ptrans_second(M, n1, n2):
    """Partial transpose on the second tensor factor of C^{n1} (x) C^{n2}."""
    out = sp.zeros(n1 * n2, n1 * n2)
    for i, k, j, l in itertools.product(range(n1), range(n2), range(n1), range(n2)):
        out[i * n2 + l, j * n2 + k] = M[i * n2 + k, j * n2 + l]
    return out


I3, I9 = sp.eye(3), sp.eye(9)
F = sp.zeros(9, 9)
for i, j in itertools.product(range(3), range(3)):
    F[i * 3 + j, j * 3 + i] = 1
Om = sp.Matrix([1 if i == j else 0 for i in range(3) for j in range(3)])
Q = Om * Om.T
P0 = Q / 3
Ps = (I9 + F) / 2 - P0
Pa = (I9 - F) / 2
Pis = [P0, Ps, Pa]
dims = [1, 5, 3]

print("Section 2: the single map")
C = choi(P, 3)
ok(sp.simplify(C - (a * I9 - (F + Q) / 4)) == sp.zeros(9, 9), "Choi matrix C_a = a I - (F + Omega Omega^T)/4")
for k in range(3):
    for l in range(3):
        ok((Pis[k] * Pis[l] - (Pis[k] if k == l else sp.zeros(9, 9))) == sp.zeros(9, 9),
           f"Pi_{k} Pi_{l} = delta_kl Pi_{k}") if k <= l else None
ok(P0 + Ps + Pa == I9 and [p.trace() for p in Pis] == dims, "projectors resolve identity, ranks 1,5,3")
lam = [a - 1, a - R(1, 4), a + R(1, 4)]
ok(sp.simplify(C - sum((l * p for l, p in zip(lam, Pis)), sp.zeros(9, 9))) == sp.zeros(9, 9), "spectrum a-1 (x1), a-1/4 (x5), a+1/4 (x3)")
ok(ptrans_second(C, 3, 3) == C, "C_a is invariant under partial transpose")

# decomposition P_a = (a-1/2) D + R + T o R
Dm = lambda X: X.trace() * I3
Rm = lambda X: (X.trace() * I3 - X.T) / 4
TRm = lambda X: Rm(X).T
X = sp.Matrix(3, 3, sp.symbols('x0:9'))
ok(sp.expand(P(X) - ((a - R(1, 2)) * Dm(X) + Rm(X) + TRm(X))) == sp.zeros(3, 3), "P_a = (a-1/2)D + R + T o R")
ok(choi(Rm, 3) == (I9 - F) / 4, "Choi(R) = (I - F)/4 = P_anti/2 >= 0, so R is CP")
ok(choi(lambda X: Rm(X.T), 3) == (I9 - Q) / 4, "Choi(R o T) = (I - Omega Omega^T)/4 >= 0, so T o R is co-CP")

# positivity threshold of P_a: P_a(e1 e1^T)
ok(sp.expand(P(E(0, 0)) - sp.diag(a - R(1, 2), a, a)) == sp.zeros(3, 3), "P_a(e1 e1^T) has eigenvalues a-1/2, a, a")

# real reduction for one copy
print("Lemma (real reduction) [num + exact identity]")
rng = np.random.default_rng(1)


def P_np(X, aa):
    return aa * np.trace(X) * np.eye(X.shape[0]) - (X + X.T) / 4


def Ppow_np(X, aa, n):
    """apply P_aa^{(x)n} to an operator X on (C^3)^{(x)n}, factor by factor."""
    T = X.reshape([3] * (2 * n))
    for k in range(n):
        T = np.moveaxis(T, [k, n + k], [0, 1])
        sh = T.shape
        M = T.reshape(3, 3, -1)
        tr = M[0, 0] + M[1, 1] + M[2, 2]
        out = np.empty_like(M)
        for i in range(3):
            for j in range(3):
                out[i, j] = (aa * tr if i == j else 0) - (M[i, j] + M[j, i]) / 4
        T = np.moveaxis(out.reshape(sh), [0, 1], [k, n + k])
    return T.reshape(3 ** n, 3 ** n)


for n in (1, 2, 3):
    for _ in range(5):
        u, v = rng.normal(size=3 ** n), rng.normal(size=3 ** n)
        x = u + 1j * v
        lhs = Ppow_np(np.outer(x, x.conj()), 0.61, n)
        rhs = Ppow_np(np.outer(u, u), 0.61, n) + Ppow_np(np.outer(v, v), 0.61, n)
        assert np.allclose(lhs, rhs) and np.allclose(lhs.imag, 0)
    ok(True, f"[num] P^(x){n}(x x*) = P^(x){n}(u u^T) + P^(x){n}(v v^T) for x = u + i v")

print("Section 3: two copies, positivity")
s = sp.symbols('s1:4', real=True)
xvec = sp.Matrix([s[i] if i == j else 0 for i in range(3) for j in range(3)])
Xin = xvec * xvec.T


def PP(Y, aa=a):
    """P (x) P applied to a 9x9 operator, from the definition."""
    out = sp.zeros(9, 9)
    for i1, i2, j1, j2 in itertools.product(range(3), repeat=4):
        c = Y[i1 * 3 + i2, j1 * 3 + j2]
        if c != 0:
            out += c * sp.kronecker_product(P(E(i1, j1), aa), P(E(i2, j2), aa))
    return out


Y = sp.expand(PP(Xin))
Dg = sp.diag(*[si ** 2 for si in s])
K = sp.zeros(9, 9)
for i, j in itertools.product(range(3), range(3)):
    K[i * 3 + j, j * 3 + i] = s[i] * s[j]
S2 = sum(t ** 2 for t in s)  # = 1 after normalisation; kept homogeneous here
formula = a ** 2 * S2 * I9 - a / 2 * (sp.kronecker_product(I3, Dg) + sp.kronecker_product(Dg, I3)) + (Xin + K) / 8
ok(sp.expand(Y - formula) == sp.zeros(9, 9), "(P(x)P)(xx^T) = a^2 I - (a/2)(I(x)D + D(x)I) + (xx^T + K)/8")
idx_diag = [0, 4, 8]
B3 = Y.extract(idx_diag, idx_diag)
ok(sp.expand(B3 - (sp.diag(*[a ** 2 * S2 - (a - R(1, 8)) * si ** 2 for si in s]) + sp.Matrix(s) * sp.Matrix(s).T / 8)) == sp.zeros(3, 3),
   "3x3 block M = diag(a^2 - (a-1/8)s_k^2) + s s^T/8")
for (i, j) in [(0, 1), (0, 2), (1, 2)]:
    ij, ji = i * 3 + j, j * 3 + i
    B2 = Y.extract([ij, ji], [ij, ji])
    ok(sp.expand(B2 - sp.Matrix([[a ** 2 * S2 - a / 2 * (s[i] ** 2 + s[j] ** 2), s[i] * s[j] / 8],
                                  [s[i] * s[j] / 8, a ** 2 * S2 - a / 2 * (s[i] ** 2 + s[j] ** 2)]])) == sp.zeros(2, 2),
       f"2x2 block on span(|{i+1}{j+1}>, |{j+1}{i+1}>)")
others = [k for k in range(9) if k not in idx_diag]
blockmask = sp.zeros(9, 9)
for k in idx_diag:
    for l in idx_diag:
        blockmask[k, l] = 1
for (i, j) in [(0, 1), (0, 2), (1, 2)]:
    for k in (i * 3 + j, j * 3 + i):
        for l in (i * 3 + j, j * 3 + i):
            blockmask[k, l] = 1
ok(all(Y[k, l] == 0 for k in range(9) for l in range(9) if blockmask[k, l] == 0), "no entries outside the blocks")

# the 3x3 block identity  z^T (M - (a-1/2)^2) z  (with sum s^2 = sum z^2 = 1)
z = sp.symbols('z1:4', real=True)
zv = sp.Matrix(z)
lhs = (zv.T * B3 * zv)[0] - (a - R(1, 2)) ** 2 * (sum(t ** 2 for t in s) * sum(t ** 2 for t in z))
# homogenised: a^2 |s|^2|z|^2 etc.  Rewrite B3 homogeneously:
B3h = sp.diag(*[a ** 2 * sum(t ** 2 for t in s) - (a - R(1, 8)) * si ** 2 for si in s]) + sp.Matrix(s) * sp.Matrix(s).T / 8
lhs = sp.expand((zv.T * B3h * zv)[0] - (a - R(1, 2)) ** 2 * sum(t ** 2 for t in s) * sum(t ** 2 for t in z))
b = a - R(1, 4)
rhs = sp.expand(sum(b * (s[l] ** 2 * z[k] ** 2 + s[k] ** 2 * z[l] ** 2) + R(1, 4) * s[k] * s[l] * z[k] * z[l]
                    for k in range(3) for l in range(3) if k < l))
ok(sp.expand(lhs - rhs) == 0, "z^T(M-(a-1/2)^2)z = sum_{k<l}[(a-1/4)(s_l^2 z_k^2+s_k^2 z_l^2) + (1/4)s_k s_l z_k z_l]")

aP = (1 + sp.sqrt(2)) / 4
ok(sp.simplify(aP ** 2 - aP / 2 - R(1, 16)) == 0, "(1+sqrt2)/4 is the larger root of a^2 - a/2 - 1/16")
ok(sp.simplify((a - R(1, 2)) ** 2 - (a ** 2 - a / 2 - R(1, 16)) - (R(5, 16) - a / 2)) == 0,
   "(a-1/2)^2 - (a^2-a/2-1/16) = 5/16 - a/2: the two minima cross at a = 5/8")

print("  [num] global minimum of lambda_min((P(x)P)(rho)) over pure real inputs")


def lmin2(xflat, aa):
    x = xflat / np.linalg.norm(xflat)
    return np.linalg.eigvalsh(Ppow_np(np.outer(x, x), aa, 2))[0]


for aa, pred in [(5 / 8, 1 / 64), (0.6036, None), (0.70, None), (0.60, None)]:
    best = min(minimize(lmin2, rng.normal(size=9), args=(aa,), method='Nelder-Mead',
                        options={'maxiter': 6000, 'xatol': 1e-10, 'fatol': 1e-13}).fun for _ in range(40))
    mu = min((aa - .5) ** 2, aa ** 2 - aa / 2 - 1 / 16) if aa >= .5 else None
    print(f"        a={aa:.4f}: search min {best:+.3e}, formula mu_2 = {mu:+.3e}")
    assert abs(best - mu) < 1e-6
ok(True, "[num] searches agree with mu_2(a) = min{(a-1/2)^2, (a-1/4)^2 - 1/8}")
for aa, sign in [(-0.11, +1), (-0.09, -1), (0.30, -1)]:
    best = min(minimize(lmin2, rng.normal(size=9), args=(aa,), method='Nelder-Mead',
                        options={'maxiter': 6000, 'xatol': 1e-10, 'fatol': 1e-13}).fun for _ in range(40))
    print(f"        a={aa:+.2f}: search min {best:+.3e}")
    assert (best > -1e-9) if sign > 0 else (best < -1e-4)
ok(True, "[num] (extra, negative a) positive at a = -0.11 <= (1-sqrt2)/4, not positive at a = -0.09 and a = 0.30")

print("Section 4: two copies, (in)decomposability -- explicit 81x81 matrices")


def reorder_ABAB_to_AABB(M):
    """operator on A1 B1 A2 B2 -> operator on A1 A2 B1 B2 (each factor C^3)."""
    perm = [0, 2, 1, 3]  # new order positions: A1 A2 B1 B2 taken from A1 B1 A2 B2
    out = sp.zeros(81, 81)
    for r in itertools.product(range(3), repeat=4):
        rr = (r[0], r[2], r[1], r[3])
        ri = ((r[0] * 3 + r[1]) * 3 + r[2]) * 3 + r[3]
        rri = ((rr[0] * 3 + rr[1]) * 3 + rr[2]) * 3 + rr[3]
        for c in itertools.product(range(3), repeat=4):
            v = M[ri, ((c[0] * 3 + c[1]) * 3 + c[2]) * 3 + c[3]]
            if v != 0:
                cc = (c[0], c[2], c[1], c[3])
                out[rri, ((cc[0] * 3 + cc[1]) * 3 + cc[2]) * 3 + cc[3]] = v
    return out


def pt_B(M):
    """partial transpose of the output pair B1B2 of an operator on A1 A2 B1 B2."""
    return ptrans_second(M, 9, 9)


print("  building Choi(P(x)P) from the definition (81x81) ...")
C2 = sp.zeros(81, 81)
for I, J in itertools.product(range(9), range(9)):
    blk = PP(E(I, J, 9))
    for p in range(9):
        for q in range(9):
            if blk[p, q] != 0:
                C2[I * 9 + p, J * 9 + q] = blk[p, q]
ok(sp.expand(C2 - reorder_ABAB_to_AABB(sp.kronecker_product(C, C))) == sp.zeros(81, 81),
   "Choi(P(x)P) = C_a (x) C_a after reordering A1B1A2B2 -> A1A2B1B2")


def inv_op(w):
    """sum_{kl} w[k][l] Pi_k (x) Pi_l on A1B1A2B2, reordered to A1A2B1B2."""
    M = sp.zeros(81, 81)
    for k in range(3):
        for l in range(3):
            if w[k][l] != 0:
                M += w[k][l] * sp.kronecker_product(Pis[k], Pis[l])
    return reorder_ABAB_to_AABB(M)


Wt = [[5, 0, 10], [0, 4, 0], [10, 0, 0]]
rho = inv_op(Wt)
ok(all(Wt[k][l] >= 0 for k in range(3) for l in range(3)),
   "rho = sum W_kl Pi_k(x)Pi_l with W_kl >= 0 and Pi_k(x)Pi_l orthogonal projectors: rho >= 0")
ok(pt_B(rho) == rho, "rho^Gamma = rho (computed entrywise): rho is PPT")
ev_rho = np.linalg.eigvalsh(np.array(rho, dtype=float))
ok(ev_rho.min() > -1e-12, f"[num] eigenvalues of rho in [{ev_rho.min():.1e}, {ev_rho.max():.1f}]")
ok(rho.trace() == 165, "Tr rho = 165 (so rho/165 is a state; the repository's normalisation by 29 is not unit trace)")
val = sp.expand((C2 * rho).trace())
ok(sp.expand(val - (165 * a ** 2 - 105 * a - R(15, 4))) == 0, "Tr(Choi(P(x)P) rho) = 165a^2 - 105a - 15/4 = (15/4)(44a^2 - 28a - 1)")
ok(val.subs(a, R(5, 8)) == R(-315, 64), "value at a = 5/8 is -315/64")
a0 = R(7, 22) + sp.sqrt(15) / 11
ok(sp.simplify(44 * a0 ** 2 - 28 * a0 - 1) == 0, "(7+2sqrt15)/22 is the larger root of 44a^2 - 28a - 1")

print("  explicit decomposition at a0 = (7+2sqrt15)/22 ...")
x0 = (21 * sp.sqrt(15) - 9) / 484
y0 = (255 + 10 * sp.sqrt(15)) / 484
Q2 = inv_op([[0, 0, 0], [0, 0, x0], [0, x0, y0]])
C2a0 = C2.subs(a, a0)
Q1 = sp.expand(C2a0 - pt_B(Q2))
# Q1 must be invariant: express it in the projector basis and check the coefficients
coef = {}
for k in range(3):
    for l in range(3):
        Pkl = reorder_ABAB_to_AABB(sp.kronecker_product(Pis[k], Pis[l]))
        coef[(k, l)] = sp.nsimplify(sp.simplify((Q1 * Pkl).trace() / (dims[k] * dims[l])))
Q1_rebuilt = inv_op([[coef[(k, l)] for l in range(3)] for k in range(3)])
ok(sp.simplify(sp.expand(Q1 - Q1_rebuilt)) == sp.zeros(81, 81), "C_a0^(x)2 - Q2^Gamma lies in span{Pi_k (x) Pi_l}")
print("        coefficients of Q1:", {k: sp.radsimp(v) for k, v in coef.items()})
ok(all(sp.N(v, 30) >= -1e-25 for v in coef.values()), "all coefficients of Q1 are >= 0, so Q1 >= 0")
for v in coef.values():
    if abs(sp.N(v, 50)) < 1e-40:
        ok(sp.simplify(v) == 0, "a vanishing coefficient is exactly 0")
ok(sp.N(x0) > 0 and sp.N(y0) > 0, "Q2 = x0 (Pi_s(x)Pi_a + Pi_a(x)Pi_s) + y0 Pi_a(x)Pi_a >= 0")
ok(sp.simplify(sp.expand(C2a0 - Q1 - pt_B(Q2))) == sp.zeros(81, 81),
   "Choi(P_a0 (x) P_a0) = Q1 + Q2^Gamma exactly in Q(sqrt15): P_a0^(x)2 is decomposable")

print("Section 5: higher tensor powers")
# GHZ witness: <y| P^(x)n (xx^T) |y> = 2^{-n}[(2a-1/2)^n - 1/2]
p = np.array([1, 1j, 0]) / np.sqrt(2)
Yop = np.zeros((3, 3)); Yop[0, 1], Yop[1, 0] = 1, -1
for n in range(1, 6):
    pn = p
    for _ in range(n - 1):
        pn = np.kron(pn, p)
    xg = (pn + pn.conj()) / np.sqrt(2)
    assert np.allclose(xg.imag, 0)
    xg = xg.real
    yg = xg if n % 2 else np.kron(Yop, np.eye(3 ** (n - 1))) @ xg
    for aa in (0.5, 0.6, 0.7, 0.75):
        lhs = yg @ Ppow_np(np.outer(xg, xg), aa, n) @ yg
        assert abs(lhs - 2.0 ** -n * ((2 * aa - .5) ** n - .5)) < 1e-12
    ok(True, f"[num] GHZ witness value 2^-n[(2a-1/2)^n - 1/2] at n = {n}")

# 2-positivity threshold 3/4 and Werner twirl
ok(sp.simplify((C * F).trace() - (3 * a - 3)) == 0 and sp.simplify(C.trace() - (9 * a - R(3, 2))) == 0,
   "Tr C_a = 9a - 3/2, Tr(C_a F) = 3a - 3, so the U(x)U twirl of C_a is (a - 1/16)I - (5/16)F")
Wer = (a - R(1, 16)) * I9 - R(5, 16) * F
ok(sp.simplify((Wer.trace() - C.trace())) == 0 and sp.simplify((Wer * F).trace() - (C * F).trace()) == 0,
   "the twirl has the same moments")
ok(sp.simplify((Om.T * ptrans_second(Wer, 3, 3) * Om)[0] / 3 - (a - 1)) == 0, "Werner^Gamma has eigenvalue a - 1 on Omega")
psi = (sp.Matrix([1, 0, 0, 0, 1, 0, 0, 0, 0])) / sp.sqrt(2)
ok(sp.simplify((psi.T * C * psi)[0] - (a - R(3, 4))) == 0, "<psi|C_a|psi> = a - 3/4 at psi = (|11>+|22>)/sqrt2")

print(f"\nAll {ok_count} checks passed.")
