"""Bi-extended (level (2,2)) certificate for positivity of P_a^{(x)n}, small n via cvxpy.

For real unit x in (R^3)^{(x)n} (inputs) and y (outputs), with psi = x (x) x (x) y (x) y (strands A, A', B, B' at
every copy),
    f(x, y) = <x (x) y| C_a^{(x)n} |x (x) y>,     f |x|^2 |y|^2 = <psi| C_AB^{(x)n} (x) 1 |psi>.
Certificate:  P (C - t 1) P = Z + sum_X P Gamma_X(Q_X) P,  Z, Q_X >= 0,
P = projector onto Sym(A A') (x) Sym(B B'), Gamma_X = partial transpose on the strand set X at every copy,
X in {A}, {B}, {A, A'}, {A, B}.  Because psi is a product of real vectors over the four slots,
<psi|Gamma_X(Q)|psi> = <psi|Q|psi> >= 0, so t <= min f.

usage: python level22.py n a [solver]
"""
import sys
import itertools
import numpy as np
import cvxpy as cp
import algebra4 as A4

GAMMAS = {'A': [0], 'B': [2], 'AA': [0, 1], 'AB': [0, 2]}


def setup(n):
    NB = A4.NB
    allk = np.array(list(itertools.product(range(NB), repeat=n)), dtype=np.int64)
    pw = NB ** np.arange(n - 1, -1, -1)
    keys = []
    for perm in itertools.permutations(range(n)):
        for tr in (False, True):
            kk = allk[:, list(perm)]
            if tr:
                kk = A4.TAU[kk]
            keys.append(kk @ pw)
    canon = np.array(keys).min(axis=0)
    reps, orbit_of = np.unique(canon, return_inverse=True)
    prod = lambda v: np.prod(v[allk], axis=1)
    sg = dict(rA=prod(A4.ROW_A), rB=prod(A4.ROW_B), cA=prod(A4.COL_A), cB=prod(A4.COL_B))
    supp = {
        'Z': (sg['rA'] == 1) & (sg['rB'] == 1) & (sg['cA'] == 1) & (sg['cB'] == 1),
        'A': (sg['rB'] == 1) & (sg['cB'] == 1),
        'B': (sg['rA'] == 1) & (sg['cA'] == 1),
        'AA': (sg['rA'] == 1) & (sg['rB'] == 1) & (sg['cA'] == 1) & (sg['cB'] == 1),
        'AB': np.ones(len(allk), dtype=bool),
    }
    return dict(n=n, allk=allk, reps=reps, orbit_of=orbit_of, sg=sg, supp=supp, NO=len(reps))


def kron_row(M, k):
    r = np.array([1.0])
    for s in k:
        r = np.kron(r, M[s])
    return r


def blocks(n):
    out = []
    for beta in itertools.combinations_with_replacement(A4.SPINS, n):
        ms = [A4.MULT[j] for j in beta]
        rows = list(itertools.product(*[range(x) for x in ms]))
        b = len(rows)
        flat = np.zeros((b, b), dtype=np.int64)
        for R, rr in enumerate(rows):
            for C_, cc in enumerate(rows):
                f = 0
                for s in range(n):
                    f = f * A4.NB + A4.CIDX[(beta[s], rr[s], cc[s])]
                flat[R, C_] = f
        out.append(dict(beta=beta, b=b, flat=flat))
    return out


def solve(n, a, solver='CLARABEL', which=('A', 'B', 'AA', 'AB'), verbose=False):
    S = setup(n)
    oo, NO = S['orbit_of'], S['NO']
    orb_in = {k: np.unique(oo[S['supp'][k]]) for k in S['supp']}
    pos = {}
    for k, ob in orb_in.items():
        p = -np.ones(NO, dtype=np.int64)
        p[ob] = np.arange(len(ob))
        pos[k] = p
    zorb = orb_in['Z']
    c1, i1 = A4.choi_coords(a), A4.PHI[:, A4.INDEX[A4.IDENT]]
    cz = np.array([np.prod(c1[S['allk'][S['reps'][o]]]) for o in zorb])
    iz = np.array([np.prod(i1[S['allk'][S['reps'][o]]]) for o in zorb])
    maps = {}
    for X in which:
        G = A4.gamma_matrix(GAMMAS[X])
        Rm = np.zeros((len(zorb), len(orb_in[X])))
        mask = S['supp'][X]
        for ii, o in enumerate(zorb):
            row = kron_row(G, S['allk'][S['reps'][o]]) * mask
            full = np.bincount(oo, weights=row, minlength=NO)
            Rm[ii] = full[orb_in[X]]
        maps[X] = Rm
    t = cp.Variable()
    u = {X: cp.Variable(len(orb_in[X])) for X in which}
    z = cz - t * iz - sum(maps[X] @ u[X] for X in which)
    cons = []
    for B in blocks(n):
        ob = oo[B['flat']]
        for key in ['Z'] + list(which):
            m = S['supp'][key][B['flat']]
            rows = np.where(np.diag(m))[0]
            if not len(rows):
                continue
            sub = ob[np.ix_(rows, rows)]
            k = len(rows)
            vec = z if key == 'Z' else u[key]
            idx = pos[key][sub]
            assert (idx >= 0).all()
            M = cp.reshape(vec[idx.reshape(-1)], (k, k), order='C')
            cons.append((M + M.T) / 2 >> 0)
    prob = cp.Problem(cp.Maximize(t), cons)
    if solver == 'CLARABEL':
        prob.solve(solver=cp.CLARABEL, verbose=verbose)
    else:
        prob.solve(solver=cp.SCS, verbose=verbose, eps_abs=1e-8, eps_rel=1e-8, max_iters=200000)
    return prob.status, t.value


if __name__ == '__main__':
    n = int(sys.argv[1])
    a = float(sys.argv[2])
    which = tuple(sys.argv[3].split(',')) if len(sys.argv) > 3 else ('A', 'B', 'AA', 'AB')
    st, tv = solve(n, a, which=which)
    exact = {1: a - 0.5, 2: min((a - .5) ** 2, (a - .25) ** 2 - .125)}.get(n)
    print(f'n={n} a={a} gammas={which}: status {st}, t* = {tv:.10f}', f'(true minimum {exact:.10f})' if exact is not None else '')
