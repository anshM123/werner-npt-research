"""Export the exact certificate in a compact form read by verify_cert.py.

Q_X = Q0_X + sum_J delta_J D_J, where
  Q0_X        sorted blocks of the rounded certificate (exact rationals: integer numerators, one denominator per
              block), already symmetric under the stabiliser permutations of the block;
  D_J         for J = (X, beta, i, j): (1 / |Stab(beta)|) sum_{s in Stab(beta)} s( R (E_ij + E_ji) R^T ) / Rden^2,
              placed at the sorted block beta (R, Rden exported per block);
  delta_J     exact elements of Q(theta), theta^n = 2 (lists of n Fractions).
Off the sorted blocks every operator is the S_n-image of its sorted block.
Also exported: block row sets (mask rows), integer kernel bases, the integer m = 0 spin bases and their swap
signs (which fix the meaning of the coordinates).

usage: python export_cert.py n
"""
import sys
import lzma
import pickle
import itertools
import numpy as np
import algebra4 as A4
import exact4 as E4


def main(n):
    d = pickle.load(open(f'exact_stage2_n{n}.pkl', 'rb'))
    s1, s2 = d['stage1'], d['stage2']
    which, info = s1['which'], s1['info']
    perms = list(itertools.permutations(range(n)))

    def block_rows(beta):
        return list(itertools.product(*[range(A4.MULT[j]) for j in beta]))

    def stab(beta):
        return [s for s in perms if tuple(beta[i] for i in s) == tuple(beta)]

    def row_perm(beta, s):
        rows = block_rows(beta)
        idx = {r: i for i, r in enumerate(rows)}
        return np.array([idx[tuple(r[s[i]] for i in range(n))] for r in rows])

    cert = dict(n=n, which=which, rows={}, kernels={}, R={}, Rden={}, Q0={},
                bases={int(j): E4.BRI[j].tolist() for j in E4.BRI},
                signsA={int(j): [int(x) for x in E4.SGNA_R[j]] for j in E4.BRI},
                signsB={int(j): [int(x) for x in E4.SGNB_R[j]] for j in E4.BRI},
                dirs=[tuple(x) for x in s2['Jdirs']],
                delta=[[(int(c.numerator), int(c.denominator)) for c in v] for v in s2['delta']])
    for (key, beta), dd in info.items():
        cert['rows'][(key, beta)] = [int(x) for x in dd['rows']]
        cert['kernels'][(key, beta)] = [[int(x) for x in row] for row in dd['K'].tolist()]
        cert['R'][(key, beta)] = [[int(x) for x in row] for row in dd['R'].tolist()]
        cert['Rden'][(key, beta)] = int(dd['Rden'])
    for X in which:
        for beta in s1['sorted_blocks']:
            if (X, beta) not in info:
                continue
            dd = info[(X, beta)]
            R, rows = dd['R'], dd['rows']
            full_rows = block_rows(beta)
            Qi = R.dot(s1['S0'][(X, beta)]).dot(R.T)
            sts = stab(beta)
            acc = np.zeros_like(Qi)
            for s in sts:
                rp = row_perm(beta, s)
                full = np.zeros((len(full_rows), len(full_rows)), dtype=object)
                full[np.ix_(rows, rows)] = Qi
                acc = acc + full[np.ix_(rp, rp)][np.ix_(rows, rows)]
            den = s1['SCALE'] * int(dd['Rden']) ** 2 * len(sts)
            cert['Q0'][(X, beta)] = ([[int(x) for x in row] for row in acc.tolist()], int(den))
    with lzma.open(f'cert_n{n}.pkl.xz', 'wb') as f:
        pickle.dump(cert, f)
    print(f'exported n={n}: {len(cert["Q0"])} sorted cone blocks, {len(cert["dirs"])} correction directions')


if __name__ == '__main__':
    main(int(sys.argv[1]))
