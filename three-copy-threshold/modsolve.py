"""Exact solution of a square integer linear system by multimodular arithmetic.

A y = B with A (n x n) and B (n x m) integer matrices (Python ints, possibly hundreds of digits).
For each prime p (30 bits) we solve A y = B mod p by Gaussian elimination in numpy int64, obtaining det(A) mod p
and det(A) y mod p (the Cramer numerators, which are integers).  A Hadamard bound fixes how many primes are needed;
CRT (Garner) recovers det(A) and det(A) y exactly, and y = (det y) / det.  The result is checked exactly: A y = B.
"""
import math
from fractions import Fraction
import numpy as np
import sympy as sp

LIMB = 30


def to_limbs(vals):
    """vals: flat list of Python ints -> (sign array, limbs array (k, N)) with |v| = sum limbs[k] 2^(30 k)"""
    sgn = np.array([1 if v >= 0 else -1 for v in vals], dtype=np.int64)
    mags = [abs(v) for v in vals]
    nl = max(1, max(m.bit_length() for m in mags) // LIMB + 1)
    limbs = np.zeros((nl, len(vals)), dtype=np.int64)
    mask = (1 << LIMB) - 1
    for i, m in enumerate(mags):
        k = 0
        while m:
            limbs[k, i] = m & mask
            m >>= LIMB
            k += 1
    return sgn, limbs


def reduce_mod(sgn, limbs, p):
    acc = np.zeros(limbs.shape[1], dtype=np.int64)
    base = 1
    b30 = (1 << LIMB) % p
    for k in range(limbs.shape[0]):
        acc = (acc + (limbs[k] % p) * base) % p
        base = (base * b30) % p
    return (acc * sgn) % p


def solve_mod(Am, Bm, p):
    """Gaussian elimination mod p. Returns (det mod p, det*y mod p) or None if singular mod p."""
    n = Am.shape[0]
    M = np.concatenate([Am, Bm], axis=1).astype(np.int64) % p
    det = 1
    for k in range(n):
        piv = None
        nz = np.nonzero(M[k:, k])[0]
        if len(nz) == 0:
            return None
        piv = k + nz[0]
        if piv != k:
            M[[k, piv]] = M[[piv, k]]
            det = (-det) % p
        pk = int(M[k, k])
        det = (det * pk) % p
        inv = pow(pk, -1, p)
        M[k] = (M[k] * inv) % p
        col = M[:, k].copy()
        col[k] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr):
            M[nzr] = (M[nzr] - (col[nzr, None] * M[k][None, :]) % p) % p
    Y = M[:, n:]
    return det, (Y * det) % p


def crt_list(residues, primes):
    """Garner over a list of residue arrays (each a list/array of ints mod p); returns signed Python ints"""
    x = [int(v) for v in residues[0]]
    M = primes[0]
    for r, p in zip(residues[1:], primes[1:]):
        inv = pow(M % p, -1, p)
        x = [xi + M * ((((int(ri) - xi) % p) * inv) % p) for xi, ri in zip(x, r)]
        M *= p
    half = M // 2
    return [xi - M if xi > half else xi for xi in x], M


def exact_solve(A, B, log=print):
    n, m = len(A), len(B[0])
    flatA = [int(x) for row in A for x in row]
    flatB = [int(x) for row in B for x in row]
    # Hadamard bound for det and for the Cramer numerators
    lognorm = 0.0
    for i in range(n):
        big = max(abs(int(x)) for x in A[i])
        lr = big.bit_length() + 0.5 * math.log2(n) + 1          # >= log2 of the row norm
        bmax = max(abs(int(x)) for x in B[i]) if m else 0
        lr = max(lr, bmax.bit_length() + 1)
        lognorm += lr + 1
    need_bits = lognorm + 64
    sA, lA = to_limbs(flatA)
    sB, lB = to_limbs(flatB)
    primes = []
    dets, nums = [], []
    p = 2 ** 30
    bits = 0.0
    while bits < need_bits:
        p = int(sp.prevprime(p))
        Am = reduce_mod(sA, lA, p).reshape(n, n)
        Bm = reduce_mod(sB, lB, p).reshape(n, m)
        res = solve_mod(Am, Bm, p)
        if res is None:
            continue
        primes.append(p)
        dets.append([res[0]])
        nums.append(res[1].reshape(-1))
        bits += math.log2(p)
    log(f'  multimodular solve: {len(primes)} primes (bound {need_bits:.0f} bits)')
    detv, _ = crt_list(dets, primes)
    numv, _ = crt_list(nums, primes)
    det = detv[0]
    assert det != 0
    Y = [[Fraction(numv[i * m + t], det) for t in range(m)] for i in range(n)]
    # exact check
    for i in range(n):
        for t in range(m):
            s = sum((A[i][j] * Y[j][t] for j in range(n) if A[i][j]), Fraction(0))
            assert s == B[i][t], 'modular solution failed the exact check'
    log('  exact check A y = B passed')
    return Y


if __name__ == '__main__':
    rng = np.random.default_rng(0)
    n = 40
    A = [[int(x) * 10 ** 40 + int(rng.integers(-5, 5)) for x in rng.integers(-1000, 1000, size=n)] for _ in range(n)]
    B = [[int(x) for x in rng.integers(-10 ** 9, 10 ** 9, size=3)] for _ in range(n)]
    Y = exact_solve(A, B)
    print('test ok', float(Y[0][0]))
