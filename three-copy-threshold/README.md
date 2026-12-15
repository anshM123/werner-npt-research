# The exact three-copy threshold of 𝒫_a

**Claim (computer-assisted).** For a ≥ 0, 𝒫_a^{⊗3} is positive if and only if

    a ≥ a₃ = (1 + 2^{2/3})/4 ≈ 0.6468503,

where 𝒫_a(X) = a Tr(X) 1 − ¼(X + Xᵀ) on M₃(ℂ). This is Conjecture QT of `whole-problem-routes/` (Conjecture 8.2 of
the paper in `tensor-square-paper/`) at n = 3. Before this, the three-copy threshold was only known to lie in
[a₃, 0.648] (Theorem 7.13 of `whole-problem-routes/`).

It is proved by an exact certificate checked by two separately written verifiers; see "The run that proves it" below.

## Proof outline

*Below a₃.* The GHZ witnesses of Theorem 7.1 of `whole-problem-routes/` (Theorem C of the paper) give a negative
value for every 0 ≤ a < a₃.

*At and above a₃.* Positivity is monotone in a once fewer copies are positive: 𝒫_{a+t}^{⊗3} is a sum of
𝒫_a^{⊗k} ⊗ D^{⊗(3−k)}, and 𝒫_a^{⊗k} is positive for k ≤ 2 because a₃ > a₂ = (1 + √2)/4. So it suffices to treat
a = a₃. By the real-reduction lemma (Lemma 2.3 of the paper) it suffices to show

    f(x, y) = ⟨x ⊗ y| C_a^{⊗3} |x ⊗ y⟩ ≥ 0   for all real x, y ∈ (ℝ³)^{⊗3},

with C_a the Choi matrix of 𝒫_a. Put ψ = x ⊗ x ⊗ y ⊗ y, with four strands A, A′, B, B′ at every copy. Then
f |x|²|y|² = ⟨ψ| C_AB^{⊗3} ⊗ 1 |ψ⟩. A certificate consists of O(3)^3-invariant operators Q_A, Q_B ⪰ 0 such that

    Z := P (C_AB^{⊗3} ⊗ 1) P − P Γ_A(Q_A) P − P Γ_B(Q_B) P ⪰ 0,

where P projects onto Sym(AA′) ⊗ Sym(BB′) and Γ_A, Γ_B are the partial transposes on the A strands and the B
strands. For real ψ of this product form, Γ_X(ψψᵀ) = ψψᵀ, so f |x|²|y|² = ⟨ψ|Z|ψ⟩ + ⟨ψ|Q_A|ψ⟩ + ⟨ψ|Q_B|ψ⟩ ≥ 0. This
certificate is a bi-symmetric extension of the Doherty–Parrilo–Spedalieri type: both the input and the output
vector are extended once. The one-sided level-2 extension used for Theorem 7.13 is not exact at a₃: its optimum
there is ≈ −4.9·10⁻⁴. The bi-extended certificate is exact, and only the cones Γ_A and Γ_B are needed.

*The zeros.* At a₃ the GHZ pair (x₀, y₀) is a zero of f, so every certificate must annihilate the span K of the
O(3)³-orbit of ψ₀ = x₀ ⊗ x₀ ⊗ y₀ ⊗ y₀ (80 dimensions, in 73 of the 125 spin blocks). Restricted to that face, the
numerical certificate has a uniform positive margin (λ ≈ 4.4·10⁻⁴), which is what makes exact rounding possible.

*Exactness.* All numbers lie in ℚ(θ), θ = 2^{1/3} (a₃ = (1 + θ²)/4). Operators are written in rational block
coordinates with integer m = 0 spin bases, in which the partial transposes are exact rational 91 × 91 matrices
(denominator 88200). The face certificate is rounded to dyadic rationals inside the face. Z is computed exactly
(modular Kronecker products and CRT). The 452 linear equations Z K = 0 (rank 286) are then restored by an exact
correction, which needs one exact linear solve over ℚ. Positivity of every block is proved rigorously.

## Files

| file | role |
|---|---|
| `algebra4.py` | per-copy commutant algebra for four strands (floating point): 105 Brauer diagrams, spin blocks, swap-adapted bases, partial transposes |
| `level22.py` | the certificate SDP with cvxpy (exact at n = 1, 2: its optimum equals μ₂(a) at every a tested) |
| `admm22.py`, `pdhg22.py`, `pdhg_gpu.py` | matrix-free solvers for n = 3 (91³ = 753,571 coordinates); ADMM with an explicit affine projection, using K_X^*K_X = 1 on the symmetric space |
| `zeros.py`, `kernel_exact.py` | GHZ zeros, their O(3)ⁿ twirl, and the exact rational kernel bases |
| `face22.py` | facially reduced certificate with a uniform margin λ |
| `exact4.py`, `test_exact4.py` | exact rational per-copy algebra, and exact tests against explicit 81 × 81 operators |
| `exactify.py`, `modsolve.py` | rounding inside the face, exact remainder Z, exact kernel correction (multimodular solve), rigorous positivity (verifier 1) |
| `face_gpu_lean.py`, `verify_margin.py` | lean float32 GPU solver for n = 4; rigorous floating-point verification of a strictly feasible certificate (the four-copy bound) |
| `export_cert.py`, `verify_cert.py` | exports the exact certificate; a separately written verifier rebuilds the partial transposes from explicit operators and re-checks everything (verifier 2) |
| `crosscheck.py` | floating-point check that f |x|²|y|² equals the certificate's sum of squares at random points and at the GHZ zero, with f computed from the definition of 𝒫_a |

## Reproduce

    python face22.py 3 0.6468502629920499 3000 A,B 3 gpu n3_AB      # numerical face certificate (GPU, ~25 min)
    python kernel_exact.py 3
    python exactify.py 3 face_n3_AB.npz 48                          # verifier 1 (~1.5 h)
    python export_cert.py 3 && python verify_cert.py 3              # verifier 2
    python crosscheck.py 3

The same pipeline at n = 2 re-proves the two-copy threshold (1 + √2)/4 of the paper: verifier 1, verifier 2 and the
cross-check all pass.

## The run that proves it (n = 3)

`logs/exactify_n3_try6.log` (verifier 1), `logs/verify_cert_n3.log` (verifier 2), certificate `cert_n3.pkl.xz`.

- numerical face certificate: margin λ = 4.43·10⁻⁴ on the complement of the kernel, kernel residual |ZK| ≈ 8·10⁻¹⁰
  (4000 ADMM iterations, `logs/face_n3_AB.log`);
- kernel: 80 dimensions in 73 of the 125 spin blocks, exact integer bases (entries ≤ 1288);
- rounding to 2⁻⁴⁸ inside the face, with complement bases R ≈ Mᵀ W chosen well conditioned;
- 452 kernel equations Z K = 0 on the sorted blocks, rank 286; an exact 286 × 286 system (entries ≤ 156 digits)
  solved by multimodular arithmetic (4672 primes) and checked exactly; corrections |δ_J| ≤ 1.44·10⁻⁹; all 452
  equations hold exactly afterwards;
- positivity: all 68 sorted blocks of Q_A, Q_B and all 34 sorted blocks of Z (on the kernel complement) are proved
  positive definite (exact Cholesky residuals; the corrections enter through rigorous bounds, using at most 0.04%
  of the margin for Q and at most 56% for Z).

Earlier attempts in `logs/` (try1–try5) failed or were stopped for numerical, not mathematical, reasons
(an early checkpoint, an int64 overflow, a badly conditioned complement basis, a slow exact solver); each failure
was caught by the exact checks.

## Four copies: a bound (computer-assisted)

**Claim.** 𝒫_a^{⊗4} is positive for every a ≥ 6056874994588545/2⁵³ ≈ 0.6724482. With the GHZ witnesses, the
four-copy threshold lies in [a₄, 0.6724483] = [0.6704482…, 0.6724483].

*Method.* Just above a₄ no kernel is forced, so the certificate of the three-copy proof can be found with a strictly
positive margin and needs no facial reduction. The lean float32 GPU solver (`face_gpu_lean.py` with
`FACE_NOKERNEL=1`, `logs/margin_gpu_n4_plus002*.log`) found one at a = 0.6724482076268573 (an exact dyadic number), with
margin about 3·10⁻⁵ on Z and 10⁻⁴ on Q. `verify_margin.py` then:
- averages the certificate over copy permutations and the transpose (restoring symmetries lost to float32 drift;
  this keeps both margins);
- converts it to rational block coordinates and rounds it to the grid 2⁻⁴⁰, so every entry is an exact float64
  number;
- computes Z = Ĉ − Σ_X M_Z Γ̂_X(Q̂_X) in float64 with an entrywise rigorous error bound (a priori bounds for
  floating-point sums, with safety factors);
- proves every sorted block of Q̂_A, Q̂_B (140 blocks) and of Z (70 blocks) positive definite: congruence with
  rounded eigenvectors and strict diagonal dominance, including the a priori error of the floating-point product.

For a' ≥ a, 𝒫_{a'}^{⊗4} is a sum of 𝒫_a^{⊗k} ⊗ D^{⊗(4−k)}, and 𝒫_a^{⊗k} is positive for k ≤ 3 (a > a₃), so positivity
extends upwards. The rounded certificate is `margin_cert_n4.pkl.xz`;
`python verify_margin.py 4 0.6724482076268573 margin_cert_n4.pkl.xz 0` re-checks it (about 20 s).

*Controls.* At n = 3 the same verifier proves positivity at a₃ + 0.002 (consistent with the exact theorem) and
**fails**, as it must, when the same certificate is tested at a₃ − 0.002, where 𝒫_a^{⊗3} is not positive.

*Status.* This bound has one verifier (rigorous floating-point error analysis), not two separately written exact
ones like the three-copy theorem.

*Tightening to a₄ + 0.001 (inconclusive).* The same solver at a = 0.6714482 (a₄ + 0.001) did not produce a
certificate. Started cold, the margin λ became positive (peak +4.3·10⁻⁵ at iteration 900). But the minimum eigenvalue of
Z never crossed zero (best −6.3·10⁻⁵ at 1000), and both then drifted down. A warm start from the a₄ + 0.002 solution
drifted down from the start, and a cold start with objective weight 0.5 levelled off near λ ≈ −1.0·10⁻³ by iteration 800 (`logs/margin_gpu_n4_plus001*.log`). This is a limit of float32 first-order solving at
this size, not evidence against positivity. A float64 solve (`FACE_DTYPE=float64`) needs about 17 GB of GPU memory (12 GB available here). On a 24 GB card, run
`FACE_DTYPE=float64 FACE_NOKERNEL=1 python face_gpu_lean.py 4 0.6714482076268573 2500 3 1.5 n4p001` and pass
`face_gpu_n4p001_best.npz` with its `lam` to `verify_margin.py` once both reported minima are positive.

*Five copies* are out of reach of the dense method here: a single S₅-symmetric operator in block coordinates has
91⁵ ≈ 6.2·10⁹ entries (25 GB in float32).

## Four copies at a₄ itself (numerical, inconclusive)

*Rerun with best-iterate saving (15 December 2026).* At a₄ the face solver (objective weight 1.5) reached an iterate
(iteration 810) whose face eigenvalues are all positive: Z +1.8·10⁻⁵, Q_A and Q_B +6.1·10⁻⁵. `zk_check.py` recomputed
these in float64. Its kernel residual is max|ZK| = 4.0·10⁻⁵, larger than the margin and far above what exactification
needs (8·10⁻¹⁰ in the three-copy proof). So this is not evidence that an exact certificate exists at a₄: driving the
residual down needs a float64 solve (`FACE_DTYPE=float64`, about 17 GB) and then an exact solve of about 3466 kernel
equations (`logs/face_gpu_n4_rerun.log`, `logs/zk_check_n4.log`).

The same certificate at a₄ = (1 + 2^{3/4})/4 has 91⁴ ≈ 6.9·10⁷ coordinates; the GHZ kernel is again exactly rational
(393 dimensions in 353 spin blocks, `kernel_exact_n4.pkl`). The lean float32 GPU solver (`face_gpu_lean.py`,
~4 s per iteration, `logs/face_gpu_n4.log`) gives a margin λ that rises from −8.2·10⁻³ to about +7·10⁻⁵
(iterations 900–1000, with every block of Z and Q positive on the face there) and then falls back to −1.4·10⁻⁴ by
iteration 1300. At n = 3 the same quantity settled at +4.4·10⁻⁴. So at n = 4 the best margin of this
certificate is within about 10⁻⁴ of zero, and float32 with these step sizes cannot tell its sign. Nothing is
claimed about n = 4. An exact certificate there would also need a much faster exact pipeline: about 3500 kernel
equations (against 452 at n = 3) and an exact solve of size roughly 2000–2500.
