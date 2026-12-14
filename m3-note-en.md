# The density of sets in three-space avoiding unit distances is less than 1/7

Draft note, 2026-12-14 (KST). Status: computer-verified certificate; not reviewed by mathematicians. Computations and text were prepared with an AI Assistant.

## Statement

Let m₁(ℝ³) be the supremum of the upper densities of Lebesgue measurable sets in ℝ³ that contain no two points at distance 1.

**Claim.** m₁(ℝ³) ≤ 0.141722637 < 1/7.

Three certificates are below 1/7: `cert_m3_twoscale.json` (0.141722637, four windows at two scales), `cert_m3_main.json` (0.142531206, three windows at one scale) and `cert_m3_noderiv.json` (0.142535938, the same three windows without the derivative identity (c) below). The last one shows that crossing 1/7 needs only the classical ingredients (a), (b), (d), (e) and F(1) = 0.

Consequently the measurable chromatic number of ℝ³ is at least 8 (each colour class has density below 1/7).
If one accepts the recent transfer theorem χ(ℝ³) = χ_m(ℝ³) (Koshelev–Kupavskii–Voronov, arXiv:2610.18907; H. Bass, github.com/outsidetext/euclidean-chromatic-transfer),
this also gives χ(ℝ³) ≥ 8; that step relies on results not checked here.

The best earlier bound known to the author is 0.148430 (truth-mines/three-d-unit-distance-density, 3 December 2026), whose README lists the threshold 1/7 as open.

## Method

The framework is the inclusion–exclusion linear program of Ambrus, Csiszárik, Matolcsi, Varga and Zsámboki (planar case, arXiv:2207.14179) on top of the
Fourier-analytic bound of Oliveira Filho and Vallentin. For a periodic set A of density δ without unit distances and a uniformly random isometric copy A′:

- (a) ρ(T) = P(T ⊂ A′) depends only on the congruence class of the finite set T; ρ({v}) = δ;
- (b) ρ({u,v}) = F(|u−v|), F(r) = Σ_t ν_t sinc(tr), ν_t ≥ 0, ν₀ = δ², Σ ν_t = δ;
- (c) F(1) = 0, and F ≥ 0 is continuously differentiable, so F′(1) = 0, i.e. Σ_t ν_t cos t = 0;
- (d) A′ meets every finite point set in an independent set of its unit-distance graph;
- (e) Σ_i b_i(b_i−1) δ + 2 Σ_{i<j} b_i b_j F(|x_i−x_j|) ≥ 0 for integer vectors b (hypermetric inequalities).

What is new is the choice of windows. Previous three-dimensional certificates used either one window of points in general position (where, as a computation shows,
the congruence constraints of order ≥ 3 give essentially nothing) or no window at all. Here the windows are balls in a lattice, so that congruent subsets abound:

- lattice D₃ = {q ∈ ℤ³ : q₁+q₂+q₃ even}, points q/√6 (the face-centred cubic lattice with nearest-neighbour distance 1/√3; the unit vectors are the 24 third neighbours (2,1,1)/√6);
- W₁: |q|² ≤ 6 (43 points, 192 unit pairs, 1 856 041 independent sets);
- W₂: |q − (1,0,0)|² ≤ 5 (38 points, 168 unit pairs, 143 051 independent sets);
- W₃: |q − (½,½,½)|² ≤ 27/4 (44 points, 204 unit pairs, 924 153 independent sets);
- constraints: congruent independent subsets of sizes 3, 4, 5, in the same or in different windows, have equal probability (2 183 classes);
- eight inequalities of type (e) (four small collinear triples, four five-point configurations with nearly unit distances) and the identity (c);
- for the two-scale certificate, a fourth window W₄ at another scale: points q/√14 of the same lattice (unit vectors: the 48 vectors (3,2,1)/√14), |q|² ≤ 6 (43 points, 144 unit pairs, 5 442 940 independent sets), orders ≤ 4.

Floating-point values of the linear program: W₁ alone 0.148180 (orders ≤ 3), 0.146305 (≤ 4), 0.145524 (≤ 5); W₁+W₂ 0.143914; W₁+W₂+W₃ 0.142531; W₁+W₂+W₃+W₄ 0.141723. A fourth window at the same scale (35 points around a triangle centre) gave no further gain on top of W₁+W₂+W₃.

## What the verifier checks

A certificate consists of the windows, integer coefficients g_w(T) on subsets, the cuts with integer multipliers, and integers β, κ, γ (all divided by 2⁴⁰).
In exact rational arithmetic, except for step 4 which uses ball arithmetic:

1. μ_w = max over all independent sets S of W_w of Ψ_w(S) = Σ_{T⊂S} g_w(T) (all independent sets are enumerated);
2. subsets of size ≥ 3 with the same label have identical matrices of squared distances and coefficients summing to zero, hence Σ_w μ_w ≥ G₁δ + Σ_d C(d)F(d);
3. after subtracting multiples of (e): G₁′δ + Σ_d C′(d)F(d) ≤ Σ_w μ_w;
4. K(t) = Σ_d C′(d) sinc(td) − β sinc t − κ cos t ≥ γ for all t > 0 (covering of [0,T] with second-order Taylor bounds, explicit tail bound), hence Σ_d C′(d)F(d) ≥ δ²K(0) + γ(δ−δ²);
5. Q(δ) = (K(0)−γ)δ² + (G₁′+γ)δ − Σμ_w ≤ 0 with K(0)−γ > 0 and Σμ_w ≥ 0, so δ is below any B > 0 with Q(B) > 0.

For `cert_m3_twoscale.json`: K(0)−γ = 6.2103648, G₁′+γ = −0.7602968, Σμ_w = 0.0169858163, γ = −0.048105924, κ = −0.003592846, β = −4.779133112, T = 478.6; 8 366 185 independent sets; B = 141722637/10⁹.

For `cert_m3_main.json`: K(0)−γ = 6.7838733, G₁′+γ = −0.9339100, Σμ_w = 0.0047040533, γ = −0.049634845, κ = 0.006506741, β = −4.971541687, T = 485.7; Q(1/7) ≈ 0.000326 > 0.

## Checks performed

- Two separately written verifiers (python-flint/Arb and mpmath intervals, opposite enumeration orders) and a C program for step 1 return identical values.
- Soundness on an actual set (open balls of radius 1/2 on the fcc lattice of minimal distance 2): over 200 000 random isometries Ψ_w ≤ μ_w always, the class terms cancel on average, all cuts hold.
- Tampered certificates are rejected or yield weaker bounds; no tampering produced a value below the LP optimum.
- Third-party certificates rewritten in this format are reproduced: S. Galán's X₂₇ certificate gives 0.151585374 (claimed 0.15158538); the truth-mines derivative certificate gives 0.148429887 (claimed 0.148430).

## Caveats

Both verifiers were written by the same author. The reduction to periodic sets and facts (a)–(e) are standard but are stated, not formalised. The cut configurations come from the
truth-mines certificate (CC BY 4.0, adapting configurations of C. Crocker, doi:10.5281/zenodo.23887544); their validity does not depend on their origin, since (e) holds for every integer vector b.
