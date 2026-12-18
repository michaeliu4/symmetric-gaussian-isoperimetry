# T115. One-sided signed exclusion at all central mass scales and the global pressure dichotomy

**One-sided extension of [T114](T114-SIGNED-LATE-CONTACTS-WITHOUT-AMBIENT-RATIO.md), no effective cutoff.** This combines the shifted comparison with a dimension bound on the signed cubic moment. It does not require monotonicity or a rate assumption on the pressure in the signed obstruction. The global application to actual minimizers uses concavity and G029 separately.

## 1. One-sided statement

Use T114 notation and regularity throughout. Let d=n−1→∞, δ≤0 tend to zero, H−u=b≥0 with b→0, and U≥0. Write

    h=1/√d,     τ=−3√π δ,     λ=max(h,τ),     ρ=max(λ,b).

There is no sequence of such even stable stationary chambers with

    √π P ≤ 1−τ²/6+(λ−τ)²/18+o(λ²).                           (115.1)

In particular this excludes P≤min_{1≤j≤n} j_j(1/2−δ) with the specified orientation, including any deficit from the proposed minimum, in any ambient growth regime.

To see the implication choose j−1=⌊λ^{-2}⌋≤d, x=(j−1)^{-1/2}=λ+o(λ). By the central χ expansion (R3/R6), the median radius squared is j−2/3+o(1), and the peak is (1+x²/12+o(x²))/√π. Thus the median radius is √(j−1)+x/6+o(x), and the radius at volume 1/2−δ is √(j−1)+x/6+τ/3+o(λ), since the density tends uniformly to 1/√π over this shrinking interval. The logarithmic loss from the mode is (x/6+τ/3)²+o(λ²), by the first two log derivatives. This gives (115.1). Rounding the real optimal rank loses o(λ²). No adjacent-switch theorem is needed for this implication.

## 2. Dimension-corrected saturation

In T114 §§2–5 take B=|X|+V+Z+ρ² and replace λ in order estimates by ρ. All uses through (9) require only d^{-1/2}=O(ρ), |b|=O(ρ), δ→0 and limsup √πP≤1. In particular T110B uses only the upper perimeter limit for the two-plane obstruction. The angular frame test and the recentering in (7) continue to hold because |b|/√d+1/d=O(ρ²). For the ordered terms in (5), ties are differentiated a.e. via ordered representatives (the tied absolute principal values have the same a.e. derivative on their coincidence set); the drift subgradient uses the same block-averaged weights for both equations. In (3), use EY≥(1/√π+bδ)/P; the numerator is positive and the upper bound on P is sufficient. This gives

    EY ≥ 1+τ²/6−bτ/3−(λ−τ)²/18+o(B).

Subtract (8) from this lower estimate and use (9). With A₀=E q a one obtains

    X+1.8 V ≥ (2τ²−4bτ+3b²+Z−bA₀)/3−2(λ−τ)²/9−o(B),

    .005 V+c₀ E[D₀/(1+N)]+2(τ−b)²/3
       + E[q(z+2ba+b²)]/3 ≤ 2(λ−τ)²/9+o(B).                 (115.2)

First B=O(λ²): if B/λ²→∞ on a subsequence, then b²=o(B) and V=o(B), and Z=o(B) since z≤2(z+2ba+b²)+2b². Thus |X|=o(B) by (9) and the first line here, impossible. At points s>0, z≥h² and |a|≤√z. Therefore

    z+2ba+b²=(√z−b)²+2b(√z+a) ≥ (h−b)_+².

The factor Eq in the averaged lower bound differs from one by O(λ²). The scalar expression

    2(τ−b)²/3+(h−b)_+²/3

has minimum 2(λ−τ)²/9 at b_*=(2τ+λ)/3, and exceeds it by at least 2(b−b_*)²/3. From (115.2) it follows that

    b=b_*+o(λ),     V+E[D₀/(1+N)]=o(λ²),
    E[q(z+2ba+b²−(h−b)_+²)]=o(λ²).

Consequently

    E[q Σα_i²(α_i+λ)²]=o(λ²).                                (115.3)

For τ≥h this follows directly from b=λ+o(λ). For τ≤h we have λ=h, b≤h+o(λ), b≥λ/4 eventually, and

    (√z−b)²−(h−b)_+² ≥ (√z−h)²−2(b−h)_+(√z−h).

The last error integrates against q to o(λ²) since Z=O(λ²), proving both E q(√z−h)²=o(λ²) and E q(√z+a)=o(λ), hence (115.3).

## 3. Signed obstruction

Now apply T114 §§6–7 with the following replacements. The small spectral square is ‖A²+λA‖² on s≤2 by (115.3); all differential equations and first variation identities still use the actual b. In (13) the right hand side is o(λ²) because |b|≤2λ eventually and the last estimate in §5 of T114 uses V=o(λ²). The clipping, derivative concentration (14)–(15), and rare-event Poincaré steps use tr A⁴≤2‖A²+λA‖²+2λ²q, giving

    ‖T²+λT‖=o(λ),     tr T³=−λ+o(λ),     tr(TS)=−λ+o(λ).

In the estimate on ∇W use T²+λT, not T²+bT. The final affine polarization retains b:

    b(tr T²−U tr(TS))=Cov(u,(L−2)f)=o(λ(1+λU)).

But the left side is (1+o(1))b(1+λU), b≥λ/4, U≥0. This contradiction proves (115.1). The short corrected-tensor variant must use the spectral λ in its correction if applied here; the argument above uses the rare-event version so that no such convention is required.

## 4. Consequence for actual minimizers, separately using G029

Let n_j→∞ and v_j>1/2 tend to 1/2. Every sequence of actual prescribed-dimensional minimizers for these masses is eventually convex in the larger chamber, in the sense of the S6/G029 classification inputs. Here and below assertions about representatives are up to Gaussian null sets. This claim does not force the essential ranks to diverge.

Indeed write I_n for the prescribed profile and I∞=inf_n I_n. Orient each larger chamber with H−u=−b_j. By the supporting first variation of the concave symmetric profile, −b_j is a supergradient. The strict maximum at half (for example by the ordinary constant normal test I_n″≤−1/I_n in the usual support sense) gives b_j>0. If the larger chamber is not convex, then its complementary orientation has U≥0 by S6. For a subsequence b_j→0, T115 §§1–3 give a contradiction since P=I_{n_j}(v_j)≤min_{k≤n_j}j_k(v_j).

The remaining alternative along a subsequence is b_j≥ε>0. For each fixed v>1/2 and all sufficiently large j,

    I∞(v)≤I_{n_j}(v)≤I_{n_j}(v_j)−ε(v−v_j).

For each fixed M≤n_j, I∞(v_j)≤I_{n_j}(v_j)≤I_M(v_j). Let j→∞ and then M→∞; continuity gives I_{n_j}(v_j)→I∞(1/2). Thus I∞ has right derivative ≤−ε at half, so all off-half supergradients on the larger side are ≤−ε. Each G029 dimension-free winner has pressure ≥ε and by the ordinary trace cap R27 has essential rank at most 4/ε² (the slab case is harmless). Hence I_n=I∞ at all masses for n sufficiently large by padding, symmetry and continuity. Each minimizer in the sequence is itself an off-half dimension-free winner there, hence convex by G029. This excludes the other alternative.

If no finite-dimensional chamber attains I∞(1/2), the same argument rules out b_j≥ε for any choice of minimizing pressures, since the uniform finite attainment above would include half. Thus b_j→0. The small-pressure convex theorem V43–44 then applies to the convex essential factor, provided its stated compactness and regularity hypotheses hold as in S6. It gives the proposed exact value through the pressure comparison, without an effective dimension cutoff: if the essential rank is r≤n, then

    P+b(v−1/2) ≥ min_{k≤r} sup_s [j_k(s)+b(s−1/2)]
                ≥ min_{k≤n} j_k(v)+b(v−1/2).

This last application is conditional on the absence of a finite half winner and the indicated V43–44 hypotheses. The converse large-pressure branch does not by itself give exact values, and this is not a solution of the full prescribed-dimensional problem.
**Independent internal check:** the coordinator verified the rounded-rank Gaussian mass expansion, the dimension-corrected completion of squares, the spectral saturation at the dimension floor, the reuse of the signed tensor polarization, and the concavity/finite-attainment pressure dichotomy. The eventual convexity claim concerns high-dimensional sequences approaching half mass. Exact eventual profiles in the final paragraph are conditional on the finite half-winner exclusion, which has not been proved.
