# V073. Rank thirteen, central rank-six pressures

**Scope.** Under the hypotheses of G097/G93 for χ₆ contacts (including the analogous nonround lower-knot winners with the same pressure bounds), exclude effective rank 13 with $.41\le b\le.43$. This is a spectral-and-angular contact test, not an arbitrary-set lower bound and not the remainder of the rank-13 comparison.

Use Geometry's G94 test verbatim with the following data and the [companion integer arrays](V073-chi6-rank-13-middle-replay.py). The angular observable and field are V69 with $e=.20,\zeta=.4,\mu=.35,z=4.4$ as in G94. No support derivative extension is required here. The only change in the input inequalities is to use **R115 at the upper endpoint** of each row for $C_*\ge 3-Eq$, rather than R113 at the lower endpoint: G097 gives $P/(1-m)\ge1.305$ as required (at the lower knot it exceeds 1.305011, and the candidate hazard increases). Use R111 for $r\le19.6$ and R112 for $u\ge h$. Both strips have $\omega_0=0$ in the usual G93 chord.

    n     b₀      b₁      h       C*        Uc     U*     D₀
    13   .41     .42     2.08    2.271     3.5    3.69   .27
    13   .42     .43     2       2.306     3.5    3.69   .27

In the arrays, the two extra fields after $k$ are zero. The curvature multiplier is $v=.00002$ and $k>0$ in each row. The field $\eta_r$ multiplying the radial divergence may have either sign; the first number of the final output list records its coefficients and is **not** a positivity requirement. All 54 scaled entries have moduli $<1.32$. The row-dependent angular data obey G94's transfer bounds: already $|s|<2.56, |s'|<1, |rs'|<2.13$ imply $|\phi|<4, |r\phi'|<18, |\Psi|<.12,|\Psi'|<.14,|\psi|,|\psi'|<.007$ by the triangle inequality with $L<3.3$, hence its remaining sensitivity estimates hold. In particular $|a|<2\cdot10^3$, $|c|<4$ in the notation of V69, so the same $10^{-17}$ Taylor bounds and $10^{-6}$ scalar subtraction suffice.

Running the G94 verifier with exactly the new rows, the normalized spectral coefficients exceed $2.20\cdot10^{-6}$, and both support-price margins exceed $9.99\cdot10^{-9}$. The normalized v coefficients equal $.00002$ and the normalized angular lower coefficients exceed $.00001008$ and $.00001117$ respectively, subdivision depths at most 7 and 6. Hence G94's corrected pointwise comparison is positive against its nonpositive integrated expectation. As before this uses a substantial exact rational certificate.

**Audit:** Geometry and the coordinator independently reran both exact strips with matching output. This covers only the middle pressure range; the complementary intervals are in [G102](G102-CHI6-CONTACT-EXCLUSION-RANKS-THIRTEEN-TO-TWENTY.md).
