# S091. Compress the noncommuting tensor inequality to one scalar spectral variable

Stability's S80, conditional on the same compact stationary even-stable setting as [G079](G079-LOEWNER-SHAPE-NORMAL-COVARIANCE-SANDWICH.md). The coordinator checked the normal-residual centered test, congruence, trace square bound and interpolation of the noncommuting cost. Numerical pressure ranges are still to be established; no contact exclusion is asserted.

## S80. Joint covariance/normal spectral compression without a commutativity hypothesis

Here T=E xνᵀ=EA+bS is the shape tensor, S=E ννᵀ the normal moment (T92 uses S for our T), and C=3−Eq. Let Σ be a smooth compact centrally symmetric stationary ordinarily even-volume-stable convex core in ℝⁿ, with H=u−b, b>0. All matrices are positive definite where inverses are taken: S is positive definite by the normal map, hence T is by convexity. Put
    B=T⁻¹ᐟ² S T⁻¹ᐟ²,   D=(C−2)/b.
Then
    D≥1/U>0,      tr(TB)=1,     tr(TB²)≥D.                             (80.1)
Moreover, for b₀≤b≤b₁<2 with b₀>0,
    L=(D I+2I/b₀−2B)⁻¹   ⪯ T ⪯    G=(B+B⁻¹−b₁I)⁻¹.                  (80.2)

**Proof.** Pair the coordinate drift (Dγ+1)x=bν against x and ν, using Dγν=−qν, to get E xxᵀ=I−S+bT and E(q−1)xνᵀ=−bS. Pairing on gradients instead gives T=EA+bS. The centered dilation Q(u−U)≥0 gives 1−Eq≥b/U+2Var(u)/U². For the last trace bound in (80.1), let h=ν−S T⁻¹ x. Then E hνᵀ=0, and summing even stability of the entries h_iν_j yields
    0≤E(|∇h|²−|h|²)=Eq−1+b tr(S T⁻¹ S).
Indeed the form E(∇f·∇g−fg) pairing any g with x gives −b E gν, and |∇ν|²=q. This is S2 and requires no extra line.

Cauchy yields I−S+bT⪰T S⁻¹ T, hence T⁻¹⪰B+B⁻¹−bI. In the opposite direction, even stability summed over the entries of (x·v)ν−Tv gives
    C T²−b[T+TS+ST]⪰0,
because the uncentered form is −bT and E(1+q)xνᵀ=2T−bS. Conjugate by T⁻¹ to obtain
    (S+I/2)T⁻¹+T⁻¹(S+I/2)⪯(C/b)I.
The inverse of X↦PX+XP for positive P preserves order, by integrating exp(−sP)X exp(−sP) over s≥0. Thus T⁻¹⪯(C/b)(I+2S)⁻¹, i.e. T⪰(b/C)(I+2S). Conjugate this last inequality by T⁻¹ᐟ² to conclude T⁻¹⪯(C/b)I−2B. This proves (80.2).

**A scalar continuum suffices for every rank.** The noncommuting cost tr T² is at most tr[(L+G)T−LG], since tr[(T−L)(G−T)]≥0. Diagonalize B and write β for an eigenvalue, r for the corresponding diagonal entry of T, l=(D+2/b₀−2β)⁻¹ and g=(β+1/β−b₁)⁻¹. Then l≤r≤g, Σrβ=1 and Σrβ²≥D. Suppose A is any constant, η,δ are real with δ≥0, and γ(D) is affine. To prove
    a:=‖T−(tr T)I/n‖²_F ≤ A
it suffices to check
    n[(g−η)²−γ(D)gβ+δgβ²]+γ(D)−δD ≤ A                             (80.3)
for all β>0 with
    3β+1/β−b₁−2/b₀ ≤ D.                                             (80.4)
In fact the scalar left side with g replaced by l attains its maximum, at fixed D, at an endpoint of (80.4): substituting β=(D+2/b₀−1/l)/2 gives n[l²+δ/(4l)] plus affine terms in l, which is convex. At either endpoint l=g. The left side of (80.3) interpolated linearly between l and g now has the same upper bound for every r; the interpolant replaces r² by (l+g)r−lg. Sum, use the trace bound, and (80.1) yields ‖T−ηI‖²_F≤A, slightly stronger than the stated bound. This argument never asserts simultaneous diagonalization of S and T.

For fixed β the test (80.3) is affine in D, so for a known upper bound D≤D* one may check D* and the lower endpoint in (80.4), or its maximum with a convenient lower bound for D. This leaves only single-variable rational inequalities. The tensor cost is the precise degree-two spherical obstruction in T92; the extra trace bound in (80.1) penalizes configurations in which the normal variance concentrates on the largest axes of T.
