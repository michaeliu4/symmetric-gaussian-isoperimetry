# T114. A signed-support obstruction in arbitrary ambient dimension at late rank contacts

**Internal proof, Transport + Variations.** This assembles T110, T112, the scalar/contact and polarization ideas of Variations V41, V43 and V79, T108–109 and the subsequent refinements. It is independent of T107, T111, the full projective profile, first widths, Gaussian entropy, Edgeworth/threshold transfer V8 and any upper bound on the ambient-to-active rank ratio. The asymptotic result gives no effective dimension cutoff. It does not settle all contacts.

## 1. Statement and setting

Let d→∞, ambient dimension n=d+1, and let λ→0 be positive with d^{-1/2}=O(λ). There is no sequence of centrally symmetric chambers of volume and Gaussian perimeter satisfying

    δ=γ(chamber)−1/2=−λ/(3√π)+o(λ),      √π P=1−λ²/6+o(λ²),      (1)

stationary and even volume-stable, with H−u=b, |b|=O(λ) and U=Eu≥0, under the regularity inputs below. Here E denotes normalized Gaussian surface expectation, ν the outward unit normal, A=∇ν, H=tr A and u=x·ν.

In particular take a sequence of first lower departures or contacts on the winning-rank-k arc, k→∞, k≤n, larger mass v∈[τ_{k,k+1},τ_{k−1,k}], P=j_k(v), pressure in the larger chamber H−u=−b with 0<b≤b_k(v). The two adjacent rank comparisons give (1) for the complement with λ=k^{-1/2} (see R6 and T107's rank scales, or the central χ expansion), and b=O(λ). A nonconvex larger chamber forces U>0 in the complementary orientation by S6, so is excluded. This implication is about the specified minimizer and pressure, not every possibly coexisting pressure at a corner.

**Regularity inputs.** Smooth compact regular boundaries suffice. For Gaussian perimeter minimizers use the established regular-locus hypotheses of S6/V9, T31 and T109: ordinary admissible integration and even mean-zero stability on the regular part, compact exhaustion cutoffs χ with E(1+q)|∇χ|²→0, polynomial and small Gaussian tails for the drift tests, and the regular-nearest-foot property for the normal volume upper bound. Here q=|A|² and E(1+|x|²)q<∞ in each fixed dimension by S6. For the localized drift of a truncated convex primitive, use also the E|Dχ|²→0 exhaustion of T109A (bounded local area growth and singular codimension >4, including any exceptional origin in high dimension); this need not be the same sequence. No E q² bound is assumed. The same argument works whenever these regularity and cutoff properties are supplied. We use the established planar half-mass gap >1/√π via T110B; no convex-slice argument is used for a signed chamber.

Write D=Δ_Σ−xᵀ·∇, L=D+1+q and Q(f)=−E f Lf. The stability condition is Q(f)≥0 for even Ef=0, componentwise for vector/tensor fields. With s=√q, K=|∇A|²−|∇s|² and t=|x|², the scalar, vector and intrinsic tensor identities are

    D x=−x−bν,     Dν=−qν,     D A=(1−q)A+bA²,     Lu=2u+b,
    D t=2(d−t−bu),     |∇t|²=4(t−u²).

Let X=1−Eq, V=Var s, m=Es, a=tr A³/s³, z=tr A⁴/q² with zero ratios at s=0, Z=E q z. Define the scale

    B=|X|+V+Z+λ².

## 2. An angular frame and the signed bootstrap

We give full estimates needed when b√d is not bounded. The radial drift gives E e^{r|d−t|}≤2 exp(C(|b|√d r+d r²)) for 0≤r≤1/8: apply stationarity with e^{±r(t−d)}, bound |u|≤√t≤√d+(t−d)/(2√d), rearrange the two log derivatives and integrate. As in R34 the favorable cutoff derivative on the increasing exponential in t justifies the estimate by truncation. Consequently E(t−d)²=O(d), and outside the shell |t−d|≤√d log d all fixed radial polynomial costs decay faster than every inverse power of d. Also |E(t−d)|=|bU|=O(λ√d). For each unit v, E x_v⁴=O(1) by D x_v² and D x_v⁴ and Cauchy.

Use the T110 Hilbert-space unit vector Ψ=(cos θ·xxᵀ/t,sin θ), θ=θ(√t) equal to π/2 below √d/2 and zero above √(d/2), |θ′|≤C/√d. Its angular energy e=|∇Ψ|² is bounded, and equals 2(d−|xᵀ|²/t)/t on the shell. Hence

    E(e−2)=O(λ/√d+1/d),    E(e−2)²=O(1/d),
    sup_x |⟨E(gΨ),Ψ(x)⟩|≤(C/d)√E g².                           (2)

The latter is an operator norm estimate on the matrix part by the fourth moment of x_v and Cauchy; the scalar projection is exponentially small. Write fᶜ=f−Ef, including on tensors. Then Q(Ψᶜ)≥0 first gives Eq≤1+o(1). A scalar cutoff equal to one off the shell, vanishing on its half-sized concentric shell and of gradient O(1/log d), centered in ordinary stability, gives E[q;off shell]=o(1).

The proof of T110A now gives E s³=E s+o(1), E K=o(1). Explicitly Q((χsΨ)ᶜ)≤−Eχ²K+|b|Eχs³+Eq|∇χ|²+o(1)(1+Eχs³), whereas the mixing against Ψᶜ equals Eχs−Eχs³+o(1)(1+Eχs³). This uses Ψ·∇Ψ=0, (2), and E q|e−2|→0. Cauchy for centered tests first bounds Eχs³ and then gives the claims after cutoffs. Thus q is uniformly integrable. By T110B, s→1 in L²: the proof uses N₀=(q−√(tr A⁴))^{1/2}, with |∇N₀|²≤C K by the signed Codazzi bound. Vanishing EN₀ would concentrate almost all normals in a two-plane by the even tensor test s(Π−E(sΠ)/m), Π=A/s+a ν⊗ν; set sΠ=0 at zeros. This contradicts the planar half gap. Otherwise stability makes N₀ concentrate away from zero, and the cutoff D log s identity on N₀>ε and s<R gives Eq→1. Now E(s−1)²(s+1)→0. This invocation of T110B needs only the stated radial tails, not bounded b√d or a support lower bound.

## 3. Signed normal comparison

For α_i=κ_i/s the normalized signed principal curvatures, use the V43 scalar factor with the sign of b reversed:

    Y_α(s,b)=∫_ℝ(π^{-1/2}−b sgn(t)/2)e^{−t²/2+bt} ψ(αs t)^{1/α²} dt,
    ψ(z)=(1+z)_+ e^{−z},              Y=Σ α_i² Y_{α_i}(s,b).

At α=0 use e^{−s²t²/2}; at s=0 set Y to the common factor value. The weights on the normal integrals are nonnegative for large indices. The outward and inward cut-normal volume bound and weighted AM–GM give

    P−bδ≥1/√π + P(1−EY).                                      (3)

Indeed the combined left volume contributions before multiplying by P on the Jacobian side are (1/√π−b/2)(1/2−δ)+(1/√π+b/2)(1/2+δ). The factors are uniformly bounded, continuous on bounded parameter ranges, and Y_α(1,0)<1 if α≠0 by the χ peak calculation in V43 (reflect t for α<0). With s→1 this shows Z→0: the total α_i² weight of |α_i|≥ε must vanish in mean, then use uniform integrability of q. Thus B→0.

By V43 §1, uniformly as (s,α,b)→(1,0,0),

    Y_α(s,b)=√(2/(1+s²))−α²/12−b²/4+α b/12+o(α²+b²).            (4)

Both signs are allowed by reflection or the stated derivative proof. The spectral concentration needed to integrate this expansion is established next.

## 4. Separating the leading curvature derivative

Order |κ₁|≥⋯≥|κ_d|. For a fixed large integer R put w_i=(1−(i−1)/R)_+, M²=Σ w_i κ_i², N²=q−M², c=EM and J=EM³. Use M as the convex weighted Ky Fan norm from T108A. In particular c²≤EM²≤√R √(Eq·Z), and J=O(1). Write

    D(M²/2)=|∇M|²+(1−q)M²+b Σw_iκ_i³+E_R

with E_R the nonnegative measure coming from M times its convex Hessian. At ties use an actual limiting subgradient, with weights averaged in blocks of equal absolute value by invariant full-matrix smoothing. Both the M and N drift equations use the same weights, as detailed in the T108 addendum. Also |Σw_iκ_i³|≤M³. Put D₀=|∇A|²−|∇M|². The key bounds are

    D₀≥2.995|∇N|²,       |∇N|²≤C K.                            (5)

Here is the T108A Codazzi calculation. In derivative direction j the diagonal derivatives v_i=∇_j A_{ii} cost Σ(1+2[i≠j])v_i² in the symmetric tensor. Let p_i=w_iκ_i/M, l_i=(1−w_i)κ_i/N. Then (p·l)²≤(1−|p|²)(1−|l|²), |l_j|²≤2/R, l₁=0, and p_j²≤1/2 for j>1. The squared dual norm of l relative to the indicated cost minus (p·v)² is

    (|l|²+2l_j²+(p·l+2p_j l_j)²/(3−|p|²−2p_j²))/3 ≤ 1/3+O(R^{-1/2}).

For j=1 use l₁=0 even with a degenerate first coordinate; otherwise the denominator is ≥1. This proves the first assertion on taking R sufficiently large. For the second write N=s N(A/s) and use N²≤q−κ₁², s²|∇(A/s)|²=K and the signed Codazzi inequality. At zeros use the a.e. zero-gradient rule.

As in T112, apply Q to (MΨ)ᶜ, Ψᶜ and M−c. In cutoff-limit notation this gives

    0≤Q(Ψᶜ)≤C B,
    0≤Q((MΨ)ᶜ)≤−∫E_R+|b|J+E(e−2)M²+O_R(B^{1/4}/d),
    |E(q−1)M|≤|E(e−2)M|+O(1/d)+√{Q(Ψᶜ)Q((MΨ)ᶜ)},
    2Var M+∫E_R≤|b|J+2c E(q−1)M+c² X.                        (6)

The uncentered mixed term is E M(e−1−q), and (2) controls the centering errors by E(1+q)M=O(1). All inequalities follow first with χM then by the capacity cutoffs, as in T112; the labels Q denote limits or common convergent subsequences when necessary.

Initially E|e−2|M²≤C_R √(B/d)+o(B), using E[M⁴;s≤2]≤4R Z, the uniform o(1) bound on |e−2| in the shell at s>2, and Hölder with E s³ off it. Thus (6) gives

    |E(q−1)M|≤C_R[B^{1/4}/√d+B+√(λ B J)].

On s≤2 use M³≤C_R(qz)^{3/4}; on s>2 use M³≤(4/3)(q−1)M. The negative part of (q−1)M costs O_R(B^{3/4}) by Cauchy. Hence J≤C_R(B^{3/4}+√(λ B J)), so J=O_R(B^{3/4}). It follows that Var M+∫E_R=O_R(B).

**Recenter the angular error.** Expand M²=(M−c)²+2c(M−c)+c². Then

    E(e−2)M²=o(B),      E(e−2)M=O(B).

For the first term of the expansion use the shell supremum o(1) times Var M and super-polynomial tails by E s³. The next term is O_R(B^{3/4}/√d), and the last O_R(B^{1/2}λ²). The linear estimate follows by the same centering and Cauchy. Returning to (6) gives

    Var M+∫E_R=o(B),       E|q−1|M=O_R(B^{3/4}).                (7)

This is uniform even when d and λ^{-2} are comparable; it does not use a favorable orientation or estimate of U.

## 5. Saturation at the profile scale

Set A₀=E q a. The following two estimates hold with error o(B):

    EY≤1+X/4+.45V−Z/12−b²/4+b A₀/12+o(B),                      (8)
    0≥X+1.805 V+b A₀+c₀ E[D₀/(1+N)]−o(B),                     (9)

where c₀>0 is absolute. We include details of the integration, since neglecting a possible curvature spike here would invalidate the proof.

For (8), integrate (4) using √(2/(1+s²))≤1−(s−1)/2+.20(s−1)² (the elementary V43 parabola). Since 1−m²=X+V, the average of the latter is 1+X/4+.45 V+o(B). Near s=1, the event of any fixed positive lower bound on M costs o(B) by (7) and c→0. There use the uniform scalar bound. Otherwise all normalized eigenvalues are small, and the replacement of z and a by q z and q a in the angular expansion costs at most O(εB) on |s−1|<ε. Off that central interval, E[(1+q)1_{|s−1|≥ε}]=O_ε(B). Moreover E[q z; |s−1|≥ε]=o(B): on bounded s separated from zero use (7) and then send the cap on M to zero; for s near zero use the factor q, and for s large split into M≤ρs (where z≤ρ²) and M>ρs (q mass o(B) for fixed ρ). The cross term with b and the b² term are then negligible there. Replacement of Y by the untilted diffuse factor outside the central interval costs o(B) by continuity on bounded s away from zero, uniform convergence as s→0, and the bounded factor times the probability O(B/L²) for s>L. Sending the fixed cutoffs to their endpoints gives (8).

For (9), fix 0<ε<1, F=√(N²+ε²), G=2√F. From the N equation by subtraction and (5),

    D F ≥ (1−q)N²/F + b Σ(1−w_i)κ_i³/F
          +1.99|∇G|² + c₀ D₀/(1+N) − E_R/ε.

Indeed the gradient part is (D₀−|∇F|²)/F, |∇F|≤|∇N|, and one can take c₀=.001 by (5). The cubic term before b is absolutely bounded by √(tr A⁴) via Cauchy. Its integral equals A₀+o(√B) in successive limits (sequence first, then ε↓0): on a central s range the omitted w part costs J/ε=o_ε(√B), and s/F→1 as M→0 and ε↓0. On s outside [1/2,2] the two integrals cost O(B) by E[q z] and the q mass there. On the bounded central range use Cauchy, the q z bound and convergence in probability to account for s/F−1 at fixed ε. Thus the integrated pressure contribution is b A₀ to error o(B). The defect costs o_ε(B). Integrate with cutoffs and use stability on G−EG (E|∇N|²<∞ suffices). This leaves

    E[(1−q)N²/F+1.99(1+q)(G−EG)²].                            (10)

We need a lower bound X+1.805 V−o(B). On s≤L fixed and large, the expression can be replaced after integration by

    E[(1−q)s+1.99(1+q)(2√s−2√m)² ; s≤L]

to error O_L(√ε B)+o_{ε,L}(B). In fact for either f(y)=y²/√(y²+ε²) or f(y)=2(y²+ε²)^{1/4}, the difference f(N)−f(s) equals its constant value at (s,M)=(m,c) plus o_{ε,L}(√B) in L² on s≤L. On |s−1|≤1/2, M≤1/4, use Var M=o(B) and the O_ε(c²) derivative of f(√(s²−c²))−f(s); on the rest use O(B) probability, continuity for small M and o(B) probability for M above any fixed positive threshold. The first constant is o(1) against the O_L(B) mean of 1−q there; the second cancels in centering. For the G mean one uses Taylor on the central region and E[(1+s);s>L]=O_L(B). Replacing the resulting f(s) by its ε=0 version uses C¹ convergence around 1 and uniform O(√ε) convergence on [0,L], again with centering and O(B) exceptional probability.

Subtract m(1−q)+(1−m²)(s−m), of full mean mX. The remaining quotient by (s−m)² on the bounded range is

    1.99·4(1+s²)/(√s+√m)²−(s+m) ≥ 1.805

eventually, by the elementary lower bound 1.81 at m=1 in V43 §2. For s>L and M≤s/2 the original (10) dominates this same affine subtraction plus 1.805(s−m)² by its positive cubic leading term, since N≥√3 s/2. On s>L and M>s/2 the q mass is o(B) by (7); the integrand is bounded below by −C(1+q) by completing a square in √F. This proves (9) on sending ε↓0, and in particular retains the fixed positive D₀ cost.

Combining (1), (3), (8) yields

    X+1.8 V ≥ (2λ²−4bλ+3b²+Z−b A₀)/3−o(B).

Subtract from (9) to obtain

    .005 V + c₀ E[D₀/(1+N)] + 2(λ−b)²/3
       + E[q Σα_i²(α_i+b)²]/3 ≤ o(B).                       (11)

Here Z+2b A₀+b² equals the final weighted square before division by 3 up to b²X=o(B). First B=O(λ²), since otherwise the weighted square implies Z=o(B), V=o(B), and the two bounds on X force |X|=o(B), contrary to the definition. Therefore

    b∼λ,   V=o(λ²),   E[D₀/(1+N)]=o(λ²),    E[q Σα_i²(α_i+b)²]=o(λ²).

In particular E[(1+q);s>2]=o(λ²), and

    E[‖A²+bA‖² ; s≤2]=o(λ²)                                   (12)

by multiplying the square by bounded s² and accounting for b(s−1). Also E|q−1|M=o(λ^{3/2}), because (6) gives |E(q−1)M|=O(λ²) and the negative part is o(λ^{3/2}) by V=o(λ²), 1−m²=O(λ²) and EM²=O(λ).

## 6. Freezing one eigenvalue and concentration on rare events

For any fixed C, testing D M≥(1−q)M−|b|M² against min(M,C√λ) gives

    E[|∇M|²; M≤C√λ] ≤ C√λ E[|q−1| M+|b|M²]=o(λ²).             (13)

For a precise integration near singularities use the convex primitive Φ of this test, Φ(0)=0. The drift inequality for DΦ(M) has the stated gradient term, and 0≤Φ(M)≤C√λ M makes EΦ(M)Dχ→0 along the second-order cutoff exhaustion of T109A. The chain rule at the threshold is harmless by the a.e. zero-gradient rule.

Choose C with c≤C√λ/2. As in T109B, shrink only the largest magnitude |κ₁| down to min(|κ₁|,max(C√λ,|κ₂|)), preserving its sign, and radially project the resulting matrix to the closed Frobenius ball of radius 2. Call this B₁, extended by B₁ν=0. This continuous spectral rule is Lipschitz: the eigenvalue derivative has norm ≤√2 and the divided differences for eigenvectors have magnitude ≤1. The integrated estimates are

    E‖A−B₁‖²=o(λ²),       E|∇^{intr} B₁|²=o(λ²),
    E|∇^{amb} B₁|²=O(λ²),     E tr B₁⁴=O(λ²).                  (14)

Indeed E[M²;M>C√λ]≤4 Var M=o(λ²); the final projection costs o(λ²) on s>2. For intrinsic derivatives, D₀ controls all Codazzi entries except C_{111}: the j>1 blocks retain at least one-third of their norm by p_j²≤1/2, while in the first block subtracting (p·v)² retains at least 2Σ_{i>1}v_i². When the largest magnitude is clipped its derivative in the C_{111} direction vanishes. On ties of the two largest magnitudes p₁²≤1/(1+w₂)<.6 and D₀ controls all entries. Otherwise M≤√R C√λ when no clipping occurs, so (13) covers the missing derivative. The radial projection pays the factor 1/(1+N) since the first clipped tensor has norm ≥N. The ambient extra energy is 2 tr(A²B₁²)≤2 tr A⁴ on s≤2 and ≤8q otherwise. Thus (14) follows. Furthermore on **any** events of probability tending to zero,

    E[|∇^{amb} B₁|² ; event]=o(λ²),                           (15)

because tr A⁴≤2‖A²+bA‖²+2b²q and (12) applies on s≤2.

Write T=E xνᵀ, S=E ννᵀ. By the ordinary even Poincaré bound on B₁ and (14), E‖A−EA‖²=O(λ²). Integration gives EA=T+bS, E xxᵀ=I−S−bT, T symmetric. Thus E‖A−T‖²=O(λ²), tr T⁴=O(λ²) by Jensen on B₁, and

    1+O(λ²)=tr T²+2b tr(TS)+O(λ²),
    0≤E|ν−Tx|²=1−tr T²−tr(T²S)−b tr T³.

Using |tr(TS)|≤√tr(T²S), |tr T³|≤√(tr T² tr T⁴) yields

    tr T²=1+O(λ²),    tr(T²S)=O(λ²),   E|ν−Tx|²=O(λ²),
    ‖S−T²‖_* = O(λ²).

The last follows by expanding E(ν−Tx)⊗(ν−Tx)=S−T²−TST−bT³. By (12), (14) and boundedness of B₁,

    E‖B₁²+bB₁‖²=o(λ²),     ‖T²+bT‖=o(λ),    tr T³=−λ+o(λ).

Indeed E B₁²−T² is a sum of E(B₁−T)² and two cross terms bounded by ‖T‖_op O(λ)=o(λ). Then pair with T in Frobenius norm.

For each fixed ε>0 apply even Poincaré to (|B₁−T|−ε/2)_+. Its gradient is supported on an event of probability O_ε(λ²), so (15) makes the variance o(λ²), and the squared mean is absorbed by its second moment times that vanishing probability. Thus

    E[‖A−T‖² ; ‖A−T‖>ε]=o(λ²).

Consequently E[‖A−T‖² ; event]=o(λ²) on events of probability O(λ²), by first splitting at any fixed ε and then sending ε↓0. The same Poincaré argument for |ν−Tx| works because the squared gradient is bounded by 2‖A−T‖²+2|Tν|², and |Tν|²≤‖T‖_op²=o(1). We obtain

    E[|ν−Tx|² ; |ν−Tx|>ε]=o(λ²)                              (16)

for every fixed ε. No logarithmic Sobolev input is necessary.

## 7. Polarizing away the unbounded support

We finish with Variations' test. Set f=ν·Tx, W=|Tx|². We have

    E|∇W|² ≤ 8 E|(T²+bT)x|²+8 b² E|ν−Tx|²=o(λ²)

by the bounded covariance of x and the bound for T²+bT. Since EW=1+O(λ²), stability implies E(W−1)²=o(λ²). Then f−1=(W−1−|ν−Tx|²)/2 gives E(f−1)²=o(λ²), using |f−1|≤|ν−Tx| on the exceptional set in (16), and splitting at ε↓0. Likewise

    E(T:A−tr T²)²=o(λ²)

by 2(T:A−tr T²)=q−tr T²−‖A−T‖² on ‖A−T‖≤ε, V=o(λ²) there, and the corresponding rare-event estimate above.

Thus Y=(L−2)f=2(T:A−f)−bν·Tν has Var Y=o(λ²) and EY=b tr(TS). The equation follows from D applied to x_iν_j and the mean from EA=T+bS. Indeed E(ν·Tν)²≤tr(T² S)=O(λ²). Self-adjointness with (L−2)u=b gives b E f=E uY. The tests are justified by E(1+|x|²)q<∞ per dimension and the stated regularity. Since 2 Var u≤XU²+bU by the centered dilation test, we obtain

    b(tr T²−U tr(TS)) = Cov(u,Y) = o(λ(1+λU)).

The left side is (1+o(1))λ(1+λU) since tr(TS)=tr T³+o(λ)=−λ+o(λ) and U≥0. This is impossible, proving the signed late-contact obstruction (1) in every ambient growth regime. No conclusion at fixed moderate k or without the stationarity, stability, regularity and orientation assumptions is asserted here.

**Independent internal checks.** Rank and the coordinator cold-read the recentered angular norm, signed pressure/cubic squeeze, the rare-event stability argument and final support polarization. The proof is conditional on the stated regularity/nearest-foot and planar gap inputs. Its role is to exclude the nonconvex branch of the specified large-rank comparisons; no exact moderate-rank or full ambient profile is claimed.
