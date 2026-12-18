# T107–108. Bounded mean support at signed nonconvex late contacts

**Internal audit and scope.** Rank separately cold-read T107 (shell Taylor bound, signed outward leg, and adjacent peak cancellation) and T108 (weighted clipping, signed tube and relative tails). The result remains conditional on the cited T31/T35–40 sweepout/width, B038/T99 initialization, V9 regular cutoffs, and V41's finite-coordinate contradiction using Milman's planar theorem at half; V42 alone does not provide the latter. The non-effective reduction only bounds signed mean support for the specified adjacent late contacts. The bounded regime, including $U\to0$, is not excluded here.

## T107. Width dispatch at adjacent late contacts unless the signed support is small

Use the zero-pressure width in fixed dimension (T35–40). Suppose N=k+1 tends to infinity and at a sequence of masses τ_k≤m≤τ_{k−1} a fixed-N minimizer has P=j_k(m), H−u=−b, 0<b≤b_k(m), and is nonconvex. Complement it for this note, so H=u+b and U=Eu>0 by S6. Then necessarily

    U=O(k^{1/6}).                                                   (107.1)

The assertion is asymptotic and conditional only on the quoted inputs including the half initialization in T99. It is not an effective classification or a dismissal of the exceptional small-U case.

**Rank scales.** The two contacts bracketing m have √π(m−.5)=(1/3+o(1))/√k by R6 (the continuous separation points and their baseline estimates). Hence b_k(m)√k→1, since the quantile differs from √k by o(1/√k) by the same χ density estimate. Also b_N(.5)√N→1/3 by R3 and the elementary gamma-median bounds. Thus 1/4≤b√k≤1+o(1) by T99 initialization and monotonicity. Write C_j for the peak ρ_j(√(j−1)) in this section. Then

    log(C_N/P)=b_k(m)²/4+o(1/k²).                                  (107.2)

Indeed d log C_j/dj=−1/(12(j−1)²)+O(j⁻³) by the midpoint digamma bound in R3 (or Stirling through the second remainder), so log(C_N/C_k)=−1/(12k²)+o(k⁻²). On the other hand

    log(C_k/P)=∫₀^{b_k(m)} y/(2−y/R_k(y)) dy
              =b_k(m)²/4 + b_k(m)³/(12√(k−1)) + O(k⁻³).

The last cubic term cancels the adjacent peak loss. It matters here that the pressure is that of j_k, not an estimate rounded before integration.

**Ascent.** Suppose U/k^{1/6}→∞ along a subsequence; set d=k and h₀=b/U. Use Rank R34's three-piece even sweepout with its compact-shell correction θ=h−h²(d−t)/6 for 0≤h≤h₀, then interpolation to constant h₀. Although R34 as stated concerns b√d≤.4 and half mass, the following verifies the needed change of constants, not a use of that range unchanged. The middle path has cost, relative to P, at most 1+E[buf−G₀u²] with f,G₀ as in (34.1), here G₀ denoting R34's scalar penalty, not t−u². Centered dilation gives E u²≤(3U²+bU)/2=O(U²). Also U²≤d−bU, E(d−t)=bU≤1+o(1). The R34 moment proof with b√d≤2 changes only the fixed constants in exponential estimates: E exp(s|d−t|)≤2 exp(C(s+d s²)) on 0≤s≤1/8. In particular outside |d−t|≤√d log d, all weighted tails used in R34 are negligible to arbitrary inverse-polynomial order, since h₀√d=o(1) and h₀≥1/(4d). On the core, f=h(1+o(1)), G₀=h²(1+o(1)). The leading estimate for h<h₀/10 is hence 1+b²/10+o(b²). On h₀/10≤h≤h₀ complete the square, giving the bound

    1+(b²/4)[1+(bU−2)h/3 + O(h²√d+h³d(1+U)+h⁴d²)] + o(d⁻³).

This is (34.2): the term h²[(d−t)²/18−t/9] has upper mean O(h²√d) by E(d−t)²=b E[u(d−t)]+2E(t−u²)≤2d+O(√d); the cubic term uses E(d−t)³=O(d(1+U)), exactly as there. The remainder in the bracket divided by h is O(1/U+1/U²+√d/U³)=o(1). Since bU≤1+o(1), the bracket is ≤1−h/4 for large d. The interpolating segment costs at most 1+b h₀U−h₀² E u²+o(b²)≤1+o(b²) uniformly. Thus the relative cost throughout these two segments is ≤1+b²/4−c d⁻² for some absolute c>0, using b² h₀≥c′/d². This strict margin beats (107.2) with b≤b_k(m).

**Endpoints.** The inward segment has cost ≤1. On the final segment, H₀=e^{2h₀}−1 satisfies H₀√d=o(1). With E_{H₀} the R34 exponential tilt one has U_{H₀}=(1+o(1))U by Cauchy and the core moment bound. At signed distance √(1+H₀) τ outward from the dilated body, the ratio to the initial P is at most

    C_{H₀} exp(bτ−(1+H₀)τ²/2) E_{H₀} exp(−H₀τu),

where C_{H₀} denotes the cost ratio for that dilation. For 0≤τ≤√(H₀d+2) we have H₀τ√d=o(1), hence E_{H₀}u² exp(H₀τ|u|)=O(d) by Cauchy, |u|≤√t and the exponential moment estimate. Taylor's inequality bounds the tilted exponential mean by exp(−H₀τ U_{H₀}+O(H₀²τ²d)); H₀ U_{H₀}>b and H₀²d=o(1), so this segment stays below the preceding bound. For larger τ, T32's completed-square estimate exp(H₀d/2+bτ−τ²/2)<1 applies since b√(H₀d+2)=o(1). No u-negative-part estimate is needed in this regime. T31's distance-front, R34's radial deformations and T40 give the required L¹-continuous even sweep. Its supremum lies strictly below C_N, a contradiction. This proves (107.1).

## T108. The signed support stays bounded at a nonconvex adjacent late contact

**Scope.** Keep T107's orientations and assumptions, including T35–40 only to supply T107. At any such sequence of contacts one necessarily has U=O(1), non-effectively. This is not an exclusion of all nonconvex contacts. More generally the proof below excludes U→∞, U=o(√d) for the same signed stationary stable regularity class with b comparable to 1/√d, P=1/√π+O(b²), and volume 1/2+O(b). No convexity, extra-line stability or spherical projective comparison is used in this part.

Use V9–10, Rank R13–14 and V41–43 for notation and the indicated inherited estimates. E is normalized Gaussian boundary average, s=|A|, q=s², m=E s (not the volume), H=u+b, U=E u, r=u/U, w=r−1, η=b/U, X=1−E q, V=Var s, z=tr A⁴/q² and a=tr A³/s³ (zero ratios at zero), Z=E q z, K=|∇A|²−|∇s|². Write D for Gaussian drift on the hypersurface. With Q_c(f)=Q(f−(E f)r) we have

    0≤Q_c(1)=X+η−2E w²,     E q w=X+η,
    Q_c(1,f)=E(1−q)f+η E f+2E[(f−(E f)r)w].               (108.1)

In the sequence U→∞, U=o(√d) we have b²≪η≪b. The initial bounds of V9 and Rank R13–14 give E s³=O(1), E K=o(1), s→1 in L² and Z→0. For clarity, R13–14 use the small η and the perimeter limit, not the half volume exactly: the finite-coordinate contradiction in R14 can instead use V41 §§1–2 and V42, with A allowed signed. Indeed V9 gives s−(Es)r→0 in L²; the Schatten norm M₀=(tr A⁴)^{1/4} obeys the analogue by (108.2) below. The residual (q−M₀²)^{1/2} has weighted variance O(EK) by Codazzi as in V41 (take absolute maximum of principal curvatures). If its mean tends to zero, S=A/s and Π=S+(tr S³)ν⊗ν obey E q|∇Π|²=o(1) by V10 or V41. On the q-weighted bulk Π then approximates a **signed** rank-two projection (the two signs on its plane are equal); stability tested on sΠ centers it at a constant matrix in L²(q), by V41. Thus a fixed two-plane after rotations asymptotically carries the normals; testing |ν_perp|² and using uniform integrability of q transfers the concentration to unweighted averages. The compactness argument of V41 or V42 rules this out at limiting volume 1/2. Otherwise the residual concentrates at a positive constant, forcing r→1 and s−m→0 in L², as in V41. Rank R14 then yields m→1; alternatively integrate D log s on the diffuse portion as there. To obtain Z→0 without projective inputs one may also use V43's strict signed scalar contact at s=1 after the V41 bootstrap. Cutoffs are those of V9 (capacity both for 1 and q), with ordinary admissibility of 1,r and their polarizations. No assumption E q²<∞ is needed.

### A. A clipped spectral splitting with sharp Codazzi coefficient

In an orthonormal principal frame order |κ₁|≥⋯≥|κ_d|. For a **fixed large integer** R put w_i=(1−(i−1)/R)_+, M²=Σw_i κ_i² and N²=Σ(1−w_i)κ_i². M is a convex homogeneous norm by the variational characterization as a maximum over frames of weighted Euclidean norms. Both functions are Lipschitz. Write E_R for the nonnegative defect measure

    E_R=D(M²/2)−|∇M|²−(1−q)M²−b Σw_i κ_i³.

Here total mass is with the normalized surface density. Indeed D A=(1−q)A+b A², and by the convex chain rule E_R is M times the measure from the Hessian of M along ∇A. This can be checked locally in parallel frames (or via invariant smooth convex regularizations, passing on compact charts). At eigenvalue ties ordered derivatives hold a.e. by the usual zero derivative rule on coincidence sets, and the signed cubic contraction follows from the drift equation off ties. At ties of opposite nonzero signs, one must specify the contraction: choose nonnegative weights averaged within each absolute-value block, or the convex combination from the regularization. Their sum is fixed, and the absolute bound |Σw_i κ_i³|≤M³ holds since |κ₁|≤M. Equivalently define the defect using the lower contraction −M³, retaining the inequality instead of equality below; the drift of N² is then obtained by subtraction. At zero all first derivatives of M² vanish. The gradient of M in a tie block can use any ordering at density points because the derivatives of tied absolute eigenvalues agree there.

With c=EM, integration as in V9 gives

    Q_c(M)+2E(M−cr)²+∫E_R ≤ η c²+b EM³=:J.                (108.2)

More precisely, apply this first to χM with Eχ²E_R denoting the localized defect and additional error E M²|∇χ|²; let the cutoffs tend to one. A Q_c(M) upper bound here and polarization below denote the limiting inequalities for these tests. All terms for (108.1) pass by E s³<∞.

Crucially, for R large enough a.e.

    |∇A|²−|∇M|²−|∇N|² ≥ 1.995 |∇N|².                    (108.3)

At points of differentiability with M,N positive set p_i=w_iκ_i/M, l_i=(1−w_i)κ_i/N. Then |p|,|l|≤1, (p·l)²≤(1−|p|²)(1−|l|²) by the nonexpansiveness of the two-norm map (or direct substitution). Also l₁=0, |l_j|²≤2/R since N²≥κ_j² Σ_{i≤j}(1−w_i), and p_j²≤1/2 if j≥2. In derivative direction j set v_i=∇_j A_{ii}; the symmetric Codazzi block contributes Σ(1+2[i≠j])v_i² to |∇A|². The squared dual norm of l·v relative to this form minus (p·v)² is

    ( |l|²+2l_j²+(p·l+2p_j l_j)²/(3−|p|²−2p_j²) )/3.

This is ≤1/3+O(R^{-1/2}): for j=1 use l₁=0 and 3−|p|²−2p₁²≥1−|p|²; if the denominator vanishes the j=1 entry is absent and the same bound holds. For j>1 the denominator is ≥1 and the cross error is uniform. Summing proves (108.3); on the zero levels use the a.e. zero derivative rule and |∇M|≤|∇A|. Furthermore |∇N|²≤C K: write N=s N(A/s), use s²|∇(A/s)|²=K, N²≤s²−κ₁² and signed Codazzi K≥2(1−κ₁²/q)|∇s|²/3. This ensures integration of the N equation below without an unproved fourth curvature moment.

### B. Concentration at the right scale

Let B=|X|+V+Z+b². First suppose along a subsequence B/b²→∞. Fix R as above. Since M²≤√R (tr A⁴)^{1/2}, c=O_R(B^{1/4}), and J is defined in (108.2). We have

    EM³=O_R(B^{3/4}),   J=o(B),   Var M=o(B).              (108.4)

To see this, (108.1), (108.2) and polarization give

    E(q−1)M≤η c+C√((η+B)J).

On s≤2, M³≤C_R (q z)^{3/4} there. On s>2, M³≤(4/3)(q−1)M. The negative part omitted from E(q−1)M is ≤C√B (c+√J) by Cauchy and (108.2). Thus EM³≤C_R[B^{3/4}+B^{1/4}√J], since η=O(√B). Substituting J=η c²+bEM³ gives the first estimate by Young and then J=o(B) since η=o(√B). The variance estimate follows using E w²=O(B+η) and (108.2).

Use the signed version of V43's normal integral, changing b to −b and allowing signed normalized principal curvatures. It gives

    0 ≤ X/4+.45 V−Z/12+o(B).                               (108.5)

Here are details to clarify the relative error. The mass and P hypotheses give E Y≥1−O(b²), with Y as in V43 and the indicated sign change. Since 1−m²=X+V, E(s−1)²=V+o(B). For each fixed ρ>0, E q 1_{|κ₁|>ρ}=o(B) on any bounded s interval by M≥|κ₁|, c→0, Var M=o(B). Also E q 1_{s>2,M>s/2}=o(B); more generally E q 1_{s>2,M>ρs}=o(B). Thus E q z outside any fixed neighborhood of s=1 is o(B), first bounding z≤κ₁²/q on the diffuse portion and then sending its cap to zero (near s=0 use the factor q). On bounded intervals separated from 0,1 replace Y by √(2/(1+s²)) at integrated cost o(B) by continuity and the same exceptional-set estimate. At s→0 the difference converges uniformly to zero; at s≫1 the uniform scalar bound and E(s−1)²=O(B) suffice. Near s=1, the C² expansion V43 (43.3) applies with either sign on both parameters; the quadratic −z/12 can be replaced by −q z/12 up to o(B), first restricting |s−1| to a sufficiently small fixed interval. All b² and b·a terms cost o(B) by Cauchy there. The elementary global parabola √(2/(1+s²))≤1−(s−1)/2+.20(s−1)² gives (108.5).

Now let ε>0 be fixed and F=√(N²+ε²), G=2√F. Subtract the M² equation from the s² equation and use (108.3). As weighted measures,

    D F ≥ (1−q) N²/F + b Σ(1−w_i)κ_i³/F
              +1.995 |∇G|² − E_R/ε.

Indeed the gradient contribution is (|∇A|²−|∇M|²−|∇F|²)/F and |∇F|≤|∇N|. The absolute cubic contraction divided by F is ≤(tr A⁴)^{1/2}, with the same weights as chosen in the defect. Its integrated cost after multiplication by b is ≤ b√(E q·Z)=o(B). By the N gradient estimate, testing the inequality against cutoffs and testing even stability on G−EG are legitimate (E(1+q)G²<∞ by E s³<∞). Thus

    0 ≥ E[(1−q)N²/F+1.99(1+q)(G−EG)²]−o_ε(B).           (108.6)

We spell out the replacement of N by s here, avoiding any bound of order B on E s³−1. On 0≤s≤L for a fixed large L define f_ε(s)=s²/√(s²+ε²) and g_ε(s)=2(s²+ε²)^{1/4}. On the central set |s−1|≤1/2, M≤1/4, their evaluations at N differ from those at s by constants f_ε(√(m²−c²))−f_ε(m), g_ε(√(m²−c²))−g_ε(m), respectively, up to errors o_ε(√B) in L²: use Var M=o(B) and the O_ε(c²) first derivative of the fixed-c displacement on [1/2,3/2]. Outside this set with s≤L the same conclusion holds by the O(B) exceptional probability, continuity for M small and Pr(M>δ)=o_δ(B) for every δ>0. Both constants are o(1). The f constant contributes o(B) against 1−q since the integral of 1−q on s≤L is O(B), and the g constant disappears in centering. In particular EG=g_ε(m)+[the g constant]+o_ε(√B) by Taylor on the central range and E(1+s)1_{s>L}=O_L(B). The analogous replacement of f_ε(s), g_ε(s) by s, 2√s costs O_L(√ε B)+o_ε(B) after the same centering: use C¹ convergence on [1/2,3/2], uniform convergence elsewhere on [0,L], and the O(B) probability of the latter set. Consequently the bounded part of (108.6) is, to this error,

    E[ (1−q)s + 1.99(1+q)(2√s−2√m)² ; s≤L ].

Subtract m(1−q)+(1−m²)(s−m) before pointwise comparison; its full integral is mX. The remaining bracket divided by (s−m)² equals

    1.99·4(1+s²)/(√s+√m)²−(s+m),

at least 1.81 at m=1 by the elementary quartic in V43 §2, and at least 1.805 on any fixed bounded range for all sufficiently large indices. On s>L with M≤s/2 we have N≥√3 s/2, EG→g_ε(1); the unmodified integrand in (108.6) dominates this same affine subtraction plus 1.805(s−m)² by its positive cubic leading term, for L large uniformly in ε≤1. On s>L, M>s/2 the q mass is o(B) by (108.4); the integrand is bounded below by −C(1+q), since N²/F≤F and 1.99(2√F−EG)²−F is bounded below. This proves, letting ε↓0,

    0 ≥ X+1.805 V−o(B).

Together with (108.5) it forces V+Z+|X|=o(B), impossible when b²=o(B). We conclude B=O(b²).

### C. Support contradiction

The first estimate in (108.4) and its proof still apply with B=O(b²), and J=O_R(η b+b^{5/2})=o(b²) because η=o(b). Hence Var M=o(b²). Repeating (108.6) with ε=1 and retaining the coercive cubic on s>L, M≤s/2 gives

    E[s³ ; s>L, M≤s/2] ≤ C b²,   E[q ; s>2, M>s/2]=o(b²).

For the first assertion the pressure error now costs O(b²); the lower bound on the bounded part above is −O_L(b²) for just one fixed sufficiently large L. Thus lim_{R'→∞} limsup E[q ; s>R']/b²=0.

By (108.1), E w²=O(η). On s≤R' the absolute integral of (q−1)w is O_{R'}(b√η)=o(η). On |x|≤2√d we have |w|≤Cη/b² since U=o(√d). The preceding q tail estimate therefore bounds the remaining part there by o(η) in successive limits. On |x|>2√d the radial exponential moment bound in T107 with a sufficiently small constant exponent, together with Hölder and E s³=O(1), gives a super-polynomially small remainder. We have proved E q w=o(η), contradicting E q w=X+η and X=O(b²)=o(η). This excludes U→∞, U=o(√d).

The unresolved regime after T107–108 is U bounded, including possibly U→0. The last use of η=o(b) cannot be silently extended there: η c² need not be o(b²) at the profile scale.
