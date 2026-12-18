# Unconditional angular stability and further geometric leads

S40–44 include checked Wronskian, square, angular and strict Gram calculations. Later rank and squared-coordinate identities are retained as development notes; no unrestricted symmetry theorem is inferred. The [checked two-block rigidity](S038-039-UNIFIED-TWO-BLOCK-RIGIDITY.md) remains explicitly restricted.

## S40. An unconditional hypersurface substitute for the G8 shear flux

Assume now a smooth strictly positively curved stationary compact unconditional hypersurface in arbitrary dimension. Put u=x·ν, H=u−δ, A=dν, X=x−uν, σ=|X|², Π the tangential projection. In this section use
    V=diag(ν_i/x_i),   R=ΠVΠ|_tan,   D=A R⁻¹−I.
The diagonal ratios extend smoothly and positively through mirrors by symmetry, Hopf/nondegenerate curvature, and division of smooth odd functions by the coordinate. One has the exact Gaussian divergence identity
    div_γ(u² D X) = u[δσ−2A(X,X)] − u²‖D‖².                        (40.1)
This gives a nonnegative pressure excess averaged against uσ, not an exclusion of all unconditional candidates. It was independently checked by Geometry.

Write a_i=x_i/ν_i, M=ΠV⁻¹Π|_tan. Then R⁻¹=M−X⊗X/u by the block Schur complement relative to ν. Take G_ij=ν_i x_j−ν_j x_i and F_ij=ν_i x_j+ν_j x_i. They have Jacobi images 0 and 2δν_iν_j+4A_ij, respectively. Thus
    W_ij=(G_ij ∇F_ij−F_ij ∇G_ij)/2=ν_i²ν_j²(a_j∇a_i−a_i∇a_j),
    div_γ W_ij=G_ij(δν_iν_j+2A_ij).
Multiplying the second identity by a_j−a_i and summing i<j gives δσ−2A(X,X), by Aν=0. To move the scalar factors inside divergence, note
    ∑ν_i²∇a_i=−A X,   ∑ν_i² a_i∇a_i=X−A(MX+uX),
    ∑ν_i²|∇a_i|²=‖I−A M‖²+|AX|².
These follow from ν_i∇a_i=Πe_i−a_i A e_i. Consequently
    ∑_{i<j}(a_j−a_i)W_ij=−|x|² A X−u[X−A(MX+uX)]=uD X,
    ∑_{i<j} W_ij·∇(a_j−a_i)=−u‖D‖²−D X·AX.
Use ∇u=A X to prove (40.1). On a nonround body its square term is not identically zero: D=0 implies A=R, hence ∇a_i=(Πe_i−a_i R e_i)/ν_i=ΠVν a_i. All ratios a_i/a_j are constant, so the body is an ellipsoid. In fact writing V=f V₀ with constant positive diagonal V₀, normals are proportional to V₀x; therefore the boundary is a level set of x·V₀x. Restricting the stationary equation to any two coordinate directions with distinct eigenvalues λ_i≠λ_j of V₀ gives impossibility. Indeed on x·V₀x=1, u=1/|V₀x| and H=u[tr V₀−ν·V₀ν]. Stationarity requires δ/u=1−tr V₀+ν·V₀ν, whereas u²=ν·V₀⁻¹ν. Squaring would force a nonconstant affine function of ν_i² times a nonconstant squared affine function to be constant on the two-coordinate Gauss circle. Hence only a sphere has equality in the integrated sign conclusion.


## S41. Coercive complementary shear

Take the same hypotheses and notation as S40, put C=A−R, q=‖A‖² and let E denote probability-normalized Gaussian surface integration. Then
    E[|∇log u|²+‖C‖²+|(R−δI/2)X|²/u²]
                                     = (δ²/4) E[σ/u²].           (41.1)
In particular, a nonround candidate has min κ_min < δ/2. More precisely, a positive global minimum eigenvalue r of R yields
    E[|A X|²/u²+‖C‖²] ≤ [δ²/4−(r−δ/2)₊²] E[σ/u²].
Thus if all principal curvatures are at least a>0, nonroundness forces
    a²+(r−δ/2)₊²<δ²/4.

Here is a direct derivation, also giving the local identity behind the integrated version of Geometry's dual shear. Let D_γ denote the surface drift, v_i=ν_i/x_i as in S40. Since D_γ ν_i=−qν_i and D_γ x_i=−x_i+δν_i,
    D_γ log v_i+2∇log|ν_i|·∇log v_i
        =1−q−δ v_i+|∇log v_i|²
off the mirrors. Multiply by ν_i²; all terms extend smoothly. Now
    ν_i∇log v_i= C Π e_i−ν_i Π Vν,     Π Vν=−R X/u.
Hence ∑ν_i²∇log v_i=R X/u and ∑ν_i²|∇log v_i|²=‖C‖²+|R X|²/u². Finally ∑ν_i²v_i=1/u+⟨RX,X⟩/u² by Vx=ν. Subtracting the sum from D_γ log u=1−q−δ/u−|AX|²/u² proves
    div_γ(C X/u)=[δ⟨RX,X⟩−|RX|²−|AX|²]/u²−‖C‖².                  (41.2)
Integrate to obtain (41.1). Strictness in the stated tests uses that C cannot vanish identically except on a sphere, by S40. For positive δ this controls a curvature-weighted tangential radial defect, but does not address all configurations with nearly flat principal directions.


## S42. Angular coercivity and a refinement of the centered trace budget

For the unconditional compact setting S40, suppose in addition ordinary even volume stability. Let T_i=E x_iν_i>0 and S_i=Eν_i². Regard i,j as in the same block if the corresponding rotation Jacobi field vanishes identically. Then for different blocks one has
    Q_ij:=Q(x_iν_j)=Q(x_jν_i)
          =E |C(ν_j e_i−ν_i e_j)|²/(v_i−v_j)²,                  (42.1)
and for every i
    ∑_{j in other blocks} Q_ij ≤ ∑_{j≠i}Q_ij
             ≤ (3−Eq)T_i²−δ(1+2S_i)T_i.                         (42.2)
Here v_i=ν_i/x_i as in S40. The numerator squares without denominators sum over i<j pointwise to ‖C‖² because the vectors ν_j e_i−ν_i e_j form a Parseval family of the tangent plane; for i,j in one block the numerator vanishes. This weights deviations from the local ellipsoid particularly strongly when coordinate curvatures nearly coincide. The same-block terms Q_ij in (42.2) need not vanish.

For the proof, by S27 angular ordering, G=ν_iν_j(a_i−a_j) is a positive or negative ground state in x_i,x_j>0, where a_i=1/v_i. The ground-state transform there for x_iν_j yields
    Q_ij= E G² |∇(a_i/(a_i−a_j))|²
         = E ν_i²ν_j² |∇log(v_i/v_j)|²/(v_i−v_j)².
The quadrant integrals are replicated by symmetry. If necessary, use cutoffs vanishing within ε of either mirror, equal to one outside 2ε; x_iν_j vanishes linearly or faster there so the cutoff gradient cost tends to zero. Fatou first gives integrability of the transformed right hand energy, then Cauchy and dominated convergence give equality. The expression for ν_i∇log v_i in S41 gives (42.1). Finally ∑_j Q(x_iν_j)=−δ T_i by S1; replacing only the i-th term by Q(x_iν_i−T_i) gives the upper bound (42.2) by the computation of R27, since this replacement and all j≠i tests have nonnegative energy.


## S43. Companion angular budget and fourth moments

Use the same normalization and ordinary stability as in S42. Write
    p=E∑ν_i⁴,   h=E∑ x_i ν_i³,   r=E∑ x_i²ν_i²,   U=E u.
The following matrix, the sum over ordered i≠j of the Q-Gram matrices of (x_iν_j,ν_iν_j), is positive semidefinite:
    [ r+p−1−δU                     (2h+δp)/3−δ             ]
    [ (2h+δp)/3−δ                   Eq−1+E[(1−q/3)∑ν_i⁴] ] .
For each i<j from distinct blocks, the corresponding lower-right energy equals
    Q(ν_iν_j)=E ν_i²ν_j² |∇log|a_i−a_j||²
by the same quadrant argument as S42. In particular twice the sum of these gradient costs is bounded by
    Eq−1+p−(h−δp)²/[9(1−p)].
The matrix formula and this upper bound are both sharp at the spherical endpoint δ r_sphere=2.

Proof. Use Q(fν_j)=Eν_j²(|∇f|²−f²) and ∑_j Q(fν_j)=E(|∇f|²−f²). Then ∑_i Q(x_iν_i)=1−p−r. Also D_γ ν_i⁴=−4qν_i⁴+12ν_i²(A²)_ii gives ∑Q(ν_i²)=E[(q/3−1)∑ν_i⁴]. The cross entry follows from L(x_iν_j)=δ ν_iν_j+2A_ij and Aν=0, using 3Eν_i² A_ii=E(x_i−δν_i)ν_i³ by integrating div_γ(ν_i³ Πe_i). Finally
    E q∑ν_i⁴=3 E∑ν_i² (A²)_ii ≥ (h−δp)²/[3(1−p)]
by A_ii²≤(1−ν_i²)(A²)_ii and Cauchy–Schwarz. With no angular ordering assumption the matrix still applies in a basis simultaneously diagonalizing Eννᵀ and Exνᵀ, if one exists, since the ordered-pair tests are then admissible.


## S44. Strict angular three-moment positivity via rational rigidity

Suppose i,j are in different rotation blocks in S42. Then the Q-Gram matrix of the three tests
    x_i x_j,   x_i ν_j,   ν_i ν_j
is strictly positive definite. Thus S43's displayed 2×2 moment matrix is strictly positive definite for any nonround body in its unconditional stable setting, since such a body has at least one angular pair from distinct blocks. The triple statement is a restricted rigidity refinement, not full classification.

**Proof.** All tests are even, smooth and centered by mirror symmetry. If a nontrivial combination has zero Q, its quotient by G=ν_iν_j(a_i−a_j), a_i=x_i/ν_i, has zero gradient on the quadrant by the S42 ground-state identity. Hence
    α a_i a_j+β a_i+γ=c(a_i−a_j)                                 (44.1)
throughout that quadrant. The polynomial is not an identity in two independent variables because α=β=γ=0 would follow. The support h on the Gauss sphere is analytic (S27) and even in each coordinate. Write its positively homogeneous extension as h̄. For a unit normal in the open ij-quarter-circle set s=ν_j² and q=a_i. One has
    a_i=h−2s h_s,     a_j=h+2(1−s) h_s .
Neither ratio can be constant on the arc: constancy of a_i would force h=constant+C√s by the first equation, and smooth evenness at the i pole forces C=0, contrary to strict angular ordering. The other ratio is handled at the j pole. Thus (44.1) expresses a_j=f(a_i) for a nonconstant fractional linear function f (including affine functions). If (44.1) factors into two affine one-variable factors, one would vanish identically along the analytic arc, already excluded. The relation holds also for nearby directions.

Write g(q)=q−f(q)≠0, l the meridian principal radius on this circle. By differentiating along the arc,
    2(1−s)q_s=q−l,      2s (a_j)_s=l−a_j,
    2(1−s+s f′)q_s=g,   l=q−(1−s)g/(1−s+s f′),   h=q−s g.
Thus q is a legitimate local coordinate and
    d(g² s)/dq=2g.                                                 (44.2)

The other principal radii K_k=∂²_{ν_k}h̄, k≠i,j, satisfy
    K_k=q+D_k g                                                    (44.3)
for constants D_k. The coordinate directions are principal here by reflection. To check (44.3), put y_l=ν_l², Y=∑ y_l, and F(y)=h̄(√y), well defined and smooth at the relevant faces by evenness. The ratio for a non-unit direction, evaluated at its unit normalization, is 2√Y F_i. Differentiate 2√Y F_j=f(2√Y F_i) in y_k at the arc. Since on the ij-face 2F_k=Y^{−1/2}K_k(y_j/Y), one obtains
    f(q)/2−K_k/2+(1−s)(K_k)_s
          = f′(q)[q/2−K_k/2−s(K_k)_s].
Equivalently dK_k/dq=1+(K_k−q)g′/g, proving (44.3).

Stationarity now gives a rational relation
    (1−s g′)/[q(1−s g′)−(1−s)g] + ∑_k 1/(q+D_k g) = q−s g−δ.      (44.4)
For a genuinely nonaffine fractional linear f, the coefficient of s in the first denominator, g−q g′, is not identically zero. Thus clearing denominators gives a nonzero algebraic relation in q,s (the first fraction stays bounded at formal s=∞, whereas the right side is affine with nonzero slope). But (44.2) would then make a nonzero logarithm of a linear function algebraic over rational functions: a genuine fractional linear f has a simple finite pole with nonzero residue. This is impossible, e.g. analytic continuation around that pole gives infinitely many distinct values at an ordinary base point where a nonzero polynomial relation permits only finitely many. One may alternatively clear denominators in the proposed relation, continue on the real side of the pole, divide by the smallest vanishing power of the pole variable among coefficients and then the largest surviving power of its logarithm, and pass to the limit.

Finally take f(q)=Lq+M. If L=1, then g is a nonzero constant, s=2q/g+constant by (44.2), l=3q+constant and each K_k=q+constant. Equation (44.4) has decaying left side and unbounded right side as q→∞, impossible for a rational identity. If L≠1, put a=1−L, ρ=M/a, so g=a(q−ρ). Then s=1/a+C/g², with C≠0 since s varies. Thus h=ρ−C/g, l=ρ−L g³/(a² C), K_k=ρ+(1/a+D_k)g. At formal g=0, if ρ≠0 all reciprocal radii are finite whereas h has a pole. If ρ=0 then L≠0 (else a_j=0), and 1/l has a cubic pole whereas all other terms have at most a simple pole. Both contradictions finish the argument.


## S45. No open one-parameter angular patch except the round case

Take an unconditional smooth strictly positively curved compact stationary even-volume-stable body in Rⁿ, n≥3. Then a nonround candidate has at least three rotation blocks and the differentials of the functions a_i=x_i/ν_i have rank at least two on a dense open set. In particular the body cannot have support h(ν)=F(∑ c_iν_i²), even locally on an open patch. S45 uses S27 and the checked two-block rigidity S39/G9, but allows arbitrary multiplicities of the distinct c_i.

**Reduction to one quadratic parameter.** Work on the positive octant of the Gauss sphere. The ratios a_i are smooth positive, extending to mirrors as in S40; in squared coordinates y_i=ν_i² they equal twice the i-th partial derivative of the one-homogeneous support evaluated at √y, on ∑y_i=1. Hence
    h=∑ y_i a_i,    dh=(1/2)∑ a_i dy_i,     ∑ y_i da_i=−dh.
If the body is nonround, the strict angular ordering from S27 gives dh≠0 in the interior and at least three distinct blocks by G9/S39. Suppose the ratio map has rank ≤1 on a patch. Shrink the patch within an open octant and reflect to the positive one. Locally a_i=f_i(h). For fixed h the equations ∑ y_i=1 and ∑ y_i f_i(h)=h describe an affine space in which the level fills an open patch by dimension and dh≠0. There ∑ y_i f_i′(h)=−1, so
    f_i′(h)=−1+α(h)(f_i(h)−h).
In particular all nonzero differences f_i−f_j have constant ratios; write them as ρ(h)(c_i−c_j) with fixed c_i having precisely the same equality classes as the rotation blocks. Proportionality of all differences extends analytically to the whole positive octant (analyticity follows as in S27), with a smooth nonzero factor there. Thus dh is proportional to ds for s=∑ c_i y_i. The level slices of s in the simplex interior are convex, giving h=F(s) globally. The function F is analytic also at the two endpoints, by restricting h to a circle joining the two extreme axes and using mirror symmetry. Moreover F′ never vanishes: in the interior this follows from the strict order of a_i−a_j=2F′(c_i−c_j); at an endpoint use Hopf on the angular Jacobi field for the two extreme axes, as the other extreme coordinate approaches zero. This applies also to an initially given local support h=F(s): the ratio map there automatically has rank ≤1.

**Stationary trace on a level.** Put α=F″/F′² and let primes on v_i below mean differentiation with respect to h. Set
    v_i=1/a_i, V=diag(v_i), v=νᵀVν, w=νᵀV²ν, X=x−hν, Π=I−ν⊗ν.
One has a_i=h+2F′(c_i−s), hence
    v_i′=(1+α h)v_i²−α v_i.
The radius matrix in tangent space is B=Π V⁻¹ Π+α X⊗X by twice differentiating the support. For M=ΠV⁻¹Π|_tan its inverse is Π V Π−(ΠVν)⊗(ΠVν)/v. In particular M⁻¹X=−ΠVν/v and X·M⁻¹X=h−1/v. A rank-one inversion gives
    A=Π V Π−[(1+αh)/((1+αh)v−α)] (ΠVν)⊗(ΠVν).
The denominator is positive by B>0. Taking the trace,
    Z:=tr V−(h−δ)=[(1+αh)w−α v]/[(1+αh)v−α].                 (45.1)
On a level all v_i are fixed, and v,w are linear forms in y. With at least three distinct v_i the function v is not constant on a level because v_i is not affine in 1/v_i=a_i. Thus 1+αh cannot vanish there, else (45.1) gives Z=v. With at least four distinct v_i, w is not affine in v on the level: such an affinity would make v_i² linear in 1,v_i,1/v_i on all indices, violating the root bound for a monic cubic. Hence exactly three blocks remain.

**Three blocks.** Denote their distinct v-values by v₁,v₂,v₃, multiplicities by m_j and elementary symmetric functions in the three values (without multiplicities) by S₁,S₂,S₃. Since ∑ y_i/v_i=h, one has w=S₁ v−S₂+h S₃. Comparing coefficients in (45.1) on each open level gives, for ω=α/(1+α h),
    Z=S₁−ω,    (ω−v_j)(ω−v_i−v_k)=v_i v_k(h v_j−1),            (45.2)
for each permutation i,j,k. In particular ω=S₁−Z is smooth up to the endpoint levels; 1+αh stays nonzero there since otherwise α/(1+αh) would diverge. At a pole of block j we have h v_j=1, Z=v_j from (45.1), so ω=v_i+v_k. At the middle pole ω>v_j and 1+αh=1/(1−ωh)<0. This sign persists on the entire interval. Hence D_j=S₁−2v_j=ω−v_j>0 at every pole.

At such a pole differentiate in h. The formula for v_i′ gives v_j′=v_j² and v_i′=v_k′=S₃/D_j. Differentiating (45.2) gives ω′=4S₃/D_j, whence differentiation of h−δ=∑(m_i−1)v_i+ω gives
    1=(n+1−m_j) S₃/D_j+(m_j−1)v_j².                            (45.3)
Now S₃/D_j−v_j²=v_j(v_i−v_j)(v_k−v_j)/D_j. At the shortest pole v_j is largest, so (45.3) implies 1>n v_j², i.e. h_short>√n. At the middle pole v_j is intermediate, so 1<n v_j² and h_middle<√n. This contradicts h_short<h_middle and proves the rigidity assertion.

## S46. Another one-dimensionality obstruction: principal X

For the same hypotheses, suppose X=x−hν is a principal direction on a nonempty open patch wherever nonzero. This is enough for roundness as well. By analyticity the condition extends everywhere. On the Gauss sphere X=∇h and ∇²h X is parallel to X. Therefore normalized gradient flows are segments of great circles. But if the body is nonround with at least three rotation blocks, take a positive-octant point with every coordinate nonzero. Under the unnormalized flow ν̇=X each coordinate satisfies ν̇_i=(a_i−h)ν_i, so positivity is preserved and each ratio ν_i/ν_j between different blocks is strictly monotone. Forward and backward limit points are critical (the integral of |X|² along the complete orbit is finite and the integrand uniformly continuous). A critical point has nonzero coordinates in just one block, since on a face with ν_i,ν_j positive the angular field has strict sign even on the other mirrors. By the monotone ratios the forward limit is in the longest block and the backward one in the shortest; within-block direction remains constant. The great circle containing the trajectory must therefore lie in the span of these two orthogonal endpoint directions, impossible since its initial point also has a middle coordinate. S39/G9 exclude the two-block alternative. This argument does not assert that rank-one ratio data directly make X principal; that separate statement was not used.


## S47. Developable squared-coordinate fronts have no changing normal scale

Let the hypotheses be as in S45 and let r be the number of distinct rotation blocks. Then on any open principal-octant patch where C=A−R has constant rank s, the ratio map a=(a_i) has the **same** rank s. Consequently a nonround candidate has rank C≥2 on a dense open set, and for exactly three rotation blocks it has rank C=2 there. The only pressure hypothesis in the equal-rank argument is δ≠0. Here block multiplicities are arbitrary.

Use block notation (radii ρ_i=|x_{(i)}|, multiplicities m_i) and write y_i=ρ_i². In the open octant the squared front can be written y_r=f(y₁,…,y_{r−1}) by positivity of normal components. Let p_i=−f_i for i<r, p_r=1, Λ=diag(p_i I_{m_i}), W²=∑ y_i p_i². Then
    ν=Λ x/W,    v_i=p_i/W,     u=(p·y)/W.
If L denotes the ambient matrix with columns the projected block vectors x_{(i)} in their respective blocks, and G is the Hessian of −f extended by zero in coordinate r, differentiating the defining function gives
    A=Π(Λ+2L G Lᵀ)Π/W,      C=2Π L G Lᵀ Π/W .
Thus rank C=rank G: the first r−1 columns of ΠL are independent because the last block coordinate is nonzero. This also equals the rank of the projective v-map p.

For completeness the constant-rank hypothesis supplies the following local coordinates. After reordering the first r−1 variables choose a nonsingular principal s×s Hessian block (by symmetry and rank). Write y=(q,z,y_r) with q those s variables and set α=−f_q. The partial Legendre transform
    g(α,z)=f(q,z)+α·q
has g_α=q, g_z=f_z and g_zz=0 by the vanishing Schur complement. Therefore g is affine in z, p=(α,−g_z,1) depends only on α, and the full y=(g_α,z,g−α·g_α) is affine in z. In particular p·y=g−z·g_z is constant along each α-fiber. Moreover G is rational in z along the fiber, since
    dα=(g_αα)⁻¹(dq−g_αz dz)
and dp=(dα,−g_zα dα,0). The rank-zero case simply has f affine.

Trace the curvature formula along the fiber:
    H W=∑ m_i p_i − (∑ y_i p_i³)/W²
           + 2 tr[G(diag(y)−(y⊙p)(y⊙p)ᵀ/W²)],
where ⊙ denotes componentwise multiplication. This is rational in z whereas stationarity gives H W=p·y−δ W. If δ≠0 then W is rational in z. Because W² is affine, it must be constant: a nonconstant affine function cannot be a rational square, as seen on a transverse line at its simple zero. Hence the full ratios v_i=p_i/W and their inverses are constant along the fiber. Their rank is at most s, and at least s by recovery of p. This proves the equality. By S45 no open patch with maximum rank ≤1 is possible for a nonround stable candidate. With r=3 this forces generic full rank of the squared second fundamental form, not pointwise nonsingularity or a fixed sign.

A further geometric consequence on such patches: the tangent span of the cone of squared-front normals p contains p² (coordinatewise square), since d_z y spans the annihilator of p and ∂_α p and W²=p²·y is fiber-constant. Equivalently the projective flow p_i↦p_i/(1−t p_i) preserves this cone locally. Containment of p³ in the same tangent span would force all powers by Lie brackets and hence full rank by Vandermonde. The derivative of W² alone does not give this extra step.


## S48. General scalar probes and a second exact square

In the compact smooth unconditional setting of S40 write p_i=ν_i², a_i=x_i/ν_i. For any smooth scalar f defined on the compact range of all ratios and u, let g′=f. Then
    E[(1−q)(∑ p_i a_i f(a_i)−u f(u))−δ(∑ p_i f(a_i)−f(u))]
       = E[∑ p_i f′(a_i)|∇a_i|²+f′(u)|∇u|²].                    (48.1)
Indeed div_γ(p_i∇a_i)=p_i[(q−1)a_i+δ] by the quotient rule, with the pointwise expression smooth at mirrors. Multiply by f(a_i), integrate by parts, sum and subtract the integrated equation for g(u) using D_γ u=(1−q)u−δ.

Taking f(t)=t gives
    E[(1−q)σ−2|AX|²] = E‖I−A M‖²,     M=Πdiag(a_i)Π|_tan.
This uses the third identity for ∑ν_i²|∇a_i|² in S40. The square vanishes only for a sphere: otherwise A⁻¹=M implies tr ∇²_S h=∑ a_i−n h on the Gauss sphere. A simpler direct argument is that I−A M=0 implies ν_i∇a_i=−ν_i A X for every i (use Πdiag(a)Π=M), so ∇a_i=−∇u and all differences are constant. The affine rigidity argument of S44 or simultaneous differentiation along an ij-circle then gives the sphere under stationarity. Thus the matching odd-stability sign is already automatic here, without assuming any free Gaussian dimension.

Taking f(t)=−1/t yields S41. Taking f(t)=log t gives the entropy-type relation
    E[(1−q)(∑ p_i a_i log a_i−u log u)+δ(log u−∑ p_i log a_i)]
       = E[∑ p_i |∇a_i|²/a_i+|∇u|²/u].
Both Jensen gaps on the left are nonnegative, though 1−q need not be. The identities alone do not bound a nonround candidate from below in every low-curvature direction.
