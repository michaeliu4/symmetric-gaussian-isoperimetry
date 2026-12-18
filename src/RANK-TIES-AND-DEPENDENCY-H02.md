# Barthe: additional restrictions on equality at rank switches

Optional only; the fixed-dimensional value argument does not require these results. The following uses the rank diagram and assumes its value is attained at a switch. No exclusion of additional equality cases is asserted. See T27–28 of Transport II for the reduction to compact cores; R11 and R12 of the rank live note for geometric identities; R15 of rank part 2 for related flow estimates.

## R27. A sharp stability cap on essential dimension

Let Σ be a smooth, compact, origin-symmetric, convex stationary boundary in R^n, n≥2, with outward convention A=∇ν, q=|A|², H=tr A=u−b, u=x·ν, b>0. Let E denote expectation for the normalized Gaussian surface measure. Put D=Δ_Σ−xᵀ·∇_Σ, L=D+1+q, Q(f,g)=−E f Lg, Q(f)=Q(f,f). Assume only Q(f)≥0 for mean-zero even f. Write U=Eu, Q₀=Eq, T=E x⊗ν, S=E ν⊗ν. R11's preliminaries give T=EA+bS≻0 and Lu=2u−b. Then
    b≤2/√(n+1),                                                    (27.1)
with equality only for the sphere of radius √(n+1).

Indeed 0≤Q(u−U)=(1−Q₀)U²−bU−2 Var u. Set d=n−1, h=U−b=EH>0, so Q₀≥h²/d and hU≤d. For a unit eigenvector v of T with eigenvalue t>0, write m_v=Eν_v². Since L(x_v ν)=2Av+bν_vν, we have Q(x_vν)=−bt and E L(x_vν)=2tv−bSv, summing the form across components. Centering gives
    0≤Q(x_vν−tv)=(3−Q₀)t²−bt(1+2m_v).
Thus t≥b/(3−Q₀), and summing after division by t gives (3−Q₀)U≥b(n+2). With y=h/√d this implies
    b√d≤min{y(3−y²)/(1+y²/d), d(1−y²)/y}.
The first function increases up to y²=d/(d+2) since 3−3y²−(3y²+y⁴)/d>0 there. The second decreases from that point. At that point both equal 2√(d/(d+2)), proving (27.1). Equality implies hU=d, hence Var u=0 by the centered inequality. Constant support gives the sphere.

At a switch m=τ_k of the larger mass branches k and k+1, assume k→∞. A hypothetical additional minimizer with strict interior multiplier b∈(b_{k+1},b_k) has compact essential core as in T28, where b_i=r_i−(i−1)/r_i at the χ_i quantile r_i of m. The core dimension n must be ≥k+1 since otherwise the rank diagram gives either larger value or a smooth lower support forcing b=b_k. By R5–6, m=1/2+(1+o(1))/(3√(πk)), b=(1+o(1))/√k and the common perimeter P=1/√π+O(1/k). Therefore
    k+1≤n≤(4+o(1))k,   1−o(1)≤b√n≤2,   c√n≤U≤√n+O(n^(−1/2)),
using 3U≥b(n+2) and hU≤d. The barycenter conditions below apply whenever c₀≤b√n≤2 for some c₀>0, even without a specific mass or global minimality.

## R28. Asymptotic roundness from ordinary stability alone

Under the hypotheses of R27 with c₀≤b√n≤2, as n→∞, all conclusions of R11 and R12 hold without assuming any C² lower contact to the profile. Here the support u is called h in those sections. The following details give the necessary changes to those proofs.

Put s=√q, K=E(|∇A|²−|∇s|²), C₃=E tr A³, α=Es/U, V_*=E(s−αu)². Correct even test functions by u:
    Q_c(f)=Q(f−(Ef)u/U)=Q(f)+2Ef²−2E(f−(Ef)u/U)²−b(Ef)²/U≥0.
The integrated Simons equation gives Q(s)+2Es²=bC₃−K, so K+2V_*≤bC₃. Also 0≤Q_c(1)=1−Q₀−2 Var u/U²−b/U≤1. Polarization gives
    Q_c(s,1)=(1−b/U)Es−Es³−2E[(s−αu)(1−u/U)].
Since Es≤1, Var u/U²≤1/2 and |Q_c(s,1)|≤√(bC₃), we have Es³≤1+C√(b Es³). Consequently Es³=O(1) and Γ=bC₃+1/n=O(n^(−1/2)).

Fix a small ε>0 and large M independent of n. Choose a smooth even cutoff χ=1 for u≥2ε√n and s≤M, supported where u≥ε√n and s≤2M, by functions of u/√n and s. There s≥(u−b)/√(n−1)≥ε/2 for n large. The Kato and integrated Gauss commutator proof in R11 gives
    Eχ² tr A⁴ + E|∇^{amb}(χA)|² ≤ C_{ε,M}(K+1/n).
In fact q−κ₁²≥cε² there, and the derivative of χ costs at most C_{ε,M}|∇A|, as in R11. Apply ordinary stability to the centered entries of χA to bound Var_F(χA) by that same energy. On s>M, the contribution to Eq is O(V_*+exp(−cn)), since αu≤2√n/U on |x|≤2√n; take M>4√n/U uniformly, and use the R11 radial moments for the tail since s≤u≤|x|. On u<2ε√n we have
    E[q 1_{u<2ε√n}] ≤ 2V_* + Cε² Pr(u<2ε√n) ≤ 2V_* + Cε² Var u/n,
with C independent of ε, for 2ε√n<U/2. Hence
    Var_F A ≤ C_{ε,M} Γ + Cε² Var u/n.
As Var u=Var tr A≤n Var_F A we absorb the last term. Thus Var_F A+Var s+Var u/n=O(Γ).

Use U(1−(Es)²)=b+2(Es)Cov(s,u)+E[(s−Es)²u], from Du=(1−q)u−b. The R11 radial tails now imply 1−Q₀≤1−(Es)²=O(Γ). Hence Q_c(1)=O(Γ), and improved polarization in the displayed Q_c(s,1) identity shows Es³−(Es)³=O(Γ). Since
    Es³−(Es)³=E[(s−Es)²(s+2Es)],
the portion of Es³ on s>M is O(Γ). On u<2ε√n, s≤M the contribution is O(Γ) by Var u/n. On the remaining bulk Cauchy and the fourth moment estimate give E[χ tr A³]≤√(Eq Eχ² tr A⁴)=O(√Γ). Thus Γ≤C√(Γ/n)+1/n, so Γ=O(1/n).

This proves 1−Q₀+Var s+K=O(1/n), Var u=O(1), Var_F A=O(1/n). Applying the ambient alignment argument of R11 starting at EA=T−bS gives
    E‖A−T‖_F²+E|ν−Tx|²=O(1/n), tr T⁴=O(1/n), tr T²=1+O(1/n), ‖S−T²‖_*=O(1/n).
R12 now works with just two changes. In the centered trace estimate take f=χφ, φ=A:C as there. Replace the contact bound by
    Q(f)≥−2(Ef)E[(1+q)f]+(1+Q₀)(Ef)²
from ordinary centered stability. The right side is o(1) for fixed cutoff since Ef=o(1), Eφ²=O(1) and q is bounded on the support. The limiting spectral lower edge is still β/2 for β=lim b√n, from t≥b/(3−Q₀) in R27. The R12 two-root exclusion uses no strict upper bound β<2. Thus the empirical spectrum of √n T tends to δ₁, in particular √n tr T³→1, ‖T−I/√n‖_F→0 and E|ν−x/√n|²→0.

## R29. At late switches the essential dimension must be k+o(k)

Continue in the switch setting of R27, with the strict interior multiplier. Let Ω⊂R^n denote the compact core of Gaussian mass m. Under ambient Gaussian probability γ set
    σ²=tr T², c₃=tr T³, g=(x·Tx−tr T)/2, a=m-quantile of g, d=g−a,
    F={d≤0}, Δ=1_Ω−1_F, J={Δ≠0}, W=|Tx|², v=ν·Tx.
We need only the first-moment part of R15, with sign reversed for b and mass m instead of a median.

First, a=√π(m−1/2)−c₃/3+O(1/n) and ∫_F g dγ=−σ/(2√π)+O(1/n). Indeed the characteristic function φ of g is the product of exp(−iξt/2)(1−iξt)^(−1/2) over eigenvalues t of T; it has the expansion
    φ(ξ)=exp(−σ² ξ²/4)(1−i c₃ ξ³/6)+error,
with error of order O(1/n) in L¹((1+|ξ|^(−2))dξ). On |ξ|≤n^(1/20) this follows from the Taylor log remainder O(ξ⁴ tr T⁴), squared cubic term O(ξ⁶/n), and Gaussian decay. Above that cutoff use
    |φ(ξ)|≤(1+‖T‖op² ξ²)^(−σ²/(4‖T‖op²))
by concavity of log and ‖T‖op=O(n^(−1/4)), giving negligible integral. Fourier inversion yields γ(g≤0)=1/2+c₃/(3√π σ³)+O(1/n) and density 1/(σ√π)+O(n^(−1/2)) near zero within O(n^(−1/2)); this gives a since σ=1+O(1/n). Also ∫|g|dγ=σ/√π+O(1/n) by the integral of 2(1−Re φ(ξ))/(π ξ²) on ξ>0. The truncated first moment at zero is minus half that since g is centered, and shifting to a costs O(1/n).

Gaussian divergence gives ∫_Ω g dγ=−Pσ²/2. Thus
    ∫_J |d|dγ=∫ Δ g dγ=O(1/n),      γ(J)=O(n^(−1/2)),
by the bounded density and P=1/√π+O(1/n). On Σ, E(v−1)²≤E|ν−Tx|²=O(1/n); also E(ν·Tν)=c₃+O(1/n) by R28's trace norm approximation. The identity Dd=−2g−ν·Tν+bv and the even Poincaré estimate Var d≤E|∇_Σ d|²≤E|ν−Tx|² give Ed²=O(1/n). Gaussian divergence again yields
    P E(vd)=∫ Δ(W−2gd)dγ=o(n^(−1/2)).
Here ∫Δ=0, ‖W−1‖_{L²(γ)}=O(n^(−1/2)), and ∫_J |gd|≤(∫_J |d|)^(1/2)(∫_J g²|d|)^(1/2)=o(n^(−1/2)) by uniformly bounded moments. The flux from F vanishes since d=0 on its boundary. Hence Ed=o(n^(−1/2)). Integrating Dd shows
    b=2a+c₃+o(n^(−1/2))=2√π(m−1/2)+c₃/3+o(n^(−1/2)).
Along any subsequence where b√n→β, R27 gives √(n/k)→β and R28 gives √n c₃→1. Therefore β=2β/3+1/3, so β=1 and n/k→1.

This does not rule out n=k+1 or even n−k→∞ sublinearly in k. Endpoint multipliers and differentiable masses are separate cases in T27. The optional classification question remains open in this argument.

## R30. Two further restrictions on the Viana matrix obstruction

Separate from the Gaussian equality discussion above. In the notation of T29–30, the following is a partial audit of the preprint https://arxiv.org/pdf/1907.09445 (not a claim about the published proof). On the smooth compact double cover in the unit sphere let e be position, N the unit normal, A=−∇N, q=tr A², c=tr A>0, d=dim Σ and E normalized area. Use Q(f)=∫(|∇f|²−(d+q)f²), assumed nonnegative on even mean-zero tests. Write T=ENeᵀ, V=Eeeᵀ, M=ENNᵀ, X=M−V. Assume T invertible symmetric as in Viana Lemmas 3.3–5. Coordinate differentiation gives
    (d+1)V+M=I+cT,     EA=cM−dT.
Indeed Δe=−de+cN, ΔN=−qN+ce, and ∑∇e_i⊗∇e_i interpreted as the ambient tangent projection I−eeᵀ−NNᵀ. Integrate Δ(eeᵀ) for the first formula and integrate (Δe)Nᵀ for the second.

One must have at least TWO negative eigenvalues of T. Diagonalize T and put G_ij=e_i N_j. For i≠j we have Q(G_ij)≥0 by centering, Q(G_ij)=Q(G_ji) since their difference is Jacobi, and ∑_j Q(G_ij)=−ct_i. If just one t₀<0, all t_i>0 for i>0, so Q(G_ii)<0 there. Also Q(G_ii,G_jj)<0 for distinct positive indices: their positively weighted difference can be made mean-zero, forcing the cross form negative. Hence Q(G_00)=Q(∑_{i>0}G_ii)≤∑_{i>0}Q(G_ii), since e·N=0. Adding ∑_{i>0}Q(G_0i) and using the symmetric off-diagonal energies gives −ct₀≤−c∑_{i>0}t_i<0, impossible. This rules out the specific formal T of T29 geometrically, not the formal β=0 problem. It does not rule out data with two eigenvalues of each sign.

## R31. Coupled odd Jacobi inertia

Under the same smooth compact hypotheses on the odd scalar space let A₀=−Δ−d, A₁=−Δ−q. The following strengthen the available odd tests:
    ind⁻ A₀=ind⁻ A₁=ind⁻ [[A₀,−c],[−c,A₁]]=number of positive eigenvalues of T,
    A₁−c² A₀⁻¹⪰0,      A₀−c² A₁⁻¹⪰0.
The scalar blocks are invertible. Indeed the block form on (f,g) equals ∑_j Q(f N_j+g e_j), hence is nonnegative when E(fN+ge)=0. On the subspace (a·e,0) it is −caᵀTa; this subspace is orthogonal for that form to exactly the stated centered space, and provides a direct complement by invertibility of T. The analogous complement (0,a·N) works as well. This proves the index assertions also for the scalar blocks by restriction. A nonzero element in the kernel of either scalar block paired with varying elements of the other gives an extra negative direction (the coupling −c is injective). Explicitly, if A₀f=0 take (f,εf), orthogonalize against the fixed negative A₀ eigenvectors in the first slot at cost O(ε²), retaining −2εc‖f‖²+O(ε²)<0 in addition to the already maximal negative index. The Schur bounds follow by testing (cA₀⁻¹g,g), respectively (f,cA₁⁻¹f), which are form-orthogonal to all first, respectively second, slot functions. The Schur kernels contain the N, respectively e, coordinates by the Laplace equations.

Neither these block tests nor R30 currently prove a general centered zero direction; the published classification may be cited separately, but these calculations do not audit its published proof.

## R32. The β=0 obstruction persists at the selected minmax for formal matrices

This concerns only finite-dimensional algebra, not geometric realizability. Take d=2, c=1/2, 0<δ≪1, ε=δ², t=1/(4+c)−δ³. Set
    T=diag(t,t,−t,−t), X=diag(δ,−δ,0,0), D=diag(−ε,−ε,ε,ε).
The three are trace-free symmetric and T invertible. Put F(ϕ,a,β)=aᵀDa−2c aᵀXb−c bᵀTb, b=βϕa as in Viana's preprint Lemma 4.1. Then D+cXT⁻¹X is positive definite since c/t>1. Thus every centered pair Xa+Tb=0, |a|=1 yields F>0. Nevertheless the actual max-min m₁ of the preprint equals −ε. Indeed at β=0 the minimum is −ε. For the other direction take the proper arc in SO(4)×S³×R with ϕ=Id throughout, a=e₂ for β≤0, then a quarter-circle from e₂ to e₁ in their plane at β=0, then a=e₁ for β≥0. Here F≤−ε everywhere. The arc intersects every continuous image of the zero section homotopic to it: it runs from the negative to the positive end, so the mod-two intersection number is one (restrict the arc to endpoints beyond the compact homotopy and perturb transversely). Therefore m₁=−ε. At any critical point on that level β must be zero since nonzero β forces centering. For β=0 the vector a belongs to the first two-plane, hence Xa≠0. Such critical points exist, for instance a=e₁ and ϕ taking e₁ to e₂.

These data satisfy more than the bare trace requirements. Choose V=(I+cT−X)/4, M=V+X. Both have trace one and the joint covariance [[V,T],[T,M]] is positive definite for δ small: positive-index blocks have strict gap at δ=0, and on the negative-index blocks M_i=V_i=(1−ct)/4>t. The T30 nuclear norm constraint reduces to 2δ²/t≥2[(1−ct)²/(4t)−4t], true since the bracket is O(δ³). This does not model the full collection of curvature and stability identities, and no actual violation of the projective classification is asserted.

### R32 continued. Full V24.2, constant corrections, weighted and derivative Gram checks

Continue with those same d=2 data. Define signed diagonal moment matrices Y=E[(q−d)NNᵀ], Z=E[(q−d)eeᵀ] formally by
    Y_i−Z_i=D_i,  Y_i+Z_i=−c(M_i+V_i)X_i/t_i,
and take E[(q−d)Neᵀ]=−cX as required. Then r̄=tr Y=tr Z=O(δ²). In this notation the Variations V24 matrices X_geom,Y_geom,R,X_r,Y_r are V,M,T,Z,Y respectively.

For each coordinate i let A=N_iN, B=e_i e, C=e_i N and H be the i-th constant unit vector; replacing C by N_i e makes no difference since their difference is a mean-zero Jacobi field. For these vector tests consider the scalar Jacobi form summed over the output components. All bilinear terms between different indices vanish by diagonality. Set A₀=A−(M_i/t_i)C, B₀=B−(V_i/t_i)C, H₀=H−C/t_i. The centered Gram matrix in the basis A₀+B₀,A₀−B₀,H₀ is
    [D_i+c(M_i+V_i)²/t_i−4ct_i]  ⊕  [[J_i,−J_i],[−J_i, 2d−r̄−c(1+2X_i)/t_i]],
    J_i=D_i+c X_i²/t_i.
Indeed Q(A)=Y_i−ct_i, Q(B)=−Z_i−ct_i, Q(A,B)=Q(C)=−ct_i, Q(A,C)=−cM_i, Q(B,C)=−cV_i, and the polarizations with H are minus 2d times the corresponding means minus their signed (q−d)-weighted means. The first entry is positive on positive indices by strict covariance at δ=0, and equals ε−O(δ³)>0 on negative indices. On every index J_i>0 tends to zero and the bottom-right entry tends to 4∓9/4>0. Thus the whole matrix is positive definite, implying V24.2 and hence V24.3 as well as the additional constant-subtraction tests in that summed framework. This says nothing about individual scalar-output tests not resolved by these moments.

For a=d−c²/d, the Gram matrix of (N_i,e_i) weighted by q−c²/d has entries (Y_i+aM_i, −cX_i+a t_i, Z_i+aV_i) in upper triangular order. This matrix is positive definite: on positive indices this follows by continuity, and on negative ones its determinant is
    a²[((1−ct)/4)²−t²]−ε²/4 >0
since the bracket is a positive constant times δ³ to leading order. The coordinate gradient Gram matrix of (N_i,e_i) has entries (dM_i+Y_i−ct_i, dt_i−cM_i, dV_i−ct_i). Positive indices have strict margin at δ=0, with diagonal 4/9 and off-diagonal 11/36. On negative indices M_i=V_i>t and Y_i=ε/2; even without this Y_i term the diagonal dV_i+ct exceeds the absolute off-diagonal dt+cM_i since d>c. All checks are necessary moment tests, not a realization or a geometric counterexample.

## R33. A higher-dimensional formal example near Clifford data

Variations notes that the R32 d=2 data violate the special Cayley–Hamilton identity A²−cA=(q−c²)Π/2 on the tangent plane; none of these examples is meant as a geometric realization. To avoid relying on d=2 and to put the limiting data at a Clifford point, take d=5, three positive coordinates and four negative ones. As before δ>0 is sufficiently small. Use
    X=diag(δ,−δ,0,0,0,0,0),    D=δ² diag(−2,−2,1,3/4,3/4,3/4,3/4),
    t=1/6−(31/30)δ²,    s=3t/4,   c=7−(1−14δ²)/t→1,
    t_i=t+5X_i/[2(7−c)] for i≤3,     t_i=−s for i>3.
Then T=diag(t_i) has trace zero. Let V=(I+cT−X)/7, M=V+X. For W_i=(V_i+M_i)/2 one has exactly W_i=t_i+2δ² on positive indices and W_i=s+δ²/20 on negative ones, using (7+c)s=1−7δ²/20. Hence M_iV_i−t_i²=W_i²−X_i²/4−t_i²>0. The limiting covariances are those of the product S²(1/√2)×S³(1/√2) with its normal chosen to give c=1.

Define Y,Z by the same R32 prescription, so r̄=tr Y=tr Z=O(δ²). All the centered Gram tests in R32 pass. In fact J_i=D_i+cX_i²/t_i is positive on the first two indices since c/t_i→6, and positive elsewhere. The scalar entry Q_+=D_i+4c(W_i²−t_i²)/t_i has ratio to δ² tending to 14 on i=1,2, to 17 on i=3 and to 3/4−8/20=7/20 on negative indices. The lower right entry of the constant-correction block tends to 10−6=4 on positive indices and to 10+8=18 on negative ones. The (q−c²/d)-weighted Gram determinant is exactly
    (a−cX_i/t_i)²(W_i²−t_i²)−(aX_i+D_i)²/4,
    a=d−c²/d,
hence positive to order δ² as for the unweighted covariance. For the gradient Gram on i≤3 put x=X_i, U=(d−c)t_i+2dδ²→2/3, and write the entries in the order (e_i,N_i):
    U−dx/2,    U−2(d+c)δ²−cx/2,    U+(d/2−c)x+D_i/2+O(δ³).
Its determinant is
    U[4(d+c)δ²+D_i/2]−(d−c)² x²/4+O(δ³)
with strictly positive leading coefficient. At negative indices the first diagonal exceeds the absolute off-diagonal by (d−c)δ²/20, and the second diagonal adds D_i/2>0. The directional upper bound for the trace-free shape tensor B=A−(c/d)Π,
    E B² ⪯ ((d−1)/d) E[(q−c²/d)Π],
also holds strictly by continuity: at the limiting Clifford data both eigenvalues have multiplicity at least two, so the trace-free scalar Cauchy inequality is strict on tangent directions and EΠ≻0. Here Π=I−eeᵀ−NNᵀ and all needed first and second moments of A follow from EA=cM−dT and EA²=dM+Y−cT.

Finally the same proper arc as in R32 gives m₁=−2δ², with every critical point at that level having β=0, Xa≠0, since all J_i are positive. Thus selection of the actual max-min does not remove the defect at this level of matrix information, even with a Clifford limiting covariance and these additional checks. This is a limitation of that method, not a counterexample to the geometric theorem.

## R34. Nonlinear radial ascent improves T34's support range

Independent of the projective classification, conditional on T35–39 or any width theorem admitting the same three-piece family. In the wrong-sign setting λ=b>0, E u=U>0, d=n−1, t=|x|², u=x·ν, b√d≤.4, assume the radial stationarity identity
    E[(d−t−bu)g(t)+2(t−u²)g′(t)]=0,
E u²≤(3U²+bU)/2, E u₋²≤b²/16, and the usual cutoff hypotheses of T31–36. E here denotes normalized Gaussian boundary expectation on the original hypersurface. Let d→∞ and suppose U/d^{1/6}→∞. Then the T32–33 sweep can be modified to have maximal upper Gaussian cost at most exp(b²/4) times the starting perimeter. Thus if T35–39 holds, a violating sequence with P≤j_n(1/2) and b≤b_n must have U=O(d^{1/6}). This is NOT an unconditional width classification or an exclusion at smaller U.

**Radial map.** Write z=d−t. Replace the middle dilation by y=e^{θ(t)}x with θ≥0 smooth, η=1+2tθ′>0, equal to a constant θ off a bounded t interval. For fixed d use a compact family with uniform bounds there. For v≥0 write
    ψ_v=exp(dv−(e^{2v}−1)t/2),   f=∫₀^θ ψ_v dv.
By the area formula and tangent inequality for the square root, the relative cost of the middle piece is at most
    E ψ_θ η[1+(η^{−2}−1)u²/(2t)].
The expression at t=0 is read by continuity of its coefficient. Since ∂_v ψ_v=(d−e^{2v}t)ψ_v, direct differentiation gives
    ψ_θ η−1=(d−t)f+2t f′.
Apply stationarity. The relative cost is at most
    1+E[b u f−G u²],      G=∫₀^θ (e^{2v}−1)ψ_v dv −2t ψ_θ (θ′)²/η.        (34.1)
Indeed the θ′ term from 2f′ combines with (η^{−1}−η)/(2t) to give 2t(θ′)²/η.

For T36 diffuse recovery, write g₀(y)=exp(−|y|²/(2d)) for the conformal factor to avoid overloading h below, and use the middle path Q(g₀(y)e^{θ(t)} δ_Ω(x)/ε), x the inverse image of y. At constant θ this is exactly T36 at shift zero. Continuity and the tail argument of T36 apply since the map is a constant dilation off a compact region; on compacts the family is smoothly bi-Lipschitz, and composition on H¹ is continuous by smooth approximation. After change of variables and coarea in δ_Ω(x), the leading gradient factor squared is |e^θ DF(x)^{−T}ν|²=1+(η^{−2}−1)u²/t at the interface, F(x)=e^{θ(t)}x. The other terms from ∇log(g₀ e^θ) have o(1) effect as in T36. Along normal rays x=x₀+τν(x₀), the same argument as in T36 applies on compact pieces, since the weights are continuous and the middle factor g₀ e^θ is bounded below; the gradient of δ_Ω on nearest regular rays equals ν(x₀) a.e. The T36 normal-map bound at a=1 holds prior to the change of variables, and the image is outward in radius so the extra Gaussian ratio is ≤1. Passing to the limit on the middle piece gives the displayed tangent upper cost by taking the one-dimensional transition with gradient and potential integrals both approaching σ/2. Thus use of (34.1) does not presuppose an area recovery theorem for arbitrary BV deformations.

**Moments.** We have E z=bU and 0≤bU≤.4 since U²≤Et=d−bU. Stationarity with exp(sz) gives, for positive small s, (1+2s+b/(2√d))E z exp(sz)≤(b√d+2sd)E exp(sz), by u≤√t≤√d−z/(2√d). Using −u≤√t gives the analogous inequality for −z and positive s with denominator 1−2s−b/(2√d). Thus E exp(s|z|)≤2exp(C(s+s²d)) for 0≤s≤1/8, by integration (or truncated moments first). For the negative z side one can first apply the identity to exp(−s z) times a decreasing smooth cutoff in t; the upper differential inequality for the truncated integral retains its favorable sign, then pass to the limit. In particular E|z|^p=O_p(d^{p/2}) and tails beyond |z|>√d log d are negligible to every inverse power of d even with polynomial factors in t,d and exp(C b|z|/U), by exponential tilting. Also E u⁴≤d E u²+(E z² E u⁴)^{1/2}=O(d(1+U²)). The first two nontrivial moment identities give
    E z²=b E uz+2E(t−u²)≤2d+O(√d),
    E z³=b E uz²+4E(t−u²)z=O(d(1+U)),
by Cauchy, the fourth moments and E z=O(1).

**Ascent.** Put h₀=b/U and take h from 0 to h₀. Choose θ=h−h² z/6 on |z|≤√d log d, cutting the second term smoothly to zero outside |z|≤2√d log d by a fixed rescaled bump. Then θ=h(1+o(1)) for h>0, η=1+O(d h²)>0 everywhere. On the core, since h₀√d log d→0,
    f²/G=1+(z−2)h/3 + h²[1/9−z/6+z²/18−t/9] + h³ P₃(z,t)
             +O(h⁴(1+|z|+√t)⁴).                                    (34.2)
Here G>0, P₃ a polynomial with monomials z^j t^k satisfying j+2k≤3. To check, first omit the θ′ term: f=θ+zθ²/2+(z²/6−t/3)θ³+…, while ∫(e^{2v}−1)ψ_vdv=θ²+2(1+z)θ³/3+(1/3+z/2+z²/4−t/2)θ⁴+…. The quotient is 1+(z−2)θ/3+θ²(1/9−5z/18+z²/9−t/6)+…. Substitution of θ and addition of t h²/18 from the derivative cost give (34.2). The analytic remainder follows by rescaling v=h w: f/h and G/h² are analytic in h,hz,h²t near zero with constant terms 1, and expanding in the weighted degrees 1,1,2 of these arguments. In particular |E P₃|=O(d(1+U)) since t=d−z.

On the core complete the square b u f−G u²≤(b²/4) f²/G. The expectation of (34.2) there is at most 1+(bU−2)h/3+o(h): the leading order d h² terms cancel by the z² estimate and the remaining errors are O(h²√d+h³d(1+U)+h⁴d²)=o(h), using h≤.4/(U√d) and U≫d^{1/6}. Off the core the actual unsquared cost in (34.1) is bounded above in absolute value by C(bh|u|+h²u²)exp(2h|z|). This gives o(b²) for h≤h₀. For h≥h₀/10 it gives o(b² h) if b√d stays bounded below by an inverse power of d. A uniform version for arbitrarily tiny b is supplied below. For h<h₀/10, the direct leading estimate E[b u f−G u²]≤bhU+o(b²) already gives a strict margin.

**Bridge and final segment.** At h=h₀ interpolate the coefficient 1/6 to zero. Uniformly along this interpolation f=h₀(1+o(1)), G=h₀²(1+o(1)) on the core with negligible tail as above. Hence (34.1) costs at most 1+bh₀U−h₀²Eu²+o(b²)≤1+o(b²). The endpoint dilation has H=e^{2h₀}−1=(2+o(1))b/U. Since H√d=o(1), the tilt weight exp(Hz/2) tends to 1 in L², so U_H=(1+o(1))U>b/H. Apply the final segment of T33: for τ≥√(Hd+2) the completed-square bound exp(Hd/2+bτ−τ²/2) is below 1, since b√(Hd+2)=o(1). Below this endpoint the tilted negative second moment with exp(Hτu₋) is at most exp(H(τ²+d)/2)b²/16 by the crude T33 bound, which is not uniform when Hd→∞. Instead, by Cauchy and u²≤t one has E_H[u² exp(Hτ|u|)]≤O(d) E_H[exp(2Hτ√t)]^{1/2}. Here Hτ√d=O((b/U)√d√(Hd+2))=o(1) by U≫d^{1/6}, so the expectation is bounded by the z moment estimates. Thus H² times the tilted second moment is o(1); Taylor gives the same final comparison as T33. The inward segment is unchanged.

For the very small b regime b√d≤d^{−1} one need not use this nonlinear path. T32 at H=1.5/d applies and E_H u=(1+o(1))U>b/H by the same L² tilt and E u²=O(U²), so T33 suffices. For b√d≥d^{−1}, h₀≥d^{−2} and all tail errors above are smaller than any required fixed power. Finally T32's strict scalar margin log[p_n(√d)/j_n(1/2)]>b_n²/4 gives the claimed obstruction.

### R34a. Unfinished extension via the output radius

This is a direction for the independent width route, NOT an established claim. Transport cold-read R34, and T40 makes the diffuse recovery there unnecessary if the general L¹ path theorem is used. Stability reports an alternative half-mass strategy. The following notes preserve the potential smaller-U extension but do not supersede R34.

Improve the ascent by setting θ=h+a h²(e^{2θ}(t−U²)−α), α=d−U²−bU, on the central shell, with a near 1/6. Relative to the model u=U, s=t−U²∼χ²_α, this makes θ affine in the OUTPUT y=e^{2θ}s, say θ=g(y). Replace ψ_v by φ_v=exp(α v−(e^{2v}−1)s/2), a relative O(b²) change on v=O(b/U). Then E∫₀^θ φ_v dv=E g(y), and E∫₀^θ(e^{2v}−1)φ_v dv=E[(e^{2g}−1)/2−g], by change of variables in the model law. Replace t by s in the derivative correction of (34.1); the corresponding model expectation is 2E[y e^{2g(y)} g′(y)²]. Thus up to lower terms the variance of g exactly cancels this derivative cost by the χ² radial eigenfunction identity Var g=2E[y g′²]. This removes the h⁴d² remainder in (34.2) in that idealized model, retaining the cubic slack. If transferring to the actual law, the exact Stein discrepancy for s is
    E[(α−s)F(s)+2sF′(s)]=E[b(u−U)F(s)+2(u²−U²)F′(s)].
The critical residual linear in u−U is (b f−2UG)(u−U), with f,G from (34.1). At h=b/(2U), a=1/6 cancels its leading dependence on z=d−t, and adjusting a slightly could cancel its entire radial first-chaos coefficient. The remaining order (h√d)² higher radial modes might pair with O(b) errors from the approximate equations (D+2)(q−1)=2|∇A|²−2(q−1)²+2b tr A³ and Du=(1−q)u+b. Needed: a rigorous cutoff estimate at that scale for curvature errors, the transfer of the smooth radial test by the Stein identity, and proof that the parameter tuning and exterior path work uniformly, e.g. for U≫√log d. No such estimates are claimed here.

## R35. Exact switch order in pressure coordinates

Use the notation of Reflections R34, with pressure μ≥0. For each integer k≥1, put
    B_k(μ)=max_{0≤m≤1} [j_k(m)+μ(m−1/2)],    M_k(μ)=F_k(R_k),
where F_k is the χ_k CDF, R_k−(k−1)/R_k=μ and j_k is the χ_k density at that quantile. Thus M_k is the INSIDE mass, the complement has mass 1−M_k, and B_k′=M_k−1/2. At k=1 take R_1=μ and use the continuous density extension to mass zero. At μ>0 the displayed maximum is strict and interior by strict concavity. Each B_k upper bounds the pressure width whenever that rank is available, by the exterior-cylinder sweep.

For i<j, let τ_ij be the crossing of the density profiles in R1–6. Denote by b_i(m)=−j_i′(m) the slope charge; b_j(τ_ij)<b_i(τ_ij) by strict crossing. There is one and only one pressure crossing p_ij, with
    b_j(τ_ij)<p_ij<b_i(τ_ij),
    B_j<B_i for 0≤μ<p_ij,       B_j>B_i for μ>p_ij.
Indeed at the left endpoint the rank-j maximizing mass is τ_ij and i has strictly larger maximum; at the right endpoint the reverse holds. At any zero B_j=B_i, evaluating each other maximum at the first rank's maximizing mass gives M_i<τ_ij<M_j by R1, strictly since the two ranks cannot have the same slope there. Hence the difference has strictly positive derivative at every zero. At zero pressure the peak heights strictly decrease, including k=1 by direct comparison. This proves the claim.

Write p_k=p_{k,k+1}. Every rank wins at some pressure: choose a mass m>1/2 where j_k is strictly below every other j_i, as provided by R6, then μ=b_k(m)>0 gives B_k(μ)=j_k(m)+μ(m−1/2)<B_i(μ) by evaluation at m. Therefore p_k strictly decreases, with no rank skipped. More explicitly,
    b_{k+1}(τ_k)<p_k<b_k(τ_k)<b_k(τ_{k−1})<p_{k−1}
for k≥2. Chaining adjacent comparisons locates all winners, also in any finite truncation.

**Large k.** Put u=1/√k. Then
    b_k(τ_k)=u+7u³/30+O(u⁵),        b_{k+1}(τ_k)=u+u³/15+O(u⁵),
    p_k=u+3u³/20+O(u⁵).                                              (35.1)
Indeed R5 gives √π(τ_k−1/2)=u/3+13u³/108+O(u⁵). The moving baseline of R6 is √π(F_k(√k)−1/2)=u/3+u³/270+O(u⁵) by A=1−u²/6+O(u⁴) and W=1/3+(8/135)u²+O(u⁴). Thus the two radii at τ_k exceed their respective √rank by 7u³/60 and 17u³/60 up to O(u⁵), using 1/√(k+1)=u−u³/2+O(u⁵). Substituting gives the first two formulas. Each pressure maximum differs from its tangent at b_i(τ_k) by
    [1/(4√π)+O(u²)] (μ−b_i(τ_k))²
uniformly over the crossing bracket, by B_i″=j_i(M_i)/(2−μ/R_i). The tangent lines coincide. Equating at the crossing makes the distances from the two endpoints equal up to O(u⁵), proving (35.1).

## R36. Asymptotic restrictions for a pressure deficit at the switch

This is conditional on a convex pressure-saddle realization; it requires no projective input. Suppose k→∞, μ=p_k, and the pressure width W in some ambient dimension at least k+1 is realized at pressure μ by the exterior of a compact convex symmetric stationary core Ω in essential dimension n (possibly times free factors). Assume smoothness and ordinary even volume stability on the core, Gaussian perimeter P, inside mass m, and
    W(μ)=P+μ(m−1/2)≤B_k(μ),      M_k(μ)≤m≤M_{k+1}(μ).
The mass condition holds e.g. at a local maximum of min_i B_i−W when W has a differentiable upper support of slope m−1/2 at that point. Indeed the upper support gives a lower comparison to the deficit with the same value; the left slope of the resulting comparison must be nonnegative and the right slope nonpositive.

Assume also the zero-pressure width theorem T35–40 in the CORE dimension. Then n/k→1 and B_k−W=o(1) (indeed O(1/k)). To see this, (35.1) gives m=1/2+1/(3√(πk))+O(k^(−3/2)), P≤1/√π+O(1/k). Bounded n≥2 are excluded by the signed-distance sweep in core dimension: its maximum is at most P exp(μ²/2) as in T31–36, whereas the zero-pressure peak is ≥(1+1/(12n)+O(n^(−2)))/√π, strictly above 1/√π for each fixed n≥2. The n=2 zero-pressure claim can also be replaced by the direct plane isoperimetric comparison, giving strict separation at half mass, then continuity. Rank one is excluded directly by the required mass and stationary radius. Thus n→∞, n≥c k and P=1/√π+O(1/k); R27 yields n≤(4+o(1))k. Now R28 and R29 apply with b=μ, since only these quantitative inputs and not exact tie attainment were needed in their proofs. Hence n/k→1. This does not establish the existence and convexity hypotheses or exclude a positive pressure deficit.

## R37. Optional odd spectral upgrade at a terminal contact

Work with R27 in dimension d+1, b√d=β bounded above and away from 0 and s₀=d−U(U−b)∈[0,1]. For a unit T-eigenvector v with √d Tv=a v, a=O(1), put x_v=x·v, Y=√dν_v, e=Y−a x_v, G=|∇e|. Assume E(e²+G²)=O(1/d), d e² uniformly integrable, Var u=O(1/d), and an even cutoff χ∈[0,1] tending to 1 in probability, supported where f=|A−HΠ/d|≤C/√d and u≤2√d, with E|∇χ|²=O(1/d). Here Π=I−ννᵀ. Then E e²=o(1/d). This was sought in an alternate approach to eliminating isolated spectral outliers; Stability reports a simpler x_v² test for that purpose.

On the support of χ, q=H²/d+f² is bounded, Eχ²(q−1)²=O(1/d²), ‖A‖op=O(1/√d), and G=O(1). Thus R=(D+1)e=(1−q−aβ/d)Y satisfies Eχ²R²=o(1/d). For the e term use uniform integrability, and for x_v use bounded higher moments from Dx_v=−x_v+bν_v and |∇x_v|≤1 (integration against odd powers gives uniform bounds recursively). Set ρ=(1+√d G²)^(−1/16), ζ=χρ, so G|ρ′|≤ρ/8 and sup_{G≤C′} G²ρ²=o(1). Then
    E G²|∇ζ|² ≤ o(1/d)+(1/32)E ζ² |∇²e|².
The weighted Bochner formula with Ric_μ=I−b A−A² gives
    D G²/2=|∇²e|²−(b A+A²)(∇e,∇e)+∇e·∇R.
Multiply by ζ² and integrate the last term by parts. The term with ζ² R De is o(1/d) by De=−e+R. The remaining mixed terms together are bounded by
    2(E G²|∇ζ|²)^(1/2) [(E ζ²|∇²e|²)^(1/2)+(E ζ²R²)^(1/2)].
The curvature contribution is O(1/d²). Absorb to obtain E ζ²|∇²e|²=o(1/d), hence E G²|∇ζ|²=o(1/d) and E|∇ζ|²=o(1) by |ρ′|≤C d^{1/4}ρ. In the ambient derivative of ζ∇e the additional normal component costs at most O(1/d)E G². Also E∇e=E(x−bν)e=a(S−bT)v−b Eν e is o(1/√d) since ‖S‖op=O(1/d) by E qννᵀ=E A² and E|q−1|=O(1/d) when E f²=O(1/d), Var u=O(1/d); here E f²≤s₀/d follows from R27. Since ζ→1 in probability, Eζ∇e=o(1/√d) by Cauchy. Even centered stability componentwise gives Eζ²G²=o(1/d).

Finally apply S2 to the odd scalar ζ clip(√d e,±M) with fixed M. Its gradient tends to zero in L², and its L² norm is bounded by 1+o(1) times that of the gradient: in S2, b‖T⁻¹‖op≤3 and the normal mean squared is ≤‖S‖op times the scalar second moment. Removing ζ and then the clipping by uniform integrability proves the claim.

## R38. Diffuse residue: a trace-free tensor obstruction without a free dimension

This is an alternate closure of one asymptotic terminal case from Stability's pressure argument. Assume R27 with d=n−1→∞, β=b√d→β₀∈(0,2), 0≤s₀=d−U(U−b)≤1. Write Π=I−ννᵀ, B=A−HΠ/d as an ambient tensor vanishing on ν, f=|B|, ε=E f². Assume the relative concentration estimates
    s₀=O(d ε),     Var u=O(ε),     Var_F B=O(ε/d),     ‖EB‖op=o(1/√d).       (38.1)
Then the core is a sphere for all sufficiently large d in such a sequence. No stability under an extra free Gaussian dimension is required. We argue by contradiction along a nonspherical subsequence with ε>0; R27 gives ε≤s₀/d.

**Relative tails and cubic bound.** With t=|x|², X=x−uν, E|X|²=s₀−Var u≤s₀, write w=(t−d−C)_+ for C large fixed. On w>0, t−d−bu≥w/2 for large d. Radial stationarity tested with w^m gives E w^{m+1}≤4m E|X|² w^{m−1}. Hence E w²=O(s₀), E w³=O(d s₀) by splitting w<1 and w≥1. For m≥3 bound |X|²≤t≤w+d+C there and iterate, obtaining E w^j≤C_j d^{⌊(j−1)/2⌋}s₀ for j≥2. Thus above t>2d every fixed polynomial moment is O_N(s₀ d^(−N)) for any fixed N. This applies to f,u since 0≤f≤|A|≤H≤u≤√t.

We have Var f=O(ε/d), E(q−1)=(U−b)²/d+Var u/d+ε−1. In particular E|q−1|=O(1/d) using q=H²/d+f². The identity E(qu)=U−b gives
    1−Eq−b/U=Cov(u,q)/U=O(ε/d).
Indeed the H² part costs O(Var u/√d) before division by U using t≤2d plus the tail. For the f² part expand about Ef and use Var f=O(ε/d), Cauchy in the linear term and |u−U|≤C√d in the quadratic one. The corrected form Q_c of R28 then satisfies 0≤Q_c(1)=O(ε/d).

The intrinsic Simons equation for B is DB=(1−q)B−b(A²−qΠ/d). Thus the scalar test f, by Kato and integration, yields
    0≤Q_c(f)≤b E tr BA² ≤ b E[(2H/d) f²+f³] = O(ε/d)+b E f³.
Polarizing with 1 as in R28 gives
    E f³−(Ef)³ = O(ε/d) + O(√[(ε/d)(b E f³)]).
For detail, write E[(q−1)f]=E f³+(Ef)E[H²/d−1]+Cov(H²/d,f). The covariance is O(ε/d) by the relative tail, Var u, Var f. Substitute E[H²/d−1]=−b/U−ε+O(ε/d), and note ε−(Ef)²=O(ε/d). In the correction 2E[(f−(Ef)u/U)(1−u/U)] both norms are O(√(ε/d)). Since b(Ef)³=O(ε/d), absorption gives
    E[(f−Ef)²(f+2Ef)]=O(ε/d),   E[f³ 1_{f>2/√d}]=O(ε/d).              (38.2)

**Cutoff and fourth powers.** Take L=d^(−1/4), χ=1 below 2/√d and zero above L as a function of f, interpolating linearly in log f. We have E[f²|∇χ|²]=o(ε/d). Indeed pair DB with B min(1,L/f), interpreting the product continuously at zero. Integration gives
    E[1_{f<L}|∇f|²] ≤ E[(q−1+2bH/d+b f) f min(f,L)].
The f² portion of q costs O(ε/d) by (38.2): below 2/√d use f⁴≤4f²/d, and above it use L f³. For the H²/d−1 term split H=U−b+(u−U). The constant shift from 1 is O(1/d). The linear and quadratic errors are bounded on t≤2d by C|u−U|/√d; thus their integral is O(ε/d) by Cauchy and E[f²min(f,L)²]=O(ε/d) from the same f⁴ bound, with the outside negligible. The b terms also cost O(ε/d). The log cutoff contributes a further factor O((log d)^(−2)) as required.

Set M=Eχ B. Then E‖χB−B‖²≤E f² 1_{f>2/√d}=O(ε/d) by Var f. It follows that ‖M‖_F²=(1+o(1))ε, tr M=0 and ‖M‖op=o(1/√d). On f≤L,
    E[1_{f≤L} tr B⁴]=o(ε/d).
To see this use the Schatten triangle against EB, whose fourth trace is ≤‖EB‖op² ε, and bound the remaining fourth trace by (L+√ε)²‖B−EB‖² on this range.

**Upper bound.** The exact corrected tensor test, summed over ambient components, is
    2E‖χB−(u/U)M‖²+(b/U)‖M‖²
        ≤ b Eχ² tr BA²+2 Eχ² tr(B²A²)+E f²|∇χ|².
This follows from DB as above and |∇^{amb}(χB)|²=|∇(χB)|²+2χ² tr(B²A²). Substitute A=B+(H/d)Π, use the fourth-trace bound, and bound Eχ²|tr B³|≤√(ε Eχ² tr B⁴)=o(ε/√d). In the terms with f² one can replace H/d by 1/√d up to lower order: Eχ² f² |u−U|=O(ε/√d) by Cauchy and the f⁴ bound used in the cutoff estimate, and t>2d is negligible. This gives an upper bound (2β+2+o(1)) ε/d.

**Lower bound.** Let S=Eννᵀ. We have S=(I+o_op(1))/d. Indeed E qννᵀ=E A² by the normal equation, so ‖S‖op≤E‖A‖op²+E|q−1|=O(1/d). The term E f²ννᵀ has operator norm O(ε/d) by Var f. The remaining error E(H²/d−1)ννᵀ is o_op(1/d) by Cauchy on each unit direction using E(H²/d−1)²=O(1/d²) and ‖S‖op=O(1/d). Expanding E A² now gives the claim since ‖E B²‖op≤‖EB‖op²+Var_F B=o(1/d), and the cross term is o_op(1/d) by Cauchy.

Because tr M=0, |EνᵀMν|≤‖M‖_F‖S−I/n‖_F=o(√(ε/d)). Even Poincaré gives Var(νᵀMν)≤4E|AMν|²=o(ε/d): the HΠ/d part costs O(ε/d²) by t≤2d and the relative tail; the B part costs at most ε‖M‖op². Since χB annihilates ν,
    E‖χB−M‖²≥2E|Mν|²−E(νᵀMν)²=(2+o(1)) ε/d.
This pointwise lower bound retains the off-diagonal normal block twice. Replacing M by (u/U)M changes the norm in L² by O(ε/√d)=o(√(ε/d)). Adding the b/U term shows that the left side of the corrected tensor test is at least (4+β−o(1)) ε/d, contradicting β₀<2. This proves the conditional closure.
