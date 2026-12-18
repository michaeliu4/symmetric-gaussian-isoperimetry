# S097. Exclude effective ranks 7, 8 and 9 on the rank-four arc

Stability S86–87. Use [G084](G084-CHI4-NEXT-ARC-CONTACT-APERTURE.md), [R097–100 shifted prices](R099-100-SHIFTED-COVARIANCE-PRICES.md), and [S095 short supports](S095-CHI4-SHORT-SUPPORT-BOUNDS.md). The coordinator and Rank cold-checked the spectral and radial identity interfaces and the coordinator independently reran all 24 exact rows; see [replay](S097-chi4-ranks-seven-nine-replay.py) and [output](S097-chi4-ranks-seven-nine-replay.out). This is a prospective contact exclusion, not a prescribed-half result.

## S86. Two-source angular interpolation with a low-band price (χ4 core comparison).

All statements below concern compact smooth convex centrally symmetric stationary even-stable n-dimensional cores of positive support u, with Gaussian probability mass m, perimeter P and H=u−b. Use d=n−1, t=r²=|x|², G=t−u², L=rρ_n(r), E normalized Gaussian surface mean, E₀ angular mean. The scalar substitutions V66 allow essentially the same test using just Lipschitz radial polynomials. This is a sufficient comparison criterion, not an assertion that a particular band has been certified.

**Harmonic interpolation.** Put W=F_n(r)−a, ω=m−a=E₀W. For any even angular test φ in H¹, any even f in L², α≥0, β real, and c=1+4/n:
\[
 E_0[2φW-W^2-2ω(φ-W)-|\nabla_0φ|^2/(2n)+α(2βφ f-φ^2)-α^2β^2 f^2/(α+c)]
 \le ω^2+\frac{αcβ^2}{α+c}(\|\Pi_2 f\|^2+(E_0 f)^2).
\]
Indeed, subtract ω² and use 2E₀φ(W−ω)−E₀(W−ω)²≤Var₀ φ. The degree-two gap 2n pays variance and degree ≥4 leaves c times the high-frequency energy by the eigenvalue 4(n+2). Complete the square separately on the high and low harmonics, using −α on all harmonics, −c additionally on the high ones, and no other term. This couples radial slope to the anisotropic low harmonics without differentiating the curvature-sensitive observable f.

**Normalization.** At a χ4 contact, take τ₄₅≤m≤τ₃₄, P=j₄(m), 0<b≤b₄(m), .4595≤b₀≤b≤b₁≤.577. Use R100 with a spectral center e and price A:
\[
 \|(T-.4S)^\circ\|^2+(U-.4-ne)^2/n\le A,\qquad
 T=E x\nu^\top,\ S=E\nu\nu^\top,\ U=E u .
\]
For .25≤e≤.31 set f=(1−.4b)(F_{n+2}(r)−.609)+.533(e+.4)−.4 Lt/(nu). R97 gives
\[
 \|\Pi_2 f\|^2=P^2(n+2)\|(T-.4 S)^\circ\|^2/(2n),\quad
 E_0 f=(1-.4b)(m-.609)+(.533-P)(e+.4)-P(U-.4-ne)/n .
\]
The magnitude of the sum of the first two terms in E₀ f is ≤.00864·.82+.00498·.71<.01063. Completing the square in U−.4−ne and using .5286<P<.53798 gives, for n≥6,
\[
 (\|\Pi_2 f\|^2+(E_0f)^2)/P \le .538 (n+2)A/(2n)+.00029=:\mathcal A ;
\]
indeed (n+2)·.01063²/(n·.5286)<.00029.

Put x=max(0,(b₀−.52132)/3.30), a=.60058488+x, p=.53797555−.52131x−1.5x². The χ4 formulas at .60058488 give j₄<.53797555 and .52131<b₄<.52132. Throughout [.60058488,.617635], 3<−j₄″=(1+3/r₄²)/j₄<3.30 since 2.012<r₄<2.045, .5286<j₄<.538. Hence 0≤ω≤.017051−x and
\[
 P-p+d_p(b)ω+2nτ ω^2\le 0
\]
for any affine d_p with both endpoints ≤.52131+3x and any 0≤2nτ≤1.5.

**Radial certificate.** Take φ=φ(r), z>0, u≥h>0. Define
\[
 J=G/u+r(u-h)(r-u)(u-z)^2/(hz^2u),\quad
 B=2n\{ u[2φW-W^2-2ω(φ-W)+α(2βφ f-φ^2)-α^2β^2 f^2/(α+c)]
 -Lαcβ^2\mathcal A/(α+c)\}-tJφ'^2
 -2n α^2β^2(.4Lt/n)^2(J-G/u)/(t(α+c)).
\]
J is a cubic polynomial in u, J≥G/u; the final term simply pays to replace the positive reciprocal 1/u in uf² by (J+u)/t. Hence B is cubic in u. Since E₀g=P E[ug/L], |∇₀r|²=tG/u², the previous two inequalities give
\[
 E[(L-pu+d_p(b)uW+τB)/L]\le0.
\]
Add the V66 drift and optional S71 trace terms:
\[
 Q=L-pu+d_p(b)uW+τB+\mathcal M(Y)+(r-u)\mathcal M(\eta)+\eta G(KH-1/r)
 +L[v(\ell uH²-H)-v'KHG/r]+wL[G-d(1-bu/2)],
\qquad \mathcal M(Y)=[1-bu+(1-n/t)u²]Y-GY'/r .
\]
Use Y=Y₀−k(b−b₀), k≥0; v≥0, w≥0; primes are r derivatives. Then E[min Q/L]≤0, minimizing over K∈{0,1/(4d),3/(4d),1}, ℓ=max(1/d,(1−2K)/(d−1),(1−1/(4d)−K)/(d−1)). Indeed the divergence of [Y+(r−u)η]X/L, X=x−uν, with negative sign gives the first drift pair; D u=H−u q, ∇u=AX give E[v(uq−H)−v' A(X,X)/r]=0. At K=A(X,X)/(GH) the tangents at 0,1/(2d),1/d lower-bound q/H²≥K²+(1−K)²/(d−1); take K=1/d if G=0. Finally EG≤d(1−bU/2) by S71. To certify positivity it suffices to test all 4 vertices at both ω endpoints and both b endpoints, charging the explicit subtraction u(k+Lℓv)(b₁−b₀)²/4: the dependence on ω is affine and the extra mixed f² contributes only concavity in b. As in V66, every endpoint expression is cubic in u. No constraint on the sign of η is used.


## S87. Mixed comparison on χ4: exact exclusions of effective ranks 7, 8, 9.

Under S86's hypotheses at a χ4 contact and with n=7,8,9, there is no core. This uses G81's pressure range, R94's pole bound, S83's every-direction short supports and R100's mixed price. It does not infer that a fixed-ambient minimizer is convex without a separate argument.

The accompanying **stability-S87.py** gives the full rational table and an exact replay. Its 24 rows indexed 7 to 30 each list
\[
 (i,n,b_0,b_1,h,M,e,A,z,\alpha,\beta,(\phi_j),(\text{integer coefficients})).
\]
The first pressure floors are .476, .467, .4595 respectively by G81, the upper endpoint is .577, and R94 gives r≤M=11.5,12.5,13.4 respectively. Take e,A from R100, h from S83. Use
\(R=2.73,2.91,3.07\) respectively, \(D=(r+2)/3,\ s=(r-R)/D\). The φ coefficients are unscaled ascending powers of s; divide the final 44 integers by 10¹², obtaining Y₀ and η on ascending powers 0,…,13, v on 0,…,10 and k,w,dₚ(b₀),dₚ(b₁),τ in that order. In particular v need not be a polynomial in s². Use S86 with exactly these choices.

Here are the scalar details to reproduce positivity without optimization. For each integer j from 2 to 13 on |r−j|≤.5 use the Taylor polynomials of degree 32 of L,F_n. Seeds are given by c_j times the sum of (−j²/2)^i/i!, 0≤i<600, with the extra factor 1/(n+2i) in the case of F_n; c_j equals jⁿ/(n−2)!! times 1 or √(2/π) according as n is even or odd. The latter constant may use the given decimal to absolute error 10⁻⁶². Recurrences rL′=(n−r²)L, rF_n′=L and rounding the resulting coefficients to 35 decimal places suffice. Tail of the seed series <10⁻⁸⁰ by the first omitted term. For the Taylor remainder, on the complex circle of radius 2 centered at j, |L|≤3 exp(4) and |F_n|≤1+2 exp(4), by the corresponding real radial maxima of L and its quotient by r, and the factor exp((Im r)²). Thus the errors on the real interval are <10⁻¹⁷ by Cauchy's bound. The minute errors of the two initial values propagate as a relative factor on L and an additive constant plus the same factor on F_n; here even at j=13 the L seed exceeds 10⁻³⁵. 

Subtract 10⁻⁶ in Q in addition to the indicated b-chord cost. This pays more than the Taylor error. For example, 1.81≤r≤13.4, |s|<2.1, |s′|≤1.2, |Y₀,j|,|η_j|,|v_j|≤12, |v|<40000, |v′|<300000, |φ|<200, |f|<30. Directly in S86 before clearing denominators the partial derivatives of the charged Q in L,F_n have magnitude <10¹⁰ even for 0≤L≤4, |F_n|≤2. Only the terms in v,v′ and the angular expression need estimation; for this bound one may use J≤10⁴ and |f_L|≤8.

Clear denominators by tD¹⁴, retaining the resulting polynomial \(\widetilde Q\) of degree ≤96 in r after evaluating at linear u. Write
\[
 (1+y)^3 \widetilde Q(r,(h+r y)/(1+y))=A_0+B_0y+C_0y^2+D_0y^3 .
\]
Use degree-96 Bernstein coefficients on each quarter interval of |r−j|≤.5 when j<6, and each half interval otherwise, truncated at h,M. For every simultaneous ordinate divide these four coefficients by the corresponding strictly positive ordinate of tD¹⁴, obtaining a,b,c,d temporarily. Check a,d> .000106, and either b,c≥0 or
\[
 4ac^3+4b^3d+27a^2d^2-b^2c^2-18abcd>10^{-12}.
\]
Indeed the latter gives only one real zero, necessarily negative; hence the cubic is positive on y≥0 in either case. Convex combination proves strict positivity pointwise including u=r. Likewise the ratios for D¹⁴v versus D¹⁴ exceed .0000098. The stated margins passed rational arithmetic on all rows, both pressure endpoints, both ω endpoints and all four curvature vertices. The univariate arithmetical verification is substantial, so this packet should be described as certificate-backed, not human-only verification of the numerical margins. S86 supplies the contradiction. The reusable advance is the tunable mixed projection and pressure transfer, not a finite search over surfaces.


**S87 trace detail (S71).** Diagonalize T=E xνᵀ in an orthonormal basis, eigenvalues tᵢ>0 (T=EA+bS from surface divergence and S positive definite). For fixed i sum vector stability Q(xᵢν−tᵢeᵢu/U)≥0. Product differentiation gives Q(xᵢν)=E(|∇xᵢ|²−xᵢ²)=−btᵢ by D_Σ xᵢ=−xᵢ+bνᵢ. Use Lu=2u−b (L here the Jacobi operator). Dividing by tᵢ gives 0≤−b+4E[xᵢνᵢu]/U−b tᵢ/U−2tᵢ E u²/U². Summing gives 2E u²≥(n+1)bU; subtract from E r²=d+bU for the claimed trace.