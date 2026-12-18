# Stability and the single long axis

S37 is the internally checked all-mass exclusion for the stated compact, positive-curvature, simple-long-axis two-block class and `k ≥ 3`. It supersedes the earlier thresholds noted below; the proof uses [G7–8](G007-008-ROTATIONAL-MERIDIAN.md), [G9](G009-REPEATED-LONG-BLOCK.md) and the convex pressure cap. It is not a classification of general symmetric bodies. Earlier open-status words concern the individual precursor arguments.

## S32. Revolutions: curvature energy is strictly convex in the squared radius

Continue the one-long-axis setup of Geometry G7–9: the compact stationary stable nonround meridian (r,s) in R^k×R, k≥2, r'=-b, s'=a, ν=(a,b), a'=-κ b, b'=κ a, u=a/r, v=b/s, w=sa−rb>0, h=ra+sb. Here δ=h−H is the pressure (the symbol b denotes a normal coordinate in this section). Write p=r^{k−1} exp(−(r²+s²)/2), g=p′/p=−(k−1)b/r−w<0, D₀=κ−uvh, Δ=u−v. Geometry gives u>κ>v, κ′>0 and 0<D₀<a²b²Δ²/(uvh). Thus
    Δ′=uv w Δ−D₀(ub/a+va/b)>0,
using w=ab Δ/(uv), ub/a+va/b=uvh/(ab). Let q=κ²+(k−1)u², x=b/a, E=u−κ, C=(k−1)x u E/w and J=κ′/w=κ−C. Then
    c=q′/w=2κ²+2C E,
    c′=4J² w+2C E[3x u+(κ/v−1)/w] >0.                            (32.1)
In particular q, as a function of (r²+s²)/2, is strictly convex on the open meridian. For the calculation use u′=x u E, h′=κ w, w′=1−κh and
    C′/C=2x u+(κ/v−1)/w−J w/E,
obtained by logarithmic differentiation with h+w/x=1/v.

A centered radial test gives a necessary inequality exploiting this convexity. Write ⟨·⟩ for normalized expectation against p, D=p^{-1}(p ∂_τ)′ and L=D+1+q. Put f=r²+s²−k−δh=−(pw)′/p and P=2−δκ, so f′=P w. Then
    0≥3⟨f L f⟩
     =⟨ w³[c′−2gc+(P/h)(δ−2κ)g
             −(4−δκ+δ²)κ′/h−Pκ(κ+δ)w/h²] ⟩.                       (32.2)
Indeed integrating by parts gives ⟨fLf⟩=⟨c w² f+(q−1+δκ)P w²⟩. The first term is ⟨(c′−2gc)w³⟩/3>0, while h(q−1+δκ)=−Dh−δw′=−(κ+δ)w′−(κ′+gκ)w. Integration by parts of w²w′ gives (32.2). No endpoint cost remains since w vanishes on both axes and the smooth axis expansions give bounded c. The pressure factor δ−2κ has mean zero against p w a b by G8. I do not yet obtain an overall positive sign for (32.2); large negative terms cannot be discarded.


## S33. An exact curvature-dual target for a compact convex pressure saddle

This records an unfinished route to the discrete pressure width lower bound. Let K be a smooth strictly positively curved centrally symmetric compact body, stationarity H=u−b, b>0, E the boundary expectation, m=γ(K), and P its probability-normalized perimeter. For desired candidate B≥b/2, define
    F(κ)=∫_{−u}^∞ [B+(b/2)sgn t] e^{−bt−t²/2}
              ∏_i[(1+t κ_i)_+ e^{−t κ_i}] dt,     u=H+b.
Then
    [B−b(m−1/2)]/P ≤ E F(κ).
This is the normal formula outside and the upper Jacobian estimate inside; the inward time is at most u by the antipodal supporting half-space: for y=x−tν inside K the distance to complement is ≤2u−t. Thus proving E F≤1 implies the sharp pressure lower bound P+b(m−1/2)≥B, with B the minimum of the available rank pressures R35. For sphere spectra (equal nonzero principal curvatures at stationary radius, any additional zeros) the truncated integral agrees exactly with the true normal tube expression, also for the slab having no nonzero curvatures.

Available dual terms are
    E[H−u q]=0,     E∑_i Ψ_i(κ) κ_i (1−q−b κ_i) ≤ 0
for differentiable convex spectral functions Ψ of the second fundamental form, by Du and the chain rule for DΨ(A) with intrinsic Simons. Convexity may be replaced by nonnegativity of the sum of Hessians on the fully symmetric Codazzi derivative. For instance if s=√q, θ=tr A³/q,
    E f(s) (1−q−bθ)
       = E [(f−s f′)|∇log s|² − f (|∇A|²−|∇s|²)/q].
The bracket is nonpositive for f≥0 and s f′≥f; this sufficient condition can be relaxed by Kato where the principal curvatures are diffuse. All these moment factors vanish exactly on every stationary round spectrum, irrespective of rank. I do not yet have a pointwise upper bound of F−1 using the dual terms. In particular a naive constant multiple of the first identity has an incompatible scaling under different effective ranks; a small curvature magnitude can also invalidate an uncut logarithmic multiplier.


## S34. Dual radial index test for the simple long axis

Notation as in S32. Put m=k−1, c=2h/(2h−δ), 1<c<2, σ=h′/h, V=2−δ/h=2/c. The following extra gate uses only even volume stability. For every smooth y vanishing linearly at the two axes so that the following integrations are legal,
    ∫ p h² { y² − [y′+(g+2σ)y]²/V } ≤ 0.                            (34.1)
Indeed Lh=2h−δ. For arbitrary smooth radial z the test h(z−constant) can be centered by the appropriate constant. Stability via the ground state transform gives ∫ p h² z′²≥inf_b ∫ p h² V(z−b)². Use z′=y and integrate ∫ p h² y² by parts against z−b, followed by Cauchy with weight V and minimization in b. For y=w/h smoothness at the axes follows by symmetry.

Write S=−g/w>0, J=κ′/w as before. Testing (34.1) at y=w/h gives the necessary inequality
    0≥∫ [p w³/(2h−δ)] · [(1+c)κ′+g(δ−(2+2c)κ)
                                  −σ((2c²+3)κ+c δ)].                  (34.2)
To verify it, let l=g+2σ and γ=(k−1)/r². The rotation equation is y″+l y′+(V−γ)y=0, and g′+γ=q−1+δκ. Integrating (34.1) by parts gives exactly
    ∫ (p w²/V) [l′+γ−(V′/V)(y′/y+l)] .
Using Dh=(1−q)h−δ, w′=1−κh and h′=κw,
    l′+γ=[κ′w+(κ−δ)w′−gκw−2κwσ]/h.
Indeed l′+γ=(q−1+δκ)+2σ′, and h(q−1+δκ)=−Dh−δw′. Hence the integrand equals p w³/(2h−δ) times
    κ′+[(2−c)κ−δ]w′/w−cκg−(1+c)κσ .
Integrating the w′/w term, with c′=−(c−1)cσ, yields (34.2) after multiplying by 3. The relation to the earlier raw radial test is that the sign on κ′ has improved; (34.2) is still an open obstruction.

## S35. A finite threshold for the remaining simple long axis

**Claim, for independent checking:** under G7–9 there is no nonround compact stationary centrally symmetric volume-stable O(k)×O(1) convex core with simple long axis for k≥10. The proof uses only G7–9 and S34, no postulated global pressure solution. In particular the finite threshold here does not rely on the non-effective high-dimensional argument T41–45. It says nothing about noncompact mixed profiles or bodies without the specified rotations.

Use m=k−1, S=s², R=r², η=v/u∈(0,1), subscript 0 for initial axis values, and keep letters a,b for normal components, δ=h−H for pressure. From G7–8, δ>2v₀>0, u>κ>v, h′=κw>0, κ′>0. The meridian has R_S=−η and
    η_S=D₀/(2s²u a²),   D₀=κ−uvh,      0<D₀<a² b² (u−v)²/(uvh),
where the inequality is G9, the derivative by G7 and s′=a. In particular
    η_S/η≤(1−η)²/[2(R+η S)],      R+η S≥R₀.
Since u=1/√(R+η² S),
    v_S/v = [R η_S/η+η(1−η)/2]/(R+η² S)
           ≤ (1−η)/[2(R+η S)] ≤ α/2,       α=(1−η₀)/R₀.
Consequently v≤v₀ exp(α S/2) and
    κ=v+2S v_S ≤ v₀(1+α S) exp(α S/2).                           (35.1)

**Pressure average.** The G8 shear identity (p r s D₀)′=p w a b(δ−2κ) shows that δ/2 is the mean of κ with respect to the probability proportional to
    p w a b dτ = R^{m/2} e^{−(R+S)/2} a s² (1−η)v ds.
Relative to s² exp(−A S/2)ds, A=(m−1+η₀)/R₀, this density is nonincreasing. Indeed a and 1−η decrease, the log derivative of v in S is at most α/2, and the S log derivative of R^{m/2} exp(−R/2) is η(1−m/R)/2≤(1−m/R₀)/2 since R₀>m by δ>0. These bounds sum with −1/2 to −A/2. Extend by zero beyond the terminal axis. Thus expectations of increasing functions are bounded above by those under χ₃ scaled by A^{-1/2}, by the covariance inequality for opposite monotonicities. From (35.1) and the elementary gamma integral, for m>2,
    δ/(2v₀) ≤ (1+z)^{3/2}(1+3z),   z=α/(A−α)=(1−η₀)/(m−2+2η₀)
                                                      ≤1/(k−3).   (35.2)

**Stability reverse inequality.** Write y=δ/h, c=2/(2−y), ρ=κ/h≤(1−y)/k, S_*=−g/w>1. Since D₀>0,
    κ′=uv w(δ+κ)−gD₀≥(κ/h)w(δ+κ).
For clarity, substituting κ=uvh+D₀, the inequality reduces to −g≥w(δ+κ)/h, which follows from −g>w and δ+κ<h. The integrand bracket in (34.2), divided by κ w, is therefore at least
    (1+c)(y+ρ)+ S_* (2+2c−δ/κ) − (2c²+3)ρ−cy.
If δ/v₀≤4−3/k, then δ/κ<4−3/k in the interior. Replacing S_* by 1 gives a strict lower bound
    2+2c+y−(2c²−c+2)ρ−δ/κ >0.
Indeed (2c²−c+2)(1−y)=−2c²+5c−4+4/c≤3 for 1≤c≤2 (differentiate, or factor the difference). Thus stability requires δ/v₀>4−3/k. This contradicts (35.2) for every k≥10: the worst case is 2(8/7)^{3/2}(10/7)<4−3/10 by squaring. The compact threshold is proved subject to G7–9 and the dual centered inequality above.


## S36. Sharpened equatorial obstruction and k≥9

In S35 the strict necessary inequality improves to
    δ/v₀ > 4                                                        (36.1)
for every k≥2. Suppose δ≤4v₀; then x=δ/κ<4 in the interior. Using y=xρ and ρ≤1/(k+x) implies 0≤y≤2/3, so c≤3/2 and 2c²−c+2≤5. Applying S35's reverse bound with S_*>1 and 2(c−1)≥y gives the normalized bracket in (34.2) strictly greater than
    4−x+2y−5ρ=4−x+(2x−5)ρ.
This is positive: if x<5/2, it is at least 4−x+(2x−5)/(2+x)=(3+4x−x²)/(2+x)>0, and otherwise immediate. This contradicts stability, proving (36.1).

Now (35.2) at z≤1/6 gives δ/(2v₀)≤(7/6)^{3/2}(3/2)<2. Hence no such simple-long-axis core exists for k≥9, or for k≥4 with η₀≥(9−k)/8. These exclusions require only the stated regularity, stationarity, symmetry, stability, and G7–9.


## S37. Matching the pressure weight: all compact simple-long-axis candidates k≥3

**Claim for independent audit.** Under the compact smooth strictly convex stationary even-volume-stable hypotheses of G7–9 there is no nonround simple-long-axis O(k)×O(1) candidate with k≥3. This replaces the thresholds in S35–36 by one analytic argument; it does not cover k=2.

Keep S32–35 notation (m=k−1, p the meridian density, δ=h−H positive, D₀=κ−uvh). Introduce the positive multiplier
    Y²=(2h−δ)/(1/v−δ−κ).
The denominator equals 1/v−h+m u>0; Y is smooth and even at the poles. In (34.1) use Yw/h in place of w/h. Let S_*=−g/w. Then (34.2) holds with the integrand multiplied by Y² and the following two terms added inside its bracket:
    2(Y′/Y)[δ−(2−c)κ] − (3h/w)(Y′/Y)².                          (37.1)
In detail, for y=w/h, μ=p h², l=μ′/μ, the new left functional is
    ∫ μ Y² y[y+((y′+ly)/V)′] − ∫ μ y² Y′²/V.
The first term uses the same zero-rotation-mode simplification as (34.2); the integration of the w′/w term with the extra weight Y² gives the linear addition, while the second term gives the quadratic addition. All boundary terms vanish as before.

In the resulting integral separate the term g(δ−2κ) in the bracket. By G8 this term integrates to
    −∫ K (prsD₀)′=∫ prsD₀ K′,
    K=w³ S_*Y²/[(2h−δ)ab]=w²/a²=s²(1−v/u)².                   (37.2)
Here −g=(b/a)(1/v−δ−κ); K is bounded at each pole. This exact match of the shear weight is the reason to choose Y.

**Pointwise reduction.** Use dimensionless quantities in the interior
    A=hu>1,   B=hv∈(0,1),   β=1−B,   T=hκ,   D=hδ,
    λ=(T−AB)/[(A−1)β]∈(0,1),   t=T/A,   z=B+λβ,
    d=D/A=δ/u,   e=h²/A=m+t+d,   M=m/β,    c=2e/(2e−d).
The inequalities follow from G7, G9 (hD₀<(A−1)(1−B)), so 0<B<t<z<1. Moreover d<2: at the first axis δ/u₀=R₀−m−η₀, and G9 gives R₀<k+2=m+3; for the sharper bound use the centered trace test R27, δ≤2/√(k+2), and u≥u₀=1/√R₀.

Direct differentiation gives
    S_* e=M+t+d,       j=hκ′/(A w)=t−m B(1−t)/(e β),
    P=2h²Y′/(A w Y)−ct=(B j+z)/(1−B(t+d)/e)
                       =(z+B)(m+t+d)/(m+β(t+d))−B(1−t)/β,
    h² K′/(K w)=2B[A/(A−1)−λ].
For example use κ′=κw−m(b/r)(u−κ), h(b/r)/w=AB/(h β), and h v′/(v²w)=A[1+λβ/B]. For K use K′/(2Kw)=w′/w²+κ b/(aw), w²/h²=(A−1)β/(AB).

Restore the common prefactor p w³Y²/(2h−δ) after (37.2), and multiply the resulting bracket pointwise by h³/(A² w)>0. The pressure integration term becomes 2(M+t+d)(z−t)(1−t)/β, using rs=ab/(uv), hD₀=T−AB, and z−t=λβ/A. The full normalized bracket is
    (1+c)e j+2c(M+t+d)t−(3+2c+7c²/4)t²
        +dP−(2+c/2)tP−3P²/4+2(M+t+d)(z−t)(1−t)/β.
Indeed the additional terms (37.1) contribute (ct+P)[d−(2−c)t]−3(ct+P)²/4. Since e j=t(t+d)+M(t−B), it remains to show strict positivity of
    F=(c−2−7c²/4)t²+(1+3c)dt+(1+c)M(t−B)+2cMt
        +dP−(2+c/2)tP−3P²/4+2(M+t+d)(z−t)(1−t)/β.                (37.3)

**Elementary sign proof.** Treat B≤t≤z≤1 as fixed. For m≥2, 0≤d≤2, one has 1≤c≤4/3,
    P≤2(1+(t+d)/m),  0≤P_d=mB(z+B)/(m+β(t+d))²≤B(1+B)/m≤1.
The coefficient of c_d in F_d is
    t[(1−7c/2)t+3d+M(3−B/t)−P/2] ≥ t(2M−4),
using c−1=d/(2m+2t+d)≤d/4. Thus
    F_d≥4t+c_d t(2M−4)+P+(d−8t/3−3P/2)P_d.
If P_d≤2/3 this is positive. Otherwise m=2 and B>3/4, so c_d=2(m+t)/(2m+2t+d)²≥3/32, M>8, P≤3+d. The last two terms are bounded below by min{P,d−8t/3−P/2}; even the second choice gives at least 4t/3+(3/32)12t−3/2>0 after adding the first two positive terms. Hence it suffices to prove (37.3) at d=0.

There c=1, 0<P≤z+2Bt by the formula above (use (m+t)/(m+βt)≤1+Bt/m). Since M≥2/β,
    βF≥G=4(2t−B)+4(z−t)(1−t)/β
            −β[11t²/4+5t(z+2Bt)/2+3(z+2Bt)²/4].
This is concave in z, so consider just z=t and z=1. For z=t it is 4(2t−B)−βt²(6+8B+3B²), concave in t. At t=B it is positive since Bβ(6+8B+3B²)≤6/4+11·4/27<4. At t=1 its value is 2−6B+5B²+3B³>0 by the negative discriminant of the quadratic part.

For z=1 write g(t)=G. Then g(1) is the same positive value, while
    g(B)≥4−β[3/4+5B/2+55B²/4]≥4−3/4−5/8−55/27>0.
Also g′(1)=B(2B−1)(3B+5), hence
    2g(1)−βg′(1)=(1−B²)(4−7B)+2B²+6B⁴>0,
immediate for B≤4/7, and otherwise by 7B−4≤3B². These three positive numbers are the coefficients of (1−x)², x² and x(1−x) in g(B+βx), proving positivity throughout. This finishes the sign contradiction in (34.1).