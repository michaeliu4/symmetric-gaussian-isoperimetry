# Barthe: polar estimates beyond the rank-three edge

## R55. A calibrated radial pressure identity for rank three

**Internally checked conditional result.** Under the hypotheses of Rank R47 (compact, smooth centrally symmetric convex stationary body of rank three, with even volume-preserving stability and H=u−μ, .95≤μ≤1) its exterior corrected cost W=P−μ(m−.5) satisfies
    B₃(μ)−W<.00291,       B₃(μ)−B₂(μ)>.00307.                   (55.1)
Here m is exterior Gaussian mass and P Gaussian probability perimeter, and B_j is the pressure cost of the exterior rank-j round cylinder. Thus this realization cannot win against rank two. The proof uses Rank R45's exact kernel and Rank R47's geometric upper support certificate. The remaining estimates here involve only ordinary stationarity, not AC or lower-contact tests.

Use E for normalized Gaussian area on the compact boundary, r=|x|, t=r², u=x·ν with the outward normal of the **convex body K**, U=Eu, G=t−u², q=|A|², b=3−Eq. Write M=Eν⊗ν, T=E x⊗ν in that orientation, R=R₃(μ) solving R−2/R=μ, so 1.966<R≤2. Let ρ,F be the χ₃ density and CDF, and φ,Φ the one-dimensional standard normal density and CDF.

### 1. Support moments and a lower inradius bound

Rank R47 gives min eig M>.236, b<2.536, U>1.873 and r<3.1. We have T⪰(μ/b)(I+2M), μ≤.5072 U by trace, E t=2+μU, and U≤R by Jensen. Hence
    E G+Var u=2+μU−U²≤2−.4928·1.873²<.272,
    (R−U)²<.009,        Var u<.058.                              (55.2)
Indeed R≤R₃(.5072U), whose difference from U decreases and is <.094 at U=1.873. For U≤1.885 the centered dilation bound Var u≤(.536 U²−.95 U)/2 suffices. For U≥1.885 use Rank R47's elimination
    Var u≤U²(.9856−.4928² U²)/(4+U²),
decreasing on this interval from <.05772. Also PU≤max_r rρ(r)<.926 as in Rank R45. These are all support-moment inputs used in the final cost estimate.

**Lower inradius.** Let a=min u=min r and choose an axis e such that K⊂{|x·e|≤a}. With M_e=eᵀMe, T_e=eᵀTe, Gaussian divergence gives
    T_e=P⁻¹∫_K (1−(x·e)²)dγ ≥ γ(K) g(a)/P,       g(a)=2aφ(a)/(2Φ(a)−1).
Indeed the transverse Gaussian measure of parallel sections is even nonincreasing with |x·e|. To see this, intersect each section with a common centered transverse ball and apply Brunn–Minkowski between opposite sections, then integrate the ball indicators by layer cake. The conditional second moment on K therefore does not exceed the second moment on the strip, by one-dimensional monotone covariance. In particular g is decreasing.

Define J₀(t)=∫₀¹ s² exp[(1−s²)t/2]ds=F(√t)/(√tρ(√t)). Radial projection and Jensen give
    γ(K)/P=E[u J₀(t)]≥ U J₀(E[ut]/U) ≥ U J₀(2+.95U).
For the last inequality, integration by parts against the tangential position field X=x−uν gives
    Cov(t,u)=μ Var u+E A(X,X)≥0,
since div_γ X=2−t+μu and ∇u=A X. This step only requires nonnegative curvature.

Suppose a≤1.35. Then T_e/U≥g(1.35)J₀(2+.95U). At U=1.873 the right side exceeds .4238, and at 1.912 it exceeds .4280. However
    T_e≤U−2·.95(1+2·.236)/2.536 < U−1.1028,
so T_e/U<.4233 for U≤1.912. For U≥1.912, the coordinate Cauchy bound and μ/U≤.5072 yield
    T_e/U ≤ [.5072 M_e+√((.5072 M_e)²+4M_e(1−M_e)/U²)]/2 <.4274,
using M_e≤1−2·.236=.528. The expression increases in M_e up to .528: the derivative of the radicand is linear, positive at 0 and .528 for U≥1.912. This is a contradiction in both ranges. Thus
    1.35<u≤r<3.1.                                               (55.3)
Numerical constants here can be checked by Rank R43's continuous scalar conventions: g(1.35)=.52617666±.00000002, J₀(2+.95·1.873)=.80561414±.00000002, J₀(2+.95·1.912)=.81364280±.00000002.

### 2. Corrected radial kernel

Put D=r²−2−μr=(r−R)(r+2/R),
    J=[ρ(R)−ρ(r)+μ(F(R)−F(r))]/ρ(r).
As in Rank R45, J has a double zero at R, and
    (B₃−W)/P = E G K₀,     K₀ = a₀ u/(r+u)−b₀,
    a₀=[1+(r²−2)J/D]/r²,      b₀=J(2r−μ)/(rD²).               (55.4)
This is precisely Rank's corrected kernel (including +μJ in J′). For clarity, by polar projection the left hand side equals E[(1+J)u/r−1]. Integrating div_γ[(J/D)X] gives E J=E G[(J/D)′/r−μ(J/D)/(r+u)], where prime denotes r derivative. Substitute J′=D/r+(r−2/r)J to obtain (55.4).

A further correction is the point. For
    h(t)=.002(t−R²)_+²,   c=.065,    ℓ=.007,
we claim for all (55.3) that
    G K₀ ≤ c(R−u)²+ℓG + h(t)(t−2−μu)−2h′(t)G.                (55.5)
Here h′ is the t derivative. The last two terms have exactly zero mean by integrating div_γ(h(t)X). The correction replaces the large positive remainder at the upper tail by a small cost at intermediate radii.

### 3. Scalar bounds on J

Use x=|r−R| and write J=x²j. Below R use
    j≥j₋:=1/2+1/R²−x/6+x²/4.
Indeed by Rank R45
    j=∫₀¹(1−z)(1+2/[R(r+zx)])ρ(r+zx)/ρ(r) dz.
The first parenthesis after (1−z) is ≥A+B x(1−z) with A=1+2/R², B=2/R³. The density ratio is ≥1−μzx+A x²(z−z²/2) by integrating the log derivative and using the exponential tangent. These lower bounds are positive. Multiplying and dropping the positive cubic term yields A/2+(−μA/6+B/3)x+(A²/8−μB/12)x². Here μA=R−4/R³≤1.5 and B≥1/4; also B<.264 and A≥1.5. This proves the bound.

Above R use
    j₊:=.75+.14x+.28x²+.14x³ ≤ j ≤1.88.
For the lower bound put Q=x²j₊. The ODE J′=(r−2/r)(1+J)−μ gives J≥Q by comparison: the residual r[(r−2/r)(1+Q)−μ−Q′] is
    (2/R−R/2)x + (.75R²−.42R−2)x²
     +(.14R²+.38R−.7)x³ +(.28R²−.42R−.93)x⁴
     +(.14R²+.56R−.84)x⁵ +(.28R+.28)x⁶+.14x⁷ .
It is nonnegative by R≥1.966, since terms of degrees three through five together are ≥x³(.58−.68x+.80x²).

For the upper bound j is increasing in x≥0. Use the above integral formula, replacing r+zx by r−zx, and write the density ratio as d(z)=ρ(r−zx)/ρ(r). Its log derivative in x is at least μz, by monotonicity of s−2/s. The derivative of the other factor 1+2/[R(r−zx)] is ≥−.264(1−z). Thus the derivative of j is ≥∫₀¹(1−z)d(z)[.95z−.264(1−z)]dz>0, since d(z) is increasing and the bracket has positive mean with weight 1−z. Now J at fixed r≥R decreases with μ by the numerator derivative F(R)−F(r). Hence j≤J(3.1,.95)/(3.1−2)²<1.88 using J(3.1,.95)<2.265 by Rank R43's series (z≤5).

Below R it is enough to prove (55.5) with j=j₋. Indeed K₀ decreases in J at fixed u≤r here: if r²≥2 since D<0 this is immediate, while otherwise its derivative is at most the value at u=r, namely −[2r(2r−μ)−(r²−2)D]/(2r²D²)<0, using 2r(2r−μ)≥2·1.35·1.70 and (2−r²)(−D)≤(2−1.35²)(2+1.35−1.35²). Above R it suffices by affinity to prove it at j=j₊ and j=1.88.


### 4. A quadratic comparison

Put ε=sgn(r−R), y=r−u≥0, d=.002 for ε=+1 and 0 otherwise. Put L₀=r+2/R and T₀=x(r+R). Thus when d>0, h=d T₀² and h′=2d T₀. Use
    a₀=[1+ε(r²−2)x j/L₀]/r²,     b₀=j(2r−μ)/(rL₀²),
    K₁=a₀/2−b₀−ℓ+4d T₀,
    A=c+a₀/2+K₁,    B=εc x+rK₁−μd T₀²/2,    C=x[c+d x(r+R)²L₀].
The difference of right and left in (55.5) is precisely
    A y²−2B y+x C.
We check two linear inequalities
    ηxA≥B,                       C≥ηB,                         (55.6)
with η=.38 on the j₋ branch, .89 on j₊, and .83 on j=1.88. When B>0 this gives nonnegative discriminant margin xAC−B²≥0 and A>0. When B≤0 and A≥0 the conclusion is immediate. When A<0, use y≤r and
    A y²−2B y = A(y²−2ry)+2[r(c+a₀/2)−εcx+μdT₀²/2]y ≥0.
Here a₀>0 on the three branches: for j₋ use j₋<.8, x≤.65, L₀≥2.35, r²−2≤2; otherwise it is immediate. At r=R use continuity.

For transparent verification of the two elementary polynomial signs, the following is one positive-coefficient expansion. No numerical search or graph enumeration is needed. Multiply the left-minus-right sides of (55.6) by
    2r² L₀² (R/2)^k,   with k=4 below R and k=3 above R,
to obtain polynomials in x,R, using r=R+εx, μ=R−2/R. If their x-degree is m, substitute x=L/(1+w) and multiply by (1+w)^m. Here L=R−1.35 below R and L=1.14 above R, so w≥0 on the required intervals. In each coefficient of w substitute R=2−v. A lower bound on the resulting coefficient ∑ a_i v^i is
    a₀ + ∑_{i≥1} min(0,a_i)·.034^i,
since 0≤v≤.034. The following are strict rational lower bounds by multiplication, in ascending powers of w; columns I and II mean the first and second inequalities in (55.6).

    j₋   I   .12, 1.6, 8.8, 22, 30, 22, 7.6, .87
         II  .04, 1.7, 9, 20, 24, 15, 4.4, .33
    j₊   I   4, 24, 96, 213, 268, 193, 77, 14, .68
         II  6, 40, 98, 120, 101, 91, 69, 32, 7, .61
    1.88 I   5, 113, 605, 1496, 2099, 1755, 863, 230, 25
         II  9, 90, 535, 1714, 3114, 3416, 2317, 951, 217, 21

For example, if ∑ p_i(R)x^i is either polynomial after clearing denominators, the coefficient of w^j to be bounded is just ∑_{i=0}^{m−j} binom(m−i,j) L^i p_i(R). This supplies (55.6) and hence (55.5). The estimates use a fixed polynomial identity and simple inequalities, not a machine-dependent validation of the variational argument.

### 5. Cost and scope

Integrating (55.5) and applying (55.2) gives
    B₃−W ≤ P[(c−ℓ)Var u+c(R−U)²+ℓ(2+μU−U²)]
          < (.926/1.873)[.058·.058+.065·.009+.007·.272]<.00291.
Meanwhile B₃−B₂ increases, since the derivative m₂−m₃ is positive. To check, exterior masses at the endpoints satisfy
    m₂(.975)>.2780,    m₃(.95)<.2761,    m₂(1)>.2700,   m₃(.975)<.2688,
and each mass decreases with pressure. Directly B₃(.95)−B₂(.95)>.00307, by the same Rank R43 scalar convention. This proves (55.1).

Thus conditional on Rank R47 and the preceding geometric inputs, R53 and this lemma exclude every ordinary nonslab, nondisk realization with μ≥19/20 in any dimension. This statement alone does not classify rank three at lower pressures or resolve the full symmetric Gaussian perimeter problem.


## R56. Revised interval if R55 passes

Using R53, R55 and the complete hypotheses of R54, take the last ordinary nonslab, nondisk realized pressure a≤c=.95 and repeat the R54 gluing word for word with
    τ=√[(2/3)(1+.95²)]=1.12620306±.00000002.
The G barrier agrees with R44 through μ=c and is then constant up to τ, hence G(c)=.42317985±.00000002. Its disk comparison below c uses ρ₂(R₂(c))>.452. The backward loss for (B₂−L)/μ on [c,1.1] is at most (.424−.404)(1/.95−1/1.1)<.00288, less than the terminal gap >.003. Above 1.1 the original obstacle comparison holds. The R54 scalar expression gives
    D=2Q(τ)+√(8/3)e^{−1/3}[Q(1/√3)−Q(c√(2/3))]−1/√(πe)
      ∈(−.00856,−.00853),
using Q(τ)=.13003979±.00000002 and Q(c√(2/3))=.21897141±.00000002, with the other enclosures unchanged.

Thus the same conditional argument gives the exact slab value for 0<v≤2Q(τ)>.26007 and the half lower bound >.55885 in every n≥3. For the last inequality, z=.5−D>.50853, C=√(e/π)>.93019 and exp((.55885/.50853)²/2)<1.82915<.93019/.50853. The refreshed interval uses both R55 and Rank R47 and should remain conditional until independently checked.

Audit note: Geometry of the pole bound, all six rational coefficient expansions, and the ordinary dual/gluing comparison were checked internally. The corrected below-R derivative argument is included. No projective theorem is used.
