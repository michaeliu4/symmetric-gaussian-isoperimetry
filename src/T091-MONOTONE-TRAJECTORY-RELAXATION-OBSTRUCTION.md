# T091. Why a scalar or monotone-trajectory proof of the mixed test fails

This is a countermodel to a **relaxation**, not a body and not a counterexample to any Gaussian isoperimetric claim. It identifies a specific geometric role for transverse curvature in [T090](T090-RANKS-FIVE-TO-SEVEN-DISK-CONTACTS-TO-TAU23.md).

Along a regular radial-gradient trajectory of a convex stationary boundary, parameterize by r and write a=A(X,X)/G. Then
    du/dr = r a,   0≤a≤H=u−b,   G=r²−u².
Also divγ X=d−r²+bu. The scalar flux rule on a trajectory with weight p(r)dr is
    F=G p/r,   F′=(d−r²+bu)p.
No global disintegration is needed here. Consider the relaxation that retains this rule, the support slope bound, both radial endpoint contacts u=r, aperture bounds as in T90 II, and the integrated S71 trace. In particular it enforces the vanishing integral of the divergence of f(r,u)X for every C¹ f: the integrand times p equals (F f)′.

**Example.** Use n=5, d=4, b=.692, h=1.675. The graph of u is the polygonal line through
    (h,h),   (1.95,h),   (2.35,2.228),   (7−(7−2.228)/9,2.228),   (7,7).
Use the unique positive flux on the open interval with F(1.95)=1 and F′=r(d−r²+bu)F/G, and set p=r F/G. The slopes are 0, 1.3825, 0, 9, each in [0,rH] (check the left endpoint). We have u≤r, strictly inside. At the two endpoints F vanishes as a positive power and p is integrable, as follows also from the formula below. Denote normalized expectation under p by E. With g,T,L as in T90, define
    A=E[u/L],   B=E[uT/L],   C=E[u(3b−u)].
One obtains
    1.96147003 < A < 1.96147004,    .69353473 < B < .69353474,
    −.00483869 < C < −.00483868.
In particular E[G−d(1−bu/2)]=C<0 by the scalar flux rule. For R₀=1.44157, any comparison pressure β≤R₀−1/R₀ and any w≥0,
    E[1−u((R₀−β)e^(−R₀²/2)+βT)/L] + w C < −.000060 .
Indeed the β slope is e^(−R₀²/2)A−B>.00040, and substitution of the upper endpoint gives the strict bound. Equivalently the formal values P=1/A, m=1−B/A satisfy m∈(.64641,.64644), b≤R−1/R for R=√(−2 log(1−m)), and P<j₂(m). Adding integrated divergence tests with arbitrary C¹ multipliers does not cure this. The strict margins also allow approximation by smooth support curves with strict slopes 0<u′<rH on the interior: first mix the curve by a sufficiently small positive amount with u=r, then round its two interior slope changes and its last one on disjoint small intervals. The endpoint powers stay bounded away from zero, giving continuity of the moments.

**What is missing.** On the constant plateau u=2.228, a=0 and u(u−b)>3=d−1. If this radial law also satisfied the T89 support equation against every radial v, take nonzero v≥0 supported strictly in that plateau. There E[u Dγv]=0 by the radial flux rule, but q≥H²/(d−1)>H/u would give E[v(H−uq)]<0, a contradiction. This explains why the V57 mixed control sees something that a merely monotone trajectory with correct radial density does not. It does not rule out a more constrained trajectory argument.

### Reproduction of the moment bounds
Use the four linear pieces, further cutting the long constant piece at 2.58, 3.2 and 5. On each of the seven intervals put r=y+s z, −1≤z≤1 with y the midpoint and |s| the half-length; take s<0 on the very first interval only. Write u=m₁r+c and define
    j=1−m₁²,   e₁=c/(1−m₁),   e₂=−c/(1+m₁),
    α=(d−e₁²+b e₁)/(2(1−m₁)),   σ=(d−e₂²−b e₂)/(2(1+m₁)),
    a₀=s(b m₁/j−2m₁c/j²−y/j),    a₁=−s²/(2j),   Pᵢ=s/(y−eᵢ).
In fact F/F(y)=exp(a₀z+a₁z²)(1+P₁ z)^α(1+P₂ z)^σ by logarithmic differentiation. On the first and last intervals P₁=−1 and α>1. Write Φ for this last expression with the (1−z)^α factor omitted on those two intervals. Let F₋ denote F at z=−1, initially 1 on the first **and** second intervals, and thereafter obtained at each consecutive exit by F₋Φ(1)/Φ(−1) from the previous interval (through interval 6).

For each of the four quantities
    f=1,   3√(π/2) u exp(r²/2)/r⁵,   u(r³+3r+3M(r))/r⁵,   u(3b−u)
where M(r)=∫₀^∞exp(−rx−x²/2)dx, integrate the analytic factor
    J_f(z)= r f Φ(z)/[(1+P₂z)D(z)],
    D(z)=1 on the first and last,  D(z)=1+P₁z otherwise.
Multiply the resulting integral by |s|F₋/(G(y)Φ(−1)). Here use weight (1−z)^(α−1)/2^α on the first and last and weight 1 elsewhere. The four f are precisely 1,u/L,uT/L,u(3b−u) by the chi integral. Sum over the seven intervals.

To check with rational operations, truncate Φ at the endpoints and J_f in the weighted integral through degree 200 at z=0, allowing ±10⁻¹⁹ for each such evaluation. Indeed on |z|≤7/4 the regular Pᵢ have |Pᵢ|≤.486, |a₀|<4.22, |a₁|≤.405, |σ|<1.57, and 0<α<2.52. Thus |Φ|<10⁷. Also Re r>1.4, |r|<7.21, |u|<9, |M(r)|≤√(π/2), giving |J_f|<10²⁷. The geometric Cauchy tail 2·10²⁷ (4/7)^201/(1−4/7)<10⁻¹⁹ suffices, including the weight integrals. For the special intervals the weight moments are m₀=1/α, mᵢ=(i mᵢ₋₁+(−1)^i)/(i+α); elsewhere use (1+(−1)^i)/(i+1).

The series use ordinary convolution, generalized binomial coefficients and the exponential series. For M use M′=rM−1 and M(y)=exp(y²/2)[√(π/2)−∫₀ʸ exp(−x²/2)dx]. Evaluate initial exponentials and the integral through exponential index 220, adding ±10⁻⁸⁵ to each; y<7 suffices by Taylor's bound. For √(π/2) use 1.25331413731550025120788264240552262650349337030496915831496178817114682730392099 ±10⁻⁷⁹ (e.g. Machin formula). The four unnormalized sums by the displayed recurrence are, each to within 10⁻¹⁰,
    4.00940215013,  7.86432217700,  2.78065965348,  −.01940021890.
This finite sign check is for the failed relaxation only.
