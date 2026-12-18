# T85. Excluding a compact rank-four disk contact by shifting the benchmark pressure

Let a smooth compact centrally symmetric convex core in R⁴ be stationary for Gaussian perimeter with outward H=u−b, where u=x·ν, t=r²=|x|². Let m be its interior Gaussian mass and P the normalized Gaussian perimeter. Write R=√(−2 log(1−m)). The following conditions are inconsistent:
* P=R(1−m), R≥R₀=1.498;
* u≥h=1.38 everywhere, and either (I) .75≤b≤.80 and r≤5.4, or (II) .80≤b≤.848 and r≤5.

In particular, for any actual rank-four disk departure satisfying [R075](R075-RANK-FOUR-SUPPORT-AT-DISK-CONTACT.md) with m≥.67438 and b≤R−1/R the entire pressure range [.75,.848] is excluded. Indeed 1−exp(−R₀²/2)<.67438 and R075 supplies both pole bounds. No stability assumption is needed after the support bounds.

**Discounted comparison.** Apply the radial multiplier of [S66](S066-RANK-THREE-DISK-DEPARTURE-PRESSURE-STRIP.md), but only to the Gaussian pressure drift b. The comparison itself may use a *different* pressure d=b−λ, λ=.17 in (I) or .04 in (II). Since d≤.808<R₀−1/R₀, the function (R−d)exp(−R²/2) decreases on [R₀,∞), and
    P−d(1−m)≤c₀=(R₀−d)exp(−R₀²/2).
This anchor is useful below the disk stationary pressure, where the unrestricted Legendre support would lose information.

Write E for normalized Gaussian surface average. Put g=exp(−t/2), L=rρ₄(r)=t²g/2 and Z=c₀+d(1+t/2)g. Radial projection from the interior origin gives 1/P=E(u/L) and (1−m)/P=E[u(1+t/2)g/L]. With X=x−uν we have div_γ X=3−t+bu, ∇r=X/r and
    div_γ(Y X/L)=[−Y(1−bu+(1−4/t)u²)+rY′(1−u²/t)]/L.
Hence for arbitrary smooth radial Y, by adding the zero-average divergence,
    0≤[c₀+d(1−m)−P]/P=−E[𝒬/L],    𝒬=A u²−B u+C,
    A=(1−4/t)Y+Y′/r,   B=Z+bY,   C=L+Y−rY′.
We show that actually 𝒬>0 throughout this aperture.

**A scalar sign certificate.** Let b₀,b₁ be the pressure endpoints in each case. Write s=4(r−2.5)/(r+2), Y=10⁻⁶ Σ_{j=0}⁸ c_j s^j−k(b−b₀), with
    I: k=.15, c=(127642,197799,−115706,−68505,11325,11544,15033,−971,−5114);
    II: k=.16, c=(79905,205185,−119890,−71393,25088,10543,9202,−459,−4843).
A and C are affine in b, while B exceeds the linear interpolation of its endpoint values by k(b−b₀)(b₁−b)≤ε=k(b₁−b₀)²/4. It therefore suffices to test the two endpoints per case with B increased by ε.

Here are explicit rational bounds to check positivity. For center y and |r−y|≤.5 use G=Σ_{j=0}¹³ d_j(r−y)^j with d₁=−yd₀ and jd_j=−yd_{j−1}−d_{j−2} for j≥2, and the respective d₀ at y=1.5,2,3,4,5:
    .324652467358, .135335283237, .011108996538, .000335462628, .000003726653.
These have error <10⁻¹² by exponential series (orders 80 and 81 suffice), and .325627235<g(R₀)<.325627236. The bound sup|g⁽¹⁴⁾|≤13!! follows by differentiating the Gaussian characteristic function. Thus |G−g|≤13!!·.5¹⁴/14!+10⁻¹²exp(5·.5+.5²/2)<10⁻⁸ by the coefficient majorant. Replace L by L̄=t²(G−10⁻⁸)/2 and Z by Z̄=(R₀−d)·.325627236+d(1+t/2)(G+10⁻⁸), only decreasing the quadratic.

With D=(r+2)/4, J=D⁹, N=D⁸Y use JY=DN, JY′=D N′−2N. Define
    a=(t−4)JY+rJY′,   z=J(Z̄+bY+ε),   c=J(L̄+Y−rY′),
    χ=2h a−t z,   E₀=h²a−h t z+t c,   Δ=4ac−t z².
The reduced quadratic multiplied by tJ is a u²−t z u+t c. Below are simultaneous strict lower bounds for the Bernstein coefficients for both endpoints of both cases, at respective degrees 11,26,28,50. Each entry can be checked by substituting r=l+(v−l)x on its interval [l,v], writing the polynomial as Σ p_j x^j and taking Σ_{j≤i} p_j binom(i,j)/binom(N*,j) for 0≤i≤N* with N* the stated degree (binomial theorem). All decimal constants are rational.

| [l,v] | y | a | χ | E₀ | Δ |
|---|---:|---:|---:|---:|---:|
|[1.38,1.61]|1.5|.119|.0068|.000070| |
|[1.61,2.5]|2|.220| | |.00014|
|[2.5,3.5]|3|1.78| | |.037|
|[3.5,4.5]|4|19.5| | |2.05|
|[4.5,5.4] in I, [4.5,5] in II|5|111| | |30|

In the first row the reduced quadratic is positive and increasing from u=h. In all remaining rows it is positive on ℝ. This contradicts the integrated inequality. The table verifies a radial comparison only, not rigidity in other pressure or rank ranges.

Independent check: all twenty aperture/endpoint Bernstein rows were reproduced in exact rational arithmetic, including the smallest reduced positive endpoint value .00007083697… and the smallest positive discriminant .00014459386… on the determinant intervals. The statement uses the discounted disk comparison only at actual disk equality.
