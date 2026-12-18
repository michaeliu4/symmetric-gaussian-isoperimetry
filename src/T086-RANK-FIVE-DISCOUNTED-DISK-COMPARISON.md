# T86. Rank five at the rank-six hazard threshold

As in T85 consider a smooth compact centrally symmetric convex stationary core, now in R⁵, H=u−b. If
    .77≤b≤.817,   1.38≤r≤6.5,   R≥R₀=1.525,   P=R(1−m),
then a contradiction follows. This statement is conditional on both pole bounds, not on a bound u≥1.38 at every point.

Use [T85](T085-RANK-FOUR-DISCOUNTED-DISK-COMPARISON.md) with d=b−.45 and c₀=(R₀−d)exp(−R₀²/2). Again d<R₀−1/R₀. Set
    g=√(2/π)exp(−t/2)/3,    T=1−F₅(r)=1−∫₀ʳ x⁴g(x) dx,
    L=r⁵g,    Z=c₀+dT.
The only drift changes are div_γ X=4−t+bu and the coefficient 5 instead of 4 in the formula for A. We again have 0≤−E[𝒬/L] with
    𝒬=A u²−B u+C,   A=(1−5/t)Y+Y′/r,  B=Z+bY,  C=L+Y−rY′.
Put s=4(r−2.5)/(r+2) and use
    Y=10⁻⁶ Σ_{j=0}⁷ c_j s^j−.17(b−.77),
    c=(157084,273897,−96015,−126367,15423,35847,1940,−6245).
As before test only b=.77,.817 after increasing B by ε=.17·.047²/4.

Use the Taylor polynomials G of T85 on |r−y|≤.5, now with d₀ approximating g(y) and T₀ approximating T(y). Both errors are <10⁻¹² by the exponential series of orders 120 and 121 and its integral against x⁴ (e.g. .26596152026762178<√(2/π)/3<.26596152026762179). Then |G−g|≤.27·13!!·.5¹⁴/14!+10⁻¹²exp(3+.5²/2)<10⁻¹⁰, so
    |T−[T₀−∫_y^r x⁴G(x) dx]|≤10⁻¹²+.5·6.5⁴·10⁻¹⁰<10⁻⁷.
Use the lower L̄=r⁵(G−10⁻¹⁰) and upper Z̄=(R₀−d)·.312605740+d[T₀−∫_y^r x⁴G(x) dx+10⁻⁷].

With D=(r+2)/4, J=D⁸, N=D⁷Y use JY=DN, JY′=D N′−7N/4. The following are simultaneous strict lower bounds at both b endpoints for all Bernstein coefficients (same substitution as T85) for
    a=(t−5)JY+rJY′,   Δ=4a J(L̄+Y−rY′)−t J²(Z̄+bY+ε)²
at degrees 10 and 54 respectively.

| interval | y | d₀ | T₀ | a | Δ |
|---|---:|---:|---:|---:|---:|
|[1.38,1.5]|1.5|.086345063777|.813581779784|.092|.00023|
|[1.5,2.5]|2|.035993977675|.549415951353|.179|.00062|
|[2.5,3.5]|3|.002954565608|.109064157950|2.03|.061|
|[3.5,4.5]|4|.000089220151|.006844073922|24.1|3.17|
|[4.5,5.5]|5|.000000991146|.000139333791|152|306|
|[5.5,6.5]|6|.000000004051|.000000949811|589|3966|

Thus even the reduced quadratic is positive for every real u. Positivity combines across b for the actual u>0 as in T85. This contradicts the integral inequality.

For use at an actual even-stable disk departure: A₅(.77)=1.524724672…<1.525, so the S59 hazard gate gives b>.77 if R≥1.525. The R27 pressure cap gives b≤2/√6<.817, while the short pole follows by [R075](R075-RANK-FOUR-SUPPORT-AT-DISK-CONTACT.md) under its extra contact hypothesis b≤R−1/R. The long-pole estimate below supplies the remaining aperture. No higher-rank inference without a matching hazard or support argument is claimed.

### Long support sufficient for this comparison

Use normal covariance and pressure notation as in [R53](RANK-R053-RANK-FOUR-PRESSURE-0884.md): (M=Eνν^T), (T=E xν^T), (y=λ_{min}(M)), and (B=3-E|A|^2) (not the pressure). The same ordinary rank-five vector test yields (T≽(b/B)(I+2M)). Indeed vector centering gives (BT^2-bT-b(TM+MT)≽0); apply the positive inverse anticommutator of positive definite T. The centered odd trace test gives (E|A|^2-1≥-b\operatorname{tr}(MT^{-1}M)), as in R53. Hence (2/B≥1-4 f(y)-f(1-4y)), with (f(y)=y^2/(1+2y)), by the same convexity/majorization argument. The coordinate Cauchy bound in a least eigenvector direction gives (2/B≤[y+\sqrt{y^2+4y(1-y)/.77^2}]/(1+2y)) for (b≥.77). Combining, (y≤.153) is impossible: in
[
 (2+y-20y^2)^2-(3-8y)^2[y^2+4y(1-y)/.77^2]
]
the ascending coefficients at (y=.153-z) exceed ( .00713,7.476,61.235,277.729,767.776). The support inequality (u≥L|ν·e|) at a longest pole and the stationary radial upper bound (E u^2≤E r^2≤6) give (L<\sqrt{6/.153}<6.263<6.5). This shows the upper aperture at every relevant contact without a sharpened rolling-ball bound.

### Internal checks

The Taylor center and tail brackets were checked in exact rational arithmetic; all twelve Bernstein endpoint rows were reproduced. The smallest first-column coefficient exceeds .09261569, and the smallest discriminant coefficient exceeds .00023214625. The direct discounted anchor and the support tests are geometric; the finite univariate certificate checks their scalar signs. No claim below the stated pressure or rank range.
