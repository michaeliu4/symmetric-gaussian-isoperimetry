# S073 (Stability S70). Effective ranks eight and nine excluded at disk departures with m≥.655

Assume a compact smooth centrally symmetric convex ordinarily even volume-stable core in rank n=8 or 9, H=u−b, interior Gaussian mass m≥.655, P=j₂(m), b≤b₂(m). Write r=|x|, t=r². This is impossible. We use the short-pole test in S67, Rank R73a, the radial calibration of S66/T85, and the Transport lane's useful suggestion to include a trace term in that calibration. This is a disk-contact restriction, not a classification of all stable shapes.

Indeed R27 gives b≤2/√(n+1). By S59, r₂(m)≥r₂(.655)>1.45891 and r₂(m)≤A_n(b). Since A₈(.637)<1.45874 and A₉(.629)<1.45854 (direct evaluations by the same exponential series as below), we need only the strips
    n=8:  .637≤b≤.667;         n=9:  .629≤b≤.633.
S67 case I uses only b≤.759, p=P/m≤.76844 for its short-support bound and gives h=1.46≤u. Rank R73a gives r≤9.6 and 3−E|A|²<2.25 on these strips intersected with R27's cap, so the trace in R47/R49 gives
    U=Eu≥V=(n+2)b/2.25.
The scalar certificate uses the entire displayed strips, without requiring the moment inputs outside the actual pressure caps.

**Pressure comparison.** Set d=b−.35, g=α_n exp(−t/2), α₈=1/48, α₉=√(2/π)/105, T(r)=1−∫₀ʳ s^{n−1}g(s) ds and L=rⁿg. Since 0<d<b₂(.655) and r₂(.655)<1.458912, monotonicity gives P−d(1−m)≤(1.458912−d)·.345. Put Z=(1.458912−d)·.345+d T. Radial projection and the mean-zero divergence of Y X/L with X=x−uν give, exactly as in T85,
    0≥E[{((1−n/t)Y+Y′/r)u²−(Z+bY)u+L+Y−rY′}/L],
where the division by L in this display is INSIDE the average. Add w(V−U)≤0, where w>0. The resulting inequality is
    0≥E[𝒬/L],
    𝒬=[(1−n/t)Y+Y′/r]u²−(Z+bY)u+(1+w(V−u))L+Y−rY′.

Take D=(r+3)/4, s=(r−3.5)/D, Y=10⁻⁶ Σ_{j=0}⁶ c_j s^j−k(b−b₀), with b₀,b₁ the strip endpoints. Use the data
    n=8: k=.02284, w=.05839,
      c=(250221,282423,−289169,−97293,130334,12672,−21323);
    n=9: k=−.259904, w=.07026,
      c=(220147,368908,−282538,−175325,147480,32564,−28427).
The only nonlinear dependence on b is bY in the linear coefficient; it exceeds its chord by at most ε=max(k,0)(b₁−b₀)²/4. It suffices to check both endpoints with Z replaced by Z+ε. Also 1+w(V−u)≥1−.071·9.6>0, so replacing L by its lower bound is legitimate in the whole expression.

**Analytic sign details.** For center y and |r−y|≤.5 let G=Σ_{j=0}¹⁵ d_j(r−y)^j with d₁=−yd₀, j d_j=−y d_{j−1}−d_{j−2}. Take d₀,T₀ as the nearest multiples of 10⁻¹⁵ to
    α* Σ_{i=0}^{235} e_i,    1−α* Σ_{i=0}^{235} yⁿ e_i/(2i+n),
    e_i=(−y²/2)^i/i!,    α*₈=1/48,    α*₉=.007598900579074908.
The errors from g(y),T(y) are <10⁻¹⁵: the exponential remainder is ≤50²³⁶/236! and normalization error is <10⁻¹⁸ before integration, with integral ≤1/α_n. By the Fourier Gaussian moment bound and the coefficient majorant,
    |g−G|≤.021·15!!·.5¹⁶/16!+10⁻¹⁵ exp(5+.5²/2)<10⁻¹².
The tail integral error is at most 10⁻¹⁵+.5·9.6⁸·10⁻¹²<.00004 on the used intervals (for y=10 retain the bound .5·10⁸·10⁻¹² with the sharper density error 2·10⁻¹³ from the displayed formula, again <.00004). Thus use
    L̄=rⁿ(G−10⁻¹²),    Z̄=(1.458912−d)·.345+d[T₀−∫_y^r s^{n−1}G(s) ds+.00004]+ε.

Set J=D⁷, N=D⁶Y so that JY=DN and JY′=D N′−3N/2. With h=1.46 put
    a=(t−n)JY+rJY′,   z=J(Z̄+bY+wL̄),   c=J[(1+wV)L̄+Y−rY′],
    χ=2h a−t z,     E₀=h² a−h t z+t c,    Δ=4ac−t z².
The scaled quadratic under these conservative replacements is a u²−t z u+t c after multiplication by tJ. The following are simultaneous strict lower bounds for the Bernstein coefficients at all four endpoints, degrees 9,33,33,64 for a,χ,E₀,Δ. Use the S66 binomial substitution on each stated interval, padding absent coefficients with zeros.

* The a coefficients exceed 2.9 on every interval. On [1.46,1.75] at y=1.5, χ>2.7 and E₀>.018 coefficientwise. On [1.75,2] at y=2 the respective bounds are .66 and .10.
* On [2,2.5] with y=2, then [y−.5,y+.5] with y=3,…,9, and [9.5,9.6] with y=10, the Δ coefficients respectively exceed
    4.12, 3.29, 139, 2373, 95360, 171100, 1060000, 22000000, 7800000.

On the first two intervals the quadratic is positive and increasing from h; elsewhere positive for every real u. This proves the desired contradiction in the stated aperture.

### Radius and curvature inputs (Rank R73a)

Use the quartic in the lower moment/circumradius gate R71 with the auxiliary normal-component bound set to 0.106 in rank 8 and 0.109 in rank 9. After substituting this bound minus a nonnegative variable, its ascending coefficients respectively strictly exceed (0.0081, 10.32, 126.59, 722, 4872) and (0.0037, 9.71, 121.95, 329, 7516). Consequently the bounds in the main test can be strengthened to 9.22 and 9.58 for the long radius and 2.245 and 2.201 for the trace deficit. The independent exact rational check of the radial quadratic reproduced all four sets of sign bounds. The smallest lower-bound margins in the short endpoint rows were >0.0189 and >0.1006 respectively; no sampling of candidate bodies is used.
