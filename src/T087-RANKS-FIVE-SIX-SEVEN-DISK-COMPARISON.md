# T87. A simultaneous radial exclusion through ranks five, six, seven

This supersedes T86 on [R077's stronger pole data](R077-RANK-FIVE-SIX-SEVEN-CIRCUMRADIUS.md). With n the essential Gaussian dimension, assume H=u−b for a smooth compact centrally symmetric convex core, P=R(1−m), R=√(−2 log(1−m))≥R₀=1.498. The following four alternatives are all impossible, given 1.38≤u≤r≤r* and the indicated b aperture:

| case | n | [b₀,b₁] | r* | λ | k |
|---|---:|---|---:|---:|---:|
| I |5|[.73,.77]|6|.31|.12|
| II |5|[.77,.817]|5.1|.08|.15|
| III |6|[.707,.756]|6.5|.47|.10|
| IV |7|[.704,.708]|8|.70|.10|

All four use the same discounted radial identity as T85. With t=r² set
    g=α_n exp(−t/2), (α₅,α₆,α₇)=(√(2/π)/3,1/8,√(2/π)/15),
    T=1−∫₀ʳ x^{n−1}g(x) dx,    L=rⁿg,    d=b−λ,
    Z=(R₀−d)exp(−R₀²/2)+dT.
We have 0<d<R₀−1/R₀. As div_γ X=n−1−t+bu, T85 gives
    0≤−E[𝒬/L],   𝒬=A u²−B u+C,
    A=(1−n/t)Y+Y′/r,  B=Z+bY,  C=L+Y−rY′.
Use s=4(r−2.5)/(r+2), Y=10⁻⁷ Σ_{j=0}⁹ c_j s^j−k(b−b₀) with integer rows:
    I   (1180427, 2756601, −962828, −1150768, 174795, 169533, 43013, 21229, −13651, −10188)
    II  (385654, 2833807, −917543, −1286162, 375822, 89068, −108866, 162244, 15865, −53237)
    III (1065092, 3370907, −371614, −1639382, −114503, 344762, 113121, −25729, −20002, −2205)
    IV  (1179913, 3865822, 500999, −1918443, −703927, 492819, 334995, −102897, −57661, 16396).
It suffices as in T85 to check b=b₀,b₁ with B increased by ε=k(b₁−b₀)²/4.

**Scalar bounds for reproduction.** On |r−y|≤.5 use G=Σ_{j=0}¹³ d_j(r−y)^j, d₁=−yd₀ and jd_j=−yd_{j−1}−d_{j−2} for j≥2. Take d₀,T₀ as the nearest multiples of 10⁻¹² to
    α* Σ_{i=0}¹⁶⁰ e_i,   1−α* Σ_{i=0}¹⁶⁰ yⁿ e_i/(2i+n),
    e_i=(−y²/2)^i/i!,  α*=(.265961520267621785, .125, .053192304053524357)
in ranks 5,6,7 respectively. Each constant has error <10⁻¹² from g(y),T(y): indeed the exponential remainder is at most 32¹⁶¹/161!, and the normalization change before rounding contributes <10⁻¹⁶, since ∫₀ʸ x^{n−1}exp(−x²/2) dx≤1/α_n. As in T85,
    |g−G|≤.27·13!!·.5¹⁴/14!+10⁻¹²exp(4+.5²/2)<10⁻¹⁰,
    |T−[T₀−∫_y^r x^{n−1}G(x) dx]|≤10⁻¹²+.5·8⁶·10⁻¹⁰<.00002.
Thus take
    L̄=rⁿ(G−10⁻¹⁰),  Z̄=(R₀−d)·.325627236+d[T₀−∫_y^r x^{n−1}G(x) dx+.00002].

With D=(r+2)/4, J=D¹⁰, N=D⁹Y use JY=DN, JY′=D N′−9N/4. Set h=1.38 and
    a=(t−n)JY+rJY′,  z=J(Z̄+bY+ε),  c=J(L̄+Y−rY′),
    χ=2h a−t z,   E₀=h²a−h t z+t c,   Δ=4ac−t z².
These are the simultaneous strict lower bounds for the Bernstein coefficients in all four cases at both endpoints, degrees 12,32,32,62 for a,χ,E₀,Δ respectively. Intersect each listed interval with [h,r*], ignoring empty intersections and singletons; the coefficient test uses this *truncated* interval. On each such [l,v] substitute r=l+(v−l)x and write Σ p_j x^j; take Σ_{j≤i} p_j binom(i,j)/binom(N*,j) for 0≤i≤N* at the stated degree N*.

| interval | y | a | χ | E₀ | Δ |
|---|---:|---:|---:|---:|---:|
|[1.38,1.79]|1.5|.060|.0077|.00017| |
|[1.79,2.5]|2|.37| | |.00017|
|[2.5,3.5]|3|2.17| | |.015|
|[3.5,4.5]|4|27| | |2.2|
|[4.5,5.5]|5|199| | |175|
|[5.5,6.5]|6|1525| | |13284|
|[6.5,7.5]|7|14517| | |4764000|
|[7.5,8]|8|40015| | |34712000|

In the first row a u²−t z u+t c is increasing and positive from h onwards, and in all others it is positive for every u. Thus 𝒬>0 contradicts our integral inequality.

**Use at disk departure only.** Given m≥.67438 and a compact symmetric convex ordinary even-stable disk departure with b≤R−1/R, [R075](R075-RANK-FOUR-SUPPORT-AT-DISK-CONTACT.md) supplies the short pole and [R077](R077-RANK-FIVE-SIX-SEVEN-CIRCUMRADIUS.md) gives the displayed long poles at the indicated pressures. By the S59 hazard gate R≤A_n(b), while
    A₅(.73)<1.49749,  A₆(.707)<1.49190,  A₇(.704)<1.49767,
by evaluating ρ_n(R_n)/T(R_n) at R_n=(b+√(b²+4(n−1)))/2 (the exponential expansions above suffice). Thus R≥1.498 forces pressures above the lower endpoints; R27 bounds them by 2/√(n+1), below the upper caps. This rules out all three ranks for such a departure, not arbitrary stationary cores or a global profile.

The exact substituted binomial rows at all endpoints were reproduced independently by three readers, including the truncated final radial intervals and the omitted singleton. The minimum positive determinant coefficient exceeds .0001714952. Pressure gates are used only at actual disk contacts; this is not a classification of arbitrary stationary shapes.
