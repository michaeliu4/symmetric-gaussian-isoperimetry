# T089. The geometric multiplier on the disk arc, ranks five to seven, m≥.655

**Scope.** Let n be the essential rank 5, 6 or 7, and take a smooth compact centrally symmetric convex stationary ordinarily even volume-stable core with P=j₂(m)=R(1−m), R=√(−2 log(1−m)), m≥.655, and 0<b≤R−1/R, H=u−b. No such core exists. This is only an obstruction to the specified disk departure.

**Idea.** Radial transport alone loses the direction of the support gradient. Coupling a scalar test of the support equation to the radial transfer charges this lost direction by the nonnegative curvature defect q−H²/(n−1). A directional stability trace gives a second, independent budget. Both preserve a low angular degree.

Put D_γ=Δ_Σ−X·∇, X=x−uν, t=r², q=tr A². Write E for the normalized Gaussian perimeter average. We have D_γu=(1−q)u−b. Thus for any nonnegative radial v(r),
    E G_v = −E[u v(q−H²/(n−1))] ≤0,
    G_v = u v (u−b)²/(n−1) − v(u−b)
          +u [(n−1−t+bu)v′/r + (1−u²/t)(v″−v′/r)] .                   (89.1)
Indeed self-adjointness gives E[vD_γu]=E[uD_γv] and the square bracket is D_γv. Likewise the R47/R53 directional trace gives Eu≥(n+2)b/(3−Eq). Thus if 3−Eq≤B₀ and α≥0, then
    E [α((n+2)b/B₀−u)] ≤0.                                         (89.2)
Use R₀=1.4589<R and the T87 transfer, with g,T,L as there, d=b−λ and Z=(R₀−d)exp(−R₀²/2)+dT. The data below all satisfy 0<d≤.773<R₀−1/R₀. Then for an arbitrary radial Y and
    Q=(1−n/t)Y u² + Y′ u²/r −(Z+bY)u + L+Y−rY′
we have E[Q/L]≤0 as in T85–87. By (89.1–2) the same holds after adding L(G_v+α((n+2)b/B₀−u)) to Q. In fact this latter expression will be strictly positive.

**Apertures.** R27, S59 (Stability) restrict b to the following bands since b≤2/√(n+1), R≤A_n(b) and A₅(.672)<1.45845, A₆(.657)<1.45825, A₇(.646)<1.45855 (via the same integrated exponential series as T87). In the table h≤u≤r≤r* and 3−Eq≤B₀:
* [S074](S074-INTERMEDIATE-SHORT-SUPPORT-AT-0655.md) supplies h in I–IV, VI, VIII; S67 supplies VII and supplies V through .78, S66 thereafter.
* [R080](R080-LOWER-ARC-RANK-FOUR-FIVE-SIX-SEVEN-SUPPORT.md) supplies r*,B₀ in I, III, VI, VIII. In II use R73, in IV use R71. In V use R73 through .77 and R71 above it; in VII use R73 through .707 and R71 above it. The two extended rows V and VII use the weaker bounds of the respective subintervals.

| case | n | [b₀,b₁] | h | r* | B₀ | p | j | k | α | λ | ρ |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| I |5|[0.672,0.702]|1.55|7|2.54|2.43|0.0462187|0.1377763|0|0.2103755|1.73|
| II |5|[0.702,0.72]|1.55|6.5|2.488|2.58|0.0428256|0.1471509|0|0.1474899|1.73|
| III |5|[0.72,0.73]|1.55|6.2|2.457|2.65|0.0459938|0.1335427|0.0097155|0.0354283|1.73|
| IV |5|[0.73,0.75]|1.49|6|2.44|2.69|0.0460853|0.1155598|0.0135074|0|1.68|
| V |5|[0.75,0.817]|1.38|5.4|2.403|2.725|0.0412683|0.1145047|0.0104168|0.044|1.6|
| VI |6|[0.657,0.687]|1.55|7.5|2.431|2.565|0.0428229|0.1262536|0|0.2965479|1.79|
| VII |6|[0.687,0.756]|1.46|7|2.368|2.755|0.0499833|0.1337131|0.0118523|0.08658|1.75|
| VIII |7|[0.646,0.708]|1.55|9|2.326|2.8|0.0494616|0.1191799|0.0207411|0.1154298|1.89|

Let v=j(r−p)², s=4(r−2.5)/(r+2), Y=10⁻¹⁰ Σ_{i=0}¹² c_i s^i−k(b−b₀) with integer rows
    I  (1073254057, 3777834563, -1436722076, -2557906337, 473634461, 1435045720, 62790810, -669071994, -15050176, 182222731, -33049245, -5482951, 500422)
    II  (689507038, 3828127335, -1233027248, -2579561196, 334254030, 1339828012, 182415469, -559109845, -136970988, 161267899, 20470519, -21779578, 1222393)
    III  (247897537, 3972980373, -1139650086, -2722974097, 310303341, 1387160851, 184884435, -528005784, -141511688, 122535387, 31305164, -10445713, -3288080)
    IV  (85176736, 4011414675, -1082891058, -2760297305, 263788447, 1404800831, 222136201, -530679781, -169254564, 123256071, 43028205, -12357615, -4217446)
    V  (160020815, 3877582654, -1057267246, -2624808473, 129326455, 1298512883, 383906619, -499618614, -293055723, 127913798, 90661657, -16396265, -10874733)
    VI  (609056126, 4497151226, -38169693, -3272830567, -982532777, 1526071829, 1287883891, -634429824, -747301441, 335052039, 154266998, -106672443, 15588525)
    VII  (-329248285, 4778730996, 418910986, -3591957233, -1293609718, 1682390029, 1424275037, -661778551, -760371560, 311670795, 149297964, -89771353, 10972803)
    VIII  (-862170489, 4880597443, 2233477731, -3166470205, -2913238812, 437474492, 2689205388, 396133642, -1778957382, 176002677, 526415215, -232332608, 29508525)

**Angular reduction.** The corrected expression is quadratic in b with quadratic coefficient u(k+Lv/(n−1)). Hence it suffices to check b=b₀,b₁ after subtracting
    δ u(k+Lv/(n−1)),    δ=(b₁−b₀)²/4.
Write the result as
    [(1−n/t)Y+Y′/r]u²−[Z+bY+kδ]u+Y−rY′+L W(u),
    W(u)=1+G_v+α((n+2)b/B₀−u)−δuv/(n−1).
Thus W is a cubic in u with coefficient w₃=v/(n−1)−2jp/r³. The following test does not require w₃ to have fixed sign.

**Scalar certificate.** On each cell of center y, |r−y|≤.5, take Taylor polynomial G as in T87, but now through degree 19, with d₀ and T₀ from the same two sums through i=200 (same α* as T87), rounded to nearest multiples of 10⁻¹⁸. Then d₀,T₀ have errors <10⁻¹⁸ and <10⁻¹⁶ respectively, by the bounds |α*−α_n|<.5·10⁻¹⁸ and 41²⁰¹/201!<10⁻⁵². As in T85,
    |g−G|≤.27·19!!·.5²⁰/20!+10⁻¹⁸exp(4.5+.5²/2)<2·10⁻¹⁶.
Thus an upper bound for Z is
    Z*=(R₀−d)·.34500561+d[T₀−∫_y^r x^{n−1}G(x) dx+10⁻⁹].
Use this in place of Z. Replace L by L*=rⁿG and subtract .000002. Indeed |W|≤1200 by u≤r≤9, |v|≤2.4, |v′|≤.73, |v″|≤.11, r≥1.38, α≤.03, and 1200·9⁷·2·10⁻¹⁶<.000002.

Now for each e=h,r form the quadratic
    P_e(u)=[(1−n/t)Y+Y′/r]u²−[Z*+bY+kδ]u+Y−rY′−.000002
           + L*[W(u)−w₃(u−ξ)²(u−e)],     ξ=2+.35(r−2.5).
At each point one of these is a lower bound since h≤u≤r (either sign of L*w₃). This is why the analytic check remains quadratic despite the support equation.

Let D=(r+2)/4, J=D¹³, N=D¹²Y, JY=DN, JY′=DN′−3N. Define a,z,c by J P_e(u)=(a/t)u²−zu+c, and set
    χ=2h a−t z,   E₀=h²a−h t z+t c,   Δ=4ac−t z².
All of a,z,c are polynomials, since L*=rⁿG and n≥5. The following are strict lower bounds for every Bernstein coefficient over all cases, the two b endpoints and both e. For explicit reproduction use the T87 coefficient formula: if the polynomial at r=l+(v_end−l)x is Σ d_i x^i, the j-th coefficient in degree N* is Σ_{i≤j} d_i binom(j,i)/binom(N*,i). Every displayed decimal is rational.

* a in degree 48 exceeds .031 on all the cells used below.
* In VII and VIII only, first take [h,h+.015] at y=1.5: Δ in degree 96 exceeds .000050 there.
* On [h,ρ], or [h+.015,ρ] for VII and VIII, with center 1.5, χ in degree 48 exceeds .00216; E₀ in degree 96 exceeds .000080.
* On [ρ,2.5] with center 2 and then [y−.5,y+.5] for each integer y=3,…,9, stopping at r* and truncating the last interval, Δ in degree 96 exceeds, in order,
    .00000539, .00324, 7.80, 2663, 33777, 14217000, 1762000000, 10021000000.

Hence on each cell both quadratics are positive for u≥h (either positive discriminant reserve Δ or positive value and slope from h). This contradicts the corrected expectation. The new input here is (89.1); the pole bounds, existing trace estimate, and radial calibration are inherited. None of this establishes the unsettled part of the profile by itself.

Cold check: Rank independently recomputed the truncated exact Bernstein sign certificates and the pressure/support intersections. The coordinator separately checked the radial/support identity, interpolation, angular minorants, and reproduced the tight II and VII coefficient rows. This result concerns only these three effective ranks and actual disk contacts.
