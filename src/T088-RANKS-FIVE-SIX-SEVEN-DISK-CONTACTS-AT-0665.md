# T88. Rank-five to rank-seven disk-contact exclusion for m≥.665

This strengthens T87 given [R079](R079-LOWER-DISK-ARC-LONG-POLE-BOUNDS.md) and [S071](S071-SHORT-SUPPORT-AT-0665.md). Take its same ambient shape hypotheses, b≤R−1/R, and the ordinary even volume-stability required for those pole estimates. We show that P=R(1−m), R=√(−2 log(1−m)), m≥.665 is impossible for these ranks.

Put R₀=1.4789<√(−2 log(.335)). By S59, R≤A_n(b), and by R27, b≤2/√(n+1). Since A₅(.702)<1.47857, A₆(.687)<1.47839 and A₇(.676)<1.47872 by the T87 exponential-series argument, only the following cases arise. The short support h is from Stability S68, and r* is the rank-specific long pole of [R077](R077-RANK-FIVE-SIX-SEVEN-CIRCUMRADIUS.md) (cases II, IV, VI) or R079 (I, III, V, VII, VIII). Thus h≤u≤r≤r*.

| case | n | [b₀,b₁] | h | r* | λ | k | ρ |
|---|---:|---|---:|---:|---:|---:|---:|
| I |5|[0.702,0.73]|1.55|6.5|0.32|0.123|1.84|
| II |5|[0.73,0.75]|1.55|6|0.23|0.135|1.84|
| III |5|[0.75,0.77]|1.55|5.4|0.06|0.153|1.84|
| IV |5|[0.77,0.817]|1.45|5.1|0.055|0.164|1.84|
| V |6|[0.687,0.707]|1.55|7|0.65|0.082|1.84|
| VI |6|[0.707,0.73]|1.55|6.5|0.37|0.122|1.84|
| VII |6|[0.73,0.756]|1.55|5.6|0.15|0.142|1.98|
| VIII |7|[0.676,0.708]|1.55|8.15|0.58|0.095|1.98|

Apply the T87 discounted radial identity with the data above. In every case 0<d=b−λ<R₀−1/R₀. Here s=4(r−2.5)/(r+2) and
    Y=10⁻⁹ Σ_{j=0}¹² c_j s^j−k(b−b₀)
with these integer lists in ascending powers:
    I  (127042468, 273636384, -69657268, -113252392, -56656268, 21784857, 111038844, -22225267, -68701755, 26199774, 13363712, -8777396, 1202693)
    II  (94406269, 273201383, -77652688, -101023064, -25931417, -28622050, 80734317, 46228315, -63315201, -15184609, 20967495, 541099, -1990771)
    III  (38269659, 279459924, -79704849, -112244839, 23848202, -53302889, 12293993, 116813006, -32392413, -78353674, 27930882, 20030906, -8956874)
    IV  (31872929, 281142119, -85493631, -114616703, 26511095, -45356081, 17447042, 101018171, -40946520, -63659680, 30471456, 14764755, -8162462)
    V  (165635352, 327205944, -8124408, -151516456, -119809597, 75821899, 102596969, -84003810, 9701230, 24118981, -28251806, 13765697, -2415031)
    VI  (79196847, 326320361, -25961503, -121386287, -7406359, -82051891, 17289147, 126010887, -26900079, -61215433, 17879782, 10465608, -3832254)
    VII  (4840488, 332325880, -20008483, -172265225, 65657545, -27156473, -148136259, 154248075, 120943114, -156177498, -16665163, 59159879, -16078959)
    VIII  (84823775, 361001251, 55827582, -111692078, -61504475, -129910563, 81553459, 145334601, -100344632, -26201792, 37320658, -10373339, 853370)

The endpoint excess ε, Taylor recurrence and center prescription, L̄, Z̄ and a,χ,E₀,Δ are defined as in T87 with these precise changes:
* Replace .325627236 in Z̄ by .335017469>exp(−R₀²/2). Centers y are still ≤8; for the T error use .5·8.15⁶·10⁻¹⁰+10⁻¹²<.00002.
* With D=(r+2)/4 use J=D¹³, N=D¹²Y, JY=DN, JY′=DN′−3N. Use h from the table in χ,E₀.
* On [h,ρ] take y=1.5. On [ρ,2.5] use y=2. On each successive [y−.5,y+.5], y=3,4,5,6,7,8, stop at r*, truncating the last interval there. All cells have |r−y|≤.5.

For the same binomial coefficient formula on these intervals, at both pressure endpoints and simultaneously over the eight cases:
1. Every Bernstein coefficient of a in degree 15 exceeds .11.
2. On [h,ρ], every Bernstein coefficient of χ in degree 35 exceeds .010, and of E₀ in degree **68** exceeds .000098.
3. On the remaining intervals y=2,3,4,5,6,7,8, respectively, every Bernstein coefficient of Δ in degree 68 exceeds
    .000438, .0329, 11.36, 1163, 109432, 36266000, 910400000.

The same sign argument as T87 proves 𝒬>0 for u≥h and hence the contradiction. Here the degree elevation on E₀ is important: natural degree 35 by itself can give negative coefficients on these common cells. This proves only the stated rank and aperture claim, not an extension below .665 or an unconditional classification of minimizers.

Independent internal audit: regenerated rounded Gaussian series centers, checked the whole shifted pressure argument, and reproduced every endpoint coefficient row using exact rational arithmetic and the declared degree elevation. Simultaneous minima exceed .1121104 for a, .0100807 for χ, .000098718 for E₀, and .000438094 for Δ. The pole bounds are independent prerequisites, not inferred from this sign check.
