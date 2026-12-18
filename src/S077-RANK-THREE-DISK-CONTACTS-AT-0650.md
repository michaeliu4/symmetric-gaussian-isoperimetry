# S077 (Stability S69). Rank-three disk contact excluded at larger-side mass m≥.65

The first four short-support estimates needed in the former conditional statement are now furnished by [G070](G070-SUPERHARMONIC-NORMAL-SHORT-SUPPORT.md), in arbitrary directions in the exact rank-three stability scope. The last short support is established below. The result does not impose any extra coordinate-reflection hypothesis. As in S67 take a compact even-stable convex stationary rank-three core at P=j₂(m) with .65≤m≤τ₁₂ and b≤b₂(m). Then r₂(m)≥1.4490149>A₃(.707), so b>.707 by S59. For .707≤b≤.78 we have r≤4.6 by [G069](G069-RANK-THREE-CIRCUMRADIUS-THROUGH-0707.md) and [R072a](R072-MODERATE-RANK-THREE-CIRCUMRADIUS.md). On the five pressure ranges use the following data, where h denotes a **required** lower bound for u, ρ a radial split, and d=b+δ the comparison pressure, not the geometric pressure.

| [b₀,b₁] | h | ρ | δ |
|---|---:|---:|---:|
| [.707,.73] |1.55 |1.59|0|
| [.73,.74]  |1.51 |1.59|.018|
| [.74,.75]  |1.46 |1.56|.018|
| [.75,.77]  |1.42 |1.545|.018|
| [.77,.78]  |1.38 |1.52|.018|

The last h is unconditional under the standing assumptions: in [S066](S066-RANK-THREE-DISK-DEPARTURE-PRESSURE-STRIP.md) interpolate between (.77,.77124) and (.78,.7632) as the two endpoint bounds on b,p₀(b) using S63's convexity; at .77 the degree-ten Bernstein minima on the two equal halves of [0,1.38²] for the short-pole discriminant exceed .049 and .0062.

Take the S66 calibration Y=10⁻⁷[Σ_{j=0}⁸ c_j s^j−k(b−b₀)] with the following integer rows (c₀,…,c₈,k) in order.

    (1258444,1190250,−1123608,−456341,145210,289499,90194,−118776,−45342,1559131)
    (1172361,1202093,−1124502,−427874,141213,250648,107217,−101696,−54479,1312534)
    (1157625,1206942,−1123572,−424621,118610,249192,136913,−100150,−66453,1413782)
    (1141657,1208242,−1124137,−409418,114790,234372,140792,−94049,−67385,1491384)
    (1107690,1205633,−1133484,−378697,140574,201776,111745,−81886,−56690,1557148)

Use δ only in the comparison Z=C₂(d)+d(.5−F₃). The geometric pressure in B=Z+bY and in the calibration stays b. In the first row C₂(d)=sup_{v≥.65}[j₂(v)+d(v−.5)] is bounded at both pressure endpoints by C*=(1.449015−d)·.35+.5d, by monotonicity and r₂(.65)<1.449015. Use the additional interpolation allowance ε=10⁻⁷ k(b₁−b₀)²/4 as in S67. In rows 2–5 take C₂(d)=B₂(d) unrestricted; then ε=0 since B₂″(d)>.312 by the same argument as S66 for 1.44<R₂(d)<1.48, ρ₂(R₂(d))>.49. For d=.748,.758,.768,.788,.798 respectively the B₂ upper bounds C* are .6193757,.6208554,.6223695,.6255005,.6271172, by elementary exponentiation.

For S66's same degrees and Taylor approximations take Z̄=C*+d(.50000015−F_y)+ε. Replace 1.38 by h in χ,E₀. Across all ten endpoints, the following simultaneous lower bounds on the Bernstein coefficients suffice. The a coefficients exceed .100 everywhere. On [h,ρ] at y=1.5 the χ and E₀ coefficients exceed .001 and .000020 respectively. On successive intervals the Δ coefficients exceed
    [ρ,1.75],[1.75,2],[2,2.5] (y=2): .0000053, .000071, .00027 ;
    [2.5,3],[3,3.5]           (y=3): .003, .40 ;
    [3.5,3.75],[3.75,3.875],[3.875,4],[4,4.3],[4.3,4.6]
                              (y=4): 3.18, .87, .94, 14.9, 7.35 .
Thus under the listed short supports all five ranges are excluded. Above .78 apply the previous S66 plus the separate R60–61 high-pressure comparisons. No assertion that the entire disk branch or any other rank is established by these signs: the independent short-support input is necessary, and is furnished here by G070.

Independent exact arithmetic reproduced both final short-support endpoint rows and all ten radial endpoint sets. The smallest a, χ, E₀ and Δ respectively exceed .100345, .0010894, .00002005 and .00000537. This exclusion through .65 concerns only rank three at the stated disk contacts, not the all-dimensional profile below .655.
