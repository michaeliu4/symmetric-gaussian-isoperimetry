# T72. Rank-four cap .848 via a first-order density-kernel subsolution

Assume .848≤μ≤.860, with the ordinary rank-four stationarity and stability of R53 and the Rank R58 support and variance bounds. In the notation of T70–71 we claim

    (B₄−W)/P ≤ .010 E G+.060 E(u−2.12)² < .00706.

Indeed R58 gives U∈(2.091,2.215), P≤8e⁻²/U<.518, S=E G+Var u≤3−.5945 U²,
    Var u ≤ min[(.433 U²−.848 U)/2, .5945(3−.5945 U²)U²/(6+U²)].
Bound .010 S+.050 Var u+.060(U−2.12)² by the first variance estimate up to 2.15 and by .27(3−.5945 U²) for Var u thereafter. Both expressions are convex in U, and the endpoint values are all below .00706. Thus the price loss is <.00366. By the explicit formula and rounding convention of T70–71, B₄−B₂>.00384 at .848, and this gap increases on [.848,.870] since 1−F₄(R₄(.848))<.301<.312<1−F₂(R₂(.870)). In particular the strict exclusion W>B₂ follows on [.848,.860] without the extra hazard condition of S57.

To prove the first inequality use f(t)=.001+.00039(t−3.25)². Keep the T71 drift estimate and notation, with 2.206<R<2.215. Use the same J₁,J₂ chords but the improved denominators B₁=B₂'=r+1.354 (since 1.354<3/R<1.36). The lower comparison denominator remains B₀=r+1.36. Instead of Jensen, a direct differential comparison gives j≥J₀, where

    z=r−2.215,     J₀=.805+.139z+.385z²+.055z³.

Indeed j satisfies
    r(r−R)j′+[2r+(3−r²)(r−R)]j = r+3/R,
by differentiating (r−R)²ρ₄(r)j. The polynomial
    r+1.354−r(r−R)J₀′−[2r+(3−r²)(r−R)]J₀
is affine in R. Its degree-six Bernstein coefficients on [1.4,2.215] and [2.215,4.10] exceed .0072,.0138 respectively when R=2.206, and .0027,.0028 when R=2.215, by T70's coefficient formula. Thus the derivative of (r−R)²ρ₄(r)(j−J₀) has the sign of r−R; its primitive expression vanishes at R, proving the comparison. The polynomial J₀ is positive on the required interval (z≥−.815). This comparison extends to any rank k≥2 by replacing 3 here by k−1 in the operator; the numerical coefficients are specific to rank four.

The remaining check is exactly (71.3) with the following substitutions throughout: .018→.010, .080→.060, 2.15→2.12, .870→.860, the new f and J₀,B₁,B₂' as above. In particular 2Y−Z_β has degree-four Bernstein coefficients >2.68 on [1.4,3.2] at β=.848 and .860. Use bidegree (12,4), y=(r−u)/(r−1.4), and the proof and signs of T71, with these rational lower bounds, listed by y index. The first-column zeros again use the exact square (r−2.12)².

    i  β     r interval  y int.    lower bounds by y index
    0  .860  1.4–1.59    0–1       0.37  0.21  0.11  0.05  0.01
    0  .860  1.59–1.74   0–1       0.25  0.10  0.08  0.05  0.04
    0  .848  1.73–2.12   0–1       0.00  0.06  0.10  0.23  0.50
    0  .848  2.12–2.6    0–1       0.00  0.12  0.49  2.36  4.61
    0  .848  2.6–3       0–0.5     1.46  1.02  0.78  0.22  0.32
    0  .848  2.6–3       0.5–1     0.32  0.32  2.28  6.84  11.04
    0  .848  3–3.2       0–0.5     7.94  6.17  3.06  0.71  0.58
    0  .848  3–3.2       0.5–1     0.58  0.46  2.56  8.35  18.67
    0  .848  3.2–4.1     0–0.5     14.90  14.73  10.48  6.90  7.22
    0  .848  3.2–4.1     0.5–1     7.22  7.53  11.74  23.06  43.21
    1  .848  3.2–3.7     0–1       14.86  15.20  0.71  9.26  54.43
    2  .848  3.7–4.1     0–0.25    52.37  66.04  28.77  12.75  28.06
    2  .848  3.7–4.1     0.25–0.5  28.06  43.37  90.00  139.84  165.50
    2  .848  3.7–4.1     0.5–1     165.50  216.82  296.56  421.84  599.81

Only low-degree polynomial comparisons and the stated convex core inputs are used; no full profile conclusion is asserted here.


Internal audit: the 14 rational tensor coefficient groups, both sign-split lower comparisons and four endpoint subsolution signs were independently reproduced. The maximal displayed moment budget is .00705799128, and the corrected rank-four/rank-two pressure gap at .848 is .00384191959.
