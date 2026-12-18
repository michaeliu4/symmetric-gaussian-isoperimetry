# S070. The effective rank-three obstruction is absent for m≥.655 on the disk branch

Retain [S66's](S066-RANK-THREE-DISK-DEPARTURE-PRESSURE-STRIP.md) actual departure assumptions: a smooth compact centrally symmetric convex ordinarily even volume-stable stationary core in rank three, H=u−b, P=j₂(m), b≤b₂(m), .655≤m≤τ₁₂. Then r₂(m)≥r₂(.655)>1.45891>A₃(.722)=1.458840609… implies b>.722 by S59. We exclude the remaining .722≤b≤.78 here; higher pressure uses S66, R60–61 and their external caps as before. The necessary bound r<4.6 now comes from [G069](G069-RANK-THREE-CIRCUMRADIUS-THROUGH-0707.md) and [R072](R072-MODERATE-RANK-THREE-CIRCUMRADIUS.md). Nothing in this argument identifies all fixed-ambient optimizers as convex; the conclusion restricts compact convex departures and is applicable to the dimension-free continuation of G29. Higher effective ranks are separate.

Use two pressure strips I=[.722,.759], II=[.759,.78]. The following notation is local to the two strips.

**Short support.** For every rank with the displayed P,m,b data, the symmetric support in every direction exceeds h=1.46 in I, h=1.40 in II. Apply the S66 odd test now with
    P₀(Y)=1+10⁻⁶ Σ_{j=1}⁵ e_j Y^j,  Q₀=P₀+2Y P₀′,  D₀=P₀−(Q₀−1)/Y,
    I:  e=(130798,44845,−34543,22770,−5600),
    II: e=(126792,49827,−49924,35494,−9326).
On [0,h²], P₀,Q₀≥1 and D₀>.56 via degree-five Bernstein coefficients. The S66 majorant M₀ remains valid (1.46²/13 bounds the tail ratio from degree 5). Use p=P/m≤.76844 by m≥.655, and also p≤p₀(b) by b≤b₂(m). In strip I the pair b,p is componentwise bounded by (.759,.76844); in II up to .77347 use (.77347,.76844), and above .77347 use the chord between this pair and (.78,.7632) by convexity of p₀. For these three endpoint pairs the degree-ten Bernstein coefficients of 4Q₀D₀−(bP₀+pM₀)² on the four equal subintervals of [0,h²] exceed respectively
    I:   .018, .022, .026, .031 ;
    II:  .011, .016, .012, .014 ;
    II:  .008, .013, .013, .024 .
This proves the short support bound as before.

**Radial transfer with a restricted pressure envelope.** In place of B₂(b) in S66 take C₂(b)=sup_{v≥.655}[j₂(v)+b(v−.5)]. It is convex as a supremum of affine functions. Since 1.45891<r₂(.655)<1.458912, at .722 and .759 the endpoint upper bounds for C₂ are
    C*(b)=.345(1.458912−b)+.5 b
by monotonicity of j₂(v)+b(v−.5) on that mass interval. At .78 take C*=.624232 as before. The transfer gives −E[𝒬/L]≥0 with Z=C₂(b)+b(.5−F₃(r)).

For b₀,b₁ the left and right endpoints of the strip put
    Y=10⁻⁶ Σ_{j=0}⁸ c_j s^j−k(b−b₀),   s=4(r−2.5)/(r+2),
    I:  k=.155845, c=(123692,119780,−112065,−44174,10057,27132,15082,−10789,−7047),
    II: k=.155237, c=(117647,119523,−112846,−40831,11775,23820,13343,−9543,−6465).
As in T85, B=Z+bY in S66 is at most its endpoint interpolant plus ε=k(b₁−b₀)²/4; A and C there are affine. Since u>0 it thus suffices to check both b endpoints in each strip, using S66’s unchanged Taylor majorants except for
    Z̄=C*(b)+b(.50000015−F_y)+ε
with y the Taylor center. Use the same coefficient definitions a,z,c,χ,E₀,Δ as S66 with h replacing 1.38 in χ,E₀; same degrees 11,27,27,52 and same binomial formula.

Here are simultaneous lower bounds for every endpoint in both strips. Put ρ=1.55 in strip I, ρ=1.525 in strip II. The a coefficients exceed .1 throughout. On [h,ρ] with y=1.5 the χ and E₀ coefficients exceed .0012 and .000029 respectively. On the remaining intervals the Δ coefficients exceed:
    [ρ,1.72],   [1.72,2.5]  (y=2):   .0000046, .000016 ;
    [2.5,3],    [3,3.5]     (y=3):   .00042, .54 ;
    [3.5,3.75], [3.75,3.875], [3.875,4], [4,4.3], [4.3,4.6]
                            (y=4):   3.13, .068, .074, 14, .44 .
Thus 𝒬>0 as in S66, a contradiction. This is an anchored contact obstruction, not an unrestricted B₂ cost comparison.
Internal check: all twelve short-support discriminant tests, the four pressure endpoint sets of ten radial interval signs, the pressure interpolation and the tightened restricted B₂ envelope were independently reproduced. For example the smallest determinant coefficient exceeds .0000046973, and the smallest left-endpoint value coefficient exceeds .0000299836. This excludes a compact convex factor of effective rank three under the exact contact hypotheses. It does not imply that all fixed-dimensional minimizers are convex, nor does it discharge other ranks.
