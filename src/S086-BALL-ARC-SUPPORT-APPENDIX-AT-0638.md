# S086. Short-pole support appendix for the ball arc

The following is the Stability lane's S74 input to [T093](T093-BALL-ARC-CONTACTS-RANKS-FIVE-TO-SEVEN-AT-0638.md). Worker G70 and G71 are [G070](G070-SUPERHARMONIC-NORMAL-SHORT-SUPPORT.md) and [G071](G071-DISK-ARC-SHORT-SUPPORT-TO-THE-LOWER-KNOT.md). S63 is [S063](S063-CUBIC-SHORT-SUPPORT-BARRIER-AT-DISK-CONTACT.md); S73 is the short-pole convention documented in [S079](S079-ADDITIONAL-ALL-RANK-DISK-SHORT-SUPPORT.md). Only the R=1.65 angular improvement is needed here.

## S74. Short-pole bounds for contact with the χ₃ ball profile

Let a smooth compact centrally symmetric convex stationary core of any rank satisfy
    H=u−b,   0<b≤b₃(m)=r₃−2/r₃,    P=j₃(m)=ρ₃(r₃),   m∈[τ₃₄,τ₂₃].
Then:
1. Every support exceeds 1.58, with no stability or circumradius hypothesis.
2. If .48≤b≤.697 and the circumradius is ≤10, every support exceeds 1.65. This also holds along mirror axes without the circumradius bound.
3. At b≤.53 every support exceeds 1.90, and the table gives intermediate bounds at lower pressures.

These are necessary geometric conditions for prospective contacts, not a ball-profile theorem. The input p=P/m is decreasing along this branch: .789<p<.85588 by τ₃₄∈(.6176348,.6176349), τ₂₃∈(.6462137,.6462138), or Rank/Geometry's knot estimates. For .6063≤b≤.697 use p≤p₀(b)=ρ₃(R₃(b))/F₃(R₃(b)), R₃−2/R₃=b. The function p₀ is convex on this interval: putting a=1+2/R₃²,
    p₀′=−p₀(b+p₀)/a,    p₀″=p₀[(b+p₀)(b+2p₀+a′)−a]/a²,
where a′=−4/(R₃³+2R₃)>−.46, a<1.66, p₀>.788. Upper test points (b,p) for convex interpolation are
    A=(.6063,.85588),    B=(.625,.84177),    C=(.65,.82311),    D=(.697,.78861).
The p₀ values lie respectively in (.85585,.85586), (.84176,.84177), (.82310,.82311), (.78860,.78861) by direct exponential series and termwise integration as in S66. The pressure b₃(τ₂₃)<.697, and when b≤.6063 one can use A directly on the positive sector.

**Unconditional table.** Repeat S73 with the following b₊,h,10⁷ times five ascending nonconstant P₀ coefficients and strict lower coefficient bound ε. For b≤b₊ use p=.85588 in the upper comparison.
    
    0.6063  1.59  1459594  346197  -116283  79506  -19505  0.0039
    0.59  1.67  1490831  310464  -41366  40208  -10464  0.0028
    0.58  1.71  1544300  173300  121200  -26280  0  0.0057
    0.57  1.75  1544300  173300  121200  -26280  0  0.0179
    0.56  1.8  1515313  315581  -8940  20612  -5162  0.0101
    0.55  1.84  1500566  338501  -22163  25334  -5403  0.0157
    0.54  1.88  1497931  341650  -15734  22378  -4641  0.0235
    0.53  1.9  1479087  325284  2545  15667  -3641  0.002

In each case on the two equal halves of [0,h²], P₀,Q₀≥1, D₀>.53 coefficientwise in degree five; 4Q₀D₀−(b₊P₀+.85588 M₀)² has degree-fourteen coefficients >ε. For the uniform 1.58 bound, take coefficients (1421198,334975,−106520,81666,−20678) with the same scale; P₀,Q₀≥1, D₀>.56. With the endpoint pairs A,D the discriminant reserves on the two halves are respectively >.00435 and >.0512, so convex interpolation works with just these two endpoints. The S63 identity gives the claims.

**Angular improvement.** Use the G70–71 superharmonic normal test with R=1.65 and the same notation. For the three pressure ranges [.48,.625], [.625,.65], [.65,.697] use endpoint pairs A,B; B,C; C,D respectively. The integer rows below are 10⁷(A₁,…,A₉,H₁,…,H₅) in G70 notation, i.e. t=s/R, x=t², a=s(1+Σ A_i x^i), h=Σ H_j(t^{2j+1}−t¹³).

    4131638 2137856 3809599 7624295 -51666128 90864011 -99000000 64257360 -17412763 8986 -8986 1890381 212520 -4710083
    4103592 1939176 -207537 25362413 -75823203 99000000 -88826348 52407390 -13100247 34145 -34145 0 5708288 -10232455
    4023116 1882585 -261481 24709405 -74691576 99000000 -88517683 51246864 -12407444 53071 -53071 0 5318723 -9696209

G70's coefficient formulas (including the split at .94, degrees (11,13) and (11,21), and equal halves in first variable) give strict lower bounds .00089, .00341, .00530 respectively for the three column minima of the two positive-sector triangles and for h/[t³(1−x)] at degree eight. The M majorant in G70 is valid since 1.65²/19<1/6. Also, applying its univariate coefficient formula in degree 11 on the equal halves gives
    a≥s,   a′≥.72,    1+sa−a′≥.88t²,    0≤h≤.024t,   |h′|≤.17t²,    h″≤.26t.
Thus on z≥0 the b coefficient in B of (70.1) is nonpositive, justifying A also below .6063. For s≥0,z<0 keep the favorable p s M |z| term and use q f′(z)≤100 as in G71. With f(1)<1.34,
    B−h D f ≥ .88t²+.72 z²+
       [( .48+.789)1.65−1.34(.26+.17(1.65+.697))−.024·100]t|z|>0
away from the origin, by the quadratic inequality. A mirror direction does not need this negative-sector check. This proves the angular improvement.
