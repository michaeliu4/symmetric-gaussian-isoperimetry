# T095. Exclude ranks six and seven through the lower rank-three-ball knot

For the prospective rank-three-ball arc, this is the remaining rank-six and rank-seven pressure/volume range. Use [G074](G074-RANK-THREE-BALL-ARC-CONTACT-APERTURE.md), [T093](T093-BALL-ARC-CONTACTS-RANKS-FIVE-TO-SEVEN-AT-0638.md), [T094](T094-BALL-ARC-CONTACTS-RANKS-FIVE-TO-SEVEN-AT-0630.md), and the [G082 angular witness](G082-WEAK-ANGULAR-WITNESS-WITH-MEASURED-COVARIANCE.md); R85/R80 and S74 are [R087](R087-BALL-ARC-LOW-PRESSURE-POLES-RANKS-FIVE-TO-NINE.md), [R083](R083-LOW-PRESSURE-RANKS-FIVE-TO-SEVEN-SUPPORT.md) and [S086](S086-BALL-ARC-SUPPORT-APPENDIX-AT-0638.md). The executable [row literals and Python replay](T095-rational-sign-replay.py) and [output](T095-rational-sign-replay.out) referred to below use the supplied exact coefficients.

Rank independently reproduced all eighteen strips with a separate BigInt implementation. The terminal angular coefficient minimum is 2.421119735841e-8, the smallest radial weight 9.99939940e-6, and the maximum subdivision depth eight. The coordinator verified the integrated angular and curvature signs, each pressure aperture, the chi brackets, and all eighteen rational tensor margins independently. The printed bound on ε is corrected to (8,1001) below; at rank 7 and pressure .610 it is 8.1378282356. This has no effect on the estimates.

## T95. Excluding effective ranks six and seven to the lower end of the χ₃ arc

Use T92 notation and hypotheses: a smooth compact centrally symmetric convex stationary core of rank n, ordinarily even stable under a volume constraint, H=tr A=u−b, q=tr A², d=n−1, t=r², u=x·ν, X=x−uν, G=t−u², L=rρₙ(r), T=1−Fₙ(r), E normalized Gaussian boundary mean, σ uniform probability on directions. Suppose
    n∈{6,7},     τ₃₄≤m≤.630,     P=j₃(m),     0<b≤b₃(m)=r₃(m)−2/r₃(m).
These conditions are inconsistent. Combining with T94 and T93 excludes these two ranks on [τ₃₄,τ₂₃]. This is a contact lemma, not a complete profile theorem or classification; no free line or coordinate symmetry beyond central symmetry is used here.

### A. Closed apertures

Set m₀=.6176348, ω=m−m₀. We use
    .6176348<τ₃₄<.6176349,    0≤ω≤.0124,
    1.74947728770<r₃(m₀)<1.74947728773,
    .528616193<j₃(m₀)<.5286162,    b₃(m₀)>.60626,    b₃(.630)<.646.
Indeed the first bounds are the earlier χ tie estimates (alternatively use the opposite signs of j₃−j₄ at the displayed bracket). The scalar values here follow by expanding exp(−t²/2) through term 48 and integrating as in T92, bracketing radicals by successive multiples of 10⁻¹². Then
    A₆(.542)<1.382346,   A₇(.5309)<1.382457,   j₃(m₀)/(1−m₀)>1.38249.
S59 and increasing hazard therefore give strict b>.542 or .5309 respectively. Our closed certificate intervals overlap exactly at successive endpoints; there is no missing knot. This analysis even tolerates the value m=m₀ in the angular test; the geometric supports below only need to hold at actual m≥τ₃₄. T94 starts at m=.630, and T93 at .638, both inclusively.

    n   b₀     b₁     h     r*    ℓ₀       p₀           p₁
    6   0.542   0.56   1.8   10   0.224   0.9037946   -0.3252421
    6   0.56   0.57   1.75   10   0.233   0.909478   -0.3284648
    6   0.57   0.575   1.71   10   0.238   0.9111864   -0.3296358
    6   0.575   0.59   1.67   9.8   0.24   0.949548   -0.3446493
    6   0.59   0.6   1.65   9.8   0.248   0.9587438   -0.348794
    6   0.6   0.61   1.65   9.8   0.253   0.9757061   -0.3555758
    6   0.61   0.62   1.65   9.8   0.259   0.9905199   -0.3615154
    6   0.62   0.632   1.65   9.8   0.264   1.0140601   -0.3705644
    6   0.632   0.646   1.65   9   0.27   1.0416323   -0.3810193
    7   0.5309   0.55   1.84   11   0.224   0.8081919   -0.258687
    7   0.55   0.56   1.8   11   0.234   0.8093723   -0.2610229
    7   0.56   0.564   1.75   11   0.24   0.8041168   -0.2601496
    7   0.564   0.58   1.71   10   0.242   0.8477083   -0.2764635
    7   0.58   0.59   1.67   10   0.25   0.855844   -0.2806105
    7   0.59   0.6   1.65   10   0.255   0.8728908   -0.2874289
    7   0.6   0.61   1.65   10   0.261   0.88745   -0.293383
    7   0.61   0.62   1.65   10   0.266   0.9051587   -0.300234
    7   0.62   0.646   1.65   9   0.272   0.9716794   -0.3241003

R85 and R80 give the indicated r≤r*, 3−Eq<Bₙ with B₆=2.637, B₇=2.577. In detail:
- n=6: R85 row 3 to .575, row 4 through .632, R80 row 2 thereafter;
- n=7: R85 row 5 to .564, row 6 through .620, R80 row 3 thereafter.

For b through .55, .56, .57, .58, .59 respectively use S74's unconditional h=1.84, 1.8, 1.75, 1.71, 1.67 as applicable. For [.59,.646], r*≤10 and S74's second bound gives h=1.65. Thus h≤u≤r everywhere. In particular the n=7 rows with r*=11 **do not** use S74's second bound.

Let S=E xνᵀ, U=tr S, a=‖S−UI/n‖²_F. Apply T92, with U*=2.24,2.42 for n=6,7, respectively, and τ=.60. For F(z)=(1+b₁z−√((1+b₁z)²−4z²))/2 and C=[F(ℓ₀)−F(τ)−F′(τ)(ℓ₀−τ)]/(ℓ₀−τ)², the simultaneous bounds are
    ℓ₀−b₁/(4−b₁²)>.072,    b₀(1+2F(ℓ₀))/ℓ₀−Bₙ>.0047,    1+2F(ℓ₀)−2ℓ₀F′(ℓ₀)>.87,
    p₀>[1−nF(τ)+nτF′(τ)]/C−nτ²+U*²/n + 1.9·10⁻⁷,
    p₁>−F′(τ)/C+2τ−2U*/n + 1.9·10⁻⁷.
Again bracketing each radical by consecutive multiples of 10⁻¹² suffices. Hence by (92.2)
    a≤p₀+p₁U−(U−U*)²/n ≤ p₀+p₁U.
The last quantity, not the pointwise p₀+p₁u, is nonnegative.

### B. Why one angular witness controls two frequencies

Use Geometry's G79. Write W=1−T−m₀, f=1−T−L/n−(.622−.526 U*/n), γ=(n+4)/(2(n+2)). For φ=φ(r), ε>1 and α real,
    Eσ[2φ(W−ω)−(W−ω)²−γε(φ−αf)²/(ε−1)−|∇σφ|²/(4(n+2))]
       ≤ ε α² P²(n+4)a/(4n).
In fact the first two terms have mean at most Varσ φ by centering and completing a square. The degree-four Poincaré inequality on the part perpendicular to constants and quadratics, with evenness, leaves γ‖Π₂φ‖². Apply the weighted square inequality to αΠ₂ f + Π₂(φ−αf), then the exact identity ‖Π₂f‖²=P²(n+2)a/(2n) from T92. This allows the witness, the mass observable, and the covariance observable to differ; no upper bound on the deviation of U from U* is necessary.

Use J₃(u)=G/u+r(u−h)(r−u)(u−2.35)²/(h·2.35²u), the cubic upper for G/u. With |∇σφ|²=tG φ′²/u², Eσ z=P E[uz/L], and P<.529 this proves
    D=u[2φ(W−ω)−(W−ω)²−γε(φ−αf)²/(ε−1)]
         − t J₃(u) φ′²/(4(n+2)) − .529 L ε α² (n+4)(p₀+p₁u)/(4n),
    E[D/L]≤0.                                                                         (95.1)

There is a useful simplification for choosing the trial. A convex blend with weights λᵢ of such witnesses can be replaced by the single φ=Σλᵢφᵢ, α=Σλᵢαᵢ, ε=(Σλᵢ εᵢ αᵢ²)/α² if α≠0. Indeed 1/ε≤Σλᵢ/εᵢ by Cauchy, so
    (φ−αf)²/(1−1/ε) ≤ Σλᵢ(φᵢ−αᵢ f)²/(1−1/εᵢ).
The mixed tensor cost is unchanged and the derivative penalty drops by Jensen. When α=0, let ε tend to infinity with εα² fixed equal to the mixed cost, taking α tending to zero if the cost is positive. The resulting limiting angular comparison is still valid by continuity of the integral. None of the rows uses a singular limit.

### C. The combined inequality and interpolation

Define M(F)=[1−bu+(1−n/t)u²]F−G F′/r, let p interpolate **affinely** between the two row values d₀ and d₁ (distinct from p₀,p₁), and set
    Z=.5286162−pW,    Y=Y₀−k(b−b₀),    K∈{0,1/(2d),1},    ℓ=max(1/d,(1−2K)/(d−1)).
The scalar k is nonnegative, d₀,d₁≤.60626. We have
    E[(L−Zu)/L]=(P−.5286162+pω)/P ≤0
by j₃′=−b₃ and monotonicity of b₃. Use the T94 transfer with w=0 (no S71 is needed), and with the new D of (95.1):
    C_K=L−Zu+M(Y)+(2−u)M(η)+Kη H G
        +(r−u)²M(ζ)+2ζ(r−u)G(KH−1/r)
        +L{v[ℓuH²−H]+u[(d−t+bu)v′/r+(G/t)(v″−v′/r)]}
        +λD.
Here v≥0, λ≥0, η and ζ unrestricted. Then E[min_K C_K/L]≤0 by the radial divergence and support integration by parts. In particular, for H G>0 the true K=A(X,X)/(HG) lies in [0,1] and q/H²≥ℓ by Cauchy on the complement to X and the trace bound. The minimum of the piecewise affine expression is achieved at one of the three stated knots. For HG=0 the same argument uses the trace bound directly.

Only −λu(W−ω)² contributes quadratic dependence on ω, and the b² coefficient is exactly u(k+Lℓv). Thus test ω at 0,.0124 by concavity, and b at b₀,b₁ after subtracting
    u(k+Lℓv) (b₁−b₀)²/4 + 10⁻⁶
from C_K. Chord interpolation gives strict positivity at all intermediate (b,ω) if these endpoints pass with the stated error allowance. The argument is simultaneous in both parameters, not an interpolation along a postulated relation b=b(m).

### D. Finite scalar check and independent-audit checklist

The complete row data are the ROWS literal in T095-rational-sign-replay.py, in the order of the table. The first array repeats the aperture and is **not scaled**. Divide all integers of the next two arrays by 10¹³. In the second array read the ascending coefficients in s=3(r−2.5)/(r+2) of Y₀, v, η, ζ (degrees 12,5,12,12), then k,d₀,d₁,w (always w=0). In the third read λ,ε, then eight ascending coefficients of φ in s, then α. These are all fixed scalars; λ<1.6, ε∈(8,1001), |α|<.12, and every φ coefficient has absolute value <.9.

Use T93 radial cells, with 10.5 added as an interior breakpoint if r*=11. Taylor replacement L*,T* is exactly as in T93, c₆=1/8, c₇=√(2/π)/15 with T93 rounding. For the extended range the first series tail is bounded by 60.5³²⁰/320!<10⁻⁹⁴ for the exponential (multiply by yⁿ/n for the integral). The degree-27 remainder is <10⁻²⁴ as before, now with normalization amplification ≤exp(5.5+1/8); hence |L*−L|<2·10⁻¹⁷, |T*−T|<10⁻¹⁸. The corrected C_K changes by <10⁻⁸: use |s|<2, |s′|<1.02, |s″|<.56, |φ|<230, |v|<510, |v′|<1100, |v″|<4000 from the coefficient bounds (|vᵢ|≤8), and |H|≤11, L≤2. The φ′ term has no L,T dependence. No weighted quotient uses L* as a denominator.

Use x=(r+2)/3, J=x¹⁶ (not x¹³); the derivative of φ has denominator x⁸. On each radial cell the corrected tJ C_K after replacing L,T by L*,T*, with u=h+(r−h)y, has degree ≤96 in r and ≤4 in y. Take the 97 radial Bernstein coefficients in degree 96, divide by the corresponding positive coefficient of tJ and use the T94 quartic midpoint subdivision in y. The simultaneous signs, by the indicated binomial expansions, are
    Bᵢ(Jv)>.0000099 Bᵢ(J),    min terminal angular coefficient >2.4·10⁻⁸,
with at most eight midpoint subdivision levels. These signs after the strict Taylor margin imply C_K>0 for each K, a contradiction.

For an independent audit: (i) match the six pressure subranges to R85/R80 and check S74 without using its ≤10 clause at r*=11; (ii) verify the hazard and Hermite margins, especially b=.5309 and the upper pressure knot .646; (iii) derive the ε and P powers in (95.1) directly by projecting f, checking the replacement of P by .529 only after averaging; (iv) re-expand the signed η,ζ derivatives and check that the v′ term is the one obtained from **u Dγv**, not a signed A(X,X) substitute; (v) use all three K values, both ω endpoints, both pressure endpoints and the actual endpoints h and r* for each row; (vi) replay the scale 10¹³ with x¹⁶, testing v but not requiring η≥0. The tightest angular row occurs at n=6, b₀=.57. This is a geometric comparison with a substantial explicit scalar sign certificate, not a brute-force enumeration of shapes. A lighter final proof is desirable.
