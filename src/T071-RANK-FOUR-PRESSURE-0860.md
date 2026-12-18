# T71. Nonlinear radial drift extends the rank-four pressure gate to .860

Use rank-four notation as in T70. Assume .848≤μ≤.870 and the Rank R58 support bound 1.40≤u≤r≤4.10. Then

    (B₄−W)/P ≤ .018 E G + .080 E(u−2.15)².                   (71.1)

In particular, on [.860,.870], Rank R58 bounds the right side by .00741 and P by .508. Thus B₄−W<.003765<B₄−B₂ (gap >.00406 at .860, increasing as in T70). Together with T70 and R53, this excludes rank-four convex compact stationary ordinarily stable cores at μ≥.860 from pressure cost ≤B₂(μ). Below .860 only (71.1) is asserted without an additional estimate; a separate hazard budget, such as Stability's conditional one, may use this same kernel.

**Proof.** Instead of the constant correction of T70, take
    f(t)=.005+.0005(t−5)²,       t=r².
Integrating div_γ(f(t)G X) gives
    E G[(t−5−μu) f(t)−2G f′(t)] = −2E u A(X,X) f(t)≤0 .
It therefore suffices to prove
    G[K₀−(t−5−μu)f(t)+2G f′(t)] ≤ .018 G+.080(u−2.15)².    (71.2)
This retains the signs of the drift and of the u/(r+u) correction. No logarithmic rolling bound is needed.

Here are details of the scalar comparison. Keep j,R,B from T70, now 2.206<R<2.23. Write
    J₀=.78+.30(2−r)²,    B₀=r+1.36,  B₁=B₂'=r+1.345.
Write J₁,J₂ for the affine chords joining respectively the first two and last two points of
    (3.20,1.541),   (3.70,3.26),   (4.10,7.59).
We have J₀/B₀²≤j/B² on the entire interval, and j/B²≤J_i/B_i² on the two chord intervals (i=1,2; B₂' denotes the latter denominator, distinct from the pressure B₂). For the upper bounds use convexity and monotonicity in R as in T70: the three endpoint j values at μ=.848 are below 1.5404,3.2561,7.5886, by the T70 series convention. For the lower bound use Jensen exactly as in T70, with log second derivative ≥−2.16 since r,s≥1.4. Put
    J=(2r+2.23)/3,   x=(J²−r²)/2+.06[(r−2.23)²+(r−2.206)²].
Then .06 times the bracket dominates the full variance correction for all r. We get
    j ≥ (J+1.345)J²(1−x+x²/2−x³/6)/(2r³) ≥ J₀ .
The second inequality follows since the numerator after clearing 2r³ and dividing by two has degree-nine Bernstein coefficients greater than .020 and .062 on [1.4,2.23] and [2.23,4.10] respectively. Taylor's cubic lower bound for exp(−x) holds for either sign of x.

Let
    v=r−u,    Y=r(2r−.870),   Z_β=(t−3)(t−3−β r),
where use β=.870 below √3 and β=.848 above it; this is the larger of the two Z values. By substituting the formulas of R53 into the right side minus the left of (71.2), and multiplying by t, it suffices to check
    t{G[.018+(t−5−.870u) f(t)−2G f′(t)]+.080(u−2.15)²}
                    −u v+(j/B²) v[(r+u)Y−u Z_β]≥0.          (71.3)
Indeed the term (t−3)D in a₀ is at most Z_β, and 2r−μ≥2r−.870. For r≤3.2 the last bracket is nonnegative, since 2Y−Z_β has degree-four Bernstein coefficients >2.6 for either β on [1.4,3.2]. Thus only the lower bound for j/B² is needed there. For r≥3.2, check both ends of the interval of possible j/B², since (71.3) is affine in this variable.

**Exact arithmetic check.** Put y=(r−u)/(r−1.4)∈[0,1] with the singleton at r=1.4 taken by continuity. Substitute u=r−(r−1.4)y and G=t−u². For index i replace j/B² by J_i/B_i² and clear B_i² in (71.3), forming a polynomial of bidegree at most (12,4) in r,y. Apply the coefficient formula in T70 separately to each variable. Each row below gives lower bounds on all coefficients, grouped by the y index from zero through the indicated degree, using r degree 12. Degrees 6 are ordinary degree elevations of the quartic. A zero in the first column of bounds denotes nonnegativity: in the corresponding rows the y=0 polynomial is exactly .080 t B₀²(r−2.15)² on an interval ending or beginning at 2.15, so it has nonnegative coefficients.

    i  β       r interval    y interval   y degree   lower bounds by y index
    0 .870    1.40–1.74       0–1          4        .39 .15 .11 .08 .05
    0 .848    1.73–2.15       0–1          4        0 .016 .12 .25 .56
    0 .848    2.15–3.20       0–1          6        0 .078 .61 .042 1.72 4.88 7.15
    0 .848    3.20–4.10       0–1          6        18.7 17.2 10 4.33 5.92 19 46
    1 .848    3.20–3.70       0–1          4        18.6 17.7 5.19 17.4 67.4
    2 .848    3.70–4.10       0–.5         4        66.9 65.1 3.87 65.2 149
    2 .848    3.70–4.10       .5–1         4        149 191 263 382 556

For convenience the unscaled expression for these substitutions can be checked in powers of v. Put L=.018+(t−5−.870r)f(t), D_i=t B_i². The polynomial equals
    D_i [.080(r−2.15)²
            +v(2rL−.160(r−2.15))
            +v²(.080+1.74r f−L−8t f′)
            +v³(8r f′−.870 f)−2v⁴ f′]
       +v r[J_i(2Y−Z_β)−B_i²]+v²[B_i²+J_i(Z_β−Y)].
This proves (71.2) and hence (71.1). The overlapping r intervals in the first two rows cover the switch of β at √3; each bound is used only on its prescribed side. All constants pertain to the ordinary rank-four core, not the full fixed-dimension profile.


Independent audit: Rank, Stability and root reproduced the exact polynomial signs, chord endpoints and support/drift interface. For (r=4.10) apply the T70 Taylor enclosure to (-r^2/4) and square; this covers the exponent (-8.405) without enlarging the given interval.
