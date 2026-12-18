# Every compact strictly positively curved two-block stable core is round

S38–39, independently read against [the preceding dual and shear calculations](S032-037-ROTATIONAL-STABILITY.md), [G7–8](G007-008-ROTATIONAL-MERIDIAN.md) and [G9](G009-REPEATED-LONG-BLOCK.md). For dimension at least three and the stated rotation symmetry, no nonround smooth compact positively curved centrally symmetric ordinary even-volume-stable stationary core remains. No extension outside these hypotheses is asserted.

## S38. Adaptive shear multiplier closes k=2

**Joint input with Geometry.** Still in the hypotheses of S37, now m=1 (k=2). This argument concerns the smooth compact strictly convex two-block class. No general symmetry reduction is used or proved. The argument uses (34.1), G7–9 and the algebra through (37.3); the sharper R27 pressure bound is unnecessary for this section.

**Kinematic barrier (Geometry).** Write dot for (h²/(A w)) times arclength differentiation, and retain S37 notation. From the displayed formulas there,
    dot t=(1+t)(t−B)/β+d t,   dot log B=t+z.
Indeed dot log u=B(1−t)/β, dot h/h=t, dot v/v=z, dot t=e j−t dot log u. Therefore
    t<√B.
For if t≥√B at an interior point then (1+t)(t−B)/(tβ)≥1; so dot log(t/√B)>0 wherever t≥√B. This precludes the terminal limit t=B=1. Set
    X=(t−B)/β,   M=1/β=(1−X)/(1−t),   W=(M+t+d)(t−B)/B.
We have 0<X<t/(1+t) and W=X+(1+t+d)(t−B)/B.

**Free derivative.** Replace the S37 multiplier Y by
    Y exp(∫ ξ A w/(2h²) dτ).
After the same shear integration and restoration of the new positive prefactor, (37.3) acquires the extra term
    ξ[d−(2+c/2)t−3P/2+W]−3ξ²/4.
Indeed the new squared multiplier enters the K derivative in (37.2), giving the extra ξW, and changes 2h²Y′/(AwY) from ct+P to ct+P+ξ. We can maximize pointwise by choosing ξ=2[d−(2+c/2)t−3P/2+W]/3. It is a bounded function: X is bounded, B has positive minimum on the fixed compact arc, and P=(Bj+z)/(1−B(t+d)/e) is bounded as well. Thus the multiplier is positive with bounded derivative vanishing at each endpoint. The integration is legal directly by limiting on interior arcs, or by smoothing the bounded ξ at the endpoints and using dominated convergence. In particular no boundary term survives in (37.2).

The resulting normalized bracket is
    F_* = F+[d−(2+c/2)t−3P/2+W]²/3.
This expression is affine in z: the quadratic in P cancels, its remaining coefficient is −W, and
    WP=X[e j+e z/B].
At z=t, use e j=(t+d)t+X and Xe t/B=t W+t(t+d)X. Direct completion of the square gives
    F_*(t)=A_c+[W+d−(7+c)t/2]²/3,
    A_c=X(1+c−X)+2cMt+(2+3c−2X)dt
                      −[19/4−c/2+7c²/4+2X]t².
At z=1 the change is exactly
    F_*(1)−F_*(t)=(1−X)[2−X+2(1−t)(t+d)−W].
Thus a positive lower bound at these two endpoints suffices.

**Endpoint z=t.** Since 1≤c<2 and c−1=d/(2+2t+d), one has
    A_c≥A₀=X(2−X)+2Mt−(6+2X)t²:
the extra negative coefficient is (c−1)(7(c+1)/4−1/2)t²≤(19/16)dt, less than the explicit positive dt term for d>0. The expression A₀ is concave in X on [0,t/(1+t)]. At X=0 it equals 2t[1−3t(1−t)]/(1−t)>0. At X=t/(1+t) it is
    t[2/(1−t²)+2−8t−t/(1+t)²]>0.
Indeed t/(1+t)²≤1/4, and
    15−32t−7t²+32t³
        =1/27+(4/3)(t−2/3)+(32t+107/3)(t−2/3)²>0
by the negative discriminant after dropping the 32t term on the right. This polynomial is 4(1−t²)[2/(1−t²)+2−8t−1/4].

**Endpoint z=1.** For t≥1/2 the change from z=t is nonnegative. In fact
    W≤1/t−t²/(1+t)+d(1−t)/t
by B≥t² and X≤t/(1+t); consequently the bracket in the change is at least
    2−1/t+t(1−t)[2−1/(1+t)]+d(1−t)(2−1/t)>0.
For t≤1/2, complete the square once more in W, using the same formulas. This gives
    F_*(1) ≥ A_c+(1−X)[5/4−X/4+2(1−t)(t+d)+d−(7+c)t/2]
            ≥ A₀+(1−X)[5/4−X/4−2t−2t²],
as (c−1)t/2≤d. This final lower bound is concave in X. At X=0 it equals 5/4−t²[8−2/(1−t)]≥1/4, since the subtracted term increases through t=1/2. At X=t/(1+t) it is
    2t/(1−t²)−8t²+(5+4t−4t²)/(4(1+t)²)≥0.
The first two terms sum to at least −2/3 by
    2+6t−26t²+24t⁴=(1−2t)(2+10t−6t²−12t³)≥0,
and the last term is at least 2/3 by 7−4t−20t²≥0. The strict inequality X<t/(1+t) therefore ensures strict positivity throughout. This contradicts (34.1), proving the claimed exclusion in the last k=2 case.

Combining G9, S37 and S38, every compact smooth strictly positively curved stable centrally symmetric stationary O(k)×O(ℓ) body in ambient dimension k+ℓ≥3 is a centered ball, subject to independent review. This is a rigidity result under a two-block symmetry hypothesis, not the unrestricted profile.


## S39. Unified two-block proof for every m≥1

The adaptive proof S38 actually suffices for every m≥1, superseding the detailed monotonicity-in-pressure part of S37. Keep the definitions through (37.3), do not require d<2 or R27. In S38 use
    dot t=(m+t)(t−B)/β+d t,      dot log B=t+z.
The same barrier t<√B follows since m≥1. Take M=m(1−X)/(1−t) and W=m X+e(t−B)/B. The free derivative and the affine cancellation hold without change. Here e j=(t+d)t+mX and Xe t/B=tW+t(t+d)X. Consequently the two identities in S38 become
    F_*(t)=A_{m,c}+[W+d−(7+c)t/2]²/3,
    A_{m,c}=mX(1+c−X)+2cMt+(2+3c−2X)dt
                       −[19/4−c/2+7c²/4+2X]t²,
    F_*(1)−F_*(t)=(1−X)[m(2−X)+2(1−t)(t+d)−W].
The same bound A_{m,c}≥A_{1,c}≥A₀>0 applies. For t≥1/2 use W≤mX+(m+t+d)(1−t)/t. The last bracket is bounded below by
    m[2/(1+t)−(1−t)/t]+(1−t)(2t−1)+d(1−t)(2−1/t)>0.
For t≤1/2, completing the square as in S38 only adds nonnegative terms A_{m,c}−A_{1,c} and (1−X)(m−1)(2−X). This proves the result uniformly, using only G7–9, S34, the weighted identity of S37, and S38–39.
