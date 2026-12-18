# S53. A projective- and width-independent terminal slab interval, with a pressure improvement

**Dependencies and normalization.** Let I∞ be the infimum of centrally symmetric Gaussian probability perimeters over all finite ambient dimensions, j_i the rank-i ball branch. This is a conditional combination of internal G25/G29 (off-half attainment and convex reduction), R27 (compact rank cap), S10 (convex exterior) and the external planar theorem of Milman, [arXiv:2611.12456](https://arxiv.org/abs/2611.12456). The first version needs no projective isoperimetry, no AC or width argument, no Barchiesi–Julin strip theorem, and no R55–R58. A sharpened version adds **only** the stationary three-dimensional pressure estimates R55, R58 and their geometric/scalar inputs. R55–58 of Reflections and R45–49 of Rank have local labels distinct from each other.

**Claim.** Define
    r_k(b)−(k−1)/r_k(b)=b,   A_k(b)=ρ_k(r_k(b))/(1−F_k(r_k(b))),
where F_k,ρ_k are χ_k CDF and density, b>0. Let x_c be the unique solution
    A_1(x_c)=A_3(c),    m_c=F_1(x_c).
Then for every m≥m_c, m<1, in every finite ambient dimension, the unique minimizers modulo rotations, complementation at reflected masses, and null sets are the symmetric slabs. Here one may take
* c=1, giving m_c≈.752573, with the first dependencies only;
* c=.95 if also using R55; m_c≈.734236;
* c=.932 if also using R55 and R58; m_c≈.727439.
The result for m≤1−m_c follows by complementation. These numerical indications merely locate the exact implicit endpoints, and e.g. m≥.7275 is a safe explicit bound in the last version. The estimates improve as the rank-three pressure exclusion improves, up to the rank-four ceiling discussed below.

**Geometric inputs and scope.** G25 supplies finite convex attainment at dense lower contacts above half by a two-line lift. Uniform local rank bounds by strict concavity and R27 give attainment at every off-half mass by finite-dimensional compactness as in G29. Every such finite winner after padding by an independent line y remains optimal for the dimension-free value. Its multiplier is λ=−b<0 by strong concavity and symmetry. With normalized surface integral E and u=x·ν, the mean-zero even product test u(y²−1) gives
    0≤Q(u)+2Eu²=b U,    U=E u.
Approximate the polynomial by even cutoffs correcting its mean with an even compact bump and use S6 for the other factor. If U=0, polarization with g(y²−1), g any compact even boundary speed of nonzero mean, gives 0=b Eg, impossible. Thus S6 yields a convex representative with compact smooth core. This use of a free line applies to I∞ winners, not to general I_n competitors. At effective dimension k≥2, R27 and S10 give, respectively,
    b≤2/√(k+1),         P/(1−m)≤A_k(b).                           (53.1)
The latter is an upper bound on hazard. A_k is strictly increasing by S10. For rank three and .932≤b≤1 the improving input is R55 or R58:
    P+b(m−1/2)>B₂(b)=max_v[j₂(v)+b(v−1/2)]
where m is the mass of the convex body, not its exterior. Since P=I∞(m)≤j₂(m), this is impossible. Thus b<c in rank three in either improved version. At c=1 the R27 equality implies a sphere at r=2; hence (53.1)'s hazard bound is also strict in rank three at the cap unless the winner is that sphere.

**A dimension monotonicity at the stability edge.** The function k↦A_k(2/√(k+1)) is strictly decreasing, even for real k≥2. Set r=√(k+1). Its reciprocal equals the integral over t>0 of
    K_r(t)=(1+t/r)^{r²−2} exp(−rt−t²/2).
Writing z=t/r, direct differentiation gives
    ∂_r log K_r = r[2(1+z)log(1+z)−2z−z²]/(1+z)+2z/[r(1+z)]
                ≥ t/[r(r+t)] (2−t²/3).
The numerator in brackets is ≥−z³/3 by differentiating twice and using 2/(1+z)−2≥−2z. Differentiation under the integral is permitted by the Gaussian tail on compact r-ranges. Under the probability density t exp(−t²/2) on t>0 one has E t²=2, while the positive factor K_r(t) exp(t²/2)/(r+t) is decreasing. The integral of ∂_r K_r is thus strictly positive by the monotone covariance inequality. In particular for every k≥4 the right side of (53.1) is at most
    A₄(2/√5)=5√5/7 < A₃(.932).
More generally replace A₃(c) by max(A₃(c),5√5/7) if c is lowered further.

**Why this implies the interval, not just an upper hazard estimate.** For m≥m_c the only possible ranks below three are slabs or disks by planar classification and convexity. The disk has j₂(m)>j₁(m) here (see below). Define H(m)=I∞(m)/(1−m), a continuous function. On the set where I∞(m)<j₁(m), all minimizers must have rank ≥3, so H(m)≤A₃(c). But H(m)→∞ as m→1 by ordinary Gaussian isoperimetry. A nonempty deficit set on [m_c,1) would therefore have a supremum m*>m_c where H(m*)=j₁(m*)/(1−m*)=A₁(F₁^{-1}(m*))>A₃(c), contradicting continuity along the deficit sequence. The strict inequality m*>m_c follows by openness. Hence I∞=j₁ there. Every finite-dimensional minimizer then attains I∞. No higher rank can tie above m_c, nor at m_c by the strict rank-three bound just noted; at c=1 the possible critical sphere has mass F₃(2)<.74<m_1. Thus all minimizers are slabs. S51 and compactness yield a positive (possibly n-dependent) quadratic stability constant on compact subintervals of this region.

**Scalar details.** A₁(x)=f(x)/(1−F₁(x)), f(x)=√(2/π)e^{−x²/2}, is strictly increasing for x≥0 by the strict upper tangent bound; it tends to infinity. For all c in the display x_c>1.08 by the bounds below. At m=F₁(1.08), A₁(1.08)<1.590 and 1−m<.281, so A₁(1.08)<√(−2log(1−m))=j₂(m)/(1−m) (indeed exp(1.590²/2)<3.55<1/.281). By rank single crossing j₁<j₂ thereafter. Alternatively the difference −2 log(1−F₁(x))−A₁(x)² has strictly positive derivative: A₁′=A₁(A₁−x)<1 by positivity of the conditional Gaussian variance above x. For the explicit .932 version one has
    1.9550117<r₃(.932)<1.9550118,   1.60350<A₃(.932)<1.60352,
    1.60360<A₁(1.0973)<1.60361,      .72748<F₁(1.0973)<.72750.
Use 1−F₃(r)=1−F₁(r)+r f(r), ρ₃(r)=r² f(r). All displayed bounds follow, for example, by integrating the exponential Taylor polynomials through degrees 20 and 21 in x²/2 on [0,2], with alternating remainder sign, and .7978845607<√(2/π)<.7978845609. For c=1 use 1.6519<A₃(1)<1.6521, A₁(1.15)<1.647 and F₁(1.15)>.749. At .95 use 1.6162<A₃(.95)<1.6164. The endpoint formulas, not approximate decimals, are used in the proof.


## S54. Pressure improvement at .913 and an open margin in the slab interval

Assume now Reflections R60 with the earlier R55/R58 and their stationary inputs: in compact rank three, every stable convex core with .913≤b≤1 has corrected pressure cost above B₂(b). As in S53 this excludes such a core among I∞ minimizers. The geometric cutoff in (53.1) is now
    h*=max(A₃(.913),A₄(2/√5))=5√5/7.
Indeed 1.9425660<r₃(.913)<1.9425661 and 1.59010<A₃(.913)<1.59012. Define x*>0 by A₁(x*)=h* and m*=F₁(x*). Then m*≈.724021104. The safe bound m≥.7241 follows from 1.59727<A₁(1.0895)<1.59728, .72406<F₁(1.0895)<.72407, with the Taylor conventions of S53. Here x*>1.08 and m*>.719. At the endpoint a rank-four equality in the cap forces, by R27, the sphere of radius √5, which has mass
    F₄(√5)=1−(7/2)exp(−5/2)<.713.
Thus this equality is impossible, and the proof of S53 gives unique slabs for m≥m* simultaneously in all finite dimensions.

**An actual open margin, uniform over the free dimension.** This argument applies also to each earlier version of the cutoff. There exists an ε>0 independent of dimension such that every I∞ minimizer for m>m*−ε is a slab. In fact, choose a compact interval around m* in (1/2,1). G29 supplies attainment throughout and a single bound N on every essential dimension: strict concavity gives a positive lower bound for b there, and R27 gives n+1≤4/b² for n≥2. If non-slab I∞ minimizers occur at m_j→m*, remove their free factors and pad instead to one common dimension N≥2, as allowed by the definition of I∞. BV compactness, Gaussian tightness, and continuity of I∞ give a subsequential limit which attains I∞(m*), hence is a slab. The corresponding slabs of mass m_j converge in measure to that slab. By S51 (or G50), the deficit relative to the slab is nonnegative and strictly positive unless the set agrees with a rotated slab. But I∞≤j₁, a contradiction. Consequently the same interval works for every I_n: its value is sandwiched between I∞ and j₁, and every minimizer attains I∞. This proof uses a common finite dimension for the unknown winners, not a compactness assertion for arbitrary competitors as ambient dimension tends to infinity. The ε is not quantified. It does not extend the result to the entire putative slab branch.


Independent proof audit: the moving polar-lift and finite-attainment interfaces were checked, as were the padded sign, compact-rank cap, monotone hazard kernel, final-deficit argument, lower rank exclusions and the rank-four strict endpoint. The analytic inputs remain stated explicitly. Neither the planar switch nor the general symmetric Gaussian profile follows from these terminal intervals.
