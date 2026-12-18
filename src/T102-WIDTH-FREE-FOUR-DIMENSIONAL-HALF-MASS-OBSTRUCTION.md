# T102. A width-free four-dimensional half-mass obstruction

Uses [T101](T101-ALTERNATE-FOUR-DIMENSIONAL-HALF-MASS-ROUTE.md) and [R115](R115-PROJECTIVE-THREE-SPHERE-GAUSSIAN-COMPARATOR.md). Reflections independently cold-checked the two-turn radial comparison, the BV tilt and all elementary endpoint bounds. Scope is the stated boundary-radius-moment subclass only; it is not a new proof dependency of S099 or S100.

## T102. Width-free four-dimensional obstruction from the unused radial derivative

**Statement.** Suppose K⊂R⁴ is centrally symmetric, has Gaussian mass 1/2 and finite Gaussian perimeter P, and
    ∫ |position|² dPγ ≤ 3P.                                                     (102.1)
Then P>.5755. In particular this rules out a wrong-sign stationary winner by first variation alone. No regularity, Allen–Cahn width, or L¹ component theory is needed in this obstruction. The only non-elementary geometric input in addition to standard Euclidean/BV slicing and ordinary planar Gaussian isoperimetry is J≥.95I on RP³, proved separately in R115 using Ritoré–Ros. 

**Geometry of the correction.** In the notation of T101, put
    A=r²ρ₄/3,   B=.588,   D=F₄−G,   Z=[2.6D−.35(1−F₄)]₊.
We claim the strengthened radial comparison
    A² ≥ B² I(G)² + Z²   throughout r>0.                                       (102.2)
It retains a one-dimensional normal component missing in T101. Assuming this, (102.1), (101.3), the BV change of variables from T101, and the triangle inequality in the two components give
    P² ≥ B² I(∫v dG)² + (∫ Z |Dv|)².                                            (102.3)
Explicitly, write the two measures in (101.3) as densities against dr+|Dv|. At each point their norm dominates the Euclidean norm of (the B-scaled planar graph integrand, Z times the derivative variation density). Integrating the latter vector gives (102.3), by ordinary Gaussian isoperimetry. No relation between the signs of the radial derivative at different radii is presumed.

Here is the exact compensation of the tilted mass. Take v or 1−v so ∫v dF₄−∫v dG=y≥0; either choice has original mean 1/2. Since h=(r/R)1_{r>a} is nondecreasing, the tail ratio (1−G)/(1−F₄), the conditional mean of h on [r,∞), increases from 1 to infinity. Thus 2.6D−.35(1−F₄) crosses zero once, at r₀. The function M=2.6D−Z equals 2.6D before that crossing and .35(1−F₄) thereafter. It satisfies M′+.35ρ₄≥0 everywhere a.e.: before r₀ the tail mean is ≤2.95/2.6 and h is at most that mean; afterwards the sum vanishes. Since M(0)=M(∞)=0, v≤1, and ∫v dF₄=1/2, this gives
    2.6 y=∫v M′ dr−∫ Z Dv ≤ .175+∫ Z |Dv|.
Integration by parts is valid by truncation, since Z vanishes initially and tends to zero at infinity and (102.2) controls the derivative integral. Finally I(.5+y)²≥1−2π y² for all 0≤y≤1/2: if z=Φ⁻¹(.5+y), then √(2π)y≥z exp(−z²/2), and differentiation gives the inequality. Consequently
    P² ≥ B²(1−2πy²)+(2.6 y−.175)₊²
       ≥ B² [1−2π·.175²/(2.6²−2πB²)] > .5755²
by completing a square. In the range 2.6 y≤.175 the first expression decreases to its endpoint, which is covered by the same bound.

**Elementary radial proof of (102.2).** We give all estimates to reduce the proof to a small number of pointwise evaluations rather than numerical optimization. Use κ=√(π/8), C=1−F₅(.75), R=3κC, so dA/dG=(R/3)(5−r²), dF₄/dG=R/r on r>.75.

For r≤1.29, Z vanishes by the tail-ratio monotonicity and 2.95F₄(1.29)−2.6G(1.29)−.35<−.004. This case follows from (101.4) (and G=0 initially).

For 1.29≤r≤2.10 write X=G−.095, so 0<X<.41. We have
    A−B I(G)≥.28 X,       A+B I(G)≥.5+2X,
    Z≤min(1.66 X, .04+.84 X).                                                (102.4)
Indeed the derivative in G of A−B I(G)−.28 X has the sign of
    D₁=G−Φ((r²−5+.84/R)/(4B/C)).
Exactly as for D in T101 B, its comparison-density log derivative times r is quadratic in r², and D₁ has at most two zeros, starting negative and ending negative near infinity. We have
    D₁(1.412)<−.00008,     D₁(1.414)>.00016,      D₁(2.10)>.026.
Thus the only possible minimum on our interval is in [1.412,1.414]. There A>.34520, X<.04690, G<.14190<Φ(−1.0718), hence I(G)<.5631; these give strict positivity. The second inequality in (102.4) follows by concavity in G of both A and I and the endpoint checks
    at 1.29: A>.259, .0972<G<.0973, I(G)>exp(−1.30²/2);
    at 2.10: A>.750, .5028<G<.5029, I(G)>exp(−.01²/2).
For the third inequality, 2.95F₄−2.6G−.35 is concave in G with derivative 2.95R/r−2.6. It starts negative at 1.29 and this derivative is <1.66 there; the upper tangent at r=1.60 has slope <.831 and intercept in X below .039 (G∈(.22454,.22455), F₄∈(.36607,.36608)). This proves (102.4). Squaring the first bound for Z for X≤.04, and the second for .04≤X≤.41, gives Z²≤.28 X(.5+2X): for the latter bound check the convex quadratic .0016−.0728 X+.1456 X² at its endpoints.

For r≥2.10 we have A≥.70 I(G). Indeed A−.70 I(G) is positive at 2.10; its G-derivative there is positive since G>.5 and r²<5. The same two-zero argument with k=4·.70/C shows the only subsequent interior turning point is a maximum, and the limiting value is zero. Also .5A≥Z: subtract 2.95F₄−2.6G−.35, obtaining a function positive at 2.10 and tending to zero, with G-derivative
    (R/6)(5−r²)+2.6−2.95R/r.
This derivative decreases since r³≥2.10³>3·2.95. Concavity thus proves the assertion. Now (.588/.70)²+.5²<1, completing (102.2). The decimal enclosures here use precisely the elementary integrated exponential bounds specified in T101 C.

**Profile consequence.** Any half-mass winner in prescribed dimension four costs at most j₄(.5)<.57405 and has finite area second moment by the usual S4 cutoffs. Orient it by H−u=b≥0. Then (101.1) and T102 force b>0 and Eu<0. After complementation the negative multiplier and positive mean support give convexity by S6 and hence the hazard initialization of T99 by S10. If I₄(τ₃₄)=j₄(τ₃₄) is supplied by the upper-arc result, T99 gives equality everywhere on [.5,τ₃₄]. At half, comparison to the right yields b≤b₄(.5) for the convex phase, and the strictly increasing A₄ hazard forces equality and the centered sphere by S10. At interior masses below the knot use S4 with the smooth profile lower support, then the same exterior rigidity. These last uses of the previously derived comparison and regularity results are distinct from (102.1)–(102.4).
