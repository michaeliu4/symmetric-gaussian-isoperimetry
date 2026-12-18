# S071. Short support at m≥.665, including the rank-five trace correction

For a compact smooth centrally symmetric convex stationary disk contact P=j₂(m) with m≥.665 and 0<b≤b₂(m), the symmetric support in every direction exceeds

* 1.55 if b≤.77 in every rank;
* 1.45 if b≤.79 in every rank;
* 1.45 if b≤.817 in rank five under ordinary even volume stability.

No coordinate reflections are needed. These bounds concern the short support only. Throughout p=P/m≤.74503, since √(−2 log(.335))<1.478936. Use the S63 notation X=x·e, z=ν·e, Y=X², M(Y)=F₁(X)/(Xg(X)) for a unit axis e. A common majorant on [0,1.55²] is M₀=1+Y/3+Y²/15+Y³/105+Y⁴/945+Y⁵/8400, bounding the positive tail by a geometric progression of ratio 1.55²/13.

For the first two assertions take a(X)=X P₀(Y), Q₀=P₀+2Y P₀′, D₀=P₀−(Q₀−1)/Y as in S66. The respective ascending coefficient lists for P₀ are
    (1,.12073,.04819,−.00836),       (1,.11394,.05350,−.01403).
In each case up to the stated squared radius P₀,Q₀≥1, D₀>.54 by degree-three Bernstein coefficients. The degree-ten coefficients of 4Q₀D₀−(b₊P₀+.74503 M₀)² on the two equal halves of the interval from zero to the squared radius exceed .014,.032 for b₊=.77 and .0085,.021 for b₊=.79. By S63 these prove the respective bounds.

**An upper directional trace gate.** Now assume .79≤b≤.817 in rank five with the stated stability. Write U=Eu, q=tr A², R=R₅(b) solving R−4/R=b. Apply the R47/R49 directional lower bound to an orthonormal basis of the four directions orthogonal to e and sum:
    E[Xz]≤U−b(6−2E z²)/(3−Eq)≤U−V(U)(6−2E z²),    V(U)=b/[3−(U−b)²/4] .
Here 4q≥(u−b)² and the denominator is positive as before. On b≤U≤R<2.45, V′(U)=b(U−b)/(2[3−(U−b)²/4]²)<.13<1/6. Hence the right side increases to its value at R. Since R>2.43, V(R)=b/(2+b/R)≥K=b/(2+b/2.43), and
                     E[Xz+K(6−2z²)−R]≤0.                      (68.1)

Add c=.63823 times (68.1) to the mean-zero identity of S63, this time with P₀ having coefficient list (.74268,.12717,.01510,.01737,−.006797). We get a nonpositive mean for
    A z²−X B z+C,  A=Q₀−2cK,  B=bP₀+pM−c,  C=1+YP₀−Q₀+c(6K−R).
Replace K by a lower and R by an upper affine interpolation on each of the two consecutive pressure intervals of this table. Use also the upper interpolation for p.

| b | K lower | R upper | p upper |
|---:|---:|---:|---:|
|.79|.339769|2.433634|.74503|
|.80278|.344487|2.441271|.74503|
|.817|.349711|2.449792|.733821|

This follows from concavity of K and convexity of R and, on the second interval, p≤p₀(b) and convexity of p₀ from S63. The substitution for K,R only decreases the full expression since |z|≤1. For B use the upper interpolation of p and M₀, and take the worse sign −|Xz| B: the resulting B dominates the absolute value of the true coefficient even if the latter is negative, since P₀≥.74268 and the replacement p is ≥.733821. The result is affine on each pressure interval.

It remains to check the endpoint quadratics up to Y=1.45². At each row, P₀≥.74268 and A>.29 by degree-four Bernstein coefficients. Using the replacements just given, the degree-eleven coefficients of 4AC−YB² on the two equal halves of [0,1.45²] exceed respectively
    (.0038,.011),     (.019,.015),     (.037,.065).
Thus the augmented expression is strictly positive everywhere if the support radius in direction e is ≤1.45, contradicting (68.1) and completing the proof. All decimal certificate inputs are rational with the same coefficient formula as S66.
Independently checked the two support polynomials and the three augmented endpoint trace quadratics (smallest discriminants exceed .01453779, .00855017, and .00388813 in the respective smallest groups). The directional pressure-support correction uses ordinary stability in rank five. These are support conclusions, not a rank-five contact exclusion on their own.

