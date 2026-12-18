# T70. Rank-four pressure loss at μ≥.870, conditional on Rank R56

Use Rank R53 and R56 notation, in particular G=r²−u², U=Eu, outward H=u−μ, W=P+μ(γ(K)−1/2), and B_k the rank-k maximum corrected pressure. Assume .870≤μ≤.884; for higher pressures use R53. We prove

    B₄(μ)−W < .004198 < B₄(μ)−B₂(μ).

Only the following R56 inputs are needed:
    
    1.52≤u≤r≤3.55,   2.166≤U≤2.23,   E G+Var u<.193,   P<.50,
    r²≤3.55²−2log[(3.55−μ)/(u−μ)].

The key improvement over a uniform kernel bound is to retain the loss from u/(r+u), and allow a radial moment correction. In fact
    
    E G(r²−5−μu)=−2E u A(X,X)≤0,        X=x−uν,
    
by integrating div_γ(G X), since div_γ X=3−r²+μu and XG=2G−2u A(X,X). We show for the R53 kernel K₀ that
    
    G[K₀−δ(r²−5−μu)] ≤ c[G+(u−U)²],     δ=.008,   c=.0435.  (70.1)
    
Then (B₄−W)/P=E G K₀ by R53, and .50·.193·.0435=.00419775. The disk gap is increasing on this interval by differentiating with respect to μ: equivalently compare the two exterior masses at their maximum-corrected radii. Indeed 1−F₄(R₄(.870))<.295 and 1−F₂(R₂(.884))>.307. The gap at .870 is greater than .00424. These scalar roundings use R_k(μ)=(μ+√(μ²+4(k−1)))/2,
    
    B₄−B₂=[R₄³/2−μ(1+R₄²/2)]e^(−R₄²/2)−(R₂−μ)e^(−R₂²/2).
    
As for the few exponential roundings below, one may enclose roots by squaring with mesh 10⁻¹¹ and use the Taylor polynomial of degree 48 with error at most e⁷·7⁴⁹/49! on [−7,7].

**Density ratio.** Put R=R₄(μ)∈(2.22,2.23), B=r+3/R, D=(r−R)B=r²−3−μr. Use the R53 notation
    
    j = [ρ₄(R)−ρ₄(r)+μ(F₄(R)−F₄(r))]/[(r−R)²ρ₄(r)]
      = ∫₀¹ (1−z)(s+3/R)s² exp[(r²−s²)/2] dz/r³,    s=(1−z)r+zR.
    
The value at R is by continuity. We need
    
    j≥.78+.30(2−r)²  on [1.52,2.23];   j≥.78 on [2.23,3.2];
    j≤2.74r−7.245 on [3.2,3.55];       j≥1.90 on [3.38,3.55]. (70.2)

For the first bound use Jensen for the exponential under density 2(1−z), with mean s=(2r+R)/3 and variance (R−r)²/18. The second derivative of log[(s+3/R)s²]−s²/2 is at least −2 since s≥1.52 and 3/R≥1.345. At s=(2r+R)/3 this logarithm minus s²/2 decreases in R, by (1/3−3/R²)/(s+3/R)+(2/s−s)/3<0. Consequently, with J=(2r+2.23)/3 and x=(J²−r²)/2+.056(2.23−r)²,
    
    j ≥ (J+1.345)J² exp(−x)/(2r³)
      ≥ (J+1.345)J² (1−x+x²/2−x³/6)/(2r³).

Here for r>R the term .056(2.23−r)² need not bound (R−r)²/18; in that tiny interval instead use monotonicity in r from R onward (next paragraph), yielding j≥(1+3/R²)/2>.801, sufficient since .78+.30·.23²<.797. The low polynomial check is recorded below.

For fixed R the integrand is log-convex in r (s/r is a positive constant plus a nonnegative multiple of 1/r; alternatively differentiate the logarithm of (1+3/(R s))ρ₄(s)/ρ₄(r)). At r=R its integrated derivative is positive, since the log derivative of the density ratio is μz and that of the other factor is −3(1−z)/(R(R²+3)), and μ>6/(R(R²+3)). Thus j increases for r≥R. Also j decreases in R when r≥2.23 because s≥2.22 and the integrand pointwise decreases. At μ=.870 the values at 3.2 and 3.55 are below 1.523 and 2.479 respectively, giving the stated upper secant. At μ=.884 the value at 3.38 is greater than 1.902. This proves (70.2).

**Reduction to scalar quadratics.** Write N_μ=2r(2r−μ)−(r²−3)D and
    a₀=[1+(r²−3)jD/B²]/r²,     
    k=1/(2r²)−jN_μ/(2r²B²)−δ(r²−5−μr).
Then k is the corrected kernel at u=r. Since K₀=a₀u/(r+u)−j(2r−μ)/(r B²), (70.1) is equivalent, with v=r−u, to
    c[(u−U)²+G]−k G+v²[a₀/2+δμ(r+u)] ≥0.                     (70.3)
We have a₀>0. Indeed a negative correction in its numerator occurs only at √3≤r≤R, where j≤1 by the decreasing density and (1+3/(R√3))/2<1. Also (r²−3)|D|≤(μ r)²/4 and B≥r+1.345, giving a₀/2≥.44/r² there. This last bound also holds everywhere below √3.

For use in upper bounds for k define
    
    N₁=N_.884,     N₂=N_.870−.001,
    B₊=r+1.351,    B₋=r+1.345,     J₋=.78+.30(2−r)²,   J₊=2.74r−7.245,
    D₀(B')=2r²(B')²,
    H₀(B',N,J')=(B')²−J'N−δ D₀(B')(r²−5−.884r).
    
Then N_μ≥N₁ on [1.52,2.23], N_μ≥N₂ on [2.23,3.55], by the slope r(r²−5) in μ. Where the chosen N is positive, k≤H₀(B₊,N,J')/D₀(B₊) using a lower bound J' from (70.2). Where N is negative, use B₋ and the upper J₊ instead. Thus on [1.90,3.38] we have k≤c by the scalar signs below (for r≥3.2 and N₂≥0 just drop the N term, giving k≤.030). This proves (70.3) on the middle interval.

On [1.52,1.90] choose
    D*=D₀(B₊),   H*=H₀(B₊,N₁,J₋),   A=.88B₊²+H*+.021D*,
    C=c D*(r−2.166)²,      e=r−1.52.
On [3.38,3.55] choose
    D*=1,   H*=.080−.22(3.55−r),   A=.234+H*,
    C=c(r−2.23)²,    e=8.52(3.55−r)−13(3.55−r)².
In the high interval the checks below give k≤H* and a₀/2≥.20 using j≥1.9 and (r−R)/B≥(r−2.23)/B₊. Hence, in either interval, multiplying (70.3) by D*, its left side is bounded below by
    A v²+2 L v+C,           L=2.166c D*−r H* .
This uses (u−U)²+G=(r−U)²+2Uv. For r≤1.64 or r≥3.495 we have v≤e: in the high case use the rolling bound, writing y=3.55−r≤.055,
    v≤2.68(1−exp(−3.55 y))−y≤8.52y−13y²
by the cubic exponential truncation. The quadratic is decreasing up to e and positive at e on these end intervals. Elsewhere its discriminant is negative. This completes the proof subject to the following rational signs.

**Short arithmetic verification.** Each row lists a polynomial, closed interval, degree used and a strict lower bound for every Bernstein coefficient. The table can be checked by the single identity for the coefficients of p(r)=Σp_j r^j on [l,h] in degree n:
    c_i=Σ_{k=0}^i [binom(i,k)/binom(n,k)] (h−l)^k Σ_{j≥k} binom(j,k) p_j l^{j−k}.
Signs follow immediately from nonnegativity of the Bernstein basis and its sum one.

    polynomial                                   interval       degree   lower
    (J+1.345)J²(1−x+x²/2−x³/6)/2−r³J₋           1.52–2.23         9       .044
    N₁                                           1.52–2.23         4      5
    N₂                                           2.23–3.20         4      3
    cD₀(B₊)−H₀(B₊,N₁,.78)                        1.90–2.23         6       .028
    cD₀(B₊)−H₀(B₊,N₂,.78)                        2.23–3.20         6      3
    cD₀(B₋)−H₀(B₋,N₂,J₊)                        3.20–3.38         6      1
    −N₂                                          3.38–3.55         4      6
    H*D₀(B₋)−H₀(B₋,N₂,J₊)                       3.38–3.55         6       .45
    B₊+1.9(r²−3)(r−2.23)−.4r²B₊                 3.38–3.55         3      1.5

    A                                            1.52–1.90         6     13
    AC−L²                                        1.64–1.90        14       .45
    −L−eA                                        1.52–1.64         7      1
    Ae²+2Le+C                                    1.52–1.64         8       .12
    A                                            3.38–3.55         1       .27
    AC−L²                                        3.38–3.495        4       .00054
    −L−eA                                        3.495–3.55        3       .013
    Ae²+2Le+C                                    3.495–3.503       5       .00099
    Ae²+2Le+C                                    3.503–3.55        5       .00108

This is a conditional scalar improvement over Rank R53, not an independent proof of the rank-four support bounds or the full profile.


Independent audit: Rank checked all eighteen Bernstein rows, the radial drift sign, log-convex density ratio and pressure gap. The coordinating audit independently checked the reduction to scalar quadratics, choice of endpoint radius intervals, normal support-flow bound and applicability of Rank R56.
