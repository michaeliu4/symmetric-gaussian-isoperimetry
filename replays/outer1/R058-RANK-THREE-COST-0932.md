# R58. Extending the stationary comparison to μ=.932

**Scope and inputs.** For a compact convex stationary factor of rank three and .932≤μ≤.95 in Rank R49, assume the estimates from that lemma:
    1.28≤u≤r≤3.36,      P<.508,       E(u−R)²<.095.
In this argument u is again the **convex-body** support, R=R₃(μ) as in R55, so 1.955≤R≤1.967. With the same J,D,K₀ as in R55, I claim
    G K₀ ≤ .059(R−u)² + h(t)(t−2−μu)−2h′(t)G,       h(t)=.00245(t−R²)_+².        (58.1)
In particular the cost loss B₃−W is <.508·.095·.059<.00285, smaller than B₃−B₂ throughout this pressure strip. Indeed m₂(.95)>.2860 and m₃(.932)<.2814 give monotone increase of the difference, and B₃(.932)−B₂(.932)>.00288. As in R55, the scalar CDF enclosures follow from the Rank R43 series (χ₃ argument squared over two ≤6, through term 48).

### One-variable kernel estimates

Write x=|r−R|. Below R use exactly R55's lower j₋ for j=J/x²: its proof still works with 2/R³≤.268. The coefficient K₀ is still decreasing in j there by the same derivative calculation with 1.35 replaced by 1.28. Above R use
    jₐ=1/2+1/R²+.146x+.35x²+.05x³+.10x⁴ ≤ j ≤ 2.70.
For the upper bound use the monotonicity in R55 with .932 and .268 replacing .95 and .264 (still .932>2·.268). Then J(3.36,.932)<5.232 and 5.232/(3.36−1.967)²<2.70. For the lower bound use the same residual test as R55. If q_i are the coefficients of jₐ in increasing order, zero off [0,4], the residual
    (r²−2)(1+x²jₐ)−μr−r(x²jₐ)′
has first two coefficients zero and coefficient of x^i, i=2,…,8,
    1_{i=2}+(R²−i−2)q_{i−2}+2R q_{i−3}+q_{i−4}−(i+1)R q_{i−1}.
They exceed .002, .03, .06, .17, .12, .44, .09 respectively by using 1.955≤R≤1.967 (for i=2 use 1+(R²−4)q₀−.438R≥1+(1.955²−4)·.762−.438·1.967). Thus the lower bound follows from the linear ODE.

### Quadratic calibration

Use A,B,C of R55 §4 with c=.059, ℓ=0, d=.00245 above R and d=0 below. Again the desired difference is Ay²−2By+xC, where y=r−u. Put
    a=F A,     b=F B,     c₁=F C,       F=2r²(r+2/R)²(R/2)⁴>0,
    Y=R−x−1.28,       P₀=(x a c₁−b²)/x².
Here F is a polynomial clearing factor, unrelated to a CDF. Use P₀ only on the j₋ and jₐ branches, where divisibility is exact. Since (58.1) is affine in j, these suffice together with the upper endpoint 2.70.

* On j₋ and x≤.51, or on jₐ throughout, P₀>0 proves the claim (as c₁>0 when x>0). At x=0 use continuity.
* On j₋ and x≥.51, one has b≥aY and aY²−2bY+x c₁≥0. Thus the quadratic is nonnegative for 0≤y≤Y by monotonicity if a≥0 and by concavity otherwise.
* On j=2.70 use .826 x a≥b and c₁≥.826 b. The R55 §4 argument applies, including when a<0.

For completeness the elementary polynomial signs just invoked can be checked by the following coefficient identity. For the indicated polynomial P(x,R) of x-degree m on [L,H], substitute x=(L+H w)/(1+w) and R=1.961+.006v, multiply by (1+w)^m and divide the coefficient of w^i by binom(m,i). If the resulting polynomial is ∑ d_j v^j, bound it below by d₀−∑_{j>0}|d_j|. The entries are strict lower bounds in increasing order of i; each row is just rational multiplication. Explicitly, before the R substitution the coefficient after division is
    ∑_{j=0}^i binom(i,j)/binom(m,j) · (H−L)^j (∂ₓ^j P)(L,R)/j!.

    j₋, [0,.51], P₀:
    42, 36, 31, 26, 22, 18, 14, 11, 8, 6, 4, 2, .63
    j₋, [.51,.687], b−aY:
    .15, .48, .81, 1.14, 1.46, 1.78, 2.10, 2.42
    j₋, [.51,.687], aY²−2bY+x c₁:
    .028, .022, .039, .074, .13, .21, .32, .44
    jₐ, [0,1.405], P₀:
    21, 23, 23, 23, 20, 17, 13, 13, 21, 49, 115, 253, 516, 970, 1704, 2806, 4110
    2.70, [0,1.405], .826 x a−b:
    40, 46, 49, 49, 45, 37, 25, 12, .25
    2.70, [0,1.405], c₁−.826 b:
    33, 39, 43, 45, 43, 36, 23, 9, −1.04, 9

For the last row, the actual last three terms after restoring the binomial factors are bounded below by w⁷(324−9.36w+9w²)≥0. This proves (58.1), and integrating as in R55 proves the stated cost comparison. This is again a stationary three-dimensional estimate; it does not rule out lower pressures, and the application to higher-dimensional isoperimetric profiles needs R50 and its geometric inputs.



Internal check: Rank independently verified the six coefficient lists, the ODE bounds, divisibility at the double radial root and the monotone pressure cost. This extends R55 on an explicitly bounded pressure interval, not to all rank-three shapes/pressures.
