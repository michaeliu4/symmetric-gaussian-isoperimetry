
# Stability lane: radial effective rank and the two sides of a stationary core

## S59. An exact local-rank transfer, including a positive exterior remainder

Assume a compact smooth convex stationary body in Gaussian ambient rank n≥2, with the origin in its interior and outward convention H=u−b for b>0. Let m be its interior Gaussian mass, P its probability-normalized Gaussian perimeter and E normalized Gaussian surface averaging. Write A=dν, u=x·ν, X=x−uν, t=|x|², U=Eu. No symmetry or stability is assumed. Define
    p=p(u)=1+u(u−b)≥1,
    J⁺_p(t)=∫₀¹ r^{p−1} exp((1−r²)t/2)dr,      J⁻_p(t)=∫₁^∞ r^{p−1} exp((1−r²)t/2)dr,
    Λ⁺(u)=u J⁺_p(u²),                      Λ⁻(u)=u J⁻_p(u²).
Thus Λ⁺ and Λ⁻ are the interior and exterior volume-to-perimeter ratios of the formal χ_p radial sphere of radius u; in S53’s notation Λ⁻(u)=1/A_{p(u)}(b). The local effective rank p(u) may exceed the actual ambient dimension. This is not an assumption of integer rank or a global profile equality.

Define the two kernels
    F⁺(t,u)= (1/2) ∫₀¹ (1−s)^{n/2−1} e^{st/2} u J⁺_p((1−s)u²) ds,
    F⁻(t,u)=−(1/2) ∫_{−∞}⁰ (1−s)^{n/2−1} e^{st/2} u J⁻_p((1−s)u²) ds .
Then
    m/P     = E [Λ⁺(u)+(∂_u F⁺)(t,u) A(X,X)],
    (1−m)/P = E [Λ⁻(u)+(∂_u F⁻)(t,u) A(X,X)].                  (59.1)
Here ∂_u is taken with t fixed and p varying. Moreover ∂_u F⁻>0 and Λ⁻ is strictly decreasing and strictly convex on u≥b. Hence
    (1−m)/P≥ Λ⁻(U)+ (1/2) min_{range u}(Λ⁻)″ Var u
                          + E[(∂_u F⁻)(t,u) A(X,X)] .            (59.2)
Both corrections are nonnegative, and the first is strictly positive if u is nonconstant. This recovers an exterior comparison without using even stability. It does not decide the sign of the matching interior remainder.

**Proof of transfer.** Radial projection first gives m/P=E u J⁺_n(t) and (1−m)/P=E u J⁻_n(t). On the surface, div_γ X=n−1−t+b u, ∇t=2X, ∇u=AX. Therefore every smooth F on the relevant compact range obeys
    E[(t−n+1−bu)F−2(t−u²)∂_t F]=E[A(X,X)∂_u F].
Denote the fixed-u operator inside the left side by L_u. Put
    z(s)=(1−s)^{(n−p)/2} exp[s(t−u²)/2],      g(s)=(1−s)^{p/2−1} exp(su²/2).
Then L_u z=2(1−s)z′. Also
    F⁺=(u/4)∫₀¹ z(s)/(1−s) [∫_s¹ g]ds,    F⁻=−(u/4)∫_{−∞}⁰ z(s)/(1−s) [∫_{−∞}^s g]ds
by a change of variables. Integration by parts in s yields L_u F^±=u[J^±_n(t)−J^±_p(u²)]. The boundary contribution z(s)∫_s¹g is O((1−s)^{n/2}) at 1, even when p>n; at −∞ the other boundary term is exponentially small since t>0. Smooth differentiation on compact t,u ranges with positive lower bounds follows from the original kernel formulas by dominated convergence: J⁺ stays smooth at zero argument, while the exterior tail has the negative exponential in s from e^{st/2}. This proves (59.1).

**Exterior signs.** In u J⁻_p((1−s)u²) substitute r=1+y/u. The log integrand with respect to dy is
    ψ=(u²−bu)log(1+y/u)−(1−s)(u y+y²/2).
For w=y/u>0, s≤0, one has
    ∂_u ψ = u[2log(1+w)−w/(1+w)−w]−b[log(1+w)−w/(1+w)]+s y <0,
    ∂²_u ψ = 2log(1+w)−2w/(1+w)−(1−b/u)w²/(1+w)² >0.
The first inequality follows from the derivative of the first bracket being −w²/(1+w)² and positivity of the second. For the second inequality drop the b/u term; the remaining function vanishes at zero and has derivative 2w²/(1+w)³>0. Integrating proves the exterior signs, with a reversed sign for F⁻ due to its prefactor. Since A is nonnegative, (59.2) follows by Taylor and averaging.

**Scope.** A body with constant support is the origin-centered sphere. Thus the comparison is strict on any other such compact core. A free product can be removed before applying the result. In particular, if the hazard equals A_k(b) for some real k≥1, then U≥r_k(b), strictly unless the compact core is a sphere. This is a sharper local statement than merely bounding U above by the actual-rank pressure radius. It does not force the continuous k to be an integer.

Internal audit: the fixed-support radial Stein equation, both Laplace boundary terms, strict exterior kernel derivative signs, and variance correction were reviewed independently. The paired interior-exterior sign that would yield a pressure comparison is not known.
