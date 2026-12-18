# Barthe transport VI — pressure and effective ranks

## T73. Exact support interpolation by a continuous rank, all dimensions

Let Σ=∂K be a smooth compact strictly star-shaped boundary of dimension d in R^{d+1}. Use Gaussian perimeter P, normalized boundary expectation E, b>0, u=x·ν, H=tr A=u−b and u≥b (as for a convex chamber). Put X=x−uν, t=r²=|x|², G=t−u², W=P+b(γ(K)−1/2). Write ρ_k,F_k for chi density and CDF also at noninteger real rank k>0, and

    B_k(b)=ρ_k(R_k)+b(F_k(R_k)−1/2),     R_k=(b+√(b²+4(k−1)))/2       (k≥1).

The following decomposition requires no stability, product factor or even symmetry. Fix any benchmark M. For each boundary point introduce the continuous effective rank k(u)=1+u(u−b). Then

    (M−W)/P = E [ (M−B_{k(u)}(b))/ρ_{k(u)}(u) + g_u(t,u) A(X,X) ].      (73.1)

Here g_u denotes partial derivative at **fixed t**, and g is specified below. In particular (73.1) puts all rank-independent transfer error on a nonnegative scalar curvature flux for convex K, with explicitly signed coefficient. It does not assert that the coefficient has one sign. Constant-support cylinders are the formal equality cases in the continuous-rank interpolation; for a round sphere X=0 and the display is exact without error.

**Proof.** Put n=d+1, p=n/2, h=k(u)/2, a=p−h. Write
    L(t)=[M−b(F_n(r)−1/2)]/[r ρ_n(r)].
Radial projection dσ=u dP/(rρ_n(r)) from Σ to normalized sphere measure gives (M−W)/P=E[u L(t)−1]. The tangential divergence is div_γ X=d−t+bu=2a−G; also Xt=2G and Xu=A(X,X). It therefore suffices to solve the fixed-support Stein equation
    2G g_t+(2a−G)g=C(u)−uL(t),       C(u)=1+(M−B_{k(u)})/ρ_{k(u)}(u).
With m(z)=M−b/2+b 1_{z≥1}, gamma integration yields
    L(t)=½∫₀^∞ m(z) z^{p−1} e^{−(z−1)t/2}dz,
    C(u)=u/2 ∫₀^∞ m(z) z^{h−1} e^{−(z−1)u²/2}dz .
Consequently an explicit solution is

    g(t,u)=−u/4 ∫₀^∞ m(z) z^{h−1} e^{−(z−1)u²/2}
                      ∫₁^z y^{a−1}e^{−(y−1)G/2}dy dz .                 (73.2)

Indeed applying 2G∂_t+2a−G to the inner integral gives twice the endpoint difference of y^a e^{−(y−1)G/2}. For a>0, C(u) is also E_{w~χ²_{2a}} u L(w+u²) by gamma averaging. The formula (73.2) extends smoothly through a=0 to a<0, where there is no probabilistic χ²_{2a}: to see this substitute z=y s, separating the two regions
    g(t,u)=(M−b/2)/4 ∫₀¹ y^{p−1}e^{−(y−1)t/2} J_y(u)dy
            −(M+b/2)/4 ∫₁^∞ y^{p−1}e^{−(y−1)t/2} I_y(u)dy ,
    J_y(u)=u∫₀¹ s^{h−1}e^{−y(s−1)u²/2}ds,    I_y(u)=u∫₁^∞ s^{h−1}e^{−y(s−1)u²/2}ds .
On compact parameter ranges u,t,h>0 the powers at zero are integrable even after log derivatives, and on y,s≥1 there is exponential decay, also after differentiation. Integrating div_γ(g X) gives (73.1).

**Equivalent moving-surface formula.** Drag each point by dx/dv=−X(x), put y=e^{2v}, and pull back the measure y^{d/2}e^{−(y−1)t/2}dE along the flow. Its logarithmic derivative is
    d−y t+(y−1)G−div_γ X=(1−y)u²−bu .
In addition du/dv=−A(X,X) and dG/dv=−2G+2u A(X,X). Thus the Gaussian radial tilt is exactly a time-dependent cylinder law, constant support precisely when the relevant directional curvature vanishes. Integration over −∞<v<∞ uses the mass weight m(e^{2v})e^v u on the moving law, giving E[uL(t)]. This is a transport representation, not a monotonicity statement for the weighted integral.

## T74. Obstruction to a coefficient-sign closure and a universal large-radius correction

First, (73.1) cannot simply discard g_u A(X,X) as nonpositive. If M>b/2 and b≤u<1, then g_u(t,u)>0 for sufficiently large t. Indeed J_0=u/h has derivative (1−u²)/(2h²)>0, so it contributes a positive term of order e^{t/2}t^{−p} by rescaling y on the interval below 1, while the upper part stays bounded. For fixed u>1 the same argument gives a negative sign at sufficiently large t.

Even a core contact can have positive transfer coefficient. Suppose M=B_{d+1}(b) and R=R_{d+1}(b), λ=2R−b. The Stein equation implies
    g_u(R²,R) = [(R λ+1)/λ²] C′(R)−C″(R)/(2λ).
In fact with g₀(u)=g(u²,u) and T(u)=u L(u²), one has
    (d−u²+bu)g₀=C−T,    T(R)=1, T′(R)=0, T″(R)=λ/R.
Thus g₀(R)=−C′(R)/λ and g₀′(R)=(T″(R)−C″(R)−2g₀(R))/(2λ). Differentiating the Stein equation in t gives 2g_t(R²,R)=g₀(R)+1/(2R²). This proves the formula. In particular at any nondegenerate continuous-rank minimizing contact k=d+1 with derivative zero and positive second derivative in k, the transfer coefficient is strictly positive. Moreover even an everywhere nonpositive coefficient would in general only compare with a continuous-rank infimum, not the discrete cost requested.

Second, there is a rank-uniform correction for large radii. Let F(r)=r L(r²) so rF′=(t−d)F−br. The integral for (M−W)/P is unchanged after adding div_γ(F f X); its integrand becomes

    F [u/r + (bu−(1−d/t)u²) f + G f_r/r + A(X,X) f_u] −1−bG f/r.

Suppose M≥b/2 and b≤2/√(d+2). For r≥L₀>√(d+2) use
    f=C₀/r,      C₀=1/(2√(1−(d+1)/L₀²)−b).
Then r times the bracket is
    (1+bC₀)u−C₀(1−(d+1)/t)u²−C₀ ≤0
by the discriminant, and the full integrand is ≤−1. This is a **pointwise tail** result only: the correction cannot be turned on discontinuously at L₀ in the integrated identity without a transition flux. Remaining tasks are a core comparison with enough budget to pay this flux and the positive coefficient regions in (73.1), and a discrete-rank selector. Neither a full lower bound nor a new minimizing rank is asserted.


Internal audit: the two-sided gamma change of variables, fixed-support Stein correction, derivative at the continuous minimizing contact, and explicit large-radius discriminant were independently recovered. The coefficient need not be negative. The analytic sign obstruction is part of the result, not a missing numerical check.
