# R61. Support-drift correction through .896 in rank three

**Statement and status.** Assume Rank R54–55's compact smooth centrally symmetric stationary convex core, H=u−μ, stable for even volume-preserving variations, .896≤μ≤.913. In rank three W=P−μ(m−1/2)>B₂, where m is exterior mass. This rules out such a core times any free factor as an ordinary minimizing exterior. It is a restricted estimate; its scalar polynomial certificate is longer than R60's and not the preferred route to a conceptual proof of the full problem.

Keep R55 notation, R=R₃(μ), t=r²=|x|², u=x·ν, U=Eu with E denoting normalized boundary average, X=x^T, G=|X|², A the second fundamental form of the core, Δ=κ₁−κ₂, q=|A|². Write
    s=R−u,   z=s₊,   T=t−R²,   D₀=r+2/R.
Here 1.931<R<1.943. By Rank R54–55 in the rank-polar companion,
    1.2≤u≤r≤3.55,    U>1.7265,    μ≤.51894 U.
Then
    E[s²+.4Δ²] < .159.
Indeed Rank R51 gives (1+4/U²)Var u+EΔ²≤2w−w²U² with w=.48106 since wU>1/U. So the asserted left side is at most
    (R₃(.51894 U)−U)² + (2w−w²U²)U²/(4+U²).
This decreases: the first difference is nonnegative and decreasing, the second term's derivative has sign 8w−8w²U²−w²U⁴<0. At U=1.7265 the bound is <.15828.

### Two currents

We retain (55.4) and the exact radial projection identity 1/P=E[u/(rρ₃(r))]. Set
    h=p T₊²−d z²,      v=a−b z²,
    p=.0028, d=.0366, a=.00874, b=.02956, c=.0279, τ=.4c.
The fields hX and v∇u give two mean-zero expressions by Gaussian integration by parts:
    h(T+μs)−4pT₊G−2d z A(X,X),       v(H−u q)+2b z |AX|².
The first is negative Gaussian divergence, the second positive divergence using D_Σu=H−uq. The second current exploits the Jacobi structure of the support, not just radial stationarity. In the principal frame 2A(X,X)=(H+δ)G, |δ|≤|Δ| (set δ=0 at G=0), and 4|AX|²=(H²+2Hδ+Δ²)G. Consequently the two displayed expressions plus c(s²+.4Δ²−.159) have sum
    C+BΔ²−Nδ,
    C=c(s²−.159)+h(T+μs)−4pT₊G+v H(1−uH/2)−(d−bH/2) H z G,
    B=τ−u v/2+b z G/2,    N=(d−bH) z G.
We show pointwise
    C+BΔ²−Nδ > G K₀−.002488 u/(r ρ₃(r)).                          (61.1)
Taking expectations and applying (55.4) gives B₃−W<.002488. Since m₃(.896)<.293<.298<m₂(.913), B₃−B₂ increases on this interval, and B₃(.896)−B₂(.896)>.0024882 by the χ-series convention of Rank R43. This proves the assertion.

### Scalar reductions

Let x=r−R, j=J/x². For x≤0 and x≥0 respectively one has j≥j₋ and j≥j₊ with
    j₋=q₀+q₁ x+.358x²+.059x³+.112x⁴,
    j₊=q₀+q₁ x+.358x²+.048x³+.112x⁴,
where q₀=1/2+1/R², q₁=[1+(R²−4)q₀]/(3R). The ODE residual as in R60 with signed coefficients in |x|, after the same (R/2)³ scaling and R=1.937+.006w′, |w′|≤1, has lower coefficient bounds (degrees 3 through 8)
    above R: .014, .017, .058, .058, .432, .100;
    below R: .014, .048, .025, −.105, .442, −.103.
Below use |x|≤.743 and .025−.105|x|+(.442−.103·.743)|x|²>0. Below R the derivative of K₀ in J is negative as in R55 with 1.2 replacing 1.35. Above R monotonicity in R55 holds with .896 and .278 replacing .95 and .264, so j≤J(3.55,.896)/1.607²<3.91 since J(3.55,.896)<10.075. Thus check j₋ below, and both j₊ and 3.91 above by affinity. Replace .002488 u/(r ρ₃(r)) by its lower bound
    L=.002488·1.2533·u r⁻³ ∑_{i=0}^9 (t/2)^i/i!.

### Polynomial inequality certificate

Let Y=C−G K₀+L evaluated with one of these choices of j; explicitly
    G K₀=(r−u)u[1+(t−2)xj/D₀]/r²−G j(2r−μ)/(r D₀²).
If u≤R then B≥τ−1.943a/2>0, and 4BY−N²>0 suffices by completing the square. If u≥R then N=0, so use Y>0, and also Y+BH²>0 when u≥2.55 since 2τ/a>2.55 and Δ²≤H². These are polynomial sign tests after multiplying by r³ D₀² (R/2)⁵. Use X₁,X₂∈[0,1] in the following four formulas:

    i   r                      u                    expression before multiplying
    0   R−(R−1.2)X₁            r−(r−1.2)X₂           4BY−N²
    1   R+(3.55−R)X₁           R−(R−1.2)X₂           4BY−N²
    2   R+(3.55−R)X₁           R+(r−R)X₂             Y
    3   2.55+X₁                2.55+X₁ X₂            Y+BH²

For compact reproducibility, the table shows a lower bound on the *least* coefficient in the following elementary expansion. On Xᵢ∈[lᵢ,hᵢ], convert powers Xᵢʲ to Bernstein form of degree mᵢ by replacing each monomial with the coefficient at index kᵢ
    ∑_{t=0}^{min(j,kᵢ)} binom(kᵢ,t) binom(j,t) lᵢ^{j−t}(hᵢ−lᵢ)^t / binom(mᵢ,t).
Take products for X₁,X₂ and extend linearly. Substitute R=1.937+.006w′ and, for each resulting coefficient ∑d_j w′^j, take d₀−∑_{j>0}|d_j|. The table is obtained by these multiplications, using μ=R−2/R. The Bernstein weights are nonnegative and sum to one. Write A=[0,1], L=[0,1/2], U=[1/2,1]; in the table only, I,J,K,M mean the four consecutive quarters in order.

    i   j        m₁,m₂   (X₁,X₂)           lower bound
    0   j₋       24,8    L,L                 .000237
                         L,U                 .000103
                         U,L                 .000486
                         K,K                 .000068
                         K,M                 .000042
                         M,U                 .00163
    1   j₊       22,8    I,A                 .000554
                         J,L                 .00738
                         J,U                 .0122
                         U,A                 .0661
        3.91     22,8    A,A                 .000554
    2   j₊       21,3    A,L                 .0461
                         L,U                 .0096
                         U,U                9.91
        3.91     21,3    L,A                 .011
                         U,[0,1/8]         15.35
                         U,[1/8,1/4]        1.18
                         U,J                5.32
                         U,U               31.82
    3   j₊       21,3    A,A                8.81
        3.91     21,3    A,A                8.81

For instance on the smallest-margin line i=0, K,M the minimizing pair (k₁,k₂)=(12,3) gives >.00004267. No signs of curvature or angular variables need to be checked by sampling. This proves (61.1).


Independent verification: the geometry of both support currents, pressure derivative sign, chi-CDF constants, and every one of the twenty-one rational Bernstein rectangles were checked separately. The tightest reproduced lower coefficient is greater than .0000426738 at (12,3) in the short-radius rectangle. An exact-rational audit script and output accompany the analytic certificate.
