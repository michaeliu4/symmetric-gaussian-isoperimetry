# S66. Direct radial pressure certificate for rank-three disk departures, .78≤b≤.896

Let K be a compact smooth convex centrally symmetric stationary body in rank 3, H=tr A=u−b, u=x·ν, r=|x|, t=r², X=x−uν and G=t−u². Write E for normalized Gaussian boundary average, P for probability perimeter, m for interior mass, F_j,ρ_j for the χ_j distribution and density, R_j−(j−1)/R_j=b and B_j(b)=ρ_j(R_j)+b(F_j(R_j)−1/2). On .78≤b≤.896 the following *strict* comparison holds without stability if the indicated support bounds hold:
    1.38≤u≤r≤4.6   ⇒   P+b(m−1/2)>B₂(b).                       (66.1)

Consequently an ordinarily even volume-stable such body cannot have m∈[τ₂₃,τ₁₂], P=j₂(m), 0<b≤b₂(m)=r₂(m)−1/r₂(m) and .78≤b≤.896. Indeed j₂(m)=r₂(m)(1−m), r₂(m)=√(−2 log(1−m)), and B₂(b) is the maximum of j₂(v)+b(v−1/2) over v. The needed bound r<4.6 follows from [R072–R072a](R072-MODERATE-RANK-THREE-CIRCUMRADIUS.md), with the same stability and pressure assumptions. The lower support bound follows below. No assumed uniqueness of contact or differentiability of the profile enters the proof. At a departure with exact disk values to its right, the first variation along the competitor into that side yields −b≥j₂′(m), as required.

**Short support, all ranks.** Use S63 with p=P/m; now p≤p₀(b)=R₂(b)/(exp(R₂(b)²/2)−1), since b≤b₂(m). By the convexity computed in S63 use the affine majorant p*(b) through (.78,.7632), (.896,.6735), which dominates p₀ at the endpoints (.76317969…, .67343715…). Put Y=(x·e)², a(s)=s P₀(s²), with
    P₀=1+.127Y−.006Y²+.03656Y³−.01376Y⁴,
    Q₀=P₀+2YP₀′,    D₀=P₀−(Q₀−1)/Y .
On [0,1.38²], P₀,Q₀≥1, D₀>.61 by degree-four Bernstein coefficients. By S64, M(Y)≤M₀=1+Y/3+Y²/15+Y³/105+Y⁴/945+Y⁵/8600. The polynomial
    4 Q₀ D₀−(b P₀+p*(b) M₀)²
is concave in b and positive at both endpoints: its degree-ten Bernstein coefficients on [0,1] and [1,1.38²] respectively exceed .043,.020 at .78 and .012,.018 at .896, via the binomial substitution specified below. Thus the quadratic integrand of S63 is positive for 0<|x·e|≤1.38 and nonnegative at zero. Every support radius must exceed 1.38.

**Pressure transfer.** Put L=rρ₃(r)=r³g(r), g=√(2/π) exp(−r²/2), Z=B₂(b)+b(1/2−F₃(r)). Radial projection gives 1/P=E[u/L] and m/P=E[uF₃(r)/L]. Therefore
    [B₂−P−b(m−1/2)]/P=E[(Z u−L)/L].
Since div_γ X=2−t+b u and ∇r=X/r, we may add the mean-zero surface divergence
    div_γ(Y X/L)=[−Y(1−b u+(1−3/t)u²)+rY′(1−u²/t)]/L .
The result is −E[𝒬/L] with
    𝒬=A u²−B u+C,   A=(1−3/t)Y+Y′/r,   B=Z+bY,    C=L+Y−rY′.
The prime is a radial derivative at fixed pressure. The freedom of choosing Y implements a scalar radial calibration, with the only angular variable u appearing quadratically.

Use s=4(r−2.5)/(r+2) and
    Y=Σ_{j=0}⁸ c_j s^j−.155758(b−.78),
    c=(.115196,.121128,−.112249,−.038843,.011497,.021753,.013884,−.008523,−.006383).
For fixed r, B″ in b is positive: B₂″=ρ₂(R₂)/(1+1/R₂²)>.46/(1+1/1.46²)>.311516 since 1.46<R₂<1.544. Thus 𝒬 is concave in b for positive u and only .78,.896 need be checked.

**Scalar sign details.** All decimals in certificates denote exact rationals. At r=h+x, |x|≤.6, take G_h=Σ_{j=0}¹³ d_j x^j with d₁=−h d₀ and j d_j=−h d_{j−1}−d_{j−2} for j≥2, and F_h=f₀+∫₀ˣ(h+s)²G_h(s) ds. Use

| h | d₀ | f₀ |
|---:|---:|---:|
|1.5|.2590351913|.4778328105|
|2|.1079819330|.7385358701|
|3|.0088636968|.9707091135|
|4|.0002676605|.9988660157|

Here |g(h)−d₀|, |F₃(h)−f₀|<6·10⁻¹¹ by the exponential series through order 60 and its integral. The Fourier Gaussian moment bound gives sup |g⁽¹⁴⁾|≤√(2/π)13!!, so the true Taylor remainder is ≤.8·135135·.6¹⁴/14!<10⁻⁹. Rounding d₀ perturbs the polynomial by at most 6·10⁻¹¹ exp(4·.6+.6²/2)<10⁻⁹ using the coefficient majorant. Hence |g−G_h|<10⁻⁸, |F₃−F_h|<1.5·10⁻⁷. Replace L by the lower bound L̄=r³(G_h−10⁻⁸), Z by the upper bound Z̄=B*+b(.50000015−F_h), B*=.624232 at .78 and .644748 at .896 (bounds for B₂ by the elementary exponential series). This can only decrease 𝒬.

With D=(r+2)/4, J=D⁹, N=D⁸Y use JY=DN, JY′=D N′−2N. Set
    a=t J A,   z=J(Z̄+bY),   c=J(L̄+Y−rY′),
    χ=2·1.38 a−t z,   E₀=1.38²a−1.38 t z+t c,   Δ=4ac−t z².
The reduced quadratic times tJ is a u²−t z u+t c. The following bounds are lower bounds for every Bernstein coefficient of the stated polynomials, at degrees 11,27,27,52 for a,χ,E₀,Δ respectively. Each row follows by writing the polynomial at r=l+(h′−l)z₀ as Σ r_j z₀^j on the indicated interval [l,h′], then forming Σ_{j≤i} r_j binom(i,j)/binom(d,j) for 0≤i≤d. This supplies a rational sign certificate by the binomial theorem.

| b | interval | h | a | χ | E₀ | Δ |
|---:|:---|---:|---:|---:|---:|---:|
|.78|[1.38,1.5]|1.5|.100|.0055|.000095| |
|.78|[1.5,2.5]|2|.140| | |.000076|
|.78|[2.5,3.5]|3|1.85| | |.0084|
|.78|[3.5,4]|4|20.3| | |.86|
|.78|[4,4.6]|4|51.5| | |11.7|
|.896|[1.38,1.56]|1.5|.104|.0058|.000188| |
|.896|[1.56,2.5]|2|.169| | |.000044|
|.896|[2.5,3.5]|3|1.68| | |.061|
|.896|[3.5,4.6]|4|17.4| | |5.19|

On the rows with χ,E₀ positive, the reduced quadratic is positive and increasing from u=1.38. Otherwise Δ>0 and a>0 imply positivity on all of ℝ. This proves (66.1).

**Scope of consequence.** If higher pressures are independently excluded by [R60](R060-SUPPORT-SENSITIVE-RANK-THREE-CALIBRATION.md), [R61](R061-RANK-THREE-SUPPORT-DRIFT-0896.md) and the previously archived higher-pressure comparisons, then the residual rank-three departure must have b<.78. By S59 and U≤R₃(b) the hazard satisfies r₂(m)=P/(1−m)≤A₃(b)=ρ₃(R₃)/(1−F₃(R₃))<A₃(.78)=1.49802616016…, hence m<1−exp(−A₃(.78)²/2)=.67438552461… . This is a rank-three exclusion only, not an all-rank disk result. No claim below that hazard, at general kink contacts, or of global rigidity is made here.
### Internal independent verification

The support quadratic and the two pressure endpoint quadratics were expanded independently over the rationals. The lowest listed discriminant row coefficients by interval are strictly larger than .0000768324, .0084455768, .8698260394, 11.7978663284 at pressure .78, and .0000442050, .0614074421, 5.1999967573 at pressure .896. The two left-edge values E₀ exceed .0000955820 and .0001882961 respectively. The four short-support discriminant minima exceed .0433938491, .0204408399, .0126697499 and .0182292552. The Gaussian center enclosures, cofactor-free radial divergence, and sign of concavity in b were checked. These checks verify a finite univariate polynomial certificate for the geometric comparison, not an enumeration of sets.

In the [off-half dimension-free continuation](G029-OFF-HALF-FINITE-ATTAINMENT.md), this narrows the possible convex essential-rank-three competitors at the first departure. G29 uses a free direction; it does not establish convexity of all fixed three-dimensional competitors. Thus this is neither an exact I₃ interval for arbitrary symmetric sets nor a replacement for excluding ranks four and higher.
