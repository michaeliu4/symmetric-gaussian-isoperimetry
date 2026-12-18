# S56. Rank three at the planar slab/disk knot, pressure ≤.896

**Conditional stationary result, for audit.** Let a compact smooth strictly convex symmetric stationary factor in rank three have outward convention H=u−μ, positive pressure μ≤.896, and ordinary even volume-preserving stability. As in G54 assume, with m the **interior** mass,
    m≥τ₁₂,      P≤j₁(m),      P/(1−m)≥1.56528 .
There is no such factor. As before, the last condition holds at any terminal slab tie here, but not necessarily for arbitrary competing sets. Use G54 with new G54a of Geometry (polar support), R55 and the R60 algebra of Reflections. No pressure-width or projective claim is required for this stationary exclusion.

**Moment budget and value comparison.** Geometry G54a gives .877<μ≤.896, 1.919<R<1.932 for R−2/R=μ, 1.22≤u≤r≤3.45 (r=|x|). Put D=R−U≥0, V=Var u, U=Eu, Δ=κ₁−κ₂. By G54
    .027 D+.035 V≤.00525 ,    D<.195 .
Using E q≤1−μ/U−2V/U² and Δ²=2q−(u−μ)²,
    EΔ² ≤ D[4/R−D−2μ/(UR)]−(1+4/U²)V
         ≤ D(1.62−D)−2V .
It follows that
    .044 E(R−u)²+.014 EΔ² ≤ .03D²+.02268D+.016V < .00558 .          (56.1)
Indeed maximize the convex quadratic by checking the vertices of the triangle given by the linear moment budget and D,V≥0. The new constants in the R60 calibration below imply
    B₃(μ)−W < .46·.00558<.00257,
where W=P+μ(m−1/2). Conversely, F₁(1.04994)<.70626<τ₁₂, and j₁(v)+μ(v−1/2) decreases for v≥F₁(1.04994) because F₁^{-1}(v)>μ. Evaluating the rank-three maximum at the fixed radius 1.9275,
    B₃(μ)−W ≥ ρ₃(1.9275)−ρ₁(1.04994)+μ(F₃(1.9275)−F₁(1.04994)) > .00262 .
For example .462562<ρ₃(1.9275)<.462565, .706100<F₃(1.9275)<.706104, .459792<ρ₁(1.04994)<.459795, .706253<F₁(1.04994)<.706256 by the S53 Taylor bounds. The same comparison gives P<.46. This contradiction proves the exclusion once (56.2) is checked.

**Relaxed support calibration.** Here and below the lower-case x is the scalar |r−R| and t=r², σ=t−u². Let X be the tangential position field. Define
    D₀=r²−2−μr,  J=[ρ₃(R)−ρ₃(r)+μ(F₃(R)−F₃(r))]/ρ₃(r),
    a₀=[1+(r²−2)J/D₀]/r²,  b₀=J(2r−μ)/(rD₀²),  K₀=a₀ u/(r+u)−b₀
using continuous values at R. Reflections R55 gives (B₃−W)/P=E σK₀. Put
    c=.044, τ=.014, d=.0165, p=.00275, h(t,u)=p(t−R²)₊²−d(R−u)₊².
Then
    σ K₀ ≤ c(R−u)²+τΔ² + h(t−2−μu)−2h_t σ−h_u A(X,X).              (56.2)
In the last display h(t−2−μu) denotes multiplication of h(t,u) by t−2−μu. The last three terms integrate to zero by the tangential position divergence.

Here are complete changes to the R60 coefficient certificate. As there let z=R−u, T=t−R², ε=sgn(r−R), y=r−u, L=r+2/R, j=J/x², Z=R−1.22, e=d²/(4τ). From A(X,X)≤σ(H+|Δ|)/2, completing the square in Δ gives the lower bound for the net short-support correction at z≥0:
    z²(g(z)−4d)−(2d/R)zT,       g(z)=d z(R+4/R−z)−e(t−(R−z)²)² .
At z<0 simply use zero. To clear the purely radial difference, use p₀=p above R, 0 below, and put
    F=2r²L²(R/2)⁵,   K₁=a₀/2−b₀+4p₀ T,
    a=F(c+a₀/2+K₁),    b₁=F(εcx+rK₁−μp₀T²/2),    c₁=Fx[c+p₀ x(r+R)²L].
Before the support correction, the cleared difference is a y²−2b₁ y+x c₁.

**Bounds on j.** Put q₀=1/2+R⁻², q₁=[1+(R²−4)q₀]/(3R),
    j₋=q₀−q₁x+.357x²−.059x³+.114x⁴,
    j₊=q₀+q₁x+.357x²+.044x³+.107x⁴ .
Use j≥j₋ below R, j₊≤j≤3.29 above. For the two lower bounds the residual comparison as in R60 gives coefficients through degree two zero. At degrees i=3,…,8 the residual coefficients times (R/2)³, writing q_i* for the coefficients in j_ε (zero off 0–4), are
    (R/2)³ [ε(R²−i−2)q*_{i−2}+2R q*_{i−3}+ε q*_{i−4}−(i+1)R q*_{i−1}].
Inserting R=1.9255+.0065v, |v|≤1, and subtracting absolute nonconstant coefficients from the constant gives lower bounds
    below: .031, .073, −.007, −.089, .438, −.103;
    above: .031, .022, .108, .056, .401, .094.
Below R use x≤.712 and .073−.007x−.089x²>0, .438−.103x>0. The upper bound uses monotonicity of j above R from R55, since .877>2·.284, with J(3.45,.877)<7.563 by integrated Gaussian Taylor bounds as in G53. Thus j≤7.563/(3.45−1.932)²<3.29. Below R, K₀ decreases in j because 2r(2r−μ)>(r²−2)D₀ even when r<√2 (use 1.22≤r≤√2). Above R the desired inequality is affine in j.

**Lower radii.** Set Y=r−1.22, α=.35. The concavity g″=−2d+4e(t−3u²)<0 gives g(z)≥g(x)+J₁ y, with
    J₁=d(R+4/R−x−Z)−eY(r+1.22)²>0,
since x+Z≤1.424 and e·.712·(1.932+1.22)²<2.576d. Replace z²y by [(1−α²)x²+2(1+α)xy]y as in R60. Thus the cleared difference dominates a′ y²−2b′ y+x c₁′ where
    a′=a+F[g(x)−4d+2J₁x(1+α)],
    b′=b₁−(F/2)[2x(g(x)−4d)+J₁x²(1−α²)+(2d/R)x(2R−x)],
    c₁′=c₁+F[x(g(x)−4d)+(2d/R)x(2R−x)] .
Here c₁′=Fx[c+d x(r+2/R)]≥0. Up to .54 the discriminant test below suffices; above .54 use b′≥a′Y and nonnegativity at Y, by monotonicity if a′≥0 and by concavity otherwise.

**Upper radii.** For j₊ use the discriminant of the radial difference; for 3.29 use .815 x a≥b₁ and c₁≥.815 b₁ as in G53. This proves its nonnegativity for all 0≤y≤r, sufficient if z<0. For z≥0, g(z)≥min(g(0),g(Z)): if t≤5.95 then g″≤−2d+4e(5.95−3·1.22²)<0; otherwise u(t−u²)>4.1 by concavity at endpoints 1.22 and 1.932, so g′≤d(R+4/R)−4e·4.1<0. For each ξ=0,Z define
    M(ξ)=a+F[g(ξ)−4d],      N=b₁−xa+Fd T/R,       O=x(xa−2b₁+c₁).
The remaining polynomial is M z²−2N z+O. The checks MZ≥2N, O≥ZN/2 and O≥0 (from the radial difference at y=x) prove the sign on 0≤z≤Z as in R60.

**Coefficient details.** For the indicated degrees m on [l,h], the Bernstein coefficients of the polynomial P in x after clearing are
    Σ_{j=0}^i [binom(i,j)/binom(m,j)](h−l)^j (∂_x^j P)(l,R)/j!,    0≤i≤m .
Substitute R=1.9255+.0065v. Strict lower bounds on the smallest of the constant term minus the sum of absolute nonconstant coefficients in v are given below. These are ordinary polynomial products with the stated rational inputs, not geometric sampling. The split point s=.7655 is used for the upper two equal subintervals.

    branch  P                                  interval             m    lower bound
    j₋      (xa′c₁′−b′²)/x²                    [0,.54]              16    .73
            b′−a′Y                             [.54,.712]            9    .24
            a′Y²−2b′Y+x c₁′                    [.54,.712]           10    .044
    j₊      (xa c₁−b₁²)/x²                     [0,1.531]            16   12
            M(0)Z−2N                           [0,1.531]             9    4.17
            M(Z)Z−2N                           [0,s],[s,1.531]       9    4.71,5.57
            (O−ZN/2)/x                         [0,s],[s,1.531]       9    .81,2.55
    3.29    .815 x a−b₁                        [0,1.531]             8    2.38
            c₁−.815 b₁                         [0,1.2],[1.2,1.531]   9    9.98,2.76
            M(0)Z−2N                           [0,1.531]             8   77
            M(Z)Z−2N                           [0,s],[s,1.531]       8   77,115
            O−ZN/2                             [0,s],[s,1.531]      10   15,58

All divisions by x or x² are exact cancellations (only j₋ and j₊ have B(0)=C(0)=0 in the radial difference). This finishes (56.2). The method here does not address higher pressures without other stationary comparison results, or any rank-four obstruction.


Internal audit independently recovered all seventeen residual-kernel coefficients and the positive comparison with a fixed radial trial at the slab/disk knot. In combination with R61 and the higher-pressure bounds this excludes rank three in the stated high-hazard contact sector; the rank-four case is separate.
