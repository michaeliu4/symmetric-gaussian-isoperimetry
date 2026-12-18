# R60. A support-sensitive curvature calibration at μ=.913

**Internally checked in the following scope.** Let .913≤μ≤.932. Use the hypotheses of Rank R51 (rank-polar note) and the convex-body support convention u=H+μ, with notation as in R55. Write Δ=κ₁−κ₂, X=x^T for the tangential position vector (below, x also denotes the scalar |r−R| after the geometric identity), G=|X|²=t−u², t=r². We need Rank R51's bounds
    1.21≤u≤r≤3.45,  P<.523,  .039 E(u−R)²+.013 EΔ²<.0051.
Then B₃−W<.002668<B₃−B₂. The second inequality follows from B₃(.913)−B₂(.913)>.00268 and m₃(.913)<.2870<.2919<m₂(.932), by the earlier χ-CDF convention. For the first inequality we prove
    G K₀ ≤ c(R−u)²+τ Δ² + h(t,u)(t−2−μu)−2 h_t G−h_u A(X,X),                  (60.1)
    c=.039, τ=.013, d=.0165, p=.00267,
    h(t,u)=p(t−R²)_+²−d(R−u)_+².
Here A is the shape operator. Since ∇u=A X, integration of div_γ(h X) sets the last three terms to zero in expectation. R55 (55.4) then gives the claim by .523·.0051=.0026673.

### Mechanism and notation

Write z=R−u, T=t−R². The last term in (60.1) has the lower bound −d z_+ G(H+|Δ|) by the two principal curvatures. Thus, by completing the square against τ Δ², the correction from −d z_+² together with the curvature cost is bounded below, for z≥0, by
    −d z²(t−2−μu)−d z G H−e z² G²,
    e=d²/(4τ).
Now t−2−μu=G−z(u+2/R), and z+H=2/R. Therefore the last display becomes
    z²[g(z)−4d]−(2d/R) z T,
    g(z)=d z(R+4/R−z)−e [t−(R−z)²]².                       (60.2)
For z<0 we need no such correction. This cancellation is the reason for using the support as well as the Euclidean radius. A bound using only the radial correction loses too much near the shortest axis.

Use the letters x=|r−R|, ε=sgn(r−R), y=r−u, L₀=r+2/R, and j=J/x² as in R55, taking limits at x=0. Thus z=y−εx. Use the coefficients A,B,C of R55 §4 **for the radial part only**, i.e. with c=.039, ℓ=0 and its parameter d replaced by p above R and 0 below R. From here on A denotes this scalar coefficient. With a positive clearing factor write
    F=2r²L₀²(R/2)⁵,   a=F A, b=F B, c₁=F C,   Z=R−1.21.
Before adding (60.2), the difference (right minus left) times F, ignoring τ Δ² and the support correction, equals
    a y²−2b y+x c₁.                                         (60.3)

### Comparison for j

We have 1.942≤R≤1.956. With q₀=1/2+1/R² and q₁=[1+(R²−4)q₀]/(3R), put
    j₋=q₀−q₁x+.357x²−.059x³+.114x⁴,
    j₊=q₀+q₁x+.357x²+.052x³+.115x⁴.
Then j≥j₋ below R, and j₊≤j≤3.21 above R. To see the lower bounds write qᵢ* for the signed coefficients on the appropriate branch, zero outside 0,…,4. The residual in increasing x, as in R58, has coefficients zero through degree 2; those of degrees i=3,…,8 are
    ε(R²−i−2)q*_{i−2}+2R q*_{i−3}+ε q*_{i−4}−(i+1)R q*_{i−1}.
Multiplying by (R/2)³, direct expansion in R=1.949+.007v, |v|≤1, and subtracting absolute values of nonconstant coefficients from the constant gives lower bounds
    above R: .010, .012, .018, .066, .456, .105;
    below R: .010, .012, .0085, −.105, .459, −.107.
For the latter use x≤.746, so .0085−.105x+(.459−.107·.746)x²>0. These residual signs give the claim by the linear ODE with initial error zero. Monotonicity from R55 (with .913 and .274 replacing .95 and .264) gives the upper bound using J(3.45,.913)<7.148 and 7.148/(3.45−1.956)²<3.21. Below R the derivative sign from R55 continues to hold with 1.21 replacing 1.35. Thus by affinity in j we need only use j₋ below R, and j₊ and 3.21 above R.


### Lower radii, j₋

Here z=x+y∈[x,Z], 0≤y≤Y:=r−1.21. Since
    g″(z)=−2d+4e(r²−3u²)<0
in this range, the chord gives
    g(z)≥g(x)+J₁ y,    g(x)=d x(R+4/R−x),
    J₁=d(R+4/R−x−Z)−eY(r+1.21)²>0.
Indeed R+4/R≥4, x+Z≤1.492, and eY(r+1.21)²<.0394<2.508d. With α=.35, replace z² y in the J₁ term by its lower bound [(1−α²)x²+2(1+α)xy]y. Thus (60.3) plus F times (60.2) is bounded below by
    a′ y²−2b′ y+x c₁′,
    a′=a+F[g(x)−4d+2J₁x(1+α)],
    b′=b−(F/2)[2x(g(x)−4d)+J₁x²(1−α²)+(2d/R)x(2R−x)],
    c₁′=c₁+F[x(g(x)−4d)+(2d/R)x(2R−x)].
On [0,.54] the discriminant margin (x a′ c₁′−b′²)/x² is positive by the coefficient check below. Since c₁′=F x[c+d x(r+2/R)]>0 for x>0, this suffices. On [.54,.746] one has b′≥a′Y and a′Y²−2b′Y+x c₁′≥0, so the endpoint argument of R58 applies.

### Upper radii, j₊ and 3.21

First, (60.3) is nonnegative without the support correction: on j₊ by (x a c₁−b²)/x²>0, and on 3.21 by .817 x a≥b and c₁≥.817 b as in R55 §4. This handles z≤0.

For 0≤z≤Z, g(z) is bounded below by min(g(0),g(Z)). Indeed if r²≤5.95, g″≤−2d+4e(5.95−3·1.21²)<0. Otherwise u(r²−u²)≥4.1 for 1.21≤u≤1.956 by concavity and the endpoints. Thus g′≤d(R+4/R)−4e·4.1<0.
In the z coordinate the remaining expression is bounded below on both endpoint branches by
    M z²−2N z+O,    M=a+F[g(0)−4d] or a+F[g(Z)−4d],
    N=b−xa+Fd T/R,      O=x(xa−2b+c₁).
Indeed (60.3) has y=x+z. The polynomial checks give MZ≥2N and O≥ZN/2. Since O≥0 by (60.3) at y=x, this suffices. If N≥0, use M z²−2Nz≥2N(z²/Z−z)≥−NZ/2. If N<0 use Mz≥2N for 0≤z≤Z. This proves (60.1) once the signs below are checked.

### Elementary coefficient bounds

Use exactly the coefficient formula in R58, now R=1.949+.007v. To keep the check compact, the table records the degree in x and a strict lower bound for the **minimum** of d₀−∑_{j>0}|d_j| over the m+1 normalized coefficients of the polynomial in each row. For example, the lower-radius first row has bounds 2.91, 2.93, 2.97, 3.01, 3.03, 3.02, 2.96, 2.86, 2.70, 2.50, 2.25, 1.96, 1.63, 1.27, .88, .48, .061. No geometric discretization enters; the signs use just the polynomial expansion supplied in R58.

    j      polynomial                          x interval      m      minimum >
    j₋     (x a′ c₁′−b′²)/x²                  [0,.54]         16      .061
           b′−a′Y                             [.54,.746]       9      .031
           a′Y²−2b′Y+x c₁′                    [.54,.746]      10      .0038
    j₊     (x a c₁−b²)/x²                     [0,1.508]       16      8.33
           M(0)Z−2N                           [0,1.508]        9      4.44
           M(Z)Z−2N                           [0,.754]         9      2.96
           M(Z)Z−2N                           [.754,1.508]     9      1.57
           (O−ZN/2)/x                        [0,.754]         9      .65
           (O−ZN/2)/x                        [.754,1.508]     9      2.31
    3.21   .817 x a−b                         [0,1.508]        8      1.05
           c₁−.817 b                          [0,1.2]          9      8.10
           c₁−.817 b                          [1.2,1.508]      9      .82
           M(0)Z−2N                           [0,1.508]        8      81.1
           M(Z)Z−2N                           [0,1.508]        8      81.6
           O−ZN/2                             [0,1.508]       10      17.2

M(0), M(Z) denote the values of the coefficient M obtained by using g(0), g(Z) respectively. All divisions by x in the table are exact polynomial cancellations. This calculation, conditional on Rank R51 and the preceding stationary identities, excludes the rank-three pressure strip .913≤μ≤.932, not all convex stationary factors.


Independent checks recovered the support/curvature square completion, both endpoint decompositions, and every rational coefficient lower bound. The optional audit script and output are included as checks, not substitutes for the proof.
