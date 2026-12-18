# T090. At the disk/ball tie and to its right, no effective rank 5–7 compact disk departure

**Local scope.** Take a compact smooth centrally symmetric convex Gaussian stationary, ordinarily even volume-stable body of essential rank n=5,6 or 7. Write m for the interior Gaussian mass, P for Gaussian perimeter and H=u−b for the scalar mean curvature, with u=x·ν. Assume
    τ₂₃ ≤ m ≤ τ₁₂,    P=j₂(m)=R(1−m),    R=√(−2 log(1−m)),    0<b≤R−1/R .
These assumptions are inconsistent. The departure or profile theorem using this obstruction separately needs its existing selection and reduction hypotheses.

For m≥.655 this is [T089](T089-RANKS-FIVE-TO-SEVEN-DISK-CONTACTS-AT-0655.md). Otherwise b≤.773469<.774. In fact the proof below applies for any of the above m when b≤.774. The new feature relative to T89 is that the radial multiplier now depends on the actual supporting height, and controls curvature in the direction of radial flow. This is the [V057](V057-RANK-FOUR-DISK-CONTACTS-TO-TAU23.md) mixed correction combined with the pressure-stability trace from [S076](S076-ALL-RANKS-AT-LEAST-EIGHT-DISK-CONTACTS.md); T89 supplies the self-adjoint support test. No spare Gaussian direction or pointwise shape pinching is being assumed.

### Geometric transfer
Set d=n−1, r=|x|, t=r², X=x−uν, G=t−u², q=tr A² for A=Dν, E normalized Gaussian surface expectation, Dγ the surface drift Laplacian. Let
    R₀=1.44157,   g=αₙ exp(−t/2),   αₙ=2^(1−n/2)/Γ(n/2),
    L=rⁿg,   T=1−∫₀ʳ sⁿ⁻¹g(s)ds,    p=b−λ,
    Z=(R₀−p)exp(−R₀²/2)+pT.
Here 0<p≤.74788<R₀−1/R₀. Since R≥r₂(τ₂₃)>R₀, radial projection as in T89 gives E[(L−Zu)/L]≤0. For any scalar radial f write
    M(f)=−L divγ(fX/L)=[1−bu+(1−n/t)u²]f−G f′/r.

As in V57, use the multiplier Y+(2−u)η in this divergence, with Y,η radial and η≥0. Since ∇u=AX it adds M(Y)+(2−u)M(η)+η A(X,X) to the numerator with zero change of expectation. Adding L(u Dγv−v Dγu) for a nonnegative radial v is also free. With Dγu=H−qu, the curvature-dependent terms are η A(X,X)+Lvu q. For a=A(X,X)/G (any unit normal curvature if G=0), convexity and Cauchy give
    a≥0,    q≥max{H²/d, (H²−2aH)/(d−1)} .
Therefore each nonnegative linear combination of a,q is at least its minimum over the two vertices
    a=K H,    q=ℓ H²,   K∈{0,1/(2d)},    ℓ=(1−2K)/(d−1).
This is the exact piecewise linear lower test here, not the stronger curved bound with the a² term.

Finally S71 gives 2E u²≥(n+1)b E u, so E[G−d(1−bu/2)]≤0 by E t=d+b E u. For any w≥0 this yields
    E[min_K C_K/L]≤0,
    C_K=L−Zu+M(Y)+(2−u)M(η)+Kη H G
        + L {v[ℓu H²−H]+u[(d−t+bu)v′/r+(G/t)(v″−v′/r)] + w[G−d(1−bu/2)]}.
Thus all angular dependence reduces to two cubics in u, with the position-dependent coefficient K selected before integration. The following data make both strictly positive.

### Geometric apertures
Use [R083](R083-LOW-PRESSURE-RANKS-FIVE-TO-SEVEN-SUPPORT.md) and [S059](S059-REAL-EFFECTIVE-RANK-RADIAL-TRANSFER.md): A₅(.646)<1.44112, A₆(.632)<1.441565 and A₇(.620)<1.44118 are below R₀. The high endpoints use R27's b≤2/√(n+1) as needed. Here h≤u≤r≤r*; the long supports are from Rank and the short ones from Stability or Geometry. A slash means the weaker bound over the two adjacent source intervals, with the split noted.

    row n [b₀,b₁]      h       r*    short                 long
     I  5 [.646,.672]  1.75    8     S73                   R80
    II  5 [.672,.695]  1.675   7     G71 (.70)             R75
   III  5 [.695,.712]  1.60    7     G71 (.712)            R75 / R73 at .702
    IV  5 [.712,.730]  1.50    6.5   G71 (.73)             R73
     V  5 [.730,.774]  1.38    6     G71 / S69 at .77      R71
    VI  6 [.632,.687]  1.68    9     S73                   R80 / R75 at .657
   VII  6 [.687,.756]  1.38    7     G71 (.77)             R73 / R71 at .707
  VIII  7 [.620,.708]  1.57    9     S73                   R80 / R75 at .646

All uses of [G071](G071-DISK-ARC-SHORT-SUPPORT-TO-THE-LOWER-KNOT.md) have r*≤7.4. [S079](S079-ADDITIONAL-ALL-RANK-DISK-SHORT-SUPPORT.md) supplies the S73 inputs. Only the all-rank short-support statement of [S077](S077-RANK-THREE-DISK-CONTACTS-AT-0650.md) through .78 is used, not a rank-three conclusion. R75, R73 and R71 refer to the support packages [R080](R080-LOWER-ARC-RANK-FOUR-FIVE-SIX-SEVEN-SUPPORT.md), [R079](R079-LOWER-DISK-ARC-LONG-POLE-BOUNDS.md), and [R077](R077-RANK-FIVE-SIX-SEVEN-CIRCUMRADIUS.md) respectively.

### Polynomial sign data
Use D=(r+2)/3, s=(r−2.5)/D, J=D¹³. Each block specifies in turn Y+k(b−b₀), v, η by ascending polynomial coefficients in s, followed by (k,λ,w). Divide every integer by 10¹⁰, so k,w≥0.

    I:
    (1136134359, 4773142508, -3677403470, -6612427823, 8750541861, 3223738293, -8446908823, -688833777, 5151279257, 920051842, -4706456816, 2645005760, -478402348)
    (28255990, 340532871, 1098826810, 110847320, -970887882, 254844166)
    (60554487, 406253367, 755420953, -115395779, -1723806940, -1616403104, 2112473422, 4773975698, -765318950, -14613416185, 17928089830, -8330496800, 1399349273)
    (1119523769, 1708546846, 0)
    II:
    (609886300, 5117957312, -2947070379, -8215466064, 8708936515, 3441329153, -6788970329, -674944359, 2195297667, 3106436345, -4986631354, 2495213317, -452086520)
    (9873490, 206888516, 1215147049, 533579251, -885180001, 552167749)
    (15485254, 215921526, 832108594, -55167902, -3085667537, 1074154228, 4216709958, -2283271080, -60001480, -8225619811, 14102385643, -8306685764, 1691643986)
    (1488833206, 495686127, 25489491)
    III:
    (426991096, 5177048923, -2641628802, -7409702091, 6211605709, 3183283118, -3320589298, -575036436, -1136184882, 3065133692, -1890107362, 500091155, -58831047)
    (3374794, 114486371, 1149743597, 572842161, -468746161, 498888937)
    (13537955, 201911857, 808272840, -205139077, -2968294489, 2005062413, 3931547713, -4677189479, 157590947, -1931722349, 6371751871, -4624302030, 1050430368)
    (1395713931, 255323646, 37371964)
    IV:
    (80757297, 5512268692, -1933641438, -7996033653, 2256759135, 8405563550, -1229181707, -7072021491, 1289212660, 4358651774, -3044200091, 841278622, -117173624)
    (3289409, -116927187, 1158108023, 884052371, -4623352, -76301912)
    (1930525, 49175622, 398547778, 587389591, -954275170, -1543713047, 1399271110, 1693130735, -2437240581, -1263061131, 5048266267, -3910843925, 979641879)
    (1187450093, -178800000, 63184486)
    V:
    (147870524, 5640855194, -1713953611, -6744903472, -843201554, 5464525190, 4050970733, -2818331603, -3692830080, 343886835, 1488746546, 544217929, -542762204)
    (7288544, -186781398, 1225798583, 1119258892, 977735244, 406754169)
    (545973, 13222906, 133165433, 462714521, 302611866, -1216492108, -1617560624, 899214187, 1807581680, 392985242, -809253526, -984507609, 620157582)
    (1206227329, 261200000, 51612782)
    VI:
    (-153299295, 5917613106, -627978231, -10186965518, 7798554371, 5618677349, -12097068970, 5295320408, 3186681536, -3768803337, 745819500, 332040110, -114770789)
    (7660415, -154530658, 835501366, 6725977, -1326032361, 689685949)
    (4669119, 135995196, 1235185630, 1977419392, -5823917267, -5299831261, 17709149950, -8035354582, -4901849434, 1058605227, 4913217316, -3253979773, 607163919)
    (1482418318, 769987009, 43720368)
    VII:
    (-795584470, 6480118868, 666925427, -9062503641, -2476348092, 9538269482, 3665164445, -8246158129, -1833909399, 5242256438, -1287678026, -519419589, 190092125)
    (61442515, -511905104, 986978893, 407322970, -84233631, -208158813)
    (551364, -21188843, 253207444, 1309390700, 421295469, -3867094148, -1736325703, 5782826394, 845948357, -4877004935, 2145916066, -51582902, -78710390)
    (1204213305, 81200000, 73666384)
    VIII:
    (-995576016, 6477479528, 3323932678, -11453493237, -1959961232, 12199200914, -2134320864, -7598046297, 3546129094, 3636102980, -4507924060, 1868669229, -285144626)
    (65072921, -506410760, 979639125, 292239711, -1086681865, 397002571)
    (2335393, -67591664, 425066099, 2707227851, -764848182, -8517411514, 5748862540, 7107154784, -6105735561, -5707890238, 8889330257, -4006503287, 628784944)
    (1333630035, 1193223269, 52175381)

Check b=b₀,b₁ after subtracting δu(k+Lℓv), δ=(b₁−b₀)²/4. The pressure dependence of C_K is quadratic with leading coefficient u(k+Lℓv), so this pays the interpolation error. In particular λ may be negative in row IV: only the indicated restriction on p=b−λ matters.

Use the T89 Taylor bounds uniformly: for y=1.5 on [1.375,1.5], y=2,3,4 on each of [y−.5,y] and [y,y+.5], and integral y=5,…,9 on [y−.5,y+.5], intersect with [h,r*] and omit empty interiors. Let
    α* = .265961520267621785, .125, .053192304053524357  for n=5,6,7,
    e_i=(−y²/2)^i/i!,   d₀=round₁₈(α*Σ_{i=0}^{200} e_i),
    T₀=round₁₈(1−α*Σ_{i=0}^{200} yⁿ e_i/(n+2i)),
    G_y=Σ_{j=0}^{19} d_j(r−y)^j,  d₁=−y d₀,  j d_j=−y d_{j−1}−d_{j−2} (j≥2).
Here round₁₈ means nearest multiple of 10⁻¹⁸. The T89 estimates give |g−G_y|<2·10⁻¹⁶: |α*−αₙ|<.5·10⁻¹⁸, 41²⁰¹/201!<10⁻⁵², and .27·19!!·.5²⁰/20! +10⁻¹⁸exp(4.5+.125)<2·10⁻¹⁶ by the Gaussian characteristic function. The T₀ error is <10⁻¹⁶ (integrate the same series, with relative normalization error below 10⁻¹⁷). Thus replace Z by the upper bound
    Z*=(R₀−p)·.353786367+p[T₀−∫_y^r x^{n−1}G_y(x)dx+10⁻⁹].
Use L*=rⁿ(G_y±2·10⁻¹⁶) for both signs in all other terms, since the remaining expression is affine in L. Denote the resulting corrected cubic by P_K=C_K(Z*,L*)−δu(k+L*ℓv)−10⁻⁶.

For completeness here is a rational binomial sign trace in the format of V57. For each cell [l,w*] let
    B_i(F)=Σ_{j=0}^i [x^j]F(l+(w*−l)x) binom(i,j)/binom(48,j),   0≤i≤48.
All B_i(Jη),B_i(Jv) exceed .0000099 B_i(J). Form
    A+Bξ+Cξ²+Eξ³ = B_i( t J (1+ξ)³ P_K((h+rξ)/(1+ξ)) ) / B_i(tJ).
The binomial operator acts on r after the displayed substitution. Denominators are cleared: for any f with D^m f polynomial, D^{m+1}f′=D(D^m f)′−mD^m f/3; the apparent r⁻³ in the support term is cleared by rⁿ. The total degree in r is at most 44. Direct binomial expansion gives the following strict lower bounds over i, cells, pressure endpoints, K and both signs in L*. The third column is needed only where min(B,C)<0, and Δ=B²C²−4AC³−4B³E+18ABCE−27A²E².

    row     A            E            −Δ
      I   .001660       .001660       9.10·10⁻⁹
     II   .000422       .000421       5.27·10⁻¹⁰
    III   .0000873      .0000869      1.25·10⁻¹⁰
     IV   .000765       .000765       6.60·10⁻⁹
      V   .001327       .001327       4.95·10⁻⁹
     VI   .000892       .000892       6.90·10⁻⁹
    VII   .001155       .001154       2.29·10⁻⁸
   VIII   .002687       .002680       1.70·10⁻⁷

Thus every coefficient cubic is positive on ξ≥0, either termwise or because it has a single real root, necessarily negative. At ξ=∞ use E>0. Bernstein reconstruction now gives positivity on h≤u≤r and across each radial interval; affine enclosure and the pressure chord give C_K>10⁻⁶. This contradicts the geometric transfer. This rational certificate contains substantial scalar arithmetic; it is not an enumeration of sets, and a shorter structural sign argument would be desirable.

Independent exact replays by Rank and the coordinator reproduced all degree-48 normalized coefficient signs, their support conditions, and the interpolation/rounding deductions. The coordinator evaluated 30,184 coefficient cubics across both endpoint and enclosure signs. The smallest A, E, and negative discriminant where needed respectively exceed .000087318, .000086948, and 1.25342·10⁻¹⁰. These are sign checks of explicit scalar inequalities, not enumeration of geometries or an independent proof of the full profile.
