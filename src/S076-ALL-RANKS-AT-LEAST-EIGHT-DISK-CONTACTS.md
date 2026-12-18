# S076 (Stability S71). Effective ranks 8, 9 and 10 excluded down to the disk/ball switch

Let a compact smooth centrally symmetric convex stationary, even volume-stable core of rank n have H=u−b, u=x·ν, b>0, P=j₂(m)=r₂(m)(1−m), m≥τ₂₃. Such a contact is impossible in effective ranks 8, 9 and 10. This is not an assertion for arbitrary stationary sets or a proof of the full conjecture.

**Parameter ranges.** Use the S59 hazard bound A_n(b)≥r₂(m)≥1.44157=:R₀, R27's cap b≤2/√(n+1), and monotonicity. A₈(.611)<1.44134, A₉(.603)<1.44113, A₁₀(.597)<1.44148 (Taylor as in S70). Put t=r²=|x|², G=t−u², E the normalized Gaussian surface average. The ranges needed are:
    
    case n   b₀     b₁      h      r_max
     I   8  .611    .637   1.90     8.50
     II  8  .637    .667   1.80     7.50
     III 9  .603    .633   1.90    10.35
     IV 10  .597    .604   1.90    10.70

Here h≤u≤r≤r_max. For n=8 use [R081](R081-SUPPLEMENTARY-POLAR-RADIUS-BOUNDS.md), rows 2–3. For n=9,10, the R71 obstruction for y=min eigenvalue of Eννᵀ is
    (2+y−n(n−1)y²)²−(3−2(n−1)y)²(y²+4y(1−y)/b₀²)≤0.
Replacing y by y₀−z with y₀=.094,.097 respectively gives ascending coefficients greater than (.0086,11,164,1008,7744) and (.0023,10,157,492,11412). Thus y>y₀; supporting the longest antipodal segment gives (max r)² y≤Eu²≤n+1 as usual.

For the short supports, p=P/m<.79. Use S63, S68 with Y the squared axial coordinate and
    M₀(Y)=Σ_{i=0}^6 Y^i/(2i+1)!!+1.3 Y⁷/15!!,
which majorizes the positive series since 1.9²/17<1−1/1.3. For b≤.637, h=1.90, take P₀ with ascending coefficients (1,.157606,.020837,.009615,−.001719); for b≤.667, h=1.80, use (1,.15443,.01733,.01212,−.002628). Then Q₀=P₀+2Y P₀′, D₀=P₀−(Q₀−1)/Y satisfy P₀,Q₀≥1, D₀>.52 by degree-four Bernstein on [0,h²]. Degree-fourteen coefficients of 4Q₀D₀−(b₊P₀+.79 M₀)² exceed .072 and .0189 respectively, b₊=.637,.667. These short-pole facts hold in all ranks.

**Additional correction.** R27 gives 2Eu²≥(n+1)bU, U=Eu. Indeed in a principal basis of T=E xνᵀ, t_i=E x_iν_i>0, apply stability to x_iν_j−T_ij u/U and sum over j. The result is
    0≤−b t_i+4 t_i E[x_iν_i u]/U−(b/U+2Eu²/U²)t_i².
Divide by t_i, multiply U, then sum over i. Since Et=n−1+bU, this proves
    E[G−(n−1)(1−b u/2)]≤0.
This correction is different from just the trace bound in S70.

Set d=b−.235, g=α_n exp(−r²/2), α₈=1/48, α₉=√(2/π)/105, α₁₀=1/384; define T(r)=1−∫₀ʳ s^{n−1}g(s)ds, L=rⁿg, Z=(R₀−d)·.35378637+dT(r). As d<R₀−1/R₀, P−d(1−m)≤(R₀−d) exp(−R₀²/2)≤(R₀−d)·.35378637. Apply S70's radial argument and the additional correction with coefficient w>0:
    0≥E[𝒬/L],   𝒬=[(1−n/t)Y+Y′/r]u²−(Z+bY)u+Y−rY′+[1+w(G−(n−1)(1−b u/2))]L.
The L factor is positive since w<.028. Here Y now denotes the radial calibration.

Use D=(r+3)/4, s=(r−3.5)/D, Y=Σ_{i=0}⁸ c_i s^i−k(b−b₀). The lists (c₀,…,c₈,k,w), in row order, are
    I  (.19345571,.29256343,−.29256157,−.16339357,.19083796,.07527689,−.06959330,−.01887511,.01212213,.10672126,.01195834)
    II (.18406437,.27469999,−.29676691,−.13724926,.17485558,.04800257,−.05218589,−.01084693,.00589661,.10747515,.01142371)
    III(.16227189,.40403143,−.24696375,−.28258317,.17551588,.12017367,−.06341006,−.02105631,.00970263,.08281952,.01755231)
    IV (.10847784,.51357529,−.16781264,−.42171507,.15105543,.18902391,−.07555882,−.02498781,.01022799,−1.70724421,.02710731).
As in S70 check the two endpoints with ε=max(k,0)(b₁−b₀)²/4 added to Z.

**Rational sign details.** At integral center y=2,…,11 and |r−y|≤.5, use G_y=Σ_{j=0}^{17}d_j(r−y)^j, d₁=−y d₀, j d_j=−y d_{j−1}−d_{j−2}. Take d₀,T₀ as nearest multiples of 10⁻¹⁶ to
    α*Σ_{i=0}^{260}e_i,    1−α*Σ_{i=0}^{260}yⁿ e_i/(2i+n),     e_i=(−y²/2)^i/i!,
where α*=α_n except α*₉=.007598900579074908. Errors are <6·10⁻¹⁷ and <10⁻¹⁵ respectively (Taylor remainder ≤60.5²⁶¹/261!, error in α₉ <10⁻¹⁸ before integrating). Then
    |g−G_y|≤.021·17!!·.5¹⁸/18!+6·10⁻¹⁷ exp(5.5+.125)<2·10⁻¹⁴,
by the Fourier Gaussian moment bound as in S70. On the stated segments integral error ≤10⁻¹⁵+.5·11⁹·2·10⁻¹⁴<.00003. Thus use
    L̄=rⁿ(G_y−2·10⁻¹⁴),    Z̄=(R₀−d)·.35378637+d[T₀−∫_y^r s^{n−1}G_y(s)ds+.00003]+ε.

Let J=D⁹, N=D⁸Y so JY=DN, JY′=D N′−2N. For the reduced quadratic multiplied by tJ, a u²−t z u+t c, put
    a=(t−n)JY+rJY′−wtJ L̄,     z=J(Z̄+bY−w(n−1)bL̄/2), 
    c=J[(1+w(t−n+1))L̄+Y−rY′],
    χ=2ha−t z,    E₀=h²a−ht z+t c,   Δ=4ac−t z².
The coefficient inequalities below are by the S66 binomial formula, at degrees 38,38,76,76 respectively for a,χ,E₀,Δ. All segments are intersected with [h,r_max], dropping empty interiors. The a coefficients exceed 3 throughout. 

* At y=2 split [h,2.5] at 2.30,2.30,2.35,2.50 in rows I–IV respectively. On the first portions χ>.28 and E₀>.022 coefficientwise. On the second portions (absent in IV), Δ>.99 coefficientwise.
* Take [y−.5,y+.5] thereafter. At y=6 in rows I,III,IV and y=7 in rows III,IV, χ>2300 and E₀>100 coefficientwise.
* On the remaining intervals for y=3,…,11, the Δ coefficients exceed, respectively,
    1.64, 188, 11000, 132000, 532000, 6500000, 1600000000, 4700000000, 36000000000.
This proves strict positivity for u≥h by the endpoint or discriminant test as appropriate, contradiction.


### Numerical anchors and the remaining high ranks

For the lower radius at the disk/ball comparison, take \(R_0=1.44157\), \(m_0=1-\exp(-R_0^2/2)\), and \(r=1.804492605\). Direct alternating series through degree 28 in the exponent, using \(.7978845608028653558<\sqrt{2/\pi}<.7978845608028653560\), show \(F_3(r)<m_0\) by more than \(3.7\cdot10^{-9}\) and \(\rho_3(r)<\rho_2(R_0)\) by more than \(2.2\cdot10^{-9}\). The true rank-three radius at \(m_0\) is larger than \(r>\sqrt{2}\), where the rank-three radial density is decreasing. Thus the ball profile is still strictly below the disk at \(m_0\), so \(R_0<r_2(\tau_{23})\) by the disk/ball crossing separation. Also \(P/m\le R_0 e^{-R_0^2/2}/(1-e^{-R_0^2/2})<.789225<.79\).

Every rank \(n\ge11\) is excluded at such contacts by the monotone exterior hazard cap [S069](S069-ALL-DIMENSION-DISK-INTERVAL-3256.md). Indeed the rank-eleven radius at pressure \(2/\sqrt{12}\) is \(\sqrt{12}\). Put \(I_k(r)=\int_r^\infty s^k e^{-s^2/2}\,ds\). The recurrence \(I_k(r)=r^{k-1}e^{-r^2/2}+(k-1)I_{k-2}(r)\) gives, after dropping the positive \(945 I_0(r)\),
\[
 A_{11}(2/\sqrt{12})<\frac{20736\sqrt{12}}{50085}<1.435<1.44157.
\]
Therefore no effective rank ≥8 can produce a nonplanar disk departure anywhere on the disk arc. Ranks 3–7 on the remaining segment must be proved separately. The exact replay independently reproduced all eight radial endpoint rows, both covariance quartics, both short-pole discriminants, and verified the three hazard floors. The smallest first-row χ and E₀ exceed .288431 and .0229647; its neighboring discriminant minimum exceeds 1.00417. These are analytic scalar certificates, not a check of finitely many shapes.
