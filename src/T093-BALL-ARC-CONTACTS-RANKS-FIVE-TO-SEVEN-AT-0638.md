# T093. Exclude essential ranks five through seven at rank-three ball contacts for larger mass at least 0.638

Use the contact setting of [G074](G074-RANK-THREE-BALL-ARC-CONTACT-APERTURE.md). Equations below labeled T90 refer to the mixed radial-normal identities of [T090](T090-RANKS-FIVE-TO-SEVEN-DISK-CONTACTS-TO-TAU23.md), whose radial benchmark is replaced here. Rank's R85, R80, R75 and R73 support apertures are archived as [R087](R087-BALL-ARC-LOW-PRESSURE-POLES-RANKS-FIVE-TO-NINE.md), [R083](R083-LOW-PRESSURE-RANKS-FIVE-TO-SEVEN-SUPPORT.md), [R080](R080-LOWER-ARC-RANK-FOUR-FIVE-SIX-SEVEN-SUPPORT.md) and [R079](R079-LOWER-DISK-ARC-LONG-POLE-BOUNDS.md). The short-support input S74 is included in the [support appendix](S086-BALL-ARC-SUPPORT-APPENDIX-AT-0638.md). The centered xᵢν tensor estimate is already in [G029](G029-OFF-HALF-FINITE-ATTAINMENT.md); the diagonal Cauchy estimate is detailed below. Read the [exact replay](T093-rational-sign-replay.py) and [reproduced output](T093-rational-sign-replay.out) alongside this note. Rank independently cold-read the angular reduction. The coordinator rechecked the mixed expansion, pressure interpolation, all ten tensor rows with outward arithmetic, and ran all 42,292 angular cubic rows in Python, reproducing the displayed margins.
 
## T92. Two angular frequencies compared with the shape tensor

Take a smooth compact centrally symmetric convex stationary core in essential rank n, ordinarily stable for even volume-preserving variations. Use outward normal ν, A=Dν, u=x·ν, H=tr A=u−b, q=tr A², t=r²=|x|², X=x−uν, G=t−u², and d=n−1. Let m denote its Gaussian mass, P Gaussian perimeter, E normalized Gaussian boundary average and σ probability on the sphere of directions. Set
    L=rρₙ(r), T=1−Fₙ(r), S=E xνᵀ, U=tr S=E u, a=‖S−UI/n‖²_F.
The angular calculation first only needs a smooth centrally symmetric convex body with interior; its radial function r is smooth and u>0. Put
    f=F_{n+2}(r)=1−T−L/n,    v₀=1.2(Fₙ(r)−m*),    g=f−c+3v₀.
Here m*, c are constants to be chosen later, and F, ρ are chi distribution and density. Overbars denote σ-means. By radial projection and Gaussian integration by parts,
    Eσ h=P E[uh/L],    |∇σr|²=tG/u²,
    n Eσ[f θθᵀ]=∫_body xxᵀ dγ=mI−PS,    f̄=m−PU/n,    Eσ Fₙ=m.
In particular S is symmetric, and the second spherical harmonic projection of f is
    Π₂ f=−(n+2)P θᵀ(S−UI/n)θ/2,    ‖Π₂ f‖²=(n+2)P²a/(2n).
These constants follow from Eσ θᵢ²θⱼ²=(1+2δᵢⱼ)/(n(n+2)). Evenness gives the angular estimate
    Varσ(g) ≤ Eσ|∇σg|²/[4(n+2)] + γ ‖Π₂g‖²,    γ=(n+4)/(2(n+2)),
because the degree-two and degree-four eigenvalues are 2n and 4(n+2). Combine it with
    ‖Π₂g‖²≤4(‖Π₂ f‖²+3 Varσ(v₀)),    r g′=L(t/n+3.6).
Thus
    Eσ[g²/4−3γv₀²−(G/u²)L²(t/n+3.6)²/(16(n+2))]
       ≤ ḡ²/4−3γ v̄₀² + P²(n+4)a/(4n).                                          (92.1)
More generally replace 3 by any α>0 and 4 in the *variance weights* by 1+α. This keeps the low angular frequency under control by the actual shape tensor rather than treating it as an arbitrary mode. The factor 1.2 is adjustable. This synthesis uses the same harmonic principle as V60 but keeps the degree-two obstruction separately; no assumption of an extra stable coordinate.

### Aperture and the cost of the tensor

Now fix n=5,6 or 7, m∈[.638,τ₂₃], P=j₃(m), 0<b≤b₃(m)=r₃(m)−2/r₃(m). The following rows give pressure endpoints, short and long radii, a trace node ℓ₀ and an affine majorant with coefficients p₀,p₁. In row order:
    
    n   b₀     b₁     h     r*    ℓ₀       p₀           p₁
    5   0.62   0.646   1.65   9.4   0.261   1.2134427   -0.5018573
    5   0.646   0.672   1.65   8   0.275   1.2584454   -0.5189464
    5   0.672   0.697   1.65   7   0.289   1.302746   -0.5353351
    6   0.606   0.632   1.65   9.8   0.263   1.1163537   -0.4147472
    6   0.632   0.652   1.65   9   0.277   1.1430005   -0.4251429
    6   0.652   0.672   1.65   9   0.289   1.1759601   -0.437469
    6   0.672   0.697   1.65   9   0.301   1.2262639   -0.455707
    7   0.594   0.62   1.65   10   0.266   1.0194444   -0.3459483
    7   0.62   0.646   1.65   9   0.281   1.0616563   -0.3621909
    7   0.646   0.697   1.65   9   0.296   1.1896499   -0.4068836

S59 and the increasing hazard give Aₙ(b)≥P/(1−m)≥j₃(.638)/.362>1.42436, where Aₙ(x) is the chi hazard at (x+√(x²+4d))/2. The values A₅(.620), A₆(.606), A₇(.594) are respectively <1.42390, 1.42433, 1.42392. Also .67020<b₃(.638)<.67021, .51561909<j₃(.638)<.51561910 and b≤.697. These constants and the estimates below follow directly using .6462137<τ₂₃<.6462138, 1.78847620<r₃(.638)<1.78847621, 1.804493<r₃(.646214)<1.804494, expanding e^{−r²/2} through term 48 with error bounded by the next term and integrating termwise for F. The radii in the table and the bound
    3−E q < Bₙ,   (B₅,B₆,B₇)=(2.662, 2.586, 2.514)
use the pressure-only estimates R85, R80 and R75, splitting the n=6 strips at .657 and .687 and using R73 above .687. All long radii are ≤10, so S74 gives h≤u≤r≤r*. These inputs are required only within their ordinary even-stable compact scope.

Write (U₅,U₆,U₇)=(2.15,2.37,2.58) and U*=Uₙ. Then
    a ≤ p₀+p₁U−(U−U*)²/n.                                                      (92.2)
Indeed use R88.a,b (Rank) at the weaker Bₙ bound. For clarity, diagonalize S, with eigenvalues tᵢ and mᵢ=Eνᵢ². The centered xᵢν test of R71 gives (3−Eq)tᵢ≥b(1+2mᵢ), and tᵢ²≤mᵢ(1−mᵢ+btᵢ) by coordinate drift and Cauchy. Hence tᵢ>0 and
    mᵢ≥F(tᵢ),   F(z)=(1+b₁z−√((1+b₁z)²−4z²))/2.
On every row ℓ₀>b₁/(4−b₁²), b₀(1+2F(ℓ₀))/ℓ₀>Bₙ+.004, 1+2F(ℓ₀)−2ℓ₀F′(ℓ₀)>.84. Because F″=2[(1+b₁z)²−4z²]^{-3/2}>0 this gives tᵢ≥ℓ₀. And F″ is increasing from ℓ₀ onwards. Set τ=.6,
    C=[F(ℓ₀)−F(τ)−F′(τ)(ℓ₀−τ)]/(ℓ₀−τ)².
Taylor's integral remainder gives F(z)≥F(τ)+F′(τ)(z−τ)+C(z−τ)² on [ℓ₀,1/(2−b₁)], including the endpoint by continuity. Sum over i and use Σmᵢ=1. This gives (92.2), since
    p₀ > [1−nF(τ)+nτF′(τ)]/C−nτ²+U*²/n,    p₁ > −F′(τ)/C+2τ−2U*/n.
Each last margin exceeds 1.9·10⁻⁷, by substituting the row values and bracketing each F radical by consecutive multiples of 10⁻¹² using squared comparisons.

Set m*=.6421, P*=.51286, c=m*−P*U*/n. Then .510≤P≤.51562, |m−m*|≤.004114 and
    ḡ=4.6(m−m*)+(P*−P)U*/n−P(U−U*)/n.
In (92.1) divide by P, discard −3γ v̄₀² and use (92.2). Complete the square in U−U*: the positive excess over .516(n+4)(p₀+p₁U)/(4n) is at most
    (4.6·.004114+.00286·.43)²/[.510(4−4/9)] < .00024.
Here p₀+p₁U is nonnegative by (92.2); the extra factor .516 upper bounds P. Finally, with z=2.35 define the cubic
    J₃(u)=G/u + r(u−h)(r−u)(u−z)²/(h z²u).
The apparent pole at u=0 cancels and J₃≥G/u on [h,r]. It matches G/u at h and r, with double contact at z when z is in the interval. The angular result is
    E[D/L]≤0,    D=u(g²/4−3γv₀²)−J₃(u)L²(t/n+3.6)²/[16(n+2)]
                    − L[.516(n+4)(p₀+p₁u)/(4n)+.00024].                         (92.3)
This is a cubic in the support u. Its derivative-free comparison is valid after integration and is not a pointwise restriction on a single radial trajectory.

## T93. Rank 5–7 contact exclusion at m≥.638

Under the hypotheses of T92's aperture, no such contact exists. This is not a pointwise profile comparison obtained without a contact argument.

Use the same mixed-curvature calculation as T90, adding the angular test (92.3). To avoid confusion, v denotes the T90 radial multiplier, distinct from v₀ in T92. Set
    p=b−λ,      Z=.51561910+p(T−.362),      M(f)=[1−bu+(1−n/t)u²]f−G f′/r.
Since p≤.6702<b₃(.638) and m≥.638, j₃(m)−p(1−m)≤j₃(.638)−.362p. This gives E[(L−Zu)/L]≤0 by radial projection. For w, a₀≥0 define
    C_K=L−Zu+M(Y)+(2−u)M(η)+Kη H G
        +L{v[ℓuH²−H]+u[(d−t+bu)v′/r+(G/t)(v″−v′/r)]+w[G−d(1−bu/2)]}
        +a₀ D,
    K∈{0,1/(2d)},   ℓ=(1−2K)/(d−1).
As in T90 the mixed correction is obtained by integrating −divγ((Y+(2−u)η)X/L), uDγv−vDγu, and bounding the normal curvature along X jointly with q, while w uses S71 and a₀ uses T92. Thus E[min_K C_K/L]≤0 if v,η≥0. The following data give C_K>0 in both cases.

### Exact scalar stencil

In each of T92's ten rows use x=(r+2)/3, s=(r−2.5)/x, J=x¹³. Each tuple below is divided by 10¹⁰ and gives
1. the ascending coefficients in s of Y+k(b−b₀), degree 12;
2. those of v, degree 5;
3. those of η, degree 12;
4. k, λ, w, a₀.

```
1:
  (603025057,3355261558,-2920234190,-1785947073,7164932981,-6165428268,-5365604820,11319368106,-1427641379,-7875962018,6361906820,-1951618103,213420195)
  (5487991,90976500,339992550,-573652212,-596885056,758383476)
  (48946884,430235367,898078700,-1383921123,-4114455120,5637788046,8162551426,-15879283780,210029112,14705964316,-11847987490,3805258018,-449472465)
  (1613141341,711752475,0,1246154564)
2:
  (405567091,3253678424,-2506946681,-3042691950,6855852431,-2170894684,-6548707010,4934445156,3266949622,-3333044900,-1171081184,1738003484,-423421443)
  (3331489,73530139,418210557,-261511893,-692679784,481528210)
  (22598035,232163089,609436151,-545718045,-2643439183,2208602680,4851066675,-5827805941,-1182788825,2387578022,1350462554,-1792323420,437162499)
  (1986937544,374865932,0,1574350411)
3:
  (288732368,3322244681,-2536849362,-3613189271,7577245798,-1550353700,-7751911554,3795317027,5613895465,-2508973582,-4738196670,4163430960,-958949295)
  (1258477,45785615,481113365,-200101794,-793748728,499520591)
  (11049707,152313511,577335533,-88729561,-2539225164,330548753,5117705326,-777134288,-5452647412,-2500145151,11143231404,-7506626137,1592989140)
  (1800533151,268000000,0,1618781765)
4:
  (297417649,4633448619,-1615590324,-4976996017,6032655930,-731486405,-8179382917,9662124035,111372087,-7228837161,5309570028,-1558955304,165407562)
  (929168,-36611582,452298789,-426575427,-558644249,581592568)
  (30474993,364603127,1272799738,-44160106,-5827778861,1118495300,15126493761,-15058986698,-3543414931,12697431470,-7386237691,1709364479,-126701673)
  (1275010066,1596273356,0,865392085)
5:
  (22625855,3572126415,-1094904250,-4138252643,5308506662,530537173,-9334754024,6589216147,5931762493,-10025018637,4773929703,-762521124,-8467070)
  (144348,-5715267,243638988,-193853505,-480408032,448291186)
  (14531558,175791342,626090828,-96902702,-3424224525,1388864874,12080169531,-15209356998,-5867817141,22710723080,-17101828947,5537231199,-676493697)
  (1910849558,727362210,0,1838399132)
6:
  (-204376350,3814327888,-730090740,-5266410505,5052157999,2669402022,-9609639954,4167988450,7226248176,-9016882774,3558030477,-330185235,-61469804)
  (1282445,-37862784,323405412,-53418284,-597115263,369221606)
  (5335823,102100595,593986262,473644468,-3420777767,-580588823,12993347753,-12425127087,-8421031042,21885965208,-15187894829,4671692124,-546443182)
  (1969449086,270000214,14593592,1705142842)
7:
  (-294769002,4199371297,-471472302,-6610945023,5200078430,4438148411,-9568192588,1571533843,7949756824,-6627018828,1137024562,577879074,-185934966)
  (4357730,-83995500,426829186,45829412,-784225214,413489110)
  (2598689,71029152,606412251,984223391,-3123467055,-3007240542,12087368023,-5770685626,-10734373112,15087731801,-7502485533,1550419301,-89541114)
  (1741586136,268000000,25215001,1443324956)
8:
  (-124066491,5326401187,1091628571,-7432422248,1610427579,4885910690,-5914689661,3030839176,2570184484,-5062816480,2952426402,-715939577,55941324)
  (12365672,-156617696,549737545,-188977094,-676097598,460167418)
  (12971028,226957360,1218614085,1249443807,-4520563754,-4521320698,14201158410,-4219995515,-9951597761,8690277287,-1614768978,-574449852,186013853)
  (1085669536,2434025244,0,624052551)
9:
  (-694512177,4674578943,2149486401,-8811391814,373654075,10928990033,-6089052036,-8963702897,11589877270,-894879453,-5130541438,2990794244,-525227679)
  (23822936,-216691999,479425849,276083516,-1000838243,459906311)
  (154054,-6969558,289022275,1852625443,-208159905,-9399864582,7854322906,11144416299,-18265735007,4666483947,5254265102,-3640254226,665118504)
  (1777627001,727073644,20073579,1287241565)
10:
  (-1197144296,5592719444,4368632449,-11883078608,-3084745521,14763579074,-1620339955,-11944403868,4655470668,8030343179,-9058048200,3629944459,-534503602)
  (58664334,-430001450,674785020,779706502,-1433201464,486865086)
  (4077526,-63831089,24105165,2303149746,1651744295,-9834451954,2814328826,9686340116,-1767515847,-14526125058,15200752486,-6117466524,904867540)
  (1412781739,268000000,50787685,453011358)
```

At b=b₀ and b₁ subtract u(k+Lℓv)(b₁−b₀)²/4 and 10⁻⁶ from C_K. The b² coefficient is exactly u(k+Lℓv), nonnegative for the true L. Hence nonnegativity of these corrected endpoint tests suffices. Here D has the fixed data of the entire row and is independent of b. Each row has 0≤w,a₀,k≤1 and b₁−λ≤.6702.

Use radial cells cut at all of 2, 2.5, 3, 3.5, 4, 4.5, 5.5, 6.5, …, 9.5 strictly inside [h,r*], with actual midpoint y of each resulting cell. To form the radial polynomials, take
    a*=.797884560802865355879892119868763736951717262329869315331851659,
    cₙ=a*/3, 1/8, a*/15 respectively,
    eⱼ=(−y²/2)^j/j!,   d₀=round₄₀(cₙ Σ_{j=0}^{319} eⱼ),
    T₀=round₄₀(1−cₙ Σ_{j=0}^{319} yⁿ eⱼ/(n+2j)),
    d₁=−yd₀,    j dⱼ=−ydⱼ₋₁−dⱼ₋₂ (j≥2),   G_y=Σ_{j=0}^{27} dⱼ(r−y)^j.
Here round₄₀ means nearest multiple of 10⁻⁴⁰. Replace L and T, everywhere including in (92.3), by
    L*=rⁿG_y,    T*=T₀−∫_y^r z^{n−1}G_y(z) dz.
Use L* and T* only in this sign check. The initial errors at y are <10⁻³⁹ by the alternating remainder, 50³²⁰/320! and |a*−√(2/π)|<10⁻⁶² by the Machin series. Indeed the finite sum for T₀ is a truncated integral of the exponential. By the Gaussian characteristic function and propagation of the initial normalization error,
    |G_y−ρₙ(r)/r^{n−1}| ≤ .27·27!!·.5²⁸/28!+10⁻³⁹ exp(5+1/8) < 10⁻²⁴.
Consequently |L*−L|≤10⁻¹⁷ and |T*−T|<10⁻¹⁸. The endpoint numerator changes by <10⁻⁸: on these ranges |s|≤1.875, |s′|<1.02, |s″|<.56, |v|<100, |v′|<200, |v″|<500 from the coefficient rows (or direct substitution with each coefficient ≤2 in absolute value before differentiation for a coarser bound). Also L<2 by its maximum at √n, |J₃|<10⁴ directly from its formula with u≥1.65, |g|<6, |v₀|<1; substituting into the L,T terms suffices. In particular neither D/L nor M(f)/L is ever evaluated with the polynomial approximation in a denominator.

For the resulting corrected numerator C* on each cell [l,r₁] put
    Bᵢ(f)=Σ_{j=0}^i binom(i,j) [z^j]f(l+(r₁−l)z)/binom(96,j),   i=0,…,96.
The derivative convention of T90 applies with J=x¹³, namely x^{m+1}f′=x(x^m f)′−m x^m f/3. The polynomial tJ clears all radial denominators, since factors rⁿ in L* cover the last 1/r in the v′ term. Use
    A+Bξ+Cξ²+Eξ³ = Bᵢ(tJ(1+ξ)³ C*((h+rξ)/(1+ξ)))/Bᵢ(tJ),
after substituting for u, and use Δ=B²C²−4AC³−4B³E+18ABCE−27A²E². All radial degrees are ≤96, including those of the L*² terms. Direct binomial expansion gives the simultaneous lower bounds
    Bᵢ(Jv), Bᵢ(Jη)> .0000099 Bᵢ(J),
    min(A,E)>.000509,      −Δ>5.74·10⁻¹⁰ when min(B,C)<0.
The attached rational replay, T93.py and T93.out, supplies each row separately. Both A and E are positive, so each cubic is positive on ξ≥0 by its nonnegative coefficients or by having only one real root, necessarily negative. At ξ=∞ use E. Bernstein reconstruction, the Taylor margin, and pressure interpolation give strict positivity, contradicting the geometric transfer.

**Audit boundary.** The reduction is geometric and analytic, with a finite scalar coefficient check of substantial size. This is not a search over shapes, but the sign stencil is long; a shorter analytic comparison remains desirable. It does not cover [τ₃₄,.638) and by itself gives no result for other essential ranks.
