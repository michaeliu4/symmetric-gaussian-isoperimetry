# S083 (Stability S76). The χ₃-ball contact arc excludes effective ranks 11–14, and both pressure ends in rank 10

Scope: take a smooth compact centrally symmetric convex ordinarily even-volume-stable stationary core of effective rank n with H=u−b, satisfying the [G074](G074-RANK-THREE-BALL-ARC-CONTACT-APERTURE.md) contact hypotheses
    a=τ₃₄≤m≤τ₂₃,   P=j₃(m),   0<b≤b₃(m),
in the usual Gaussian probability normalization. Then n cannot be 11,12,13,14, and if n=10 it is necessary that .53<b<.56. This does not by itself give the ball profile or an arbitrary fixed-dimensional exclusion. The geometric ingredient is a pressure tilt of the rank-three tangent line, paired with a support-affine mixed radial normal test (T90/V57); no strict pinching of every principal curvature is needed.

For S75 above, its M majorant is G70's series majorant with last factor 7/5, i.e. degree 8 in s² with coefficient 7/5·(17!!)⁻¹ at degree 8.

### Geometric signs

Use notation and proof of [T090](T090-RANKS-FIVE-TO-SEVEN-DISK-CONTACTS-TO-TAU23.md), with the following replacements. Write g=αₙ exp(−r²/2), αₙ=2^(1−n/2)/Γ(n/2), L=rⁿg, T=1−∫₀ʳ x^{n−1}g(x)dx, r=|x|, t=r², G=t−u², d=n−1, p=b−λ. Take
    Z=.5286162+p(T−.382365).
Here 0<p≤.604<b₃(a), j₃(a)<.5286162, a<.617635. Indeed G74’s scalar calculation at .6176348 yields j₄−j₃<−1.38·10⁻⁹, j₃<.528616195, b₃>.60627. By concavity, P+p(m−a)≤j₃(a). Radial projection gives E[u/L]=1/P and E[Tu/L]=(1−m)/P, so E[(L−Zu)/L]≤0.

Set M(f)=[1−bu+(1−n/t)u²]f−G f′/r. The T90 transfer with Y+(3−u)η in place of Y+(2−u)η gives E[min_K C_K/L]≤0 where
    K=0 or 1/(2d),   ℓ=(1−2K)/(d−1),
    C_K=L−Zu+M(Y)+(3−u)M(η)+Kη H G
        + L {v[ℓu H²−H]+u[(d−t+bu)v′/r+(G/t)(v″−v′/r)] + w[G−d(1−bu/2)]}.
Indeed η HG K and L v u H²ℓ arise by the two tangent lower bounds for q=tr A² in T90, with η,v≥0. The last w≥0 term uses S71's trace 2E u²≥(n+1)b E u. We exhibit radial fields making both C_K strictly positive. The table covers all stated pressure ranges by G74, R27 and S59. For h≤u≤r≤r*, short supports h follow from [S082](S082-BALL-ARC-SHORT-SUPPORT-USING-PHYSICAL-NORMAL-RANGE.md). For long supports use [R086](R086-BALL-ARC-LONG-SUPPORT-RANKS-10-13.md) for n=10–13. For n=14 the R71 quartic at y=.06−z has ascending coefficients above (.00964,18.4,426,3624,43756) for b₋=.489; thus r²≤15/y<250 with y the minimum eigenvalue of Eννᵀ.

    row n   [b₀,b₁]      h     r*    λ
     1 11   [0.502,0.530]  2.15  12.9  0.20
     2 11   [0.530,0.550]  2.00  11.8  0.10
     3 11   [0.550,0.578]  1.79  11.8  0.00
     4 12   [0.497,0.530]  2.15  13.2  0.20
     5 12   [0.530,0.555]  1.92  13.2  0.05
     6 13   [0.493,0.535]  2.08  13.4  0.20
     7 14   [0.489,0.517]  2.15  16.0  0.20
     8 10   [0.507,0.530]  2.15  12.6  0.28
     9 10   [0.560,0.570]  1.86  11.8  0.00
    10 10   [0.570,0.604]  1.64  11.8  0.00

Use D=(r+4)/4, s=(r−4)/D, J=D¹³. The following integers divided by 10¹⁰ give the coefficients of Y₀,v,η in ascending powers of s, then k,w. Set Y=Y₀−k(b−b₀).

    1 Y  1932240080 2779542944 -5358429680 1649764421 3740078082 -4899093670 2202331569 2393505723 -3457073136 588016407 977768418 -534220914 80133098
      v  22531015 96239187 -97560995 -489663685 372478960 342161542 -176676510
      η  284325178 665341860 -821224637 -1466022232 2983119256 1520310073 -5270252286 76543759 4066335553 -1397395791 -975730275 661164690 -106423708
      k,w  989056199 21643552
    2 Y  1651758334 3023293571 -6207645275 1970991856 6258833410 -6655074777 -1128402124 4929006348 -1545306115 -1135861182 691688387 -40032792 -22790240
      v  27788026 186225864 152662609 -597116912 85939260 277048946 -101501829
      η  207436977 669250364 -323714513 -1876852212 1297447084 2805983080 -2619768797 -1697013228 2223873314 -26422599 -599641559 204067739 -17224739
      k,w  1490176545 37222744
    3 Y  1320912243 3551639950 -7145296192 1636852708 8730433306 -7066589011 -4194154620 6074662527 252317120 -2162742807 378254397 277276778 -80033661
      v  14983252 180696678 477705501 -490586219 64587325 208651438 -96201067
      η  133825531 620377214 182348109 -1919382672 -290735077 3220577881 -298508854 -2588514340 679673063 853767753 -305691895 -88079893 36034988
      k,w  1253520579 69148137
    4 Y  1708585713 3892935478 -6222934895 53358515 7078717931 -6014470877 -675699928 5341746226 -3444057334 -572315361 1482732113 -581343601 73687865
      v  13622443 102649922 42458630 -645461131 251239385 447831052 -155869160
      η  217772280 777106281 -328484485 -2448600445 1894063197 4386649467 -4939387312 -3044477332 5277078842 -552819681 -1692433316 831288088 -117926817
      k,w  980024263 26415726
    5 Y  1209427413 4545299027 -7203716698 -860692198 10551986268 -5487688835 -5940301343 5968214173 428897145 -1975092825 451062774 128253590 -42413149
      v  6151546 101901449 365497101 -673733439 21804135 317137050 -103977986
      η  122249130 657074200 380924540 -2103510645 -661664757 3845763755 -493303071 -3100710477 1466444967 601833622 -552100897 108682462 -2663488
      k,w  1330617256 55467299
    6 Y  1374515719 5281844641 -6713388435 -2878810885 10328925470 -4569691001 -4731781870 6439555520 -1863918725 -1508113228 1369841881 -400467873 40399872
      v  2896468 61169905 282341886 -763895621 259696286 506880468 -228751913
      η  157425102 774574206 198506028 -2697653406 378012732 5617213960 -3338872726 -4797664879 4983302472 152478429 -1788468806 751998924 -97997481
      k,w  963743694 36779932
    7 Y  1007916105 6335417189 -5785215180 -6846441086 12258909757 -670025123 -9991280570 7406977623 254427280 -3058111471 1732489848 -408964297 35828150
      v  365108 18665821 361163314 -809613992 13471799 606810250 -134718008
      η  105250734 730773560 875791038 -2588973050 -2520047037 7038073367 977857346 -9205009889 4574742392 2360578084 -2841663974 931121980 -105048071
      k,w  1270113712 39012329
    8 Y  2284017842 1819598544 -4322045524 1592161022 2312936235 -1751131282 547027408 -19683272 -652942166 449173358 24465597 -78950286 14640300
      v  19357463 28796871 -159830105 -150434674 392345211 116384428 -122950308
      η  377835492 455072034 -974860555 -31269023 2109582709 -1402270281 -2343287401 1926725689 1061246916 -1108889723 -20127456 193059333 -39397375
      k,w  913570245 9989840
    9 Y  1549832208 2252676949 -5839118705 3428915424 4739281223 -6743162901 -333209770 4184565281 -1134644543 -1032579221 432600407 73734478 -38836846
      v  49564573 323721849 423766973 -344319577 124947685 160960509 -108324325
      η  188103733 576450801 -276744696 -1466757054 926780455 1895215136 -1561127612 -1043299447 1081060677 106125890 -251588222 33964657 6465796
      k,w  1266545279 58930829
    10 Y  1511977609 2385587506 -6090118048 3606334743 5071974514 -7076771287 -885180627 4652105799 -789905325 -1364622059 403950896 149192935 -54273140
      v  33472830 272187240 469209366 -347633136 136657898 120590353 -91454079
      η  179118087 607860333 -197153295 -1706064551 647416702 2450641864 -1102306572 -1692383746 811712882 506370325 -250796932 -52395066 26495669
      k,w  1247626151 76005463

### Rational sign verification

For each row take integral y=2,…,16, intersect [y−.5,y+.5] with [h,r*] and omit empty interiors. For y≤6 bisect the **resulting** interval into equal halves. Set
    c*=.79788456080286535587989211986876373695171726233,
    α*=1/384, c*/945, 1/3840, c*/10395, 1/46080   for n=10,…,14,
    e_i=(−y²/2)^i/i!, d₀=round₃₈(α*Σ_{i=0}^{500} e_i),
    T₀=round₃₈(1−α*Σ_{i=0}^{500} yⁿ e_i/(n+2i)),
    G_y=Σ_{j=0}^{31} d_j(r−y)^j, d₁=−y d₀, j d_j=−y d_{j−1}−d_{j−2} (j≥2),
where round₃₈ means nearest multiple of 10⁻³⁸. The relative normalization error is below 10⁻⁴⁶ (e.g. by Machin's series for π); 128⁵⁰¹/501!<10⁻⁷⁷. Thus d₀,T₀ differ from g(y),T(y) by less than 10⁻³⁸. The Gaussian characteristic function bounds the degree-31 Taylor remainder and hence
    |g−G_y|≤.00261·31!!·.5³²/32!+10⁻³⁸ exp(8+.125)<10⁻²⁹.
Use L*=rⁿ(G_y±10⁻²⁹) and Z*=.5286162+p[T₀−∫_y^r x^{n−1}G_y(x)dx+10⁻¹²−.382365]. Indeed 10⁻³⁸+.5·16¹³·10⁻²⁹<10⁻¹². In both K cases and at both b endpoints define
    δ=(b₁−b₀)²/4,    P_K=C_K(Z*,L*)−δu(k+L*ℓv)−10⁻⁶.
Use both signs for L*, since the expression is affine in L. The chord correction in δ pays the interpolation in b before any Taylor replacement: the true leading coefficient is u(k+Lℓv)≥0. In particular no positivity is needed of the lower approximation L* in the far tail.

On each resulting interval [l,r₁], let
    B_i(F)=Σ_{j=0}^i [x^j]F(l+(r₁−l)x) binom(i,j)/binom(64,j),   0≤i≤64.
All B_i(Jη), B_i(Jv) exceed .0000097 B_i(J). Define the cubic coefficients
    A+Bξ+Cξ²+Eξ³=B_i(t J (1+ξ)³ P_K((h+rξ)/(1+ξ)))/B_i(tJ).
As in T90, derivatives use D^{m+1}f′=D(D^m f)′−mD^m f/4; tJ clears denominators (rⁿ clears the lone r⁻¹ residual in the Jv′ term). Degrees are at most 64. Direct binomial expansion gives the following simultaneous strict lower bounds, with the last column needed only for min(B,C)<0 and Δ=B²C²−4AC³−4B³E+18ABCE−27A²E²:

    row   A         E         −Δ
     1   .000972   .000972   2.90·10⁻⁸
     2   .000206   .000226   6.76·10⁻⁹
     3   .001917   .002104   5.35·10⁻⁷
     4   .002059   .002059   1.88·10⁻⁷
     5   .002377   .002631   6.96·10⁻⁷
     6   .004005   .004468   1.29·10⁻⁶
     7   .007494   .008461   6.39·10⁻⁶
     8   .001070   .001138   1.22·10⁻⁸
     9   .000139   .000151   7.90·10⁻⁹
    10   .000747   .000813   1.82·10⁻⁷

Each cubic is positive for ξ≥0, by nonnegative coefficients or a sole real root necessarily negative. At infinity use E. Bernstein reconstruction, the Taylor bounds and the pressure chord now give both C_K>10⁻⁶ everywhere, contradicting the geometric transfer.

Rank independently reproduced all ten pressure/endpoints/sign rows with exact rational or integer arithmetic. The coordinator independently verified the geometric transfer, Taylor error and knot bounds, R086 moment and support polynomials, n=14 covariance quartic and a separate exact replay of the first three full rows. The [full arithmetic supplement](S083-rational-sign-replay.md) stores the literal computation and output. This does not exclude rank ten when .53<b<.56 or resolve the whole ball arc.
