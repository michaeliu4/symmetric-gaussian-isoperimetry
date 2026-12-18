# S078 (Stability S72). Effective rank three on the disk arc down to pressure .712

There is no smooth compact centrally symmetric convex stationary ordinarily even volume-stable rank-three core at a disk departure
    τ₂₃≤m≤τ₁₂,   P=j₂(m),  H=u−b,   .712≤b≤.78,   b≤b₂(m),
provided Q₁≥0 for odd functions as in G27. This condition holds at the dimension-free product minimizers by an extra line, or intrinsically for rank three by Rank's mixed-volume identity (and for unconditional cores by the mirror argument). For b≥.78 use S66 and the earlier high-pressure exclusions separately. This does not cover the low-pressure endpoint near b₃(τ₂₃).

**Angular correction.** In the notation of S66 put G=t−u² and take g(t)=t^{−1/4} in G27.1. This gives
    E[(G/r)(t−4+5G/(4t))]≥0.
Since G²/t≤4(r−u)², we can add to S66's radial average the nonpositive correction w E[((4−t)G−5(r−u)²)/r], w≥0. The choice of a quarter power retains a quadratic in u after clearing the radial density, while charging a smaller radial tilt than g=t^{−1/2}. Thus with comparison pressure d=b+δ and
    L=rρ₃(r),    Z=B₂(d)+d(.5−F₃(r)),
    W=1−wr(t+1)+10w u+w(t−9)u²/r,
we obtain
    0≥E[𝒬/L],    𝒬=[(1−3/t)Y+Y′/r]u²−(Z+bY)u+Y−rY′+W L.
Here P+d(m−.5)≤B₂(d) by the unconstrained disk pressure comparison. The geometric pressure in the drift is still b. On our ranges w<.00224, r≤4.6, u≤r, so W≥1−.00224·4.6·(4.6²+10)>0.

**Input ranges.** [Geometry G069](G069-RANK-THREE-CIRCUMRADIUS-THROUGH-0707.md) and [R072a](R072-MODERATE-RANK-THREE-CIRCUMRADIUS.md) give the circumradius bound 4.6. [Geometry G071](G071-DISK-ARC-SHORT-SUPPORT-TO-THE-LOWER-KNOT.md) supplies the first eight short supports h. The ninth is [S077](S077-RANK-THREE-DISK-CONTACTS-AT-0650.md)'s final h from S66's short support argument interpolating through (.77,.77124) and (.78,.7632), using only b≤b₂(m).

In the following table columns are b₀,b₁,h,δ,ρ,N and the two integers 10⁹ B* giving upper bounds for 10⁹ B₂(d) at b=b₀ and b=b₁ by elementary exponentiation. One can enclose R₂(d) within 10⁻¹⁴ by squaring, then use the alternating exponential sum through order 20 with next-term error.

    0.712  0.715  1.58  0.033  1.62  12  618938400  619375613
    0.715  0.72  1.55  0.031  1.605  12  619083793  619815925
    0.72  0.725  1.525  0.029  1.59  12  619522040  620259334
    0.725  0.73  1.5  0.027  1.58  12  619963384  620705838
    0.73  0.735  1.473  0.025  1.565  12  620407825  621155435
    0.735  0.74  1.45  0.022  1.55  12  620705838  621456884
    0.74  0.745  1.425  0.02  1.54  14  621155435  621911632
    0.745  0.77  1.41  0.018  1.537  14  621608123  625500460
    0.77  0.78  1.38  0.018  1.52  14  625500460  627117186

Take D=(r+2)/4, s=(r−2.5)/D, Y=Σ_{i=0}^N c_i s^i−k(b−b₀). In row order these are the lists 10⁹(c₀,…,c_N,k,w).

    (116985690,119617612,-121822770,-38071903,40440129,5241131,-11126691,28006308,-19701714,-35672766,29636008,12406204,-11416097,119460064,2228141)
    (116846263,119943322,-121500235,-41639102,45603430,23217659,-34590060,-7776410,20557332,-3875583,-1965426,2045140,-1982732,124976972,1820716)
    (116329767,120144766,-121294991,-43761174,50321988,33477541,-53090255,-26412722,48293396,11173908,-20928782,-2420345,2944148,128861823,1359066)
    (115878369,120130280,-120498456,-43770939,47978138,34828608,-50415525,-29198903,46965821,13558392,-20897786,-3146006,3067830,133127577,1172903)
    (116038180,119944596,-121806793,-43264461,48108449,35104787,-47114872,-30571854,41550568,14842651,-17612598,-3504351,2382317,137256136,1637970)
    (116154448,119732836,-121614577,-42994132,44607369,35386731,-39069214,-30901513,33208847,14948331,-13608389,-3506795,1659721,140178606,1825438)
    (115020706,119249886,-120851300,-39500949,50388485,13864929,-76602880,24843216,117108514,-51855349,-103847523,33605344,48304026,-7736072,-9261432,146237060,1152949)
    (114955109,119395381,-120909337,-39409997,48695365,16086066,-68258145,18185321,100183899,-43452086,-86535673,28819728,39596163,-6708963,-7544372,149156268,1229835)
    (110408337,119789171,-118806462,-40170154,41115768,25174215,-51929986,-1707473,77897729,-23867598,-67649500,19656179,30882762,-5060252,-5909826,154872707,585356)

It suffices to check the two pressure endpoints of each row. Indeed the only nonlinear dependence is −u(B₂(d)+bY), concave since B₂″=ρ₂(R₂)/(1+1/R₂²)>.49/(1+1/1.43²)>.31>2k using 1.43<R₂<1.48.

**Reproducible scalar inequalities.** Use S66's Taylor data and error bounds at centers y=1.5,2,3,4. Put L̄=r³(G_y−10⁻⁸) and Z̄=B*+d(.50000015−F_y) as in S66, Taylor polynomial G_y unrelated to the angular variable G. Set J=D^{N+1}, M=D^N Y, hence JY=DM and JY′=DM′−N M/4. Put
    a=(t−3)JY+rJY′+w r(t−9)J L̄,     z=J(Z̄+bY−10w L̄),
    c=J[(1−wr(t+1))L̄+Y−rY′],
    χ=2h a−t z,   E₀=h² a−ht z+t c,   Δ=4ac−t z².
With conservative replacements the expression tJ𝒬 becomes a u²−t z u+t c. By the binomial Bernstein substitution of S66, over both endpoints of all rows, the following simultaneous coefficient lower bounds hold (degrees 38,38,40,76 for a,χ,E₀,Δ).

* a>.036 on all intervals.
* At y=1.5 on [h,ρ], χ>.00028 and E₀>.0000025.
* On [ρ,1.65],[1.65,1.8],[1.8,2],[2,2.5] with y=2, then [2.5,3],[3,3.5] with y=3, then [3.5,4],[4,4.3],[4.3,4.6] with y=4, Δ exceeds respectively
    .00000085, .0000064, .000032, .000080, .0033, .088, 2.45, 10.8, 119.

Thus the corrected polynomial is positive on u≥h, either by slope and endpoint or by the discriminant. This contradicts the corrected integral. This is an analytic certificate conditional on the stated stability and support inputs; it does not presume the conjecture or the projective isoperimetric theorem.

### Short derivation of the geometric angular identity

Let the compact hypersurface have dimension \(\ell=n-1\), \(X=x-u\nu\), \(t=|x|^2\), \(G=|X|^2\), \(\mathcal J=D_\gamma+q\), and \(Q_1(f)=-E[f\mathcal J f]\); for a vector field sum over its ambient components. For smooth radial \(\alpha=\alpha(t)\), choose \(\beta'=-t\alpha'\). The field \(\alpha u x+\beta\nu\) is odd. Use
\[
 \mathcal J(ux)=(2\mathcal A-bI)X,\quad \mathcal J\nu=0,\quad
 Q_1(\alpha ux,\beta\nu)=E[u^2\nabla\alpha\cdot\nabla\beta].
\]
The cross term follows by expanding \(\mathcal J(\alpha ux)\cdot\nu=u^2D_\gamma\alpha+\nabla_\Sigma(u^2)\cdot\nabla_\Sigma\alpha\) and integrating by parts. The ordinary multiplication rule for \(Q_1\) gives the other terms. Then \(\nabla_\Sigma G=2X-2u\mathcal A X\), \(\nabla_\Sigma t=2X\), and \(\operatorname{div}_\gamma X=\ell-t+bu\) yield
\[
 0\le Q_1(\alpha ux+\beta\nu)=E[\alpha^2G(t-\ell-2)+4(t\alpha'^2-\alpha\alpha')G^2].
\]
For \(\alpha=t^{-1/4}\) the ratio of the second coefficient to \(\alpha^2\) is \(5/(4t)\); for \(\alpha=t^{-1/2}\) it is \(3/t\). These radial choices are smooth because the compact convex centrally symmetric core contains a neighborhood of the origin. At an unrestricted-dimensional minimizing contact, prepend one free Gaussian line and use a core odd test multiplied by that free coordinate in ordinary even stability. This justifies \(Q_1\ge0\) without any assumed symmetry beyond central symmetry; the separate intrinsic rank-three proof is [R070](R070-DUAL-BODY-AND-GAUSSIAN-PRODUCT-STABILITY.md) in its strict-convexity scope.

Independent audit: the coordinator and Geometry reproduced all eighteen radial endpoint sets in exact arithmetic; lower coefficient margins include \(a>.0362181,\ \chi>.00028876,\ E_0>.000002595,\ \Delta>8.721\cdot10^{-7}\) across their respective intervals. The independent bounds for \(B_2(d)\), the angular sign, and the hypothesis apertures were checked separately.
