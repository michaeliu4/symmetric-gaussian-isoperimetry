# Outer interval and phase-eight audit — complete assigned checks

## Verdict and boundaries

The **phase-eight compact-contact package passes this private audit**, under the exact smooth compact convex, stationary, even-volume-stable hypotheses, and free-line minimality wherever used. All 215 pressure rows for effective dimensions n=9–47 now have completed exact sign replays. This lane ran the 14 rows for n=9–14 and all supporting aperture/preflight checks; the parent ran the 201 rows for n=15–47. I checked the parent's row markers against the original coefficient arrays, inspected the acceleration and its comparisons, and confirmed contiguous pressure coverage. No failed mathematical sign remains in this package.

This is not a standalone proof of the entire outer interval. The full assertion `I_infinity=J` on `[tau(8,9),1)` also needs the independently assigned phases1–7, off-half attainment/regularity for every minimizer, ordered crossings, and uniform finite-perimeter local cylinder isolation. Those inputs remain explicit in Proposition `out-assembly`. No half-mass value, one-contact theorem, or later strict-deficit exclusion is used to establish the outer phases.

All n in this report are **effective core dimension**, with tangent d=n−1. The source commit is `base-edition`, directory `src/`. The fetched original files and Git blob identities are recorded in `../replays/outer/provenance.json`. Originals were preserved, including superseded diagnostics.

## Delivered source and assembly repairs

`../revision/supplement/outer.tex` gives the outer-arc argument, its exact hypotheses, the finite contact table and the analytic transfers. It uses the shared macros and labels prefixed `out-`. It references the parent's strict-radius lemma `strict-radii`.

All points in `outer-assembly.md` have been implemented:

- Uniform local isolation now quantifies both the quadratic constant and the radius of the neighborhood for a compact radius interval in a fixed ambient space. Approaching minimizers are compared with cylinders of **their own masses**. No uniform-in-dimension local estimate is used.
- The scalar strict-radius input is explicitly `R_j(tau_(j−1))²<j+1` for j2–9, together with the median lower bound. The spectral minimum is a sufficient lower bound when free-coordinate modes are absent.
- Each phase uses the exact all-rank contact assertion on `[tau_k,tau_(k−1))`, with every pressure endpoint included and only the true rank-(k+1) sphere allowed at the lower knot.
- The pressure cap applies only to n≥2. Slabs have unrestricted radius. Terminal slab initialization and its extension to the exact slab/disk knot are separate steps.
- Circumradius derivation begins with the contradiction assumption `R_max≥L_n`. It then puts both poles ±L_n e in the core and proves the whole certified z interval before invoking the polynomial sign.
- The branch majorant `P=j_8(m)≤p_omega` is part of each finite row. Its mass term has expectation `1−p_omega/P≤0`; the zero-mean correction is not a substitute for that inequality.
- V077 uses a genuine moving-center pullback, described below, not an absolute error at an unshifted decimal knot.

The shortest located outer route is `S053/S058 -> S080 -> S094 entire ball arc -> S098 -> S102 -> S107 -> S110 -> S112`. The higher contact dimensions by cylinder rank k are:

| k | Lower mass | Higher n needing finite exclusion |
|---|---|---|
|1|tau12≈.70626|3,4; n≥5 edge hazard|
|2|tau23≈.646214|3–10; n≥11 edge hazard|
|3|tau34≈.617635|4–16; n≥17 edge hazard|
|4|tau45≈.600585|5–22|
|5|tau56≈.589089|6–28|
|6|tau67≈.580719|7–34|
|7|tau78≈.574294|8–40|
|8|tau89≈.569171|9–47; n≥48 edge hazard|

## Completed exact checks

Logs below are relative to `replays/outer/`. Jobs owned by this lane ran sequentially, one CPU each. Current exit status is distinct from archived success lines.

| Check | Scope and actual result | Log |
|---|---|---|
|R121–123a|True8/9 knot;39 pressure/radius rows;197 exterior caps;176 lower-pressure caps;10 supports; exit0|`aperture-current.out`|
|Independent Mills implementation|39 pressure floors, n48 edge and197 exterior caps; integer interval arithmetic; exit0|`independent-mills-current.out`|
|R129/129b|17 refined supports and all39 V81 aperture preflights; exit0|`support-ab-current.out`|
|R129c|All11 refined supports; exit0|`support-c-current.out`|
|R129d|All5 refined supports; exit0|`support-d-current.out`|
|R130|All1126 pressure-grid entries; exit0|`pressure-cap-current.out`|
|Independent strengthened caps|All14 V81/V82 retained-divisor caps;114 repeated R130 entries and168 repeated R123a entries matched; exit0|`stage2-01.out`|
|Supporting field/preflight checks|n21:10, n22–25:48, n39–43:12, n35–38:19, n34:7, n33:7, n26–32 upper:12, lower:43 with hinge tests; all exit0|`stage2-02.out` through `stage2-09.out`|
|V077|n9,2 full pressure rows, all radial cells and curvature vertices; exit0|`v077-current.out`|
|V078|n10,3 full rows, exact spectral comparisons; exit0|`v078-current.out`|
|S097 chi8|n11–14,9 full rows,424560 initial j tests; resumed run exit0|`s097-current.out`, `s097-resumed.out`, `s097-final-status.json`|
|Independent knot and branch anchors|True8/9 radius interval, CDF and density signs, stable radii, curvature and non-knot intercept/slope; exit0|`independent-knot-current.out`|
|Analytic norm and error budgets|All6 n9–14 Fourier budgets,9 S097 coefficient norms,2 V077 complex field bounds; exit0|`stage2-00.out`|
|High-rank transfer|All33 mode/tail/seed bounds, G108/G109 derivative budget,4 G107 field bounds and39 V81 row-specific field bounds; exit0|`high-rank-final.out`|
|V077 angular price|B=.044 spectral endpoint ratios and monotonicity signs; exit0|`v077-price-current.out`|

Independent floor reciprocal margin is >4.97321075765e−8. The exterior-cap minimum slack is >4.51820667177e−6, with Q>.12106546053776. The edge hazard at n48 is <1.279271, below the contact floor1.2804034; analytic edge monotonicity handles **every** larger n. The minimum of the14 strengthened-cap slacks is >.00008706592058. All43 G112 hinge checks have minimum degree10 Bernstein coefficient >16.2441129182.

For S097 the first full strip's304 accelerated matrix products matched the original NumPy integer multiplication exactly. After2 strips had completed, the unfinished computation was stopped and resumed at row index2 with exact FLINT polynomial multiplication;64 nontrivial actual products matched the original convolution. All data, degrees, rational denominators, floors, interpolation, subdivisions and assertions were preserved. The first stopped process had exit143; this was an intentional local acceleration, not a failed sign. The seven resumed strips ended with exit0. The nine final (j,r) depths are `(6,1),(4,0),(4,0),(6,0),(4,0),(5,0),(4,1),(6,0),(5,1)`.

The parent's `../chi8/fast.py` replays all201 n15–47 rows. `../chi8/completion.log` and `../chi8/verify-rows.log` record completion and exact partition checks. My `parent-201-status-check.json` matches every completion marker to its original n,b0,b1,h. `fast.py` replaces rational-polynomial arithmetic and the degree96 Bernstein transform with exact integer polynomial arithmetic. The parent checked transform identities on uneven subdivisions, decimal-to-rational data preservation and a complete representative row against the earlier implementation. I inspected these checks and the unchanged sign logic. The failed exploratory enlarged-tail partition in `../chi8/tailtest.log` is not used by the final `fast.py`.

## Phase-eight scope and exhaustion

| n | Primary comparison and row count |
|---|---|
|9|V077,2, retaining only the exact round tie|
|10|V078,3|
|11–14|S097 chi8,9|
|15–20|V81A/B,39|
|21|V82A,10|
|22–25|V82B/R23/R24/R25,48|
|26–32|G115 upper12 plus G116A/B/C lower43|
|33|G113A/B,7|
|34|G110,7|
|35–38|G109,19|
|39–43|G108,12|
|44–47|G107,4|

The n22–25 curvature inputs comprise40 upper-pressure R130 bounds and8 lower-pressure R123a bounds. R129d is never used below b=.320 or without its prior support floor supplying q>.17. G116's hinge uses a bound on **mean support**, not circumradius. Actual pressure is constant over the core; field choices and spectral-price multipliers are fixed globally on each row. At H=0 or G=0 the unrelaxed curvature terms vanish or the trace bound applies. The finite signs cover the continuous physical domain, including pressure and support joins.

## Moving-center transfer and norms

For V077 row1, h=2.02 and `0<R−R0<10^−60`. Put `kappa=(R−h)/(R0−h)>1`, `r=h+kappa(r0−h)`, `u=h+kappa(u0−h)`. Every actual `h≤u≤r<17.3` maps into the certified reference domain through18.2. The reference reserve is `10^−6 T0`, `T0=(r0−R0)²+r0−u0`. The actual Gaussian uses its true g(R), primitive based at R, p=R^8g(R), and recomputed beta. After removing the linear mass term, the pulled-back remainder and its parameter derivatives vanish to second order at `r0=u0=R0` for all parameter values. Cauchy estimates therefore give an error proportional to T0. In physical coordinates the reserve is proportional to `(r−R)²/kappa²+(r−u)/kappa`. The separate linear error is at most `10^−12 omega u`; the integrated slack is `−10^−9 omega/P`. Consequently omega=0 and r=u=R. An unshifted absolute bound at R0 would not prove this conclusion.

The exact field checks give V077 phi<328, Psi<1, psi<.024 on a conservative complex neighborhood, well below its printed bounds. The radial-field bounds and D_L,D_W<10 give sensitivity comfortably below10^16. The stated total analytic bound10^26 and third Cauchy derivative bound2·10^41 absorb the parameter changes. V078 and S097 have no prescribed double zero; their non-knot errors are absorbed by the checked reserves.

For n15–47, `|L(z)|≤e^4 L(|z|)` on the Cauchy circle of radius2 and the vertical primitive bound give a degree32 remainder <4·10^−18 on half-unit cells. The far-tail substitution starts at14.5; the independent maximum L there is <2.670814·10^−20, and `T≤L/(r²−n)`. The G108 divergence bound is <997452, and the principal gradient/divergence derivative costs are <4.457·10^9 and <1.308·10^9. Both data errors fit the10^−6 reserve, also after G109's doubling.

One bounded explanatory correction is needed: V81's quarter-interval absolute coefficient recipe should use **each row's actual R121 circumradius**, as its certificate does. Artificially extending all rows to r≤29 gives a bound slightly above52, whereas the actual caps give51.15331<52 and all12 size/derivative bounds pass. Keep the actual caps in the explanation, or enlarge that auxiliary coefficient bound to53 with its generous propagated error budget. The enlarged-domain diagnostic remains in `high-rank-transfer-current.out`; the corrected-domain checks are in `high-rank-final.out`.

The local strengthened JS wrappers initially mishandled the numeric pj input before any mathematical sign decision. The correction converts it with the existing rational constructor. The original files and failed diagnostic logs are retained. This was a wrapper error, not a failed source inequality.

## What remains outside this lane

The parent must combine the completed earlier-phase reports with G029, uniform S051, ordered crossings and `strict-radii` before removing the explicit hypotheses of the outer assembly. The local program results do not prove smooth reduction or arbitrary-BV local isolation. No phase-eight finite or transfer check remains running. The source filenames and exact hypotheses should remain integral to the supplement, since integer labels collide.

### Shared tensor, trace and radial identities rederived

The following derivations check the compact-core implications used by the phase-eight tests. The foundational smooth convex core and ordinary even stability remain hypotheses.

Let S=E(nu nu^T), T=E(x nu^T)=EA+bS, B=T^(-1/2) S T^(-1/2), U=tr T and D=(1-Eq)/b. Coordinate drift gives E(xx^T)=I-S+bT. For h=nu-S T^(-1)x, the entries h_i nu_j are even and have zero mean. Summing their stability inequalities gives `Eq-1+b tr(S T^(-1) S)>=0`, hence tr(TB²)>=D. The centered tests (x·v)nu-Tv give `C T²-b(T+TS+ST)>=0`, C=3-Eq. The positive inverse of the Lyapunov operator X -> (S+I/2)X+X(S+I/2) then gives T>=(b/C)(I+2S), hence `T^(-1)<=C/b-2B`. Cauchy and the coordinate covariance give `T^(-1)>=B+B^(-1)-b`. These are exactly S091/S80's two matrix bounds, with b0,b1 inserted in the safe directions. T and S are positive definite in the compact convex full-dimensional core.

For the shifted matrix K=I-zeta B, `tr((T-zeta S)^2)=sum K_i K_j T_ij² <= tr((|K|^(1/2)T|K|^(1/2))²)`. Applying the ordinary trace interpolation between |K|L and |K|G gives the stated scalar upper chord without commuting T and S. At the lower endpoint l, write `z=(D+2/b0-1/l)/2`. Then l(1-zeta z) is affine in l; the square is convex and the remaining nonlinear term is the nonnegative delta/(4l). Thus its maximum occurs where l=g, reducing to the scalar g-tests. The B(U-Uc) and C(D-.4) price terms are affine and do not change this argument. Both spectral endpoint constraints are retained.

The R107/V075 special price follows from the same calculation. With arbitrary comparison radius R, the positive residual matrix is `E[(x-R nu)(x-R nu)^T]=I+(R²-1)S+(b-2R)T`. Its trace is E[G+(u-R)²]. At the upper scalar endpoint g=(z+1/z-b)^(-1), and eta=(R-zeta)/(R²-bR+1), the ratio of `(g(1-zeta z)-eta)²` to the residual diagonal `1-[2R-b-(R²-1)z]g` reduces exactly to `(c z-eta)²/(1-bz+z²)`, c=(zeta+eta)/R. The apparent zero at Rz=1 cancels algebraically. The lower endpoint is again convex after the l substitution, so endpoint bounds on this ratio supply the uncentered-square bound. This proves the implication used by V077's B=.044 endpoint calculation.

R097's angular observable was checked from the interior identity `E_sigma[theta theta^T F_(n+2)(r)]=(mI-PT)/n` and boundary projection `E_sigma[theta theta^T Lt/(nu)]=P(I-S+bT)/n`. Their combination cancels bT. The degree-two spherical harmonic normalization gives exactly `(n+2)P²/(2n)` times the traceless squared matrix norm.

The unqualified **S71** in G105 and related files is **Stability S71 inside S076-ALL-RANKS-AT-LEAST-EIGHT-DISK-CONTACTS.md**, Additional correction, not S071-SHORT-SUPPORT-AT-0665.md. In a T eigenbasis, ordinary stability of `x_i nu_j-T_ij u/U`, summed over j, gives `0<=-b t_i+4 t_i E[x_i nu_i u]/U-(b/U+2E u²/U²)t_i²`. Dividing by t_i, multiplying by U and summing proves `2E u²>=(n+1)bU`. Combining with Et=n-1+bU gives `E[G-(n-1)(1-bu/2)]<=0`. No free line is required for this correction; the separate ux tilt correction does require it. Make this source locator explicit.

Finally, negative Gaussian divergence of F X/L gives exactly M(F)/L; multiplying F by r-u or (r-u)² produces the displayed signed drift terms through grad(r-u)=X/r-AX. Self-adjointness and D_gamma u=H-uq give `E[v(uq-H)+u D_gamma v]=0`, or equivalently the v' A(X,X) form. Since v>=0 and u>0, replacing q by its lower polygon gives the required nonpositive expectation. Thus the scalar comparisons test the correct geometric inequality rather than a pointwise surrogate selected differently at each radius.

### Shorter aperture proof and the geometric meaning of its signs

**R123 does not need R115's retained-kernel lemma.** Use the first-order part of the direct R130 exterior Jensen argument. With q0=d/r², delta=q0-Eq, and g=1/a-I_n(r), it gives `delta J<=g`, where `J=(1/2) integral t²(1+s)^(d-1) exp(-rt-t²/2)dt`, s=t/r. R123's integral Q is smaller: its bracket is `1+(14/3)s+(25/3)s²+(184/27)s³+(11/5)s⁴`, whereas

`(1+s)^5 - bracket = s/3 + 5s²/3 + 86s³/27 + 14s⁴/5 + s⁵ >= 0`.

If delta>=0, delta Q<=delta J<=g. If delta<0, C=3-Eq<3-d/r² and the same reported upper bound follows because all197 tabulated g are positive. This proves `C<=3-d/r²+g/Q` directly. The fresh arithmetic supplies Q>.12106 and the tabulated margins; it also verifies the14 retained-Q refinements. Thus these inputs can be presented through one short exterior Jensen lemma instead of inheriting R115's longer kernel comparison.

For R123a, the already rederived matrix sandwich implies `tr(S T^(-1)S)<=(C/b) sum a(m_i)`, a(y)=y²/(1+2y). Together with `b tr(S T^(-1)S)>=C-2`, this gives `C<=2/(1-sum a(m_i))`. If m is the smallest eigenvalue of S, convexity of a and sum m_i=1 give `sum a(m_i)<=d a(m)+a(1-dm)`. The directional lower bound `t_e>=b(1+2m)/C` and covariance upper `t_e²<=m(1-m+b t_e)` produce the displayed quartic in m. Its translated positive coefficients exclude m<=y*. The function d a(y)+a(1-dy) decreases on [0,1/n], so substituting the strict lower bound y* gives the C cap. This supplies the analytic implication for all176 freshly replayed quartics.

For the R121 circumradius bounds, the correct **Rank R94** source is the Direct support bound in **R093-CHI4-AXIAL-CURVATURE-SUPPORTS-RANKS-5-22.md**, not the later file R094. Its proof extends unchanged to n9–47: assuming for contradiction that the actual circumradius is at least L0 puts both antipodal poles ±L0 e inside the core and gives u>=L0|nu_e|, so z=L0 sqrt(E nu_e²)<=sqrt(n+1). The same matrix sandwich gives `t_e>=b(1+2y)/(3-Eq)`, and coordinate Cauchy gives `t_e²<=y(1-y+b t_e)`. With `Eq>=(z-b)_+²/d`, the function `b² I(I-D_b y)/D_b²` is increasing in b on the required range y<=.08, D_b=3-(z-b)_+²/d, I=1+2y. This gives exactly the necessary quartic used by the39 radius certificates; their strictly positive Bernstein coefficients contradict it. The lower restriction z>b0 follows from L0>3 sqrt3 and t_e>b0/3. The quarter intervals in the script cover the full range, including all endpoints.

For short support, the signed-adjoint identity can be obtained directly. The function sM(s) solves `(sM)' - s(sM)=1`, so Gaussian Gauss-Green gives `E[1-p sM(s)z]=0`. Integrating the surface drift of an antiderivative of a(s) supplies `E[sa-ba z-a'+a'z²]=0`. Pairing D_gamma z=-qz with h(s) supplies the remaining displayed term. Central symmetry lets one restrict to s>=0 without reflection symmetry. On the adverse z<=0 sector, `u<=L sqrt(1-z²)` and convexity give `q<=L²(1-z²)`; on the favorable sector q>=0, or the previously proved lower support supplies the positive q floor. The two charts z=t v and t=z w cover the whole square; division is only by the nonzero squared chart coordinate. Their zero intersection cannot contain the whole boundary of a full-dimensional core. This closes the implication from the exact R122/R129 coefficient signs to geometric lower support bounds.

The compact-core R27 pressure cap also follows from these same inputs. Centered dilation gives `U²(1-Eq)-bU-2Var(u)>=0`; the matrix lower bound gives `(n+2)b<=CU`. Since `Eq>=(U-b)²/d`, `b<=U<=r_b`, and `U[3-(U-b)²/d]` increases on that interval, one obtains `(n+2)b<=2r_b+b`, hence `(n+1)b²<=4`. This also gives bU<=2 used in the radius bound. Every n here is the **core dimension**; adjoining a free line for the ux test does not increment n in any aperture table or matrix inverse.

### Variance prices and the product correction

In the preceding pressure cap n≥2 is essential. No such restriction is imposed on slab radius. For G105 the separate product-stability test is yux on one free Gaussian coordinate. Its y energy cancels the +1 in ordinary stability, and `(D_gamma+q)(ux)=(2A-bI)X`. Summing coordinates gives `E[uG(2KH-b)]≤0`. This is used only for actual dimension-free minimizers; ordinary fixed-ambient stationarity is insufficient.

For G111 choose R≥U and J=d+(R+b1)². Ordinary stability of `log(u/a)`, where `a=exp(E log u)`, gives `b(D−E(1/u))≥E[(1+q)log²(u/a)]`. The pointwise log secant and Cauchy estimate `(u+a)²≤(u+R)²≤J(1+q)` give `D≥E(1/u)+4Var(u)/(b1 J)`. Inserting this into an uncentered spectral upper bound with negative coefficient C is legitimate in the upper direction. After centering u at Uc, the positive remainder is absorbed precisely by `C+Lambda b1 J/(4n)≥0`. The G113B and G116 spectral checks include this corrected feasibility bound.

For G112 the actual row hypotheses h≥R/3 and u≥h imply u/U≥1/3. The inequality `log x≥x−1−(x−1)²` then gives the stated geometric-mean floor a≥A. Retaining the squared Cauchy remainder and the positive fourth-order arctanh term supplies its degree10 hinge inequality. One divides the full nonnegative logarithmic energy by b1 **before** retaining the signed hinge; the hinge alone need not have positive expectation. Every row's eight-subinterval hinge sign and every mean/support restriction was freshly checked.

The rendering of the final section is seven pages using the project's preamble. It was compiled twice and inspected as a seven-page contact sheet and at reading size for the hypothesis, radius and moving-knot pages. No overfull or underfull boxes were reported. The standalone rendering imports the actual parent `strict-radii` cross-reference; the editable section itself keeps the ordinary shared label.
