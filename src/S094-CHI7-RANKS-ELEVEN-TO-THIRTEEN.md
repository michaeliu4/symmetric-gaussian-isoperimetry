# S94. Shifted spectral trace and support-dependent angular transfer on the seventh arc, effective ranks 11–13

**Restricted scope.** A smooth compact centrally symmetric convex ordinarily even volume-stable Gaussian stationary core, $H=u-b$, cannot satisfy
\[
 \tau_{78}\le m\le\tau_{67},\quad P=j_7(m),\quad b_{\min}(n)\le b\le b_7(m)
\]
in the following ranks. The floors are G101 contact hypotheses; arbitrary fixed-ambient minimizers are not covered. The geometry is V71–V74 and V67, as in V76. The remaining proof uses nontrivial exact scalar certificates, not a computer-free comparison.

    n b_min    radius cap   R       Uc    U*    Dmin
    11 .36127      18.7    3.348    3     3.38   .29
    12 .35667      19.8    3.5      3.2   3.54   .28
    13 .35261      20.8    3.645    3.35  3.68   .27

Use $d=n-1,\ \beta=R-d/R,\ \mu=.355,\ \zeta=.4$, and V75–76 anchors $a=.57429374,\ p=.54973359,\ \bar p=.549734,\ \sigma=.38866305$. The centers R are arbitrary constants here, not exact mass or pressure matches. Write $\omega=m-a,\ W=F_n(r)-a,\ L=r\rho_n(r)$. By the endpoint and derivative bounds of V75, $0\le\omega\le .00643,\ \omega\ge .29(b-.38867)_+$ and $P\le p-(\sigma+10^{-9})\omega-3\omega^2/2$. R117–119 apply because $P/m\in[.94221,.95724]$ and $P/(1-m)>1.2913448$ by G101 and monotonicity. In particular $h\le u\le r\le$ radius cap, $\omega\ge\omega_0$, and $3-Eq\le C_*$:

    n    b0        b1      h      ω0      C*
    11  .36127    .38     2.21     0     2.175
    11  .38       .39     2.13     0     2.210
    11  .39       .41034  1.96    .00038 2.283
    12  .35667    .39     2.13     0     2.220
    12  .39       .41034  1.96    .00038 2.292
    13  .35261    .39     2.13     0     2.228
    13  .39       .41034  1.96    .00038 2.300

As in V76, replace the degree-two variance by a price **after averaging**. Here $U^2\le d+bU$ gives $U\le U_*$ and $D=(1-Eq)/b\ge 1/U\ge D_{\min}$. In (67.2) take $\eta_*=(U_c-\zeta)/n,\ \Lambda=1$ and
\[
 \max(D_{\min},3z+1/z-b_1-2/b_0)\le D\le (C_*-2)/b_0.
\]
Use the six bracketing knots and the six exact price constants $A,B,C',\gamma_0,\gamma_1,\delta'$ in [exact verifier](S094-chi7-ranks-11-13-replay.py); check by substitution at the switches as in V76. With $z(1+z^2-b_1z)^2$ clearing denominators, degree-16 Bernstein ordinates splitting at interior hundredths exceed $1.10\cdot10^{-6}$ for both limiting D choices, while $C'\le0,\ C'+b_1U_*^2/(2n)\ge .0001,\ \delta'\ge0$. Consequently
\[
 E\mathcal B(u)\ge\|(T-\zeta N)^\circ\|_F^2,\quad
 \mathcal B=A+B(u-U_c)+C'\big(2/U_c-u/U_c^2+2(u-U_c)^2/(b_1 U_*^2)-.4\big).
\]
Even though the integrand may change sign, the price multiplied by P in the angular estimate can therefore use $\bar p$ upon integration. It does not depend on the actual pressure in each closed strip.

Take V74 §1 with this price replacing $B(G+(u-R)^2)$, V72's non-knot conventions $C=1,\ d_b=b+c_{56}+(b-\beta)c_{55}$, the V71 support-dependent fields, and
\[
 (K,\ell)\in\{(0,1/(d-1)),(1/(4d),(2d-1)/(2d(d-1))),(3/(4d),1/d),(1,1/d)\}.
\]
This is the lower polygon of tangents at $0,1/(2d),1/d$ to $K^2+(1-K)^2/(d-1)$ for $q/H^2$. Use $(b_0,b_1)$ and $(\omega_0,.00643)$ as endpoint pairs, $2\omega_0\omega-\omega_0^2$ as the minorant of $\omega^2$, and the V72 chord bound. The data obey $.56<\theta<.93,\ .07<\alpha<.16,\ 8<\lambda<16$ and $v=.0003$ identically. Thus (72.3) holds and strict positivity of the endpoint $Q_c$ contradicts it.

**Exact check.** The rows of [exact verifier](S094-chi7-ranks-11-13-replay.py) contain n followed by the three V76 arrays, in that order; all scalar decimals are read as exact decimals and the other two arrays are scaled by $10^{12},10^{17}$. For each integer $y\ge2$ with $[y-1/2,y+1/2]$ meeting $[h,\mathrm{cap}]$, restrict to the intersection. Use
\[
 c_n=\sqrt{2/\pi}/945,\ 1/3840,\ \sqrt{2/\pi}/10395,\qquad
 g=c_n e^{-r^2/2},\quad L=r^n g,\quad W'=r^{n-1}g.
\]
For $2\le y\le13$ use degree 42 of the jet of g as in V76 with the same seeds (terms through 139 or 849, $\sqrt{2/\pi}$ as in V72, 75-place rounding), integrating for W. The error at the seed is below $10^{-73}$ by alternating remainders and the indicated rounding. The initial g error propagates by the same truncated exponential shift, absolutely bounded by $10^{-73}e^{13/2+1/8}$. By Fourier inversion the 43rd derivative of $e^{-r^2/2}$ is bounded by $E|Z|^{43}=2^{43/2}21!/\sqrt\pi$ for standard Gaussian Z. Thus even with the factor $c_n13.5^n/(43!\,2^{43})$ the Taylor error is $<10^{-28}$. For $y\ge14$ simply take $L=0,\ W=1-a$: $r^n g$ is decreasing for $r\ge13.5$, there at most $1.1\cdot10^{-29}$, and $\int_r^\infty s^{n-1}g(s)ds\le L(r)/(r^2-n)$ by differentiating L. Both substituted quantities have uniform error $<10^{-27}$.

For error propagation $|s|<3,\ |s'|<1.1,\ |e|<1.35$ in the V72 coordinate. The absolute coefficient sums of the six untapered field polynomials at 3 are respectively below $(1000,1.2,.45,26,.20,.11)$. After tapers and linear factors $r-u$, this gives $|\phi|,|\Psi|,|\psi|<3000,20,20$ respectively and bounds $20000,150,150$ on both partials by differentiation. With $r\le21$, $u\ge1.96$, $|W|\le1$, $L\le5$ (maximize at $\sqrt n$), this gives $|\mathcal D|<10^{11}$, both L,W derivatives below 100, and a conservative sensitivity bound $10^{18}$ on $Q_c$. The errors together cost $<10^{-6}$.

As in V76 evaluate $r^2(r+3)^{24}u(Q_c-10^{-6})$, with bidegree $(144,8)$ since the largest radial degree is at most $2(55+2+12)+2=140$. Take the signed integer lower transforms of V75 with scale $10^{228}$, no imposed zeros. The standard j and radial bisections use downward integer rounding; the check is an exact Bernstein enclosure, not floating samples.


**Internal check.** The coordinator cold-read the contact hypotheses and Taylor/long-tail transfer and independently reran all seven pressure strips. The [output](S094-chi7-ranks-11-13-replay.out) records all spectral signs and 306,240 initial lower-bound groups across the seven strips, with no failed signs. This proves a three-rank exclusion, not the rank-seven phase.
