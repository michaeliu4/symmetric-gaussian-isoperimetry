# S97. Shifted spectral trace and support-dependent angular transfer on the eighth arc, effective ranks 11–14

**Restricted scope.** No smooth compact centrally symmetric convex ordinarily even volume-stable Gaussian stationary core, $H=u-b$, can satisfy
\[
 \tau_{89}\le m\le\tau_{78},\qquad P=j_8(m),\qquad 0<b\le b_8(m)
\]
in the following ranks. Here only this compact contact sector is tested. The geometry is V71–V74 and V67, as in V76, S94; the proof also uses nontrivial exact scalar certificates and is not computer-free.

    n b_min   radius cap  R       Uc    U*    Dmin
    11 .34400     19.7    3.339   3.14  3.38   .29
    12 .33943     20.8    3.491   3.30  3.54   .28
    13 .33540     21.9    3.636   3.45  3.68   .27
    14 .33181     22.9    3.776   3.59  3.82   .26

Use $d=n-1,\ \beta=R-d/R$ and the anchors $a=.56917072,\ p=.55163530,\ \bar p=.551636,\ \sigma=.36251478$. Again the centers R are arbitrary, not exact mass or pressure matches. Write $\omega=m-a,\ W=F_n(r)-a,\ L=r\rho_n(r)$. By [R121–123](RANK-R121-123-CHI8-PROSPECTIVE-APERTURE.md) (cf. V77), $\tau_{89}\in(a,a+3\cdot10^{-9})$, $\tau_{78}<a+.00513$, $j_8(\tau_{89})<.551635287$, $.3625147928<b_8(\tau_{89})<.3625147929$, $b_8(\tau_{78})<.37991$. Thus $3<b'_8=(1+7/r_8^2)/j_8<3.43$ using $8<r_8^2<9$ and $.54973<j_8<.55164$. Consequently $0\le\omega\le .00513,\ \omega\ge .29(b-.36252)_+$ and
\[
 P\le p-(\sigma+10^{-9})\omega-3\omega^2/2
\]
by Taylor from the true lower knot (the intercept slack exceeds the shift cost). Also $P/m\in[.95723,.96920],\ P/(1-m)>1.2804034$ by monotonicity. S59 gives the pressure floors in R121, and R121–123 give $h\le u\le r\le$ radius cap, $3-Eq\le C_*$ in these rows, with the indicated $\omega\ge\omega_0$:

    n    b0        b1      h      ω0      C*      μ     ζ
    11  .34400    .36     2.22     0     2.159   .65   .64 
    11  .36       .37     2.13     0     2.194   .65   .64
    11  .37       .37991  2.05    .0021  2.228   .65   .64
    12  .33943    .36     2.22     0     2.169   .65   .64
    12  .36       .37991  2.05     0     2.237   .525  .495
    13  .33540    .36     2.22     0     2.178   .525  .495
    13  .36       .37991  2.05     0     2.246   .525  .495
    14  .33181    .36     2.22     0     2.186   .525  .495
    14  .36       .37991  2.05     0     2.253   .525  .495

As in V76, replace the degree-two variance by a price **after averaging**. Here $U^2\le d+bU$ gives $U\le U_*$ and $D=(1-Eq)/b\ge 1/U\ge D_{\min}$. In (67.2) take $\eta_*=(U_c-\zeta)/n,\ \Lambda=1$ and
\[
 \max(D_{\min},3z+1/z-b_1-2/b_0)\le D\le (C_*-2)/b_0.
\]
Use the six bracketing knots and the six exact price constants $A,B,C',\gamma_0,\gamma_1,\delta'$ in [exact replay](S097-chi8-ranks-11-14-replay.py); check by substitution at the switches as in V76. With $z(1+z^2-b_1z)^2$ clearing denominators, degree-16 Bernstein ordinates splitting at interior hundredths exceed $9\cdot10^{-7}$ for both limiting D choices, while $C'\le0,\ C'+b_1U_*^2/(2n)>.0000999,\ \delta'\ge0$. Consequently
\[
 E\mathcal B(u)\ge\|(T-\zeta N)^\circ\|_F^2,\quad
 \mathcal B=A+B(u-U_c)+C'\big(2/U_c-u/U_c^2+2(u-U_c)^2/(b_1 U_*^2)-.4\big).
\]
Even though the integrand may change sign, the price multiplied by P in the angular estimate can therefore use $\bar p$ upon integration. It does not depend on the actual pressure in each closed strip.

Take V74 §1 with this price replacing $B(G+(u-R)^2)$, V72's non-knot conventions $C=1,\ d_b=b+c_{56}+(b-\beta)c_{55}$, the V71 support-dependent fields, and
\[
 (K,\ell)\in\{(0,1/(d-1)),(1/(4d),(2d-1)/(2d(d-1))),(3/(4d),1/d),(1,1/d)\}.
\]
This is the lower polygon of tangents at $0,1/(2d),1/d$ to $K^2+(1-K)^2/(d-1)$ for $q/H^2$. Use $(b_0,b_1)$ and $(\omega_0,.00513)$ as endpoint pairs, $2\omega_0\omega-\omega_0^2$ as the minorant of $\omega^2$, and the V72 chord bound. The data obey $.60<\theta<1.05,\ .07<\alpha<.22,\ 6<\lambda<17$ and $v=.0003$ identically. The final $\theta$ exceeds 1; since $C=1$, only $0<\theta<3/2$ is needed: the sum of the mass and angular contributions is at most $-10^{-9}\omega-(3/2-\theta)(\omega-\omega_0)^2$ after multiplying by P. Thus (72.3) holds and strict positivity of the endpoint $Q_c$ contradicts it.

**Exact check.** The rows of S97.py contain n followed by the three V76 arrays, in that order; all scalar decimals are read as exact decimals and the other two arrays are scaled by $10^{12},10^{17}$. For each integer $y\ge2$ with $[y-1/2,y+1/2]$ meeting $[h,\mathrm{cap}]$, restrict to the intersection. Use
\[
 c_n=\sqrt{2/\pi}/945,\ 1/3840,\ \sqrt{2/\pi}/10395,\ 1/46080,\qquad
 g=c_n e^{-r^2/2},\quad L=r^n g,\quad W'=r^{n-1}g.
\]
For $2\le y\le13$ use degree 42 of the jet of g as in V76 with the same seeds (terms through 139 or 849, $\sqrt{2/\pi}$ as in V72, 75-place rounding), integrating for W. The error at the seed is below $10^{-73}$ by alternating remainders and the indicated rounding. The initial g error propagates by the same truncated exponential shift, absolutely bounded by $10^{-73}e^{13/2+1/8}$. By Fourier inversion the 43rd derivative of $e^{-r^2/2}$ is bounded by $E|Z|^{43}=2^{43/2}21!/\sqrt\pi$ for standard Gaussian Z. Thus even with the factor $c_n13.5^n/(43!\,2^{43})$ the Taylor error is $<10^{-28}$. For $y\ge14$ simply take $L=0,\ W=1-a$: $r^n g$ is decreasing for $r\ge13.5$, there at most $3.9\cdot10^{-29}$, and $\int_r^\infty s^{n-1}g(s)ds\le L(r)/(r^2-n)$ by differentiating L. Both substituted quantities have uniform error $<10^{-27}$.

For error propagation $|s|<3.1,\ |s'|<1.1,\ |e|<1.35$ in the V72 coordinate. The absolute coefficient sums of the six untapered field polynomials at 3.1 are respectively below $(1200,1.3,.8,28,.22,.16)$. After tapers and linear factors $r-u$, this gives $|\phi|,|\Psi|,|\psi|<4000,40,40$ respectively and bounds $30000,300,300$ on both partials by differentiation. With $r\le23$, $u\ge2.05$, $|W|\le1$, $L\le5$ (maximize at $\sqrt n$), this gives $|\mathcal D|<10^{11}$, both L,W derivatives below 100, and a conservative sensitivity bound $10^{19}$ on $Q_c$. The errors together cost $<10^{-6}$.

As in V76 evaluate $r^2(r+3)^{24}u(Q_c-10^{-6})$, with bidegree $(144,8)$ since the largest radial degree is at most $2(56+2+12)+2=142$. Take the signed integer lower transforms of V75 with scale $10^{228}$, no imposed zeros. The standard j and radial bisections use downward integer rounding; the check is an exact Bernstein enclosure, not floating samples.

Author exact integer replay passed all nine strips. Initial j tests per strip: 44,080 (rank 11), 46,400 (12), 48,720 (13), 51,040 (14): 424560 in total. Maximum (j,r) bisection depths in strip order are (6,1),(4,0),(4,0),(6,0),(4,0),(5,0),(4,1),(6,0),(5,1). All signs positive with the stated reserve. Thus the endpoint contradiction applies, subject to the named geometric hypotheses and prior inequalities. See the [exact output](S097-chi8-ranks-11-14-replay.out). No claim here about other core ranks, ambient equality cases, or proof without scalar certificates.

**Internal check:** the coordinator reran all nine strips and matched the author output row for row; Rank also cold-read the support/pressure and Taylor/long-tail bounds and [independently reimplemented the sign check](S097-chi8-ranks-11-14-independent.js) ([output](S097-chi8-ranks-11-14-independent.out)). This remains a bounded set of effective convex contacts in the eighth-branch aperture.
