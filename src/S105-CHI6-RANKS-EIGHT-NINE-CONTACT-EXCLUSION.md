# S105. Rank-eight and rank-nine obstructions on the rank-six arc

Under the G097 sharp contact assumptions (ordinary even stable convex stationary compact effective core, \(P=j_6(m)\), \(\tau_{67}\le m\le\tau_{56}\), \(b\le b_6(m)\), including only the corresponding eligible lower-knot winners), neither \(n=8\) nor \(n=9\) is possible. This is a restricted contact exclusion, not an assertion of convexity for all fixed-dimensional minimizers.

Use S88 with V69 §§1–3 and G90–91, but take
\[
 a=.58071873,\quad p_0=.54716683,\quad W=F_n(r)-a,\quad
 \omega=m-a,\quad p_\omega=p_0-.42130\omega-1.5\omega^2,\qquad
 \omega_0=\max\{0,.29(b_0-.42131)\},\quad \omega_1=.00838 .
\]
As in G097, \(j_6(a)<p_0,\ .42130<b_6(a)<.42131,\ 3<-j_6''<3.4\), so \(P\le p_\omega,\ \omega_0\le\omega\le\omega_1\). In particular \(P/(1-m)\ge1.305\) for R115 (at the left endpoint and then by monotonicity). R111 gives upper radii 14.5 and 15.6, respectively. The following table displays successive boundaries, then the short supports h and upper prices \(C_*\) on the intervals between them:

    n=8   .4015   .40575   .41    .415   .42    .43    .44    .44930
       h        2.16    2.16   2.08   2.08   2.00  2.004   1.96
       C*       2.173   2.173  2.210  2.210  2.247 2.283   2.320
    n=9   .3942    .40    .41    .42    .43    .44    .44930
       h        2.24   2.16   2.08   2.00   1.92   1.86
       C*       2.152  2.189  2.226  2.262  2.299  2.335

The last two h in rank eight use R114, all others R112; all \(C_*\) use R115 at an upper pressure rounded up to .01. Set \(e=.23,\ \zeta=.4,\ z=3.65,\ \mu=.35,\ \lambda=7\). The V67 spectral scalars \((U_c,U_*,D_0)\) are \((2.65,2.89,.34)\) and \((2.80,3.07,.32)\), respectively. These satisfy \(U_*^2\ge n-1+b_1U_*,\ D_0U_*\le1\).

**Two useful changes to the corner test.** The coefficient of \(u(W-\omega)\) is now \(\pi(b)=b-\delta_p+t_0(b-b_0)\); this remains a multiple of the zero mass integral for each pressure. Here \(t_0\) is the formerly unused second entry after \(\theta\) in S88's 54-vector, now signed and with no other role. In particular it multiplies no trace inequality. Allow \(.75\le\theta\le4\), not just \(\theta\ge1.5\). The coefficient of \(\omega^2\) in the modified V69 expression is \(u(1.5-\theta)\le .75u\). Thus testing only the four corners is valid provided we subtract
\[
 u\left[(k+L\ell v)(b_1-b_0)^2/4+3(\omega_1-\omega_0)^2/16\right]+10^{-6}
\]
at each corner. Indeed the mass-price term is separately affine, the negative angular square is concave in b, and the remaining b correction is unchanged. Interpolate each variable in turn; the maximum difference between a convex quadratic and its secant is its quadratic coefficient times one quarter the squared width. No pressure or mass mesh inside the rectangle is used.

**Checks.** [Exact replay](S105-chi6-ranks-8-9-replay.py) supplies the exact rows with S88 conventions. The angular vector is shared throughout rank eight and over the first five intervals of rank nine. As there, \(|s|<2.3,\ |s'|<1,\ |rs'|<2.13\) by \(1.86\le r\le15.6\). The S88 coarse bounds for \(\phi,r\phi',\Psi,\Psi',\psi,\psi'\), \(a,c\) (the two V69 angular residual coefficients, not the mass anchor), \(J_3\), and \(v,v',v''\) remain valid by summing absolute powers; \( .85<\theta<1.13,\ |\pi|<1\). The same \(10^{-6}\) reserve therefore covers the G91 Taylor data. The degree-16 spectral, degree-96 radial and degree-four support checks with downward rounding at \(10^{-24}\) are unchanged. In the author replay (three batches assembled in ROWS order, prices first) all thirteen rows pass; the spectral margin exceeds \(3.45\cdot10^{-7}\), spectral feasibility margin \(4.99\cdot10^{-7}\), normalized v coefficients \(1.96\cdot10^{-5}\), and normalized support ordinates \(10^{-5}\) after at most eight halvings. The signs suffice by integration of V69. This auxiliary scalar check is considerable and is not a computation-free proof of the full conjecture.

**Independent audit:** The coordinator's full replay matches the [author's output](S105-chi6-ranks-8-9-replay.out); Rank's independent BigInt implementation also passes all 13 rows. The support and retained-hazard covariance inputs are certified in [R114–115](R114-115-CHI6-SHARP-SUPPORT-AND-HAZARD-PRICES.md).
