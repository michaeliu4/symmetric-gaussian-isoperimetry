# V056 (Variations V56). Rank-four disk departure excluded down to interior mass .655

**Claim.** In ambient rank four let the compact smooth centrally symmetric convex core satisfy Gaussian stationarity $H=u-b$ and ordinary even volume stability. Here $u=x\cdot\nu$, $m$ is interior mass, $P$ is probability-normalized Gaussian perimeter. Then
\[
 m\ge.655,\qquad P=(1-m)R,\qquad R=\sqrt{-2\log(1-m)},\qquad
 0<b\le R-1/R,\qquad b\le.803
\]
are inconsistent. Higher $b$ implies $m>.665$ since $r_2(.665)-1/r_2(.665)<.803$, so V55 and its higher-pressure continuation apply to any remaining actual departure in the disk interval. This is not a profile argument for arbitrary boundaries on its own.

**The curvature correction.** Continue V55 with $R_0=1.45891$, $r=|x|$, $t=r^2$, $L=t^2 e^{-t/2}/2$, $X=x-u\nu$, and
\[
 Z=(R_0-d)e^{-R_0^2/2}+d(1+t/2)e^{-t/2},\qquad d=b-\lambda.
\]
For a radial test $Y$ V55 gives $E[\mathcal Q/L]\le0$, with
\[
 \mathcal Q=[(1-4/t)Y+Y'/r]u^2-(Z+bY)u+L+Y-rY'.
\]
We exploit a second equation, as suggested by Transport: $D_\Sigma u=u-b-q u$ with $q=|\mathcal A|^2\ge(u-b)^2/3$. By self-adjointness and $v\ge0$ radial,
\[
 E[\mathcal Q/L+\mathcal R]\le0,\qquad
 \mathcal R=v[u(u-b)^2/3-u+b]
   +u[(3-t+b u)v'/r+(1-u^2/t)(v''-v'/r)] .
\]
Indeed the extra term is bounded above by $uD_\Sigma v-v D_\Sigma u$. The point is that $\mathcal R$ is only cubic in support. Put
\[
 p=v/3-(v''-v'/r)/t,\quad
 \eta=\min\{r-.24,2.1\},\qquad \mathcal R_e=\mathcal R-p(u-\eta)^2(u-e).
\]
Whenever $h\le u\le r$, $\mathcal R\ge\min(\mathcal R_h,\mathcal R_r)$ regardless of the sign of $p$. Both lower tests are quadratic in $u$. Thus it suffices to check both $\mathcal Q+L\mathcal R_e>0$. No derivative of the piecewise-linear $\eta$ is used.

**Parameters and inputs.** S59 gives $b>.692$ because $A_4(.692)<1.45849<R_0<r_2(.655)$. Pressure strips I–IV use [S074](S074-INTERMEDIATE-SHORT-SUPPORT-AT-0655.md), S074, [S070](S070-RANK-THREE-DISK-CONTACTS-AT-0655.md), S070/[S066](S066-RANK-THREE-DISK-DEPARTURE-PRESSURE-STRIP.md) respectively for $u\ge h$. For $r\le M$ use respectively [R080](R080-LOWER-ARC-RANK-FOUR-FIVE-SIX-SEVEN-SUPPORT.md), [R079](R079-LOWER-DISK-ARC-LONG-POLE-BOUNDS.md), R080/[R075](R075-RANK-FOUR-SUPPORT-AT-DISK-CONTACT.md), R080/R079/R075. In particular strip IV splits for this input only at .78 and .80. Also $d<.773466<R_0-1/R_0$ in all strips, as needed for V55.

| case | $[b_0,b_1]$ | $h$ | $M$ | $\xi$ | $k$ | $\lambda$ | $\rho$ |
|---|---|---:|---:|---:|---:|---:|---:|
| I | [.692,.720] |1.55|7|.30|.144609|.155710|1.55|
| II | [.720,.735] |1.55|6.2|.25|.153247|.106365|1.62|
| III | [.735,.759] |1.46|5.65|.15|.145065|.056184|1.59|
| IV | [.759,.803] |1.38|5.2|.12|.151068|.058923|1.53|

Write $D=(r+2)/4$, $s=(r-2.5)/D$, and set
\[
 v=.055(s+\xi)^2(1+.4s),\qquad
 Y=10^{-8}\sum_{j=0}^{10}c_j s^j-k(b-b_0).
\]
Clearly $v\ge0$ on the required intervals. The integer rows are
* I: (15954801, 25258084, -22312416, -10506543, 13713155, 3679657, -5603504, -904804, 1433524, -39757, -93565)
* II: (13464468, 25527538, -22059317, -11246286, 13369977, 4432597, -5247103, -1815521, 1480500, 369537, -241915)
* III: (10802444, 26452901, -21483733, -12435213, 13433926, 4776678, -5602087, -1699457, 1651519, 290938, -257827)
* IV: (10159447, 26457765, -21498968, -12751618, 13234840, 4718530, -5502686, -1461161, 1607527, 193189, -252048)

**Arithmetic certificate.** Fix $r,u$ and either choice of $e$. The coefficient of $b^2$ in $\mathcal Q+L\mathcal R_e$ is $u(k+L v/3)$, so test the two endpoints $b=b_0,b_1$ after subtracting $u(k+L v/3)(b_1-b_0)^2/4$. This suffices by the interpolation remainder. Increase $e^{-R_0^2/2}$ to $.345000576$ in $Z$. The resulting expression is affine in $g=e^{-t/2}$ throughout, including the copy in $L$; use both $g=G\pm 10^{-8}$, with $G$ the V55 degree-thirteen Taylor polynomial and $y$ as below. For $y=7$ take initial coefficient $23\cdot10^{-12}$, error below $10^{-12}$ by exponential series through degree 120; the V55 error check is unchanged with $\exp(3.5+1/8)$.

For each choice of $b,e,g$, define $a,z,c$ by
\[
 a u^2-z u+c
  =tD^{11}\left[\mathcal Q+L\mathcal R_e-u(k+L v/3)(b_1-b_0)^2/4\right]
\]
using the specified replacements. All denominators cancel. For example with $N=D^{10}Y$, $W=D^3v$,
\[
 D^{11}Y'=DN'-5N/2,\quad
 D^4v'=DW'-3W/4=:W_1,\quad
 D^5v''=DW_1'-W_1 .
\]
Let $\chi=2ha-z,\ E_0=h^2a-hz+c,\ \Delta=4ac-z^2$. The following are simultaneous strict lower bounds for Bernstein coefficients at degrees $31,32,33,64$ respectively. Use the V55 binomial formula on each displayed interval intersected with $[h,M]$, skipping empty or single-point intersections. On $r\le2.34$ use $\eta=r-.24$, otherwise $\eta=2.1$.

| interval | $y$ | $a$ | $\chi$ | $E_0$ | $\Delta$ |
|---|---:|---:|---:|---:|---:|
| $[h,\rho]$ |1.5|.10|.0028|.000072| |
| $[\rho,2.34]$ |2|.098| | |.000043|
| $[2.34,2.5]$ |2|.44| | |.003|
| $[2.5,3.5]$ |3|1.24| | |.031|
| $[3.5,4.5]$ |4|46| | |14|
| $[4.5,5.5]$ |5|355| | |430|
| $[5.5,6.5]$ |6|1680| | |12200|
| $[6.5,7]$ |7|13600| | |2900000|

Thus in the first interval the quadratic is positive and increasing from $h$, and in the other intervals it is positive for all real $u$. This contradicts the corrected mean inequality. The proof uses exact polynomial identities and estimates only; the support, stability and departure assumptions are essential to its scope.

Independent exact coefficient replays by the coordinator, Rank and Transport reproduced the endpoint tables, including Δ > .0000431447 on its tight row and E₀ > .0000721169 on the tight short row. Inputs are checked on their intersections only.
