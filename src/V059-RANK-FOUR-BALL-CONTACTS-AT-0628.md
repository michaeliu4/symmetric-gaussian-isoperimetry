# V059. The pressure envelope and rank-four contacts with the three-ball profile, interior mass at least .628

**Claim.** In ambient rank four the smooth compact centrally symmetric convex, ordinarily even volume-stable stationary core with $H=u-b$ cannot satisfy
\[
 .628\le m\le\tau_{23},\qquad P=j_3(m),\qquad 0<b\le b_3(m).
\]
Here $m$ denotes interior Gaussian mass, $P$ probability-normalized Gaussian perimeter, $j_i=\rho_{\chi_i}\circ F_{\chi_i}^{-1}$ and $b_i=-j_i'$. This addresses one contact type in [G074](G074-RANK-THREE-BALL-ARC-CONTACT-APERTURE.md), not an arbitrary-set profile without that reduction. No free-line condition is used.

**Pressure envelope.** Write $R_i(d)-(i-1)/R_i(d)=d$ and let
\[
 W_i(d)=\max_{0<v<1}\{j_i(v)-d(1-v)\}
       =j_i(v_i)-d(1-v_i),\qquad v_i=F_{\chi_i}(R_i(d)).
\]
On $i\ge2$, differentiation gives
\[
 W_i'=v_i-1,\qquad W_i''=\rho_{\chi_i}(R_i(d))/(1+(i-1)/R_i(d)^2).
\]
This retains curvature in the pressure comparison: if $W_i''\ge2\kappa$, its chord on $[d_0,d_1]$ exceeds its value by at least $\kappa(d-d_0)(d_1-d)$. For $d\le b_i(m_0)$ and $m\ge m_0$ one can instead use the stronger affine upper bound $j_i(m_0)-d(1-m_0)$ for $j_i(m)-d(1-m)$.

**Parameters.** The hazard $j_3(m)/(1-m)$ is increasing (integrate the strict decrease of the logarithmic derivative of the chi density). By S59,
\[
 A_4(.609)<1.40360<1.40366<j_3(.628)/.372,\qquad b>.609.
\]
Also $b\le b_3(\tau_{23})<.697$. [R085](R085-RANK-FOUR-BALL-ARC-SUPPORT.md) gives the first upper bound on $r$ below, and the second through $.667$; [R082](R082-RANK-FOUR-LONG-SUPPORT-TO-06665.md) (R79a) and [R080](R080-LOWER-ARC-RANK-FOUR-FIVE-SIX-SEVEN-SUPPORT.md) give the second above $.667$. In both cases [S081](S081-BALL-ARC-SHORT-SUPPORT.md) now gives the support bound. Write $u=x\cdot\nu$, $r=|x|$, $t=r^2$, $g=e^{-t/2}$, $L=t^2g/2$, $T=(1+t/2)g$, $d=b-\lambda$.

| case | $[b_0,b_1]$ | $h\le u$ | $r\le M$ | $W(d)$ | $\kappa$ |
|---|---|---:|---:|---|---:|
| I | [.609,.638] |1.65|8.35|$.522163786-.372d$|0|
| II | [.638,.697] |1.65|8|$W_3(d)$|.14|

In I, $d\le .638<b_3(.628)$, and in II, $\lambda=0$. The elementary input bounds are
\[
\begin{array}{ll}
 1.76920506537<r_3(.628)<1.76920506538,&.5221637859<j_3(.628)<.5221637860,\\
 W_3(.638)<.284827877,&W_3(.697)<.263418825.
\end{array}
\]
On II, $1.768<R_3<1.806$, so $W_3''>.28$ by the displayed formula. These constants follow, for example, by expansion of $e^{-x^2/2}$ through its alternating terms of indices 23 and 24, both directly and after integrating $\sqrt{2/\pi}\,x^2 e^{-x^2/2}$ from zero; use $3.14159265358979<\pi<3.14159265358980$ and square the endpoints when bounding radicals.

**Mixed test.** Continue [V057](V057-RANK-FOUR-DISK-CONTACTS-TO-TAU23.md) with $Z=W(d)+dT$. Its geometric proof is unchanged, because
\[
 E[(L-Zu)/L]=1-[W(d)+d(1-m)]/P\le0.
\]
In particular for nonnegative $\eta,v$ and $Y$ radial, the two cubics $C_K$ of V57, $K=0,1/6$, satisfy $E[\min_K C_K/L]\le0$. The following choices make both positive.

Use the V57 coordinates $D=(r+2)/3$, $s=(r-2.5)/D$, $J=D^{13}$. In each case the four rows below divided by $10^{11}$ specify the ascending polynomial coefficients in $s$ of $Y+k(b-b_0)$, $\eta$, $v$, then the pair $(k,\lambda)$.

```
I:
  (13916135340, 33509340367, -42942525039, -20435451830, 63541618561, -31248089268, -10688451371, 24634488201, -19003254541, 3215763869, 5120084921, -3075058945, 489183115)
  (794188100, 4406840556, 3214481694, -13441758940, -3086465995, 32143869605, -16607735082, -27508324298, 31987296941, -15261902661, 10932285026, -7139725522, 1663520924)
  (1041904514, 7458349136, 15182530626, 5152619899, -1040696914, 7424743146)
  (15352769316, 1461006818)
II:
  (13173401624, 33967439314, -39157663385, -20657295664, 43152261136, -26635272161, 27518444204, 6769297183, -50716870940, 29905150309, 6198279238, -9378941804, 2023571329)
  (851872588, 4095487873, 645604422, -15289775612, 6894911068, 39964157058, -39902629182, -31512740970, 61426093306, -35370582329, 16156611246, -7942808170, 1840277702)
  (1133565492, 7812694973, 16030430942, 9115122349, 6264216542, 11312200994)
  (14751875770, 0)
```

For each endpoint $b_0,b_1$ replace $W$ by its displayed upper bound and subtract
\[
 10^{-5}+u[k-\kappa+(1/2-K)Lv](b_1-b_0)^2/4
\]
from $C_K$. The pressure interpolation is valid because the coefficient of $b^2$ outside $-uW$ is $u[k+(1/2-K)Lv]$, the envelope refunds $\kappa u$ in this coefficient, and $k\ge\kappa$ in both rows. No numerical curvature bound on the actual unknown Gaussian profile is used.

Use V57's degree-17 Taylor brackets with the additional interval $[7.5,8.5]$, $y=8$, $10^{16}d_0=127$, and replace $g$ by both $G\pm10^{-12}$. The same Taylor estimate holds with $\exp(4+1/8)$ in the initial-coefficient error. Take the degree-48 Bernstein rows (instead of degree 44) on each interval intersected with $[h,M]$. Then $B_i(J\eta),B_i(Jv)>.000009 B_i(J)$. Apply the V57 homogenization to the corrected numerator above: take $u=(h+r\xi)/(1+\xi)$, multiply by $tJ(1+\xi)^3$, take the Bernstein row and divide by $B_i(tJ)$. Its coefficients $A,B,C,E$ and discriminant $\Delta$ have the following simultaneous strict lower bounds by binomial expansion.

| case | $A$ | $E$ | $-\Delta$ when $\min(B,C)<0$ |
|---|---:|---:|---:|
| I |.000002327|.000002327|$1.055\cdot10^{-12}$|
| II |.00003445|.00003409|$1.895\cdot10^{-11}$|

The same cubic sign argument as in V57 proves $C_K>10^{-5}$ for all $h\le u\le r\le M$ and both $K$. This contradicts the mixed mean inequality. The arithmetic here is an explicit rational coefficient trace; it does not resolve contacts between $\tau_{34}$ and $.628$.

Rank and the coordinator independently checked the support apertures, pressure-envelope bounds and both degree-48 cubic sign packages. The smallest A, E and negative discriminant where needed exceed .00000232727, .00000232718 and 1.05526·10⁻¹². This is a rank-four contact exclusion on the stated part of the ball arc, not a global comparison.
