# V057. Mixed radial and curvature test: rank-four compact disk departures through the rank-three switch

**Scope.** In rank four suppose the compact smooth centrally symmetric convex core has outward Gaussian stationarity $H=u-b$, ordinary even volume stability, and
\[
 m\in[\tau_{23},\tau_{12}],\quad P=(1-m)R,\quad R=\sqrt{-2\log(1-m)},\quad
 0<b\le R-1/R,\quad b\le.774 .
\]
Here $P$ is probability-normalized Gaussian perimeter and $m$ is interior mass. These hypotheses are inconsistent. Higher pressures in this interval have $m>.655$ because $r_2(.655)-1/r_2(.655)<.77347$. Thus the earlier V56, V55 and their higher-pressure continuation handle the remaining rank-four departures under their respective hypotheses. No claim about noncompact departures or arbitrary sets is needed in this note.

**Geometric inequality.** Write $u=x\cdot\nu$, $r=|x|$, $t=r^2$, $X=x-u\nu$, $q=|\mathcal A|^2$, $\mathcal A=D_\Sigma\nu$, and $E$ for the mean with respect to Gaussian perimeter. Let
\[
 R_0=1.44157,\quad d=b-\lambda\le R_0-1/R_0,\quad
 g=e^{-t/2},\quad L=t^2g/2,\quad Z=(R_0-d)e^{-R_0^2/2}+d(1+t/2)g .
\]
The [independent radius anchor](S076-ALL-RANKS-AT-LEAST-EIGHT-DISK-CONTACTS.md) gives $r_2(\tau_{23})>R_0$. Radial projection gives $E[u/L]=1/P$ and $E[u(1+t/2)g/L]=(1-m)/P$. As $(s-d)e^{-s^2/2}$ decreases on $s\ge R_0$, we have $E[(L-Zu)/L]\le0$. With Gaussian surface divergence and drift Laplacian $D_\Sigma$ put
\[
 M(f)=-L\,\operatorname{div}_\gamma(fX/L)
 =(1-bu+(1-4/t)u^2)f+(u^2/t-1)rf'
\]
for radial $f$. Add to $(L-Zu)/L$ the two mean-zero terms
\[
 -\operatorname{div}_\gamma((Y+(2-u)\eta)X/L),\qquad
 uD_\Sigma v-vD_\Sigma u,
\]
where $Y,\eta,v$ are radial and $\eta,v\ge0$. Since $\nabla_\Sigma u=\mathcal A X$ and $D_\Sigma u=H-uq$, this introduces
$\eta\,\mathcal A(X,X)+Lvuq$ in the numerator. The new point is to use both curvatures together. For $a$ the normal curvature in the direction of $X$ (any unit tangent if $X=0$), convexity gives $a\ge0$, while
\[
 q\ge H^2/3,\qquad q\ge a^2+(H-a)^2/2\ge H^2/2-Ha .
\]
Thus any nonnegative linear combination of $a,q$ is bounded below by its minimum on the two points $(KH,(1/2-K)H^2)$, $K=0,1/6$. This follows by interpolation for $0\le a\le H/6$ and coordinatewise comparison thereafter, including $H=0$. Consequently
\[
 E[\min_{K=0,1/6} C_K/L]\le0,
\]
where the only tests needed are cubics in $u$:
\[
\begin{split}
 C_K={}&L-Zu+M(Y)+(2-u)M(\eta)+K\eta(u-b)(t-u^2)\\
 &+L\left\{v[(1/2-K)u(u-b)^2-u+b]+
 u[(3-t+bu)v'/r+(1-u^2/t)(v''-v'/r)]\right\}.
\end{split}
\]

**Apertures.** S59 gives $b>.6665$ since $A_4(.6665)<1.44150<R_0$. Write $h\le u\le r\le M_*$.

| case | $[b_0,b_1]$ | $h$ | $M_*$ | circumradius inputs |
|---|---|---:|---:|---|
| I | [.6665,.71] |1.60|7.4|[R082](R082-RANK-FOUR-LONG-SUPPORT-TO-06665.md) (R79a) to .692, [R080](R080-LOWER-ARC-RANK-FOUR-FIVE-SIX-SEVEN-SUPPORT.md) thereafter|
| II | [.71,.73] |1.50|6.2|R082 to .72, [R079](R079-LOWER-DISK-ARC-LONG-POLE-BOUNDS.md) thereafter|
| III | [.73,.745] |1.425|5.85|R080 (R75a) to .735, R080 thereafter|
| IV | [.745,.774] |1.38|5.5|R080 (R75a) to .75, [R075](R075-RANK-FOUR-SUPPORT-AT-DISK-CONTACT.md) thereafter|

These bounds give $M_*\le7.4$, so use [G071](G071-DISK-ARC-SHORT-SUPPORT-TO-THE-LOWER-KNOT.md) through $.77$, specifically its rows $.712,.730,.745,.770$. For the last strip from $.77$ to $.774$ use only the all-rank short-support discriminant of [S077](S077-RANK-THREE-DISK-CONTACTS-AT-0650.md) via S66/S63, not S69's rank-three mass conclusion. This is where the separate geometric hypotheses and pressure comparison matter.

**Exact scalar certificate.** Write $D=(r+2)/3$, $s=(r-2.5)/D$, $J=D^{13}$. For each case the next four rows, all divided by $10^{10}$, specify the ascending polynomial coefficients in $s$ of $Y+k(b-b_0)$, $\eta$, $v$, then the pair $(k,\lambda)$. Thus $k\ge0$ and $d\le.747881<R_0-1/R_0$ throughout.

```
I:
  (1424629466, 3423184587, -3625070285, -1896264696, 2105871871, -2814511923, 6824913732, 998813194, -9821129296, 3134754242, 4733183761, -3558735894, 699836202)
  (84998931, 389878214, -120410252, -1881127764, 1358972526, 5990786426, -5496056494, -8341277074, 10197668613, 2020344066, -6488659692, 2742329196, -334181501)
  (116008361, 799177393, 1699180344, 1343331181, 1473759964, 1567197367)
  (1344330524, 512266988)
II:
  (1207829397, 3699771013, -2711533397, -2687268839, -2059829777, -354279117, 12824686957, -2981523626, -12800413771, 5422055894, 4252046334, -2712682488, 265306586)
  (57805117, 248795272, -164862165, -857961181, 2215861402, 1292345404, -8191323209, 1486556968, 10647048852, -6007158235, -3392133552, 3301430729, -630349069)
  (70623956, 623976679, 1801175496, 2316552722, 3061128105, 2274866676)
  (1529962891, 307722104)
III:
  (1163938777, 3724089030, -2931338571, -3003173943, -1277628916, 1199040352, 9669628227, -3241774768, -9825755393, 4121653134, 3521071222, -1870480128, 15859854)
  (53005356, 249564731, -56535039, -818488162, 1488664449, 1069761760, -6098676901, 860806390, 8183994337, -3567590372, -3264390271, 2033072958, -129344793)
  (58336514, 571836617, 1780323047, 2162009620, 2585794679, 1700433259)
  (1491005866, 371526902)
IV:
  (1056623728, 3779571870, -3040711658, -3426583216, -469412967, 2386975322, 6962297830, -3348222734, -7281950640, 2987246130, 2813081396, -1027600653, -255430529)
  (42427512, 229546496, 77325364, -691376231, 636198199, 528494957, -3880105201, 1244292423, 5669404467, -2587955898, -2598725502, 1064451343, 271959928)
  (40368239, 474562261, 1720870579, 2031818002, 2162595040, 1253802070)
  (1379022067, 261191317)
```

Test both pressures $b_0,b_1$ after subtracting $u[k+(1/2-K)Lv](b_1-b_0)^2/4$ from $C_K$. Indeed $u[k+(1/2-K)Lv]\ge0$ is exactly its quadratic coefficient in $b$, so the chord remainder is covered. Increase $e^{-R_0^2/2}$ to $.353786367$ in $Z$. All remaining dependence on $g$ is affine, including the correction, so substitute both $G\pm10^{-12}$. Here $G=\sum_{j=0}^{17}d_j(r-y)^j$ with
\[
 d_1=-yd_0,\qquad j d_j=-y d_{j-1}-d_{j-2}\quad(j\ge2).
\]
Use intervals between successive knots $1.375,1.5,2,2.5,3,3.5,4.5,5.5,6.5,7.5$, intersected with $[h,M_*]$, omitting empty or singleton intersections. The centers $y$ in that order are $1.5,2,2,3,3,4,5,6,7$. For $y=1.5,2,3,4,5,6,7$ respectively, $10^{16}d_0$ is
\[
 3246524673583497,\ 1353352832366127,\ 111089965382423,\ 
 3354626279025,\ 37266531721,\ 152299797,\ 228973 .
\]
For example the exponential series through degrees 120 and 121 shows each initial value has error below $10^{-16}$. Its propagated effect is at most $10^{-16}\exp(7/2+1/8)$. The centered Taylor error is at most $17!!/(2^{18}18!)$ by the normal characteristic function, so the stated enclosure follows.

For brevity the following gives a rational coefficient trace with explicit reconstruction. Use the degree-44 Bernstein row on $[l,w]$,
\[
 B_i(P)=\sum_{j=0}^i\frac{\binom ij}{\binom{44}j}[x^j]P(l+(w-l)x),\qquad 0\le i\le44 .
\]
All $B_i(J\eta),B_i(Jv)$ exceed $.000009 B_i(J)$. For each choice above, form the cubic
\[
 p(z)=\frac{B_i\left(tJ\left[C_K-u(k+(1/2-K)Lv)(b_1-b_0)^2/4-10^{-4}\right]\right)}{B_i(tJ)},
 \qquad u=h+(r-h)z
\]
where the substitution is **inside** the Bernstein row. The factor $tJ$ clears the denominators; for instance if $F=D^j f$ then $D^{j+1}f'=DF'-jF/3$. Write
\[
 A+B\xi+C\xi^2+E\xi^3=(1+\xi)^3p(\xi/(1+\xi)),\qquad
 \Delta=B^2C^2-4AC^3-4B^3 E+18ABCE-27 A^2 E^2 .
\]
Direct binomial expansion gives the following simultaneous strict lower bounds; the last column applies only when $\min(B,C)<0$.

| case | $A$ | $E$ | $-\Delta$ when needed |
|---|---:|---:|---:|
| I |.0000862|.0000859|$3.40\cdot10^{-11}$|
| II |.0002304|.0002304|$4.27\cdot10^{-10}$|
| III |.0000418|.0000418|$1.34\cdot10^{-10}$|
| IV |.0001663|.0001663|$1.88\cdot10^{-9}$|

Thus every homogenized cubic is positive on $[0,\infty)$, either termwise or because its only real root is negative. This proves $p(z)>0$ on $[0,1]$, including the upper endpoint by $E>0$. Reconstructing in $r$ and then in pressure gives $C_K>10^{-4}$ throughout for both $K$. This contradicts the mixed geometric inequality.

The geometric implication uses no enumeration of candidate surfaces. The explicit polynomial sign trace is sizable; it has been checked in exact rational arithmetic, not by floating point sampling. It is a technical certificate rather than an assertion that its arithmetic is short.

Independent cold checks by Rank and the coordinator verified the mixed-curvature lower envelope, every pressure/support intersection and all 10,800 coefficient rows. The separate [rational replay and output](V057-replay.md) are supplied for reproducibility only. This theorem eliminates effective rank four at actual disk contacts, not all ranks and not the unrestricted prescribed-dimensional problem.
