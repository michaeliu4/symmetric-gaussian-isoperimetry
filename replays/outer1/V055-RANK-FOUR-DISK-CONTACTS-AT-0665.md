# V55. Rank-four disk departure excluded down to interior mass .665

**Claim.** A smooth compact convex centrally symmetric ordinarily even-volume-stable Gaussian stationary core in dimension four, $H=u-b$ with $u=x\cdot\nu$, cannot satisfy
\[
  m=\gamma(K)\ge.665,\quad P=j_2(m)=(1-m)R,\quad
  R=\sqrt{-2\log(1-m)},\quad b\le R-1/R,\quad b\le.831 .
\]
As usual $P$ is probability-normalized. This claim concerns only this core type at a disk contact, **not** all sets or all pressures. Higher $b$ automatically has $m>.67438$, since $1.499-1/1.499<.832$ and more precisely $1.4981-1/1.4981<.831$ with $1-e^{-1.4981^2/2}>.67438$; use the existing higher-pressure exclusion separately. 

The S59 hazard gate gives $R\le A_4(b)=z^3/(z^2+2)$, $z-3/z=b$, so $b>.722$ as $A_4(.722)<1.47862<R_0=1.4789<r_2(.665)$. Let $r=|x|$, $t=r^2$. Use the following four pressure strips. The lower support bounds $h\le u$ are from [S070](S070-RANK-THREE-DISK-CONTACTS-AT-0655.md) in I–II (the two S67 subcases both imply $1.40$ on strip II), [S066](S066-RANK-THREE-DISK-DEPARTURE-PRESSURE-STRIP.md) in III–IV. The circumradius bounds $r\le M$ follow from [R079](R079-LOWER-DISK-ARC-LONG-POLE-BOUNDS.md) in I and III and [R075](R075-RANK-FOUR-SUPPORT-AT-DISK-CONTACT.md) in II and IV. The pressure bands remain the original S66–67 and R70–73 bands; only their intersections are used.

| case | $[b_0,b_1]$ | $h$ | $M$ | $\lambda$ | $k$ | $\rho$ |
|---|---|---:|---:|---:|---:|---:|
| I | [.722,.750] |1.46|6.2|.20297|.13719|1.63|
| II | [.750,.780] |1.40|5.4|.08199|.15277|1.65|
| III | [.780,.800] |1.38|5.2|.05242|.16770|1.66|
| IV | [.800,.831] |1.38|5.0|.02828|.16053|1.67|

For completeness here is the T85 discounted radial transfer with the sharper constants. Put $d=b-\lambda$, so $0<d\le .80272<R_0-1/R_0$. Thus
$P-d(1-m)\le(R_0-d)e^{-R_0^2/2}$ by monotonicity. Let
\[
 g=e^{-t/2},\quad L=t^2g/2,\quad Z=(R_0-d)e^{-R_0^2/2}+d(1+t/2)g .
\]
Radial projection gives $E(u/L)=1/P,\ E[u(1+t/2)g/L]=(1-m)/P$ under normalized Gaussian boundary measure. Write $X=x-u\nu$. Add the mean-zero divergence of $YX/L$ for a smooth radial multiplier $Y$; it is
$[-Y(1-bu+(1-4/t)u^2)+rY'(1-u^2/t)]/L$
by $\operatorname{div}_\sigma X=3-t+bu$. Therefore
\[
 0\le-E[\mathcal Q/L],\qquad
 \mathcal Q=[(1-4/t)Y+Y'/r]u^2-(Z+bY)u+L+Y-rY'.
\]
Take $D=(r+2)/4$, $s=(r-2.5)/D$, and
$Y=10^{-7}\sum_{j=0}^{12}c_j s^j-k(b-b_0)$ with the following integer rows:
* I: (1448080, 2047930, -1065174, -960669, -47961, 725661, 350153, -598655, -135668, 272312, -11241, -48678, 10765)
* II: (1011747, 2035834, -1103240, -738214, -93012, 173218, 657802, -48659, -524020, 13048, 189183, -2052, -27001)
* III: (870530, 2046230, -1128623, -723148, -39654, 127106, 633263, -16212, -544936, 5043, 212006, -1892, -32791)
* IV: (759942, 2051772, -1141381, -711915, -10710, 78717, 638697, 27610, -595000, -11737, 252809, 190, -43136)

Only the two endpoints of each strip need to be checked, with $Z$ increased by $\epsilon=k(b_1-b_0)^2/4$: indeed $bY$ exceeds its affine interpolant by $k(b-b_0)(b_1-b)\le\epsilon$ and $u>0$.

**Short rational sign calculation.** Use the same degree-thirteen Taylor polynomial $G=\sum_{j=0}^{13}e_j(r-y)^j$ as T85:
$e_1=-ye_0$, $j e_j=-y e_{j-1}-e_{j-2}$ for $j\ge2$, with initial entries
\[
 10^{12} e_0=324652467358,\ 135335283237,\ 11108996538,\
 335462628,\ 3726653,\ 15230
\]
for $y=1.5,2,3,4,5,6$, respectively. Each error at the center is $<10^{-12}$ (exponential series through degree 100 with the next term for the error). For $|r-y|\le1/2$, $|G-g|<10^{-8}$ since the Gaussian characteristic function gives $\sup|g^{(14)}|\le13!!$ and the initial error grows by at most $\exp(3+1/8)$. Also $e^{-R_0^2/2}<.335017469$. Use
\[
 \bar L=t^2(G-10^{-8})/2,\quad
 \bar Z=(R_0-d)\cdot .335017469+d(1+t/2)(G+10^{-8})+\epsilon.
\]
Put $J=D^{13}$, $N=D^{12}Y$, $U=DN$, $V=DN'-3N$, so $U=JY$, $V=JY'$. Define
\[
 a=(t-4)U+rV,\quad z=J\bar Z+bU,\quad c=J\bar L+U-rV,
 \quad \chi=2h a-t z,\quad E_0=h^2 a-h t z+t c,\quad \Delta=4ac-t z^2.
\]
Then $tJ\mathcal Q\ge a u^2-t z u+t c$ at endpoints with the interpolation loss included as above. In this notation $c$ is a polynomial, not the individual integer $c_j$. The following simultaneous *strict lower bounds* on Bernstein coefficients have degrees $15,30,32,58$ respectively. Intersect each interval with $[h,M]$ before the substitution, omitting empty intersections. On $[l,v]$ write $p(l+(v-l)x)=\sum p_j x^j$ and use $\sum_{j=0}^i p_j\binom ij/\binom Nj$ at degree $N$; missing coefficients are zero. This gives by the binomial theorem, at both endpoints of every strip:

| interval | $y$ | $a$ | $\chi$ | $E_0$ | $\Delta$ |
|---|---:|---:|---:|---:|---:|
| $[h,\rho]$ |1.5|.062|.0035|.000024| |
| $[\rho,2.5]$ |2|.15| | |.000033|
| $[2.5,3.5]$ |3|2.8| | |.032|
| $[3.5,4.5]$ |4|69| | |15|
| $[4.5,5.5]$ |5|760| | |1060|
| $[5.5,6.2]$ |6|10400| | |2000000|

Thus the reduced quadratic is positive and increasing from $u=h$ in the first interval and positive on the whole real line in the others. This contradicts $0\le-E[\mathcal Q/L]$ and proves the claim.

Internal audit: the discounted anchor, contact-only hypotheses, matched short/long apertures, and all exact Bernstein rows including the final truncated cells were independently checked. The respective common minima for a, χ, E₀ and Δ exceed .062534, .0035155, .0000242473 and .0000332985. No range beyond the displayed rank, mass and pressure assertions is inferred.
