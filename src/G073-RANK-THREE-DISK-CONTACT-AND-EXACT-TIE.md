# G073. Exact rank-three disk contact through the lower knot: an angular repayment

Let \(\tau=\tau_{23}\), \(R=F_3^{-1}(\tau)\), \(J=\rho_3(R)=j_2(\tau)\), \(B=R-2/R\), where \(F_i,\rho_i\) denote the radial chi distribution and density. Suppose that a smooth, compact, centrally symmetric stationary convex core in rank three is evenly volume-stable and satisfies the odd form \(Q_1\ge0\), with \(H=u-b,\ m\ge\tau,\ P=j_2(m),\ 0<b\le .712\). **Then \(m=\tau\), the core is the centered radius-\(R\) ball, and \(b=B\).** This is a contact theorem in a pressure window, not an assertion about arbitrary deficits. It addresses the pressure degeneracy at the legitimate sphere/disk tie.

Use S59 or S10: \(P/(1-m)\le A_3(b)=\rho_3(R_3(b))/(1-F_3(R_3(b)))\), where \(R_3-2/R_3=b\). The sphere hazard is strictly increasing (strict log-concavity of its radial density, or integrate its strictly decreasing translated density ratios). Since \(P/(1-m)=r_2(m)\ge r_2(\tau)=A_3(B)\), it suffices to take \(B\le b\le .712\). Then [G072](G072-RANK-THREE-CONTACT-CIRCUMRADIUS-TO-TAU23.md) and [G069](G069-RANK-THREE-CIRCUMRADIUS-THROUGH-0707.md) give \(r=|x|\le4.6\), and the table below gives \(u\ge h\) by [G071](G071-DISK-ARC-SHORT-SUPPORT-TO-THE-LOWER-KNOT.md). In particular \(b<b_2(\tau)\), so G71 applies.

### The angular term and the moving pressure

Use \(t=r^2,\ G=t-u^2,\ L=r\rho_3(r)\). The assumed odd quadratic form \(Q_1\ge0\) follows at a dimension-free minimizing contact by stable product with a free line, as checked in [S078](S078-RANK-THREE-DISK-ARC-0712-TO-078.md), or intrinsically under positive curvature by [R070](R070-DUAL-BODY-AND-GAUSSIAN-PRODUCT-STABILITY.md). The angular identity in S078 with multiplier \(g(t)=t^{-1/2}\) yields
\[
 E[(4-t)G/t-3G^2/t^2]\le0.
\]
As \(G^2/t\le4(r-u)^2\), we may add the following angular correction to the radial calibration in S66 for every \(\lambda\ge0\):
\[
 \mathcal Q=L-Zu+Y[(1-3/t)u^2-bu+1]-Y'G/r
 +\frac{\lambda L}{t}\{(4-t)G-12(r-u)^2\},
 \qquad Z=J+d(\tau-F_3(r)).                                              \tag{73.1}
\]
Here \(d\) is a comparison pressure, not the geometric one, and the prime is \(d/dr\). Indeed radial projection gives \(E[(L-Zu)/L]=[P-J+d(m-\tau)]/P\le0\) for every \(d\le b_2(\tau)\) by the disk tangent, and the \(Y,Y'\) terms divided by \(L\) are minus the surface Gaussian divergence of \(Y x^\top/L\). Thus \(E[\mathcal Q/L]\le0\).

The key at the tie is to set \(Y(R)=0\) and
\[
                      d=B+(b-B)Y'(R)/J.                                 \tag{73.2}
\]
Then \(\mathcal Q(r,r)=L-r Z+(t-2-br)Y\) has a double zero at \(R\): its first derivative there is \(R[(d-B)J-(b-B)Y'(R)]\). Without the angular contribution the two necessary inequalities at \(b=B\) force \(Y'(R)=J/2\) (use the second derivative along \(u=r\) and the first along decreasing \(u\)). With it, the allowed slope has a strict interval, because the term is positive to first order as \(u\) decreases at \(R<2\). This removes the degeneracy without discarding the legitimate equality case.

### Explicit choices

Write \(D=(r+2)/4,\ s=(r-R)/D,\ Y=\sum_{j=0}^{12}c_j s^j-k(b-b_0)\). Use the rows

| row | \([b_0,b_1]\) | \(h\) | \(k\) | comparison \(d\) |
|---|---|---:|---:|---|
| 1 | \([B,.700]\) | 1.675 | 0 | (73.2) |
| 2 | \([.700,.702]\) | 1.65 | .3465 | \(B+1.6(b-B)\) |
| 3 | \([.702,.704]\) | 1.65 | .3465 | \(B+1.6(b-B)\) |
| 4 | \([.704,.708]\) | 1.625 | .4095 | \(B+1.8(b-B)\) |
| 5 | \([.708,.712]\) | 1.60 | .4095 | \(B+1.8(b-B)\) |

Integer columns after the row number are \(10^{10}\lambda\) and \(10^{10}(c_0,\ldots,c_{12})\):

~~~text
1 99279335 | 0 2460264037 -35966488 -300294341 780403465 -14966562715 48268403768 -81491136973 83431203220 -52898130212 20081897063 -4114518851 339332700
2 87463427 | -15105901 2458686917 -65464356 -515131769 1411274703 -10222417161 20069458467 -14934160122 -4518748082 17289155431 -13569099524 4825970074 -673595270
3 72567531 | -22847928 2455376767 -84702078 -713349630 2271775211 -8534697664 4286466019 25291938607 -59231463181 61558771472 -34950950037 10530514074 -1321499905
4 66112336 | -36272165 2458984537 -106930691 -831649183 2724268226 -6874715892 -7618712891 54640401359 -98973583197 93857370606 -50664839196 14755379857 -1804755306
5 56485278 | -55003806 2461763220 -107685560 -874452447 2442331305 -5759035533 -6102181500 42476368139 -75165455456 70148971543 -37486619632 10856471827 -1325008571
~~~

In row 1, \(Y'(R)=4c_1/(R+2)\). In every row \(0<d<.725<b_2(\tau)\). At fixed \(r,u\) the only quadratic term in \(b\) is \(k u b^2\); thus it suffices to check the endpoints with \(Z\) increased by \(\epsilon=k(b_1-b_0)^2/4\) (a lower estimate for the interpolated quadratic). The factor of \(L\) is at least \(1-.01(4.6^2+12)>0\), so \(L\) may be lowered everywhere.

### Elementary scalar check, including the double zero

For \(y=R,3,4\) put \(\xi=r-y\), \(|\xi|\le.60\), and approximate \(g(r)=\sqrt{2/\pi}\exp(-r^2/2)\) by \(g_*=\sum_{j=0}^{19} a_j\xi^j\). Use \(a_1=-y a_0,\ ja_j=-y a_{j-1}-a_{j-2}\) and the data

| \(y\) | \(a_0\) | \(F_0\) | \(e\) |
|---|---:|---:|---:|
| \(R\) | \(J/R^2\) | \(\tau\) | \(10^{-10}\xi^2\) |
| 3 | .008863696823876 | .97070911346511 | \(10^{-10}\) |
| 4 | .000267660451530 | .998866015710215 | \(10^{-10}\) |

Set \(\widehat L=r^3(g_*-e)\),
\(\widehat Z=J+d(\tau-F_0-\int_0^\xi (y+v)^2 g_*(y+v)\,dv)+\epsilon+e\).
Here \(g_*(y+v)\) means the displayed polynomial evaluated with \(\xi=v\).
These are a lower and an upper bound, respectively. The Fourier Gaussian moment estimate \(\sup|g^{(20)}|\le .8\cdot19!!\) bounds the Taylor remainder by \(2.2\cdot10^{-14}\xi^2\); errors at centers 3 and 4 are below \(10^{-14}\) before propagation, and are magnified by at most \(\exp(4\cdot.6+.6^2/2)<14\). The integral error stays below the stated allowance, also with its \(\xi^2\) factor at center \(R\).

Rational enclosures for substitution are
\[
 R=1.804492794994589508,\quad J=.510007742681526467,\quad
 \tau=.646213726671989378
\]
each within \(10^{-18}\). One way to reproduce these is to bracket \(R\) by \(1.804492794994589507840\) and \(1.804492794994589507841\); \(\exp[-(\rho_3/(1-F_3))^2/2]-(1-F_3)\) has values respectively \(>10^{-23}\) and \(<-2\cdot10^{-23}\) there. The scalar values follow from the exponential series through order 100 and its integrated radial version for \(F_3\), with the next term bounding the alternating tails and \(\pi\) enclosed to 35 decimal places.

For exact sign details write
\[
 W=D^{13},\quad N=D^{12}Y,\quad V=DN'-3N,
\quad tW\widehat{\mathcal Q}=a u^2-pu+f,
\]
where the hat means using \(\widehat L,\widehat Z\). The three polynomials are
\[
\begin{split}
 a&=(t-3)DN+rV+\lambda W\widehat L(t-16),\\
 p&=t(W\widehat Z+bDN)-24\lambda r W\widehat L,\\
 f&=t(W\widehat L+DN-rV)-\lambda tW\widehat L(8+t).
\end{split}
\]
Use \(E_z=az^2-pz+f,\ D_z=2az-p,\ \Delta=4af-p^2\). On the intervals below, \(a\) has all coefficients \(>.097\), in the degree-76 binomial basis. The other required lower bounds hold simultaneously at both pressure endpoints. In rows 2–5 let \(\xi_0=h-1.804493\) and \(\xi_1=-.145,-.145,-.154,-.170\), respectively.

| rows | \(y\) | interval in \(\xi\) | polynomial and strict coefficient lower bound |
|---|---:|---:|---|
| 1 | \(R\) | \([-.129493,-.01]\) | \(\Delta>3.1\cdot10^{-7}\) |
| 1 | \(R\) | \([-.01,.01]\) | \(-D_r>.00017,\ E_r/\xi^2>.0157\) |
| 2–5 | \(R\) | \([\xi_0,\xi_1]\) | \(D_h>.00024,\ E_h>1.8\cdot10^{-6}\) |
| 2–5 | \(R\) | \([\xi_1,.01]\) | \(\Delta>1.4\cdot10^{-6}\) |
| all | \(R\) | \([.01,.596]\) | \(\Delta>1.2\cdot10^{-6}\) |
| all | 3 | \([-.60,.50]\) | \(\Delta>.042\) |
| all | 4 | \([-.50,.60]\) | \(\Delta>151\) |

For reproduction, expand first in powers of \(\xi\), using \(N=\sum c_j(r-R)^jD^{12-j}-k(b-b_0)D^{12}\). In the central row the first two coefficients of \(E_r\) vanish identically by (73.2); discard these before any enclosure. On \([l,h']\) substitute \(\xi=l+(h'-l)v\) and for the resulting power coefficients \(p_j\) take \(\sum_{j\le i}p_j\binom ij/\binom{76}j\), \(0\le i\le76\). The bounds allow rational interval substitution of the displayed enclosures with \(R-R=\tau-\tau=0\) at \(y=R\). Thus the sign check uses polynomial identities and the binomial theorem.

Positive \(\Delta\) gives strict positivity for every \(u\), while the \(D_h\) or \(-D_r\) signs put the minimum on \([h,r]\) at the corresponding endpoint. In the central row there can be equality only for \(r=u=R\). Consequently (73.1) and the expectation inequality force \(r=R\) on the entire boundary, and the stationarity equation then gives \(b=B\). No unrestricted higher-rank conclusion follows from this rank-three argument.

Independent audit: Stability and the coordinator verified the geometric argument, the exact double-zero cancellation, contact-pressure order and support apertures. The coordinator independently proved the knot bracket with signed residuals in (1.1509,1.1510)·10⁻²³ and (−2.6527,−2.6526)·10⁻²³, and reproduced the ten rational interval sign tables including division by the exact double zero. The first-column minima include −D_r>.00017376 and E_r/ξ²>.015756. The exact spherical equality is preserved, not replaced by a strict inequality at the tie.
