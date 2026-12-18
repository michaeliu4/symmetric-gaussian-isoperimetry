# Rank R132. Universal pole estimate and conditional χ₉ aperture

This is a necessary-obstruction packet, not a proof of the ninth phase. The contact setup and its dependencies are G097/G101, S53, S59, R27 and R94 as in R121. We only discuss ordinary stable, smooth compact convex centrally symmetric effective cores with \(H=u-b,\ b>0\).

### A. Uniform pole estimate

For every effective \(n=d+1\ge3\), with \(L=\max|x|\),
\[
             L<2+2\sqrt d/b.
\]
Thus no quartic tables are needed if one can afford this bound (a little weaker than the optimized R94 estimates). For an axis e through a longest pole put \(m=E\nu_e^2\in(0,1),\ t=E x_e\nu_e,\ z=\|u\|_2\ge b,\ B=3-(z-b)^2/d\ge 3-Eq\), by \(H^2\le d q\). Convexity gives \(L^2m\le z^2\) via \(u\ge L|\nu_e|\). As in R94,
\[
 t^2\le m(1-m+bt),\qquad t\ge b(1+2m)/(3-Eq)\ge b(1+2m)/B
\]
(the second is the directional trace estimate in positive rank). Since \((1+2m)/B>m\), substitution into \(t^2-bmt\le m(1-m)\) gives \(b^2(1+2m)[1+(2-B)m]\le m(1-m)B^2\). Cancel \(1-m\), using \(B\le3\). Consequently
\[
 bL\le z\sqrt{B^2-2b^2}<zB-z b^2/B .
\]
With \(w=(z-b)/\sqrt d\ge0\),
\[
 zB-2\sqrt d-2b=-\sqrt d(w-1)^2(w+2)+b(1-w)(1+w)\le b^2/(3\sqrt d),
\]
trivially when \(w\ge1\) and otherwise by completing a square, since \((1+w)^2/(4(w+2))\le1/3\). For \(z\ge1/\sqrt d\) the last negative term \(-z b^2/B\) offsets this cost; smaller z gives \(zB\le3/\sqrt d\le2\sqrt d\). This proves the claim.

### B. The prospective lower and upper anchors

Only conditional on the eighth/ninth knot initialization, take the hypothetical last contact \(P=j_9(m),\ \tau_{9,10}\le m\le\tau_{89},\ 0<b\le b_9(m)\). As in R121, take adjacent radii
\[
 R_0=3.172133329552519447744005107223852035369477214469347502255162,\qquad
 r_0=3.0040487658230867263934372048857635630482184932039502913011563208155766.
\]
At \(Y_i=R_0+i10^{-60}\) for \(i=0,1\), the radius \(F_9^{-1}(F_{10}(Y_i))\) lies between \(r_0+i10^{-60}\pm10^{-66}\) by CDF gaps \(>5\cdot10^{-67}\); on these brackets \(\rho_{10}(Y_i)-\rho_9(r)\) is below \(-2\cdot10^{-63}\) and above \(10^{-63}\), respectively. One may use monotonicity of \(\rho_9\) there and the already-proved adjacent single crossing. Hence
\[
 \tau_{9,10}=.56496671390891842010\ldots,\quad
 P_*=.55309889637568567611\ldots,\quad
 b_9(\tau_{9,10})=.34097615161801\ldots,\quad
 b_{10}(\tau_{9,10})=.33492597885468\ldots .
\]
Use R121 at the upper anchor. Throughout the proposed interval this gives \(8<r_9^2<10,\quad .96919<P/m<.978994,\quad P/(1-m)>1.271394429,\quad b<.355317\), by increasing exterior hazard and the decreasing interior ratio. For rank ten at the lower anchor \(9<r_{10}^2<11\) as required.

### C. Higher effective ranks still to obstruct

Let \(R_n(c)=(c+\sqrt{c^2+4(n-1)})/2,\ A_n(c)=\rho_n(R_n(c))/(1-F_n(R_n(c)))\). By S59 and R27, \(A_n(2/\sqrt{n+1})\ge A_n(b)\ge P/(1-m)\), but the edge value at \(n=54\) is already below \(1.270836\) and decreases afterward by S53. Thus the only higher ranks needing treatment are 10–53. For these, in order, \(10^5 b\) strictly exceeds respectively
\[
\begin{array}{c|rrrrrrrrrrr}
10–20&33492&32972&32518&32117&31760&31439&31148&30883&30640&30417&30210\\
21–31&30018&29839&29671&29514&29366&29227&29096&28971&28853&28740&28634\\
32–42&28532&28434&28341&28252&28166&28084&28005&27930&27856&27786&27718\\
43–53&27652&27589&27528&27468&27411&27355&27301&27249&27198&27149&27100
\end{array}
\]
since \(A_n\) at each pressure floor is below \(1.271394429\) by more than \(7\cdot10^{-8}\). In particular \(L<55.22\) by A, and \(L<19.92\) for n=10.

For reproducibility rank-R132.py and rank-R132.out give a short rational replay. The density is \(a_n r^{n-1}\exp(-r^2/2)\), where \(a_1=\sqrt{2/\pi},a_2=1,a_{n+2}=a_n/n\). Use the exponential Taylor sums through orders 259 and 260, integrated termwise for the CDF, with radii rounded upward where required. The series for the two arctangents in Machin’s identity bound π; the remaining square roots use integer square roots at 140 decimals. Output decimals are informational only.

**Internal review.** The coordinator checked the factorization of the pole bound, including the all-directions ordinary stability input and cancellation of (1-m), and independently reproduced the directed adjacent crossing and pressure bounds. The stated rank aperture is a necessary condition for a future ninth-branch deficit, not a settlement of the tenth ambient dimension.
