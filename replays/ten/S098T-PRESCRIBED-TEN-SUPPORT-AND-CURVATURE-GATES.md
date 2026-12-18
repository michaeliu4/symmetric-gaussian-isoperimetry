# S98t. Short, long and angular apertures in ten dimensions at the nine/ten knot

Assume a smooth compact centrally symmetric convex ordinary even-stable Gaussian core with full rank 10 and \(H=u-b\), where
\[
 .3332\le b\le.341,\qquad m\in[.56496671,.56496672],\qquad
 .978\le p=P/m\le.9791.
\]
We claim
\[
 2.27<u\le |x|<19.3,\quad C=3-Eq<2.133,\quad
 K_{107}(\zeta=.76,R)<.0378\quad (3.17213\le R\le3.17214).
\]
Here \(q=|A|^2\), and K is the R107 angular price before trace subtraction. This is only a set of necessary estimates, requiring neither a free line nor an exact perimeter. At the nine/ten knot, the displayed p bounds follow from the stated b bounds, the R140 scalar brackets, and B058 at a maximum: if \(P=J-(1-8(m-1/2))g\), then \(0\le8g\le b_9-b\le.341-.3332\), \(J\in(.55309889,.55309890)\). The effective pressure aperture itself should be verified separately.

**Short support.** No long or curvature bound needed. If \(|s|=|x\cdot e|\le h=2.27\) for a unit direction e, let \(z=\nu\cdot e,\ y=s^2/h^2,\ a=sA(y)\), where \(10^8 A\) has ascending coefficients
\[
 (100000000,96835679,85137761,168415850,-630492665,1831034570,-2857355478,2292923861,-748037677).
\]
Use the S63 identity
\[
 E[1+sa-a'+a'z^2-(b a+p s M(s))z]=0,\quad
 M(s)=\sum_{i\ge0}s^{2i}/(2i+1)!!.
\]
Indeed \(E[a'(1-z^2)]=E[a(s-bz)]\) by the drift of \(s\), and \(E[sM(s)z]=m/P\) by weighted divergence in the e-direction. With \(D=A+2yA'\) and \(C_0=h^2 A+(1-D)/y\), the bracket is bounded below by
\[
 y C_0+D z^2-\sqrt y\,|z|h(.341A+.9791 M_+),\quad
 M_+=\sum_{i=0}^{11}(h^2 y)^i/(2i+1)!!+1.3(h^2 y)^{12}/25!! .
\]
Indeed the series ratio in the last tail is at most \(h^2/27\). Both A and D have degree-24 Bernstein ordinates at least one on \([0,1]\); the degree-24 ordinates of \(4D C_0-h^2(.341 A+.9791M_+)^2\) exceed .01154 on each quarter interval. Here and below to check a stated degree n for a polynomial \(\sum c_i y^i\) on \([a,a+l]\), the ordinate at j is \(\sum_i c_i\sum_{r=0}^{\min(i,j)}\binom ir a^{i-r} l^r\binom jr/\binom nr\). Thus the bracket is positive off \(s=z=0\), impossible. Since e is arbitrary this gives the inradius bound.

**Long support.** Use the R94 obstruction exactly as in R121 with \(b_0=.3332,\ L_0=19.3\). Put \(y=z^2/L_0^2,\ I=1+2y,\ B=3-(z-b_0)^2/9\). All degree-12 Bernstein ordinates of
\[
 b_0^2 I(I-By)-y(1-y)B^2
\]
on intervals \([i/4,(i+1)/4],\ 1\le i\le13\) exceed .0001218. Also \(L_0>3\sqrt3,\ 11/L_0^2<.08\), so the circumradius is strictly below \(L_0\).

**Curvature and angular price.** The exterior hazard \(P/(1-m)>1.2701\). Apply R123 with \(n=10,\ d=9,\ r=3.1753412\) rounded upward at pressure .341. Its elementary integrals satisfy
\[
 .78418154<I_{10}(r)<.78418155,\qquad .12660333<Q_{10}(r)<.12660334 .
\]
These brackets follow directly by the R123 recurrence (or integrate the finite powers of \(t+r\), using the alternating series through order 100 in \(e^{r^2/2}\) and in the Gaussian primitive at r, with twice the first omitted absolute term and \(\pi\) to 40 decimals). Hence
\[
 C\le 3-9/r^2+(1/1.2701-I_{10}(r))/Q_{10}(r)<2.133.
\]
The R107 variable z satisfies \(3z+1/z\le b+C/b<6.743\), so \(.159<z<2.09\). With \(\zeta=.76,\ \eta=(R-\zeta)/(R^2-bR+1),\ \alpha=(\zeta+\eta)/R\), direct interval bounds give
\[
 .24107<\eta<.24169,\qquad .31557<\alpha<.31579.
\]
By R107 the maximum of \((\alpha z-\eta)^2/(1-bz+z^2)\) on the enlarged interval occurs at an endpoint: \(2\alpha-b\eta,\ 2\eta-b\alpha>0\). At .159 and 2.09 the expression is below .037771 and .037699 respectively, as asserted.

