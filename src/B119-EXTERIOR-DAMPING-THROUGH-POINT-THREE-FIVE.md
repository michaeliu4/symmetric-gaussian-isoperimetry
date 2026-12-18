# B119. Exact exterior damping throughout the remaining pressure aperture

This verifies a **necessary integrated damping bound**, not a pressure exclusion. At any T133 maximizing paired contact with \(0<b\le.35\), write \(a=1/U,\ y=a/b<1,\ B=ab,\ L=\Lambda/b^2\), and use T134's \(W\), \(\omega\). Then
\[
 .597<\omega<.76,\qquad
 W(1)/b<1-y+(b/\omega)(1-y-L),\qquad T<3.516(1-y).
\]
In particular the damping parameter 1, used in place of 1.2, now covers the entire independently unresolved \(.15<b<.349\) band of B118. T133 still needs the paired inward/outward stability comparison there. No geometric candidates are enumerated below.

## 1. Use the second exact term of the exterior exponent

Use V106's \(I_j,J,H,u\). For the upper ratios \(I_j/I_{j-1}\) reduce to \(b=a\) by the conditional stochastic comparison in V106. Set \(A=.35,\ c=.765,\ H(z)=z^3/3-z\), and 
\[
 D(z)=z^4/4-z^3/3-z^2/2+z=\int_0^z(r-1)^2(r+1)\,dr.
\]
The exact exterior exponent is
\[
 u=a\int_0^z\frac{r^2-1}{1+ar}\,dr
  =\frac{a}{1+a}H(z)-
    \frac{a^2}{1+a}\int_0^z\frac{(r-1)^2(r+1)}{1+ar}\,dr .
\]
For \(0\le z\le4\), \(D(z)\ge c(1+Az)H(z)\): if \(H\le0\) it is immediate, and otherwise the difference divided by z is a cubic whose degree-three Bernstein coefficients all exceed .00830 on the subintervals cut by 1.7, 2.4, 2.6, 2.7, 3, 4. Thus
\[
 u\le v=\frac{a(1-ca)}{1+a}H(z),\qquad e^u\ge e^{-2A/3}>.791 .
\]
Also \(v\le .206z^2\): \(a(1-ca)/(1+a)\) increases up to A; \(H(z)/z^2\le13/12\) for \(z\le4\). Use V106's \(u\ge aH\) on \(J\le0\). The two-interval chord of \(e^{tv}\) in the integral Taylor remainder gives exactly
\[
 e^v\le 1+v+v^2[5/24+e^{v/2}/4+e^v/24].
\]
The initial exact subtraction, rather than just a higher Taylor degree, is what makes the larger pressures possible.

## 2. Directed elementary signs for the ratios

For \((j,l)=(3,1),(2,.76)\), take \(J=z^{j+1}/(j+1)-lz^j/j\) and \(K=\int_0^z t^{j-1}(t-l)^2\,\ell(t)\,dt\). Use respectively \(\ell(t)=1.958-.488t\) and \(1.968-.534t\). They minorize \((2+al+at)/(1+at)^2\): for \(a=A\) they lie below the convex tangents at \(t=1.25,1.05\), at \(a=0\) they are ≤2, and the cleared difference is concave in a when \(\ell\ge0\). Where \(\ell<0\) the inequality is automatic. The integrated K is nonnegative up to 4 (its derivative can turn negative only once, and \(K(4)>0\)). Thus on \(z\le4\), the weighted integrand for \((1+al)^2(I_j-lI_{j-1})\) is at most \(e^{-z^2}(J-aK)e^u\), with
\[
 (J-aK)e^u\le J(1+aH)-.791aK+
 \frac{a^2}{(1+a)^2}J_+\big[
 (1-ca)^2H^2(5/24+e^{.103z^2}/4+e^{.206z^2}/24)
 -(1+a)(1+c)H\big].
\]
For \(z>4\), inner weights cost at most \(z^4/4\). The exact derivative \(-(\log f)'=z+(z+a)/(1+az)\) is at least \(4+4/(1+4A)\) on that ray, \(\log f(4)<-12.70\) by §1, and \(z^4\le256e^{z-4}\). The tail costs less than .000043.

Multiplying the resulting upper bound by \((1+a)^2\) gives a degree-four polynomial. Against \(e^{-z^2}dz\) on \([0,4]\), its only inputs are \(\int J,\int(JH-.791K),\int J_+H\), and \(\int J_+H^2(5/24+e^{.103z^2}/4+e^{.206z^2}/24)\), with \(J_+\) starting at \((j+1)l/j\). The maximum Bernstein coefficients over \(a\in[0,.175],[.175,.35]\) are respectively below \(-.0002554,-.0003638\) for \(j=3\), and \(-.0016736,-.0066469\) for \(j=2\). The attached rational replay integrates the 90-term Taylor polynomial of \(e^{-\lambda z^2}\), bounding the error by the integrated next term. This proves \(I_3/I_2<1,\ I_2/I_1<.76\).

## 3. Consequences in the actual maximizing setting

T134's lower stochastic comparison with .35 in place of .38 gives \(\omega>.597\): with \(F(.35)\in(.73517042170,.73517042171)\), \(F(1.05)\in(.53447840175,.53447840176)\), its lower comparison mean exceeds .59792044. Jensen now gives \(E_\mu[t W(t)]\ge\omega W(1)\) and \(x_{\rm ref}<b\) by R139, yielding the claimed inequality. 

The geometric localization \(T\le2.09 W(1)/b+b h_*\) from R159.5 and B116 uses only \(H_{\rm curv}\le2s/b\) and \(a\le b\), not the former .20 limit. Insert \(h_*\le\sqrt{1-B}L+\sqrt{L(T-k)/(1-B)}\). As in B116, maximize in \(\sqrt L\) and use \(2.09/\omega-\sqrt{1-B}\ge1.75\). Then
\[
 T<\frac{2.09(1+.35/.597)}{1-.35/[4(.8775)(1.75)]}(1-y)
 < 3.516(1-y).
\]
These estimates do not extend the other conclusions of R159 above .20 without further work.

**Independent review.** Transport cold-read the pressure domain, shifted exponent, polynomial enclosures, and large-radius absorption. The independent 45-digit quadrature reproduces all four Bernstein extrema; the attached root replay uses directed rational intervals.