# G128. An explicit vanishing-pressure window and an ambient pressure bound without a convexity assumption

Use the notation, directed constants and proof inputs of B049, B053 and T120, and put \(x_0=9\cdot10^{-6}\), \(c=1/\sqrt\pi\). Then
\[
 I_\infty(1/2+x)\ge c-410 x^2\quad(0\le x\le x_0).
\]
In particular if \(N\ge60000\) and \(|m-1/2|\le10^{-5}/\sqrt{N-1}\), every variational multiplier of an **arbitrary** prescribed-\(N\) minimizer has absolute value below .06217. No convexity, compactness, sign or free axis of this prescribed minimizer is assumed.

## 1. Move B049 off its endpoint

Write \(P(x)=I_\infty(1/2+x)\) and \(b(x)=-P'_+(x)\). Retain \(D,p,D_0,D_1,p_0,c_-,c_+\) from B049:
\[
 D_0=.0742937409585,\quad D_1=.0742937409586,\quad p_0=.5497335779825,\quad
 c_\pm=.56418958354776\pm10^{-14}.
\]
Set \(B=.06450,\ g=B+3.5165x-.4875x^2+3.5x^3\). I claim \(b(x_0)<g(x_0)<.064532\). If not, for \(x\in[x_0,D]\) we have
\[
 P(x)\le M=c_++Bx_0-Bx-1.5x^2,\qquad
 P(x)\ge L=p_0+BD_0+1.5D_0^2-3x_0D_0-Bx-1.5x^2.
\]
Indeed \(P(0)=c,\ P(x_0)\le c-1.5x_0^2\), and the T120 slope floor \(b'\ge3\) distributionally implies \(b(x)\ge B+3x\) there since \(g(x_0)>B+3x_0\). Integrate from either endpoint (the harmless \(-3x_0D_0\) slack can be dropped).

The identical B049 argument applies to these replacements. For reproducibility set \(y=1.9999-g'M,\ z=(c_+-L)/L,\ \mathcal L=-3\sum_{k=1}^6(2x)^k/(k c_+)+3(z-z^2/2+z^3/3)/c_-\). On \([0,D_1]\) the Bernstein minima of \(L,c_+-L,g,y,g-y\) are at least \(.54973,.001386,.06450,.015925,.04857\), and for
\[
 W=(g+y)L^3[.329y-3g-\mathcal L]+(1+g)yL^3
\]
the minimum of the 17 coefficients exceeds .00009548. To check, expand in powers and replace each \(x^k\) at index \(i\) by \(D_1^k\binom ik/\binom nk\) for degree \(n=2,2,3,4,4,16\), respectively. This is the B049 replay with the new \(B,L,M\) above. Thus in \(b\le g\) we have \(b'>g'\) a.e. by the same normal Jensen argument, and hence \(b\ge g\) on \([x_0,D)\). But
\[
 p_0+\int_{x_0}^{D_0}g(x)\,dx+1.5x_0^2-c_+>1.47\cdot10^{-7},
\]
contradicting \(P(x_0)\le c-1.5x_0^2\).

## 2. Sharp order, coarse constant

For a.e. \(0<x<x_0\), G029 gives a compact smooth convex effective winner of rank \(n=d+1\ge8\) with pressure \(b=b(x)\in(0,.06454)\). It is an ordinary minimizer in its effective ambient rank. Thus B038 and the strict chi median bound give
\[
 b\ge b_n(1/2)>\frac{1}{3\sqrt{d+1/3}},
\]
so \(d\ge27\). Set \(r=R/\sqrt d\) where \(R-d/R=b\). Then \(r\le1+.06454/(2\sqrt{27})+.06454^2/(8\cdot27)<1.00624\). T129 §4 and G122's off-half form through the first inequality (122.2) apply: that step has no \(d\ge78\) restriction, using only T124–127 and ordinary stability on this compact convex core. As \(P(x)\le c\), the nonnegative T127 remainder gives
\[
 \frac bU(E f)^2-.307 b^2
 \le 4\!\left(1-\frac{c-1.5bx}{P(x)}\right)\le6bx/c,\qquad f=.455+.35|A|.
\]
The last numerator \(c-1.5bx\) is positive. As in G122, Cauchy for curvature, \(U\le R\) and monotonicity of \((.455+.35(y-b/\sqrt d))^2/y\) on \(0<y\le r\) give
\[
 \frac{(E f)^2}{U}\ge\frac{(.455+.35/r)^2}{r\sqrt d}>\frac{.640}{\sqrt d}.
\]
Since \(b\sqrt d\le2\) by R27, we get \(.013b<6x/c\), whence \(b<820x\). Integrate using local Lipschitz continuity of the concave profile and \(P(0)=c\).

## 3. Transfer to arbitrary prescribed minimizers

Let \(\beta\) be the absolute multiplier at mass m. By symmetry orient toward increasing larger-side mass \(1/2+\Delta\) where \(\Delta=|m-1/2|\); at half use the orientation with nonpositive multiplier. First variation and concavity make \(-\beta\) a supergradient there. The median ball competitor, G122 and G127 give \(I_N(1/2+\Delta)\le c(1+.05570/(N-1))\). Therefore
\[
 \beta\le\frac{I_N(1/2+\Delta)-I_\infty(1/2+x_0)}{x_0-\Delta}
 \le\frac{.05570c/(N-1)+410 x_0^2}{x_0-10^{-5}/\sqrt{N-1}}<.06217
\]
for \(N\ge60000\), as claimed. This is a pressure control, not a convexification.

**Review.** Rank and the coordinator independently reproduced the degree-16 coefficient bound and endpoint contradiction. This proves a pressure bound on prescribed minimizers, not their convexity.
