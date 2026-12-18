# S98zzzz. One more rank from the signed price of the complementary trace

Use the 15/16 positive T133 hypotheses and notation of S98zzzx–y, now **\(d=34\)** (so \(n=35\)). From V226a, \(a>.1854\): at .1854,
\(.2495-a-.295(34a^2+.262a-1)=.0000076392>0\).
Then necessarily
\[
 D<.232,\quad .1854<a<.1866,\quad \mu<.267,\quad L<.84 T,\qquad
 x_{\rm ref}-a>.271D .
\]
This is incompatible with any independent reference-price estimate \(x_{\rm ref}-a\le.270D\) on the displayed parameters. In particular this rules out the stated rank **when combined with V226b**; no interpolation of older pressure constants is implicit.

## 1. Cubic interface and first bound

Use T218, the general part of R303, and T212–213 at \(\sigma=.576<.772-.00575(34)\). Hence \(U\le m R,\ m=1+1/\sigma\); use this m instead of 3 throughout (Y.1). We have \(\eta=.948,\ c=.745,\ L\le.857T,\ T\le.831D,\ \Lambda\le.049D\). The starting bounds from \(34a^2<1.284\) are \(a<.1945,\ y<.751,\ D<.335,\ X<.068\). T215 §4 still gives \(g\ge 1/(2+X)+.0065\), since with .068 instead of .067 in S98zzzy §2 the endpoints of the same concave test on \([.0156,.469]\) still exceed .0069 and .139.

Keep S98zzzy's formulas for \(\mu_+\) and j, and allow \(L/T\le e_0\); thus \(e=.604/(1/e_0-j)\) is the upper endpoint on \(l=L/D\). The table gives two successive inputs. The two quantities \(q,h\) are those **in (Y.1)**, recalculated at the printed g,c.
\[
\begin{array}{c|ccc|cc|ccccc}
 K&D_0&A&Y&X<&\mu_+<&j&g&c&e_0&e\text{ (approx.)}\\\hline
 .240&.335&.1945&.751&.06738&.30961&.307&.490&.745&.857&.702439\\
 .232&.240&.1873&.723&.06084&.27013&.301&.491&.650&.840&.679051
\end{array}
\]
For precision j before rounding is below .30644 and .30029. In the two rows, respectively, (Y.1)'s denominators \(q\eta-mh p^2(Y/g)^2\) exceed .69556 and .72636; \(p^2 l+u(l)<.138\) at both endpoints. In (X.3) test at \(D=K,\ b=b_-,\ y=(\sqrt{1+136(1+K)/b_-^2}-1)/68\), by the same monotonicity (the left bracket exceeds \(.490/.751-.138>.51\)). The three quadratic controls of S98zzzy are bounded below as follows by direct substitution:
\[
\begin{array}{c|c|ccc}
 K & y\text{ bracket}&0&\text{mixed}&e\\\hline
 .240&(.72250272,.72250273)&.02144&.01120&.00135\\
 .232&(.72012173,.72012174)&.02104&.01162&.00257
\end{array}
\]
Thus the first row gives \(D<.240,\ y<.723,\ a<.2591(.722503)<.1873\), independently of what follows.

## 2. Normal feedback and the price of the same remainder

With \(c=.745,\ j=.307\) from row 1 the R303 §1 estimate improves:
\[
 R\le R_0-\frac{1-pc-j}{\eta(1-pc)}\Lambda,\quad
 R_0=\frac{.604p^2(.240)}{\eta(1-pc)}<.01305,\quad
 \Gamma=R+\Lambda<.01714
\]
using \(\Lambda\le.049(.240)\). Take \(v=.270,\ f=(\sqrt{4v(1-v)+p^2v^2}+pv)/2\). Then R303 §1 applies:
\[
 \frac{b_-(v-.1873 f)^2}{f(1-.1854 f)}>.01916,\qquad
 \max_{s=.466 b_-,f}\left[\frac{s}{1-v+b_-s}
      +\frac{.01305}{s}(1/\sigma+1/(1-pc))\right]<.644.
\]
Thus use \(c=.650\). To enter the second row it remains to justify \(L/T<.840\). Use the second row's \(Y,g,j\), which were obtained using only \(.857\), **not** .840, and its new c. If \(L\ge.32T\), R303 §2 gives \(R>.380b^2L\). In the inequality preceding (Y.1) retain \(R/b^2\) as the scalar variable (before using \(R/b^2\ge R/p^2\)); the combined coefficient of \(R/b^2\) is strictly negative, since \(q\eta-mh p^2(Y/g)^2>0\). Together with \(D\ge(T-jL)/.604\), this gives
\[
 \frac LT\le
 \frac{1-h/.604}{q(1+.380\eta)-h[j/.604+p^2(1+.380m(Y/g)^2)]}
 <.83725 .
\]
The case \(L<.32T\) needs nothing further. This is a simultaneous upper and lower bound on a single \(\mathcal R\), not an extra payment extracted from the spectral slack.

This proves the assumptions of the second row and hence \(D<.232,\ a<.2591(.720122)<.1866\). Re-evaluation of \(\mu_+\) at \(A=.1866,\ D_0=.232\) gives \(<.26673\). Finally \(.2495-.2591(.720122)>.271(.232)\).
