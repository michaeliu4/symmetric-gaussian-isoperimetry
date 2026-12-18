# G173. A dual direction in the corrected normal block

Under G170's geometric hypotheses the following hold (notation there):
\[
 E[q|\nabla x|^2+\omega G]\le c\, EK
 \quad \text{for }(\omega,c)=(3.2,2.198),(5,3.26),(7,4.48),(9,5.71).
                                                               \tag{173.1}
\]
Independently, each **fixed ambient unit vector** e obeys
\[
 q|\nabla (We)|^2\le K+2G+\tfrac58 q|\nabla x|^2,\qquad
 E q|\nabla (We)|^2\le 2.374 EK .                              \tag{173.2}
\]
Thus for the directional V95 ground test one may replace the full 2.611 of G170 by 2.374, without any new stability, pressure, spectral or dimension hypothesis. The coefficient in the ambient Frobenius estimate is **not** replaced. Rank suggested retaining the larger Gauss multipliers for the trace tests.

## 1. The two annihilators

Let \(a=\alpha,\ \gamma=a^2-xa,\ V=|\gamma|^2\), and write \(P=\nu\nu^\top\). In each tangent derivative, \(B=s\nabla_i W\) is a symmetric ambient matrix satisfying two simultaneous constraints:
\[
      B:a=0,\qquad B:(P-3\gamma)=0.
\]
Indeed its tangent block is \(s\nabla_i a\), its normal slot \(s\partial_i x=3s\gamma:\nabla_i a\). For every symmetric B subject to these annihilators,
\[
                \|B\|_{\rm op}^2\le |B|^2-\tfrac38(B:P)^2.       \tag{173.3}
\]
To see this, the squared norm on the right has dual squared norm \(|Y|^2+(3/5)(Y:P)^2\). For a unit vector v put \(Y=vv^\top,\ h=Y:P,\ y=Y:a,\ z=3Y:\gamma\). The annihilators are orthogonal in the dual norm, so the squared dual distance of Y to their span is
\[
 1+\tfrac35 h^2-y^2-\frac{(\tfrac85h-z)^2}{\tfrac85+9V}.
\]
Convexity gives \(z\le3(x^{1/3}-x)y\le\sqrt{4/3}\,y\); also \(9V\le9(x^{4/3}-x^2)\le4/3\). Thus
\[
 y^2+\frac{(\tfrac85 h-z)^2}{\tfrac85+9V}
 \ \ge\ \frac{(\tfrac85 h)^2}{\tfrac85+\tfrac43+\tfrac43}
 =\tfrac35 h^2
\]
by Cauchy. The dual distance is at most one. Test against B and maximize over v to obtain (173.3). Applying this to every derivative and using G170 gives (173.2), since \(1+(5/8)2.198=2.37375\).

## 2. Retaining the Gauss multiplier

For (173.1) use the G170 pointwise proof for \(c K+\omega\mathcal P-q|\nabla x|^2\). Distinct indices are still immediate by \(c>\omega/3\). In its singleton block replace
\[
 D=3c-\omega t^2,\quad L=c+\omega-2\omega t^2,\quad N=t(L+\omega t^2).
\]
The mixed term becomes \(-2v(NR+\omega t^2 Z)\), the diagonal \(D+4\omega t r_j\), and the RZ term \(-2\omega t RZ\), where Z here denotes the moment in G170. The same transport to two endpoints applies. In the final matrix leave A, B and F in the same form with the new D,L,N, and take
\[
 E=-N-\omega t^2 h-9pfY,\quad J=-p(L+\omega th-9xY),\quad
 H=D+4\omega th-wp(L+2\omega th+9Y^2).
\]
The leading minor signs have exactly the same clearing powers and bidegrees as in G170. Cut its u interval at the value listed; the two entries in each column are strict lower bounds on the ordinary Bernstein coefficients in the two subintervals:
\[
\begin{array}{c|c|rr|rr|rr}
 \omega&\text{cut}&\multicolumn{2}{c|}{1}&\multicolumn{2}{c|}{2}&\multicolumn{2}{c}{3}\\
 3.2&.418&2.02&2.78&.0082&.0105&.132&.165\\
 5&.374&3.18&5.06&.0538&.0590&1.222&1.345\\
 7&.355&4.45&7.38&.0685&.0802&2.136&2.477\\
 9&.345&5.70&9.62&.0852&.0895&3.290&3.498
\end{array}
\]
The companion exact-rational replay is the G170 replay with the displayed substitutions. The weight-one Gauss identity \(E\mathcal P=-EG\) completes (173.1).
