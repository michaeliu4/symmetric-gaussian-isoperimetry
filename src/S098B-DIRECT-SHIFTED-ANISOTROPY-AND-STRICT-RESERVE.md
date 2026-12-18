# S98b. A direct anisotropy bound and a strict curvature reserve, without the spectral relaxation

Take a smooth compact convex Gaussian stationary core of effective rank \(n=d+1\ge3\), \(H=\operatorname{tr}A=u-b\), with \(A=D\nu\) extended by zero on the outward normal, \(u=x\cdot\nu,\ X=x-u\nu,\ \Pi=I-\nu\nu^\top\). Let \(E\) be Gaussian perimeter probability, \(T=E x\nu^\top=E A+bN\) by tangential Gaussian divergence, \(N=E\nu\nu^\top,\ U=Eu,\ V=\operatorname{Var}u,\ S=E|X|^2=d+bU-U^2-V\). No coordinate symmetry is required. Use \({}^\circ\) for **ambient** traceless part, \(B=A-(H/d)\Pi\) for the tangential traceless part, and set
\[
 L=E|B|^2=E q-\frac{(U-b)^2+V}{d},\qquad q=\operatorname{tr}A^2.
\]
The test works with any real shift \(\zeta\); put \(\delta=(\zeta-b)/(U-b)\), whose denominator is \(E H>0\).

## A. Direct shift, exact orthogonal decomposition

The matrix
\[
 Y=\frac d n(1-\delta) B+\delta(u-U)(\nu\nu^\top-I/n)
     +\frac{1+d\delta}{n}\mathrm{sym}(\nu X^\top)
\]
has \(EY=(T-\zeta N)^\circ\). Here \(\mathrm{sym}\) averages with the transpose. Indeed
\(EB=T-bN-(U-b)I/d+E[(u-b)\nu\nu^\top]/d\)
and \(E\,\mathrm{sym}(\nu X^\top)=T-E[u\nu\nu^\top]\); the unobserved weighted normal matrix cancels. The three summands are pointwise orthogonal. Thus, exactly,
\[
 \|(T-\zeta N)^\circ\|^2+ E|Y-EY|^2
  =\frac{d^2}{n^2}(1-\delta)^2L+\frac d n\delta^2 V
       +\frac{(1+d\delta)^2}{2n^2}S .                               \tag{98b.1}
\]
The norm throughout is Frobenius. When ordinary even volume stability and central symmetry are available, the centered dilation estimate improves the available input to
\[
 d L\le (1-b/U)(S+V)-(1+2d/U^2)V,
\]
since \(E q\le1-b/U-2V/U^2\). The same substitution works below.

**Quantitative strictness.** Put \(F=\operatorname{div}_\gamma X=d-|x|^2+bu\) and \(J=E A(X,X)\). Then for \(S>0\)
\[
 E|Y-EY|^2\ \ge\
 \frac{J^2}{n^2\{(d/n)(2S-bJ)+2E|AX|^2\}}>0.                          \tag{98b.2}
\]
Indeed the traceless matrix
\(Z=F(\nu\nu^\top-I/n)+2\mathrm{sym}(\nu(AX)^\top)\)
is centered by Gaussian tangential divergence of \((\nu\nu^\top-I/n)X\). Its squared norm averages to the expression in braces by \(E F^2=-E(X\cdot\nabla F)=2S-bJ\). Moreover
\[
 E\langle Z,Y\rangle
 =\tfrac{d\delta}n E F(u-U)+\tfrac{1+d\delta}n J
 =J/n
\]
by \(\nabla u=AX\). Apply Cauchy to \(Y-EY\). If \(J=0\), convexity forces \(AX=0\), so \(u\) is constant and the convex body is an origin-centered ball, contradicting \(S>0\). This also shows that every nonround smooth convex core pays a strict residual for every shift, including the special shifts killing the normal or the mixed term.

## B. Matrix regression improving the tangential price

For any traceless symmetric K set
\[
 a_K=\mathrm{tr}(K^2N),\quad m_K=\mathrm{tr}(KN),\quad
 z=\nu^\top K\nu,\quad K_T=\Pi K\Pi+(z/d)\Pi.
\]
Then \(E|K_T|^2=|K|^2-2a_K+(1-1/d)Ez^2\) and \(E|\Pi K\nu|^2=a_K-Ez^2\). Choose \(0\le t\le n/d,\ g=1-1/d+t\); take \(t>0\) if \(\delta\ne0\). Pair Y with K, testing the three pieces against \(K_T,\ \sqrt{t}(z-m_K),\ \sqrt{g}\Pi K\nu\) in their respective spaces. Cauchy gives
\[
 \langle T-\zeta N,K\rangle^2
 \le \left[\frac{d^2(1-\delta)^2}{n^2}L+
        \frac{\delta^2}{t}V+\frac{(1+d\delta)^2}{n^2g}S\right]
      \left[|K|^2-(n/d-t)a_K-tm_K^2\right].                         \tag{98b.3}
\]
Omit the zero term at \(t=\delta=0\). The cancellation of \(E z^2\) is exact. For \(\zeta=b,t=0\) this becomes
\[
  (n/d)^2\langle T-bN,K\rangle^2
  \le\left(L+\frac S{d(d-1)}\right)
          \left(|K|^2-\frac nd \operatorname{tr}(K^2N)\right).
\]
For \(t=n/d\), optimize over K to put the right side of (98b.1) over the stronger price
\[
 \|(T-\zeta N)^\circ\|^2+
 \frac{\langle (T-\zeta N)^\circ,N\rangle^2}{1-\operatorname{tr}N^2}
\]
by inversion of the rank-one correction. In fact the residual in (98b.2) can be added to this last correction: Z is orthogonal to the centered test \(\nu\nu^\top-N\) (and \(E\langle Z,\nu\nu^\top-N\rangle=(d/n)E F=0\)). Indeed \(E\langle Y-EY,\nu\nu^\top-N\rangle=-\langle EY,N\rangle\), so Bessel gives the **sum** of the two lower bounds.

This is a direct curved-surface argument unlike Rank R98, which interpolates the spectral Loewner sandwich. The two bounds need not be ordered. It does not by itself remove an interval of contact pressures or establish unrestricted rigidity.

**Independent internal check:** the coordinator verified all orthogonal projections, the averaged shift, weighted Cauchy, the strict Bessel residual and the rank-one inversion (including its exact denominator). The result is a geometric price, not yet a standalone contact exclusion.
