# S98zzv. A curvature-cap-free gap for the first odd mode beyond position

Let \(\Sigma=\partial K\subset\mathbb R^n\) be the smooth closed boundary of a bounded convex body, centrally symmetric about zero. Write \(d=n-1,\ A=d\nu,\ q=\operatorname{tr}A^2,\ u=x\cdot\nu,\ X=x-u\nu,\ r=|x|,\ t=r^2\). Use outward normal, normalized Gaussian boundary measure E and stationarity
\[
             \operatorname{tr}A=u-b,\qquad 0<b\le .38 .
\]
Assume ordinary even stability: for mean-zero even g,
\(\mathcal Q(g)=E(|\nabla g|^2-(1+q)g^2)\ge0\).
Write \(\lambda_j\) for the eigenvalues, with multiplicity, of \(L=-\Delta_\Sigma+X\cdot\nabla\) on **odd scalar functions**.

1. Under just these assumptions, \(\lambda_n<1\), and \(\lambda_{n+1}>1.10\) for \(16\le n\le55\).
2. If in addition \(E q f^2\le E|\nabla f|^2\) for all odd f (the spare-line test), then
\[
\begin{array}{c|ccccc}
 n &11\!:\!18&19\!:\!25&26\!:\!34&35\!:\!47&48\!:\!55\\ \hline
 \lambda_{n+1}> &1.35&1.30&1.25&1.20&1.18
\end{array}
\]
The dimensions are the **effective** dimensions after factoring out any Euclidean cylinder directions. Part 2 is not asserted for arbitrary fixed-ambient minimizers. Neither statement assumes a T133 contact, a pointwise curvature cap, a relative support bound or an entropy estimate.

## 1. Pay for a variable normal correction from its own slack

The R144 constant-coefficient test uses the translated first derivative \(\nabla f+cf\nu\). Instead take \(c=r/4\). This allows a large normal correction where the curvature may be large, without exposing its maximum in the final estimate. The derivative of this correction must be paid for.

Let \(0<\sigma<1,\ \lambda=1+\sigma\); suppose \(\lambda_{n+1}\le\lambda\). On the span of the first \(n+1\) odd modes choose a real unit \(f\) with \(E(\nabla f+cf\nu)=0\), just n linear constraints. Put \(U=L-I\), \([w]=Ewf^2\). Write \(\mathcal Q\) also for the bilinear form or the sum over ambient components. Weighted Bochner, ambient differentiation of a tangent vector, and \(-L\nu=-q\nu\) give
\[
\begin{aligned}
 \mathcal Q(\nabla f)&=\|Uf\|_2^2-1+
       E(2A^2+bA-qI)(\nabla f,\nabla f),\\
 \mathcal Q(\nabla f,cf\nu)&=-2E A(\nabla f,\nabla(cf)),\\
 \mathcal Q(cf\nu)&=E c^2 fUf+[|\nabla c|^2].
\end{aligned}
\]
Indeed the weighted intrinsic Ricci tensor is \(I-bA-A^2\), and the normal derivative slot contributes \(+|A\nabla f|^2\). For the cross term only the tangential part of \((-L+1+q)(cf\nu)\) pairs with \(\nabla f\). Each component of the test field is even.

By convexity \(A^2\preceq qI\) and \(A^2\preceq(u-b)A\). Thus the total curvature matrix after the undifferentiated correction is at most \(-(r-u)A\). The leftover mixed term is absorbed by this very margin:
\[
 -(r-u)A(\nabla f,\nabla f)- f A(\nabla f,\nabla r)
 \le\frac{f^2 A(\nabla r,\nabla r)}{4(r-u)}
 \le\frac{f^2\sqrt q}{4r}(1+u/r),
\]
since \(\nabla r=X/r\). At \(r=u\) the left side vanishes, so only the final upper bound is used there. Stability now implies
\[
 0\le 16\|Uf\|_2^2-16+E t f Uf+
 \left[1-u^2/t + 4\sqrt q(1+u/r)/r\right].                    \tag{V.1}
\]
In Part 1 the bracket is at most 8: use \(\sqrt q\le u\le r\) to bound its integrand by \(1+4u/r+3u^2/t\).

## 2. A radial Hardy estimate when a spare line is available

For Part 2 we have \([q]\le\lambda\). Set \(h=[1/t],\ v=[|X|^2/t^2]\). Pair \(-L\log r=(d+bu-t)/t-2|X|^2/t^2\) with \(f^2\) and use Cauchy:
\[
 d h\le1+2v+2\sqrt{\lambda v}.
\]
Consequently
\[
 [(1+u/r)^2/t]\le 4h-2v
 \le \frac4d+\frac8d\sqrt{\lambda v}-(2-8/d)v
 \le\frac4d\left(1+\frac{2\lambda}{d-4}\right).
\]
In this case the bracket in (V.1) is therefore at most
\[
       1+H(d),\qquad H(d)=8\sqrt{\frac{\lambda}{d}\left(1+\frac{2\lambda}{d-4}\right)}.
\]

## 3. The radial multiplication operator on the low span

For **every** unit g on the selected span, \(-Lt/2=d+bu-t\) gives
\[
 |E(t-d)g^2|
 = |E(bug^2+2gX\cdot\nabla g)|
 \le\sqrt{C E t g^2},\qquad C=.38^2+4\lambda ,
\]
by the ambient decomposition \(x=u\nu+X\). Thus the compression of multiplication by t to that span is within operator norm \(R=\sqrt{C(d+C/4)}\) of \(kI\), \(k=d+C/2\). It is only the compression which is needed, since \(Uf\) lies in the same span.

As \(-I\preceq U\preceq\sigma I\) there, \(U^2\preceq\sigma I-(1-\sigma)U\). Set \(z=\|Uf\|_2\). Whenever \(k>16(1-\sigma)\),
\[
 \begin{aligned}
  16 z^2+E t f Uf
   &\le 16z^2+k(\sigma-z^2)/(1-\sigma)+Rz\\
   &\le F(d):=\frac{\sigma k}{1-\sigma}
       +\frac{(1-\sigma)C(d+C/4)}{4[k-16(1-\sigma)]}.
 \end{aligned}
\]
No simultaneous diagonalization was used. It follows that \(F(d)\ge8\) in Part 1, or \(F(d)+H(d)\ge15\) in Part 2. These scalar implications hold beyond the stated dimension ranges as well, for \(d>4,\ k>16(1-\sigma)\).

## 4. Endpoints and application

Both functions are convex in d in the ranges below: the fractional term in F is constant plus a positive multiple of a reciprocal affine function, and H is log-convex by direct differentiation. It suffices to check the two endpoints of each interval. Strict upper bounds for F alone in the first row and \(F+H\) otherwise are
\[
\begin{array}{c|c|rr}
\sigma&d&\text{left}&\text{right}\\\hline
 .10 &15\!:\!54&7.664&7.599\\
 .35 &10\!:\!17&14.742&14.892\\
 .30 &17\!:\!24&12.879&14.942\\
 .25 &24\!:\!33&12.468&14.884\\
 .20 &33\!:\!46&11.949&14.757\\
 .18 &46\!:\!54&13.282&14.870
\end{array}
\]
All are elementary rational checks after subtracting F and squaring the remaining positive bound when needed. This is the contradiction. Finally \(Lx=x-b\nu\) and \(F_0=Ex\nu^\top=EA+bE\nu\nu^\top\succ0\) show that the position coordinates span a strictly negative n-space for U, proving \(\lambda_n<1\).

Here is an explicit use in the moment comparison. Put \(S=E\nu\nu^\top,\ M=EA,\ Z=EA^2,\ P=I-S,\ \Sigma_0=Exx^\top=P+bF_0\), and \(\mathcal R=Z-S+bSF_0^{-1}S\). For a vector e choose h of the form \(e\cdot\nu+w\cdot x\) orthogonal to the first n odd modes. This is possible because the negative position plane projects isomorphically to those modes. Maximizing \(EhUh\) over w and minimizing the norm separately gives
\[
 \mathcal R\succeq\sigma C_\nu,\qquad C_\nu=S-F_0\Sigma_0^{-1}F_0 .
\]
As in S98zzd (D.2), direct block inversion gives \(0\preceq Z-MP^{-1}M-\mathcal R\preceq C_\nu\). Thus
\[
             Z-MP^{-1}M\preceq(1+1/\sigma)\mathcal R .             \tag{V.2}
\]
This bounds the whole tangent regression error by the normal defect, which in turn costs inverse pressure slack. For instance \(\sigma=.18\) gives a factor \(<6.56\) at all remaining effective ranks 11–55 with spare-line stability. The estimate is available without any prior aperture in \(T,L\). It is not by itself a pressure or profile exclusion.
