# T139. A quadratic global reserve at the paired pressure knot

Work at a T133 knot of ranks \(k,k+1\), \(0<b\le.065\). Write
\[
 \ell=1/\sqrt k,\quad a=1/\sqrt{k-1},\qquad
 \sigma(z)^2+bz\sigma(z)=1,\quad \xi(z)=z\sigma(z)>0 .
\]
Then \(a<.066\) by R139, since \(b>\ell\). Use the T131 secant weights and write
\[
 Z(z)=(C-\gamma/2)Y(\xi(z))+\gamma D(\xi(z)),\qquad
 Y(\xi)=1/\rho_{d+1}(1/\xi),\quad d=1/z^2=(1-b\xi)/\xi^2 .
\]
Thus \(Z(\ell)=Z(a)=1\), and these are the signed normal widths at the corresponding pressure spheres. By R165, \(C\ge.5618,\ 0<\gamma\le1.03 b\); the weaker \(C-\gamma/2\ge.5268\) suffices. For \(x\in(0,1]\) write \(\operatorname{lin}_x\) for interpolation in z between the local adjacent nodes \(j^{-1/2},(j+1)^{-1/2}\) or evaluation at a single node.

Then, with **no cap on x**,
\[
 \boxed{\qquad 4(1-\operatorname{lin}_x Z)\ge
             \tfrac14\operatorname{dist}(x,[\ell,a])^2 .\qquad}        \tag{139.1}
\]
This is a pressure-sphere height reserve before any angular or radial transfers; carrying that reserve at nonstationary radial arguments is a separate issue.

## Tangent comparison

Let \(l_Y,l_D\) be affine secants through the two values at \(\xi(\ell),\xi(a)\). For every integer node \(z=1/\sqrt d\) outside \([\ell,a]\), \(D(\xi(z))\le l_D(\xi(z))\) since T131 gives \(D''<0\). Therefore
\[
 4(1-Z(z))\ge 4(.5268)[l_Y(\xi(z))-Y(\xi(z))]                           \tag{139.2}
\]
whenever the final bracket is nonnegative.

For \(d\ge8\), also allowing continuous d, T131 §C gives \(Y''/\sqrt\pi<-.145\). Indeed \(\xi<.354,\ b\xi<.024\), so \((\log Y)''\le -(1-5.6/64)/6+.00001,\ |(\log Y)'|\le .354/(6\cdot .976^2)\), while \(Y/\sqrt\pi\ge e^{-1/96}\). Also \(\xi'(z)\ge1-bz>.976\) by implicit differentiation. Subtract the secant of the quadratic \(-.145\sqrt\pi\,\xi^2/2\), then use concavity on the remainder, obtaining
\[
 l_Y(\xi(z))-Y(\xi(z))\ \ge\
 \frac{.145\sqrt\pi}2(\xi(z)-\xi(a))(\xi(z)-\xi(\ell))
 \ \ge\ \frac{.145\sqrt\pi}2(.976)^2 \operatorname{dist}(z,[\ell,a])^2 .
\]
Inserting this in (139.2) gives a coefficient exceeding .257.

## Outer nodes

Here \(1\le d\le7,\ z\ge1/\sqrt7\). In T131's notation \(Y/\sqrt\pi=e^{J(d)+L(\xi)}\). We have
\[
 e^{J(d)}\le1-c_d z^2,\qquad
 c_1=.0695,\quad c_d=.076\quad(d\ge2).
\]
Indeed \(e^{J(1)}=\sqrt{e/\pi}<.9305\); for \(d\ge2\), integrating the lower digamma-kernel estimate \(A(t)\ge t/6-7t^3/360\) from T131 gives \(J(d)\le-1/(12d)+7/(360d^3)\le-.0784/d\). Use \(e^{-u}\le1-u+u^2/2\) and \(z^2\le1/2\).

On the secant interval \(Y'/\sqrt\pi\ge-.170a\) since \(L'\ge0,\ L\le .0012,\ -\partial_\xi J\le a/[6(1-.065\cdot .066)^2]\). On the entire outer interval \(e^L L'\le.000026\). Also \(Y(\xi(a))/\sqrt\pi\ge e^{L(\xi(a))}-e^{L(\xi(a))}a^2/12\), and one can keep the sharper difference by factoring out \(e^{L(\xi(a))}\) before using \(e^{J(d)}\le1-c_d z^2\). In detail,
\[
 \begin{split}
 [Y(\xi(a))-Y(\xi(z))]/\sqrt\pi
 &\ge e^{L(\xi(a))}(c_d z^2-a^2/12)-.000026(\xi(z)-\xi(a))\\
 &\ge c_d z^2-a^2/12-.000026(z-a).
 \end{split}
\]
Put \(r=a/(z-a)\). Dividing the resulting secant gap by \(\sqrt\pi(z-a)^2\) bounds it below by
\[
 c_d-(.170-2c_d)r-(1/12-c_d)r^2-\frac{.000026}{z-a}.
\]
For \(d=1\) use \(r<.071,\ z-a>.934\); for \(2\le d\le7\) use \(r<.212,\ z-a>.311\). After multiplying by \(4(.5268)\sqrt\pi\), the lower bounds exceed .2509 and .2680 respectively. All numerical inequalities here follow, for example, from \(3.14159<\pi<3.14160\), \(2.71828<e<2.71829\), the elementary Taylor bounds used above and direct squaring.

This proves (139.1) at each integer node, hence everywhere by convexity of the squared distance to an interval.
**Internal check.** The coordinator checked the secant difference (including the curvature-to-normalized-rank derivative), the integrated Binet bounds, the closed outer nodes and their endpoint margins >.25099 and >.26805. The conclusion is only a height reserve at the pressure radii.
