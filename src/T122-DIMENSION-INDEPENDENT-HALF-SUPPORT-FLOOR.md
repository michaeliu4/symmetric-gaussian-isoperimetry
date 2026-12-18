# T122. A dimension-independent support floor at the finite half aperture

In the smooth compact centrally symmetric convex setting of T121 at half mass, assume \(P\le1/\sqrt\pi,\ H=u-b,\ 0\le b\le.06454\). Then every support exceeds 2.72, hence \(H>2.655\) everywhere. This uses neither an upper rank bound nor a circumradius assumption. The argument is the base directional drift of S63, S77 with a single variable positive matrix; no normal drift or curvature estimate is needed.

Suppose a unit direction has \(|s|=|x\cdot e|\le h=2.72\) throughout the body. Put \(z=\nu\cdot e,\ y=s^2/h^2,\ p=2P\le1.12838\). Write
\[
 M(s)=\sum_{i\ge0} s^{2i}/(2i+1)!!,\qquad
 M_+(y)=\sum_{i=0}^{11}(h^2y)^i/(2i+1)!!+\frac32(h^2y)^{12}/25!!.
\]
Thus \(0<M\le M_+\) by \(h^2/27<1/3\) and the geometric series. Since \((\partial_s-s)(sM(s))=1\), Gaussian divergence in the interior gives \(E[p s M(s)z]=1\). On the boundary, \(D s=-s+bz\) and \(|\nabla s|^2=1-z^2\). Hence for any smooth \(a(s)\),
\[
 E[1+sa-a'+a'z^2-(ba+p s M(s))z]=0.
\]
Take \(a(s)=sF(y)\), where the ascending coefficients of \(10^4F\) are
\[
 (10000,15752,23761,4371,92546,-300604,699972,-949793,704845,-222823).
\]
Set \(Y=F+2yF'\), \(D_0=F-(Y-1)/(h^2y)\). Then the bracket is
\(D_0 s^2+Yz^2-(bF+pM)sz\). It is positive unless \(s=z=0\): for the degree-30 Bernstein coefficients
\[
 F_j\ge1,\quad Y_j\ge1,\quad D_{0,j}>.360,\qquad
 4Y_jD_{0,j}-(.06454F_j+1.12838M_{+,j})^2>.00627 .
\]
These are scalar binomial inequalities: a coefficient \(A_j\) of any listed polynomial \(A=\sum a_i y^i\) is \(\sum_{i\le j}a_i\binom ji/\binom{30}i\). The four minima occur at \(j=0,0,1,1\); the last is \(57406271083026180311/9144140625000000000000\). Thus the matrix with off-diagonal entry \(-(.06454F+1.12838M_+)/2\) is a convex combination of positive-definite matrices; reducing the absolute off-diagonal entry preserves the conclusion. This contradicts the displayed expectation, proving the support floor. Compact convexity and symmetry give \(u>2.72\) everywhere.

**Independent check.** The coordinator checked the Gaussian directional divergence, nearest support convention, series tail and every rational positive matrix ordinate in the [accompanying replay](T122-half-support-check.py). This bounds support, not maximum curvature, and does not exclude more ranks.
