# T123. Two curvature gauges for Codazzi tensors with no spectral restrictions

Write \(s=|A|\), \(q=s^2\), \(K=|\nabla A|^2-|\nabla s|^2\), \(M=(\operatorname{tr}A^4)^{1/4}\) for a real symmetric Codazzi tensor on a Riemannian manifold. Define
\[
 F=s-M^2/s,\qquad
 F_\theta=\max\left(3\theta,\sqrt{\sum_i \min(\kappa_i^2,\theta^2)}\right),\quad\theta>0,
\]
with \(F=0\) at \(s=0\). Then almost everywhere
\[
 K\ge\tfrac{12}7 |\nabla F|^2,\qquad K\ge\tfrac{16}{11}|\nabla F_\theta|^2.       \tag{123.1}
\]
Unlike direct Kato estimates for \(s\), no upper bound on \(\max|\kappa_i|/s\) or on \(s\) is needed. In the Gaussian stationary setting of V46/T120 the even centered stability test therefore gives \(E K\ge(12/7)E(1+q)(F-EF)^2\), and likewise for each clipped gauge. The second estimate recovers the coefficient of V46 with a clipped norm. A transfer to \(s\) still costs a variance error.

**Codazzi dual.** In a principal frame put \(p_i=\kappa_i/s\). For a spectral observable let \(v_i\) denote its derivatives with respect to the principal values. In differentiation direction \(j\), put \(a_i=\nabla_j A_{ii}\). Full permutation symmetry charges to this block at least \(\sum_i(3-2\mathbf1_{i=j})a_i^2-(p\cdot a)^2\) in \(K\), with no double counting. Thus the dual squared cost bounding \((v\cdot a)^2\) relative to that block is, by rank-one inversion,
\[
 R_j(v)=\frac{|v|^2+2v_j^2}{3}
              +\frac{(v\cdot p+2v_jp_j)^2}{6(1-p_j^2)} .
\]
At \(p_j^2=1\) we use \(v_j=0\) for both gauges and omit the singular row and column. Multiple eigenvalues cause no issue: \(F\) is smooth at \(s>0\); for clipping use the a.e. zero-gradient rule on any active threshold set, or use ordered Lipschitz eigenvalues at differentiability points. The observables are globally Lipschitz and constant on \(s=0\).

For \(F_\theta\) above its lower threshold, \(v_i=\kappa_i\mathbf1_{|\kappa_i|<\theta}/F_\theta\), and \(|v|\le1\). If j is clipped, Cauchy gives \(R_j\le |v|^2/2\). Otherwise \(|p_j|,|v_j|\le1/3\) since \(s\ge F_\theta\ge3\theta\), giving \(R_j\le11/16\).

For \(F\), let \(z=M^2/s^2=(\sum p_i^4)^{1/2}\), \(y_i=p_i^2/z\), and \(y=y_j\). Then
\[
 v_i=p_i(1+z-2y_i),\quad p\cdot v=1-z,\quad
 |v|^2=(1-z)^2+4z(\sum y_i^3-z).
\]
Here \(\sum y_i^2=1\), so
\[
 \sum y_i^3\le y^3+(1-y^2)^{3/2}
 \le A(y)=1-3y^2/2+y^3+y^4/2
\]
by \(\sqrt{1-y^2}\le1-y^2/2\). Substitution in \(6(1-p_j^2)(7/12-R_j)\) gives a lower bound
\[
 B=\tfrac72(1-yz)-2(1-yz)
 [(1-z)^2+4z(A(y)-z)+2yz(1+z-2y)^2]
 -(1-z+2yz(1+z-2y))^2\ge0 .
\]
Here is a short binomial check on the entire unit square. On the rectangles with \(y\in[a/4,(a+1)/4]\), \(z\in[b/4,(b+1)/4]\), \(a,b=0,1,2,3\), the minima of the bi-degree \((5,5)\) Bernstein coefficients, increasing a by rows and b by columns, are
\[
 \begin{pmatrix}
 37/512&699/25600&17/160&1745/4096\\
 489/4096&3163/40960&145/1024&805/2048\\
 541/1280&59/128&21/32&5/8\\
 3/32&7/80&1/4&0
 \end{pmatrix}.
\]
For reproduction replace each \(y^i z^j\) in coefficient \((k,l)\) by
\(
 W(a,i,k)W(b,j,l)
\), where \(W(a,i,k)=4^{-i}\sum_{v=0}^i\binom iv a^{i-v}\binom kv/\binom5v\). This proves (123.1).

**Auxiliary covariance identity and limitation.** In the convex convention \(H=u-b>0\) put \(h=EH,\ U=Eu,\ w=u/U-1,\ m=Es,\ L=1-Eq-b/U\). The exact formula from \(D H=(1-q)H-bq\) is
\[
 (1+b/h)L = E|\nabla\log H|^2
 -\frac{bU}h E\frac{(s+m)(s-m)w}{H}
 +\frac{b m^2 U^2}{h^2}E\frac{w^2}H.
\]
Indeed \(1-Eq=bE(q/H)+E|\nabla\log H|^2\), and expand the constant part \(m^2/H\) to second order about h. At the finite half aperture \(H>2.655,\ b<.06454\), \(s\le H,\ m\le1\), \(2Ew^2\le L\). Therefore
\[
 |(1+b/h)L-E|\nabla\log H|^2|\le .092\sqrt{\operatorname{Var}(s)L/2}+.0128 L .
\]
The gradient is on the **positive** side in the formula for L. An attractive shortcut deleting this gradient to bound L from above has the wrong sign. Neither the covariance identity nor the two gauges by themselves give the required all-rank exclusion.

**Internal review.** The coordinator independently checked the Codazzi block inverse, the two clipping cases and the covariance sign, and rederived all sixteen exact Bernstein minima with the integer replay. These gauges do not yet replace the normalized curvature assumption in S98g.
