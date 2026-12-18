# G62. The angular minimum up to the mirrors and the poles

Continue G59–61. The angular differences \(d_{ij}\) are strictly positive also on the closed octant under the distinct-block hypotheses. Here are details. The rotations \(x_i\nu_j-x_j\nu_i\) have strict sign in an open coordinate quadrant and solve the linear elliptic Jacobi equation. At an ordinary point of one of its two mirrors Hopf's lemma gives a simple zero. At their intersection (the remaining pole) the function is odd in each of the two coordinate normal variables, with fixed sign on their first quadrant. The first Taylor term is harmonic homogeneous in an adapted plane and cannot have degree \(>2\), since a degree \(m>2\) planar harmonic has angular sectors of aperture \(\pi/m<\pi/2\). The leading metric there is Euclidean in tangent ambient coordinates, so the quadratic mixed term is nonzero. Dividing by \(x_i x_j\) therefore gives a strictly nonzero smooth even quotient throughout. The ratios \(v_i\) themselves extend smoothly and positively as usual. Thus \(\psi,\phi\) are smooth and even at every mirror.

At a minimum of \(\psi\) on an open face one can take (61.1) to that face directly. Tangential first derivatives vanish and the derivative normal to the face vanishes by parity. Since \(W\) is a smooth positive factor times the square of the vanishing coordinate, \(D_W\) there replaces the transverse second derivative in \(D\) by three times that derivative. The extra drifts are bounded at such points since \(G>0\). Thus the right side of (61.1) is nonnegative there as well.

At a pole of active axis \(j\) let \(i,k\ne j\) be the inactive axes, with tangent graph coordinates \(x_i,x_k\), and put \(w_i=1-u v_i,\ w_k=1-u v_k\) using the **pole** values. Both are nonzero by the preceding strict inequalities. Write \(h_i,h_k\) for the diagonal second derivatives of \(\psi\) there; at a minimum they are nonnegative and the mixed derivative is zero. With \(y=(x_i,x_k)\) one has
\[
 X_i=w_i x_i+O(|y|^3),\quad X_k=w_k x_k+O(|y|^3),\quad
 G=w_i^2 x_i^2+w_k^2x_k^2+O(|y|^4).
\]
Here \(D_W\psi\to3(h_i+h_k)\). Indeed the metric in these coordinates is Euclidean to order \(O(|y|^2)\), off-diagonal coefficients are \(O(x_i x_k)\), and the two singular logarithmic derivatives are \(2/x_i,2/x_k\) acting on even functions. The drift with coefficient \(2r/u\) in (61.1) tends to zero. The last drift is
\[
 \frac{2u\sum_{\alpha=i,k}(v_\alpha-v_2)w_\alpha h_\alpha x_\alpha^2}
      {\sum_{\alpha=i,k}w_\alpha^2 x_\alpha^2}+o(1).
\]
For \(j=2\) this is minus twice a weighted average of \(h_i,h_k\), leaving a nonnegative total. For \(j\ne2\) take the approach along axis 2, i.e. the other inactive coordinate is \(o(x_2)\), through the interior; the drift tends to zero. Hence for a global minimum at a pole there is always a limiting radial direction with
\[
                 X\phi/G\ \le\ -(H-b/2)/u                     \tag{62.1}
\]
in the limit. For the middle pole both inactive coordinate directions work.

For a sharper pole constraint, put \(t_i=v_i/u\) in this paragraph only, and let \(m_{ik}=\partial_{x_k}^2 t_i\) at the pole. Then for either inactive index \(i\) and the other inactive \(k\),
\[
 m_{ik}=m_{ki},\qquad m_{ji}=0,\qquad
 3m_{ii}+m_{ki}=\frac{v_i w_i (b-2v_i)}{u^2}.                 \tag{62.2}
\]
Indeed the square of the homogeneous gauge of the body, divided by two, has ambient gradient \(\nu/u\) along the surface, and in squared coordinates its first partial derivatives are \(t_i/2\). At the pole the change of the active squared coordinate in a tangent coordinate is already quadratic and its second-mixed contribution vanishes by the radial homogeneity of these first partials. Equivalently, use
\(\nabla t_i=C(\Pi e_i/x_i-v_i X/u)/u\).
At the pole \(C=0\), and its tangent components are \(O(|y|^2)\) by reflection parity. The tangent components of this identity then give \(C_{\alpha\beta}=u m_{\alpha\beta}x_\alpha x_\beta+o(|y|^2)\) for inactive indices, and \(m_{ji}=0\). Along \(x_i\), \(u''=v_i w_i\) since \(\nabla u=AX\), and
\[
 (\operatorname{tr}R)''=(H/u)v_i w_i+u(m_{ii}+m_{ki})+2 v_i^2(v_j-v_i).
\]
Now \(H=\operatorname{tr}R+\operatorname{tr}C=u-b\) yields (62.2).

At the **shortest** pole \(j=1\), \(v_1=1/u,\ w_2>0\). If this pole is a global minimum of \(\psi\), then (62.1) in the middle-axis direction and \(h_2\ge0\) imply respectively
\[
 m_{23}\ge\frac{(v_1-v_3)w_2(H-b/2)}{u^2},
 \qquad m_{22}\ge\frac{v_1-v_2}{v_1-v_3}m_{23}.
\]
For the first, \(\phi_{22}=-u m_{23}/(v_1-v_3)\), \(X\phi/G\to\phi_{22}/w_2\). For the second use \(\psi=\log[(t_2-t_3)/(t_1-t_2)]\). Inserting in (62.2) gives
\[
 v_2(b-2v_2)\ge (4/u-3v_2-v_3)(H-b/2)
 \iff (H-4/u)(H-b/2)+2v_2(H-v_2)\ge0 .                        \tag{62.3}
\]
As pointed out by Stability, \(v_2(H-v_2)\le H^2/4\), giving the necessary inequality
\[
                       u(3H^2-bH)/2-4H+2b\ge0 .
\]
This is impossible if \(0<b\le.927,\ u\ge1.57 b\). Indeed \(u\le R_b\), \(R_b(R_b-b)=2\), by the supporting inner ball at a shortest pole. The last cubic is strictly convex in \(u\) throughout this interval (second derivative \(9u-7b\)). At \(u=R_b\) it equals \(b-2/R_b<0\); at \(u=1.57b\) it equals \(b[1.57(3\cdot.57^2-.57)b^2/2-.28]<0\). Thus under the indicated aperture, e.g. when supplied by the separate S64 disk-contact lemma, the shortest pole cannot be a global angular minimum.

At the **longest** pole \(j=3\) the middle-axis limit and \(h_2\ge0\) give
\(m_{12}\ge-(v_1-v_3)w_2(H-b/2)/u^2,\ 
 m_{22}\ge (v_2-v_3)m_{12}/(v_1-v_3)\).
Now \(w_2<0\), so the analogous necessary condition is
\[
                   (H-4/u)(H-b/2)+2v_2(H-v_2)\le0 .
\]
Since \(v_2>1/u,\ v_2<H/2\), this requires
\[
                    (uH-2)(uH-bu/2)+bu-2<0.
\]
We next use the global radius constraint to dispose of this pole.

**Longest-pole completion.** As observed by Stability, the strict gate \(L=\max u>2\) does hold here. One may use G27 when the product with a free line is stable, or S40 under the present unconditionality alone. Indeed integrate (40.1) to get \(E u(b G-2A(X,X))\ge0\). Since \(\nabla G=2(X-u AX)\) and \(\operatorname{div}_\gamma X=2-t+bu\),
\[
 E u(b G-2A(X,X))=E G(t-4).
\]
If \(L\le2\), the latter is strictly negative on a nonround body: \(G>0\) on an open patch and \(t<4\) there because a point of maximal radius has \(X=0\). Thus \(L>2\). At the longest pole \(u=L>2\), for \(0<b\le1\) we then have
\[
 (uH-2)(uH-bu/2)+bu-2>(2-2b)(4-3b)+2b-2=6(1-b)^2,
\]
contrary to the last necessary condition. Under the indicated pressures and the short-pole aperture in G62, therefore, only the middle pole, open faces and open octant remain as possible locations for a global minimum of \(\psi\).

Independent internal reads checked the mirror and pole limits, quadratic gauge coefficients, and extreme-pole exclusions. This leaves the middle pole and nonpole minima.