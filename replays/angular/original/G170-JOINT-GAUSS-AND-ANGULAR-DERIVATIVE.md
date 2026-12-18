# G170. A joint Gauss and angular derivative estimate

Let \(\Sigma\) be a smooth closed convex Gaussian stationary core with outward shape \(A=d\nu\), \(H=u-b\), \(s=|A|>0,\ q=s^2\), and Gaussian area probability E. As in V93–95 let
\[
 \alpha=A/s,\quad x=\operatorname{tr}\alpha^3,\quad
 G=\operatorname{tr}A^4-(\operatorname{tr}A^3)^2/q,\qquad
 K=|\nabla A|^2-|\nabla s|^2.
\]
Then with \(W=\alpha+x\nu\nu^\top\) (A extended by zero on the normal), the **ambient** derivative satisfies
\[
 \boxed{E q |\nabla W|^2=E[K+2G+q|\nabla x|^2]\ \le\ 2.611\,E K.}        \tag{170.1}
\]
Here the derivatives in K are intrinsic. There is no pressure, rank or angle threshold, and stability is not required. In contrast, pricing G and the derivative of x separately gives \(1+2(.62)+4/3\). The reason is geometric: the direction saturating the angular gradient estimate has essentially a pure triple derivative, on which the Gauss integration by parts costs nothing. Retaining the first moment of all principal fractions *other than one* suffices to respect that competition.

## 1. One singleton and a split measure

The identity on the left follows by separating the two tangent slots, the two mixed blocks with entries \(-(A^2-sxA)/s\), and the normal slot of the derivative. Take the V93 Gauss integration by parts with weight 1, so \(EG=-E\mathcal P\). In a principal frame write \(C_{ijk}=\nabla_i A_{jk}\), \(a_i=\kappa_i/s\), \(g_i=\partial_i s\). Explicitly,
\[
 \mathcal P=\sum_{ijl}[a_j(a_i+a_l)-a_l^2]C_{ijl}^2
 -\sum_i g_i^2-2\sum_i g_i[a_i\sum_j a_j^2 C_{ijj}-a_i^2g_i].
\]
We prove the pointwise inequality
\[
              c K+2\mathcal P-q|\nabla x|^2\ge0,\qquad c=1.611.
\]
Distinct indices are immediate since the symmetrized Gauss coefficient is at least \(-1/3\). In the remaining terms group by the singleton i including iii. Write
\[
 t=a_i,\quad h=\sqrt{1-t^2},\quad p=h^2,\quad v=C_{iii},\quad
 r_j=a_j,\ v_j=C_{ijj}\ (j\ne i),\quad
 R=\sum_{j\ne i}r_jv_j,\quad Z=\sum_{j\ne i} r_j^2v_j .
\]
Thus \(g_i=tv+R\), \(s\partial_i x=3[t(t-x)v+Z-xR]\). The block to prove nonnegative is
\[
 \begin{split}
 cp\,v^2-2v(NR+2t^2Z)+\sum_{j\ne i}(D+8t r_j)v_j^2
 -L R^2-4tRZ-9[t(t-x)v+Z-xR]^2,\\
 D=3c-2t^2,\qquad L=2+c-4t^2,\qquad N=t(L+2t^2).
 \end{split}                                                         \tag{170.2}
\]
This uses three occurrences of \(C_{ijj}\), but only one of \(C_{iii}\).

If \(p=0\) this is immediate. Otherwise drop the nonnegative contributions from zero \(r_j\). Under probabilities \(r_j^2/p\), transport each pair \((r_j,v_j/r_j)\) to the two endpoints \(0,h\) of the first coordinate with barycenter \(r_j\), keeping the second coordinate unchanged. Then replace the second coordinate by its conditional mean at each endpoint. This preserves the first moment \(h w\) of the first coordinate, hence
\(x=t^3+w h^3\), where w is the mass at h. It also preserves R and Z, and cannot increase the positive sum since its weight is affine and nonnegative. If the two conditional means are U, V, use
\[
 R=p[(1-w)U+wV],\quad Z=phwV,\qquad
 \sum_{j\ne i}(D+8t r_j)v_j^2\ \ge\ p[(1-w)DU^2+w(D+8th)V^2].
\]
An absent conditional mean can be set to zero.

## 2. The three-dimensional check

After division by p the resulting quadratic in \((v,\sqrt{1-w}\,U,\sqrt w\,V)\) has entries
\[
 \begin{pmatrix}
 A & \sqrt{1-w} B & \sqrt w E\\
 \sqrt{1-w}B & F & \sqrt{w(1-w)} J\\
 \sqrt w E & \sqrt{w(1-w)} J & H
 \end{pmatrix},
\]
where, writing \(f=t(t-wh),\ Y=h-x\),
\[
\begin{array}{ll}
 A=c-9p f^2,& B=-N+9p f x,\\
 E=-N-2t^2 h-9p fY,&F=D-(1-w)p(L+9x^2),\\
 J=-p(L+2th-9xY),& H=D+8th-wp(L+4th+9Y^2).
\end{array}
\]
The three leading minors are \(A,\ AF-(1-w)B^2,\)
\[
 A(FH-w(1-w)J^2)-(1-w)B^2H-wE^2F+2w(1-w)BEJ.
\]
For brevity the following are elementary rational coefficient signs. Substitute \(t=2u/(1+u^2),\ h=(1-u^2)/(1+u^2)\) and clear \((1+u^2)^j\) with \(j=6,8,10\) respectively. The resulting polynomials have bidegrees \((12,2),(16,3),(20,3)\) in \(u,w\). Their ordinary Bernstein coefficients over \(w\in[0,1]\) and the two intervals of u obey
\[
\begin{array}{c|ccc}
 [0,.476] &>1.064 &>.00215&>.02893\\
 [.476,1] &>1.032&>.00455&>.05174
\end{array}
\]
using the binomial transform of G167 §3 (rational replay included). This proves (170.2) and (170.1).

## 3. Immediate use

With ordinary even stability and \(0<b<.8\), take \(C=E(sW)/Es,\ H_0=E(s-1)^2(s+1)\). The V95 ground argument gives
\[
 (2-1.25 b)E q|W-C|^2\le 2.611\,EK+b(3+\rho)H_0,\qquad
 \rho=Esx^2/Es.
\]
Indeed \(\|C\|^2\le1+\rho\), hence \(|W-C|^2\le3+\rho\) by positive semidefiniteness. The directional version for \(|(W-C)e|^2\) at any fixed unit e can replace \(3+\rho\) by 1 using \(0\preceq W,C\preceq I\). This tightens the concentration input; it is not a profile conclusion.
