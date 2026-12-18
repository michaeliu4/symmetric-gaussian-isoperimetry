# G60. Angular area, logarithmic coordinates and the second current

Continue [G59](G059-CORRECTED-TRIAXIAL-CURRENTS.md). Work in the open positive octant, using \(d_{ij}=v_i-v_j>0\) for \(i<j,\ v_i=1/a_i\), and \(Y=JX/\sqrt G\). Let
\[
 \psi=\log(d_{23}/d_{12}),\quad p=d_{23}/d_{13},\quad
 W=(x_1x_2x_3)^2 d_{12}d_{23}.
\]
The symbol \(t\) below still denotes \(|x|^2\), and \(r,s\) are the two diagonal entries of \(R\) in G59.

The incident projective angular map \(x\mapsto Y\) is a diffeomorphism onto its signed octant, by S28. Its Euclidean surface Jacobian is \(-\eta/\sqrt G\): with tangent frame \(e,f\) at \(x\), and \(e,\nu\) at \(Y=f\), the two ambient derivative columns give the matrix
\[
 \begin{pmatrix}u\eta/\sqrt G&-(1-u(H-\kappa))/\sqrt G\\
                -\eta&-(H-\kappa)\end{pmatrix}.
\]
Consequently \(\int_{\Sigma_{+++}}-\eta\,dA/\sqrt G=\pi/2\), with *unweighted* Euclidean surface measure. Also
\[
 \frac{|\xi|}{\sqrt G}=\frac{u\,|Y_1Y_2Y_3|}{x_1x_2x_3}.
\]
Indeed \(JX=(x_2x_3d_{23},-x_1x_3d_{13},x_1x_2d_{12})\) and \(G\xi=-u(x_1x_2x_3)d_{12}d_{13}d_{23}\). Hence with \(\theta=x/|x|\) the radial direction one has
\[
 \frac{dA(Y)}{|Y_1Y_2Y_3|}
    =\frac{\eta}{\xi}\ \frac{dA(\theta)}{\theta_1\theta_2\theta_3}.
\]
In the log ratios \(y=\log(x_1/x_2),\,z=\log(x_3/x_2)\) the second area form on the right is Lebesgue measure \(dy\,dz\). The angular map in those coordinates is simply
\[
 (y,z)\longmapsto (-y+\log p,-z+\log(1-p)).
\]
Its derivative, up to a sign, is a rank-one perturbation of the identity. In particular
\[
 \frac{\eta}{\xi}=1-\partial_y\log p-\partial_z\log(1-p)
                 =1+\frac{X\psi}{u d_{13}} .                    \tag{60.1}
\]
The sign of the determinant in this formula can also be seen from the direct differentiation below; \(Xy=-u d_{12},\ Xz=u d_{23}\).

Write \(E_{ij}=\nabla\log(x_i/x_j)\). Then
\[
 \nabla\log d_{ij}= C E_{ij}/d_{ij}+R X/u,\qquad
 \nabla\psi= -\frac{C J X}{x_1 x_2 x_3 d_{12}d_{23}}
           =\frac{u d_{13}}{G\xi}\, C J X ,\qquad V_2=W\nabla\psi .
\]
These follow from \(x_i\nabla v_i=(A-v_i I)\Pi e_i\) and
\(E_{23}/d_{23}-E_{12}/d_{12}=-JX/(x_1x_2x_3d_{12}d_{23})\).
Dotting the gradient formula with \(X\) gives (60.1), and with \(JX\) gives
\(\kappa=H-s-\xi(JX)\psi/(u d_{13})\). Thus the corrected divergence of G59 is precisely the scalar PDE
\[
 \left[D_W+
 \frac{2}{uG}\left((t\,r-u^2s)X+(t+u^2)\xi JX\right)\cdot\nabla\right]\psi
 =
 d_{13}\left[b-2H+\frac{2t}{G}(H-\operatorname{tr}R)\right],
 \qquad D_W=D+\nabla\log W\cdot\nabla.                           \tag{60.2}
\]
For example at an interior critical point of \(\psi\), \(C=(H-\operatorname{tr}R)e\otimes e\), and the right side is nonpositive at a maximum, nonnegative at a minimum, agreeing with the independent dual-ratio critical calculation of Stability. The corrected trace term \(H-\operatorname{tr}R\) has no established global sign or uniform estimate here. This is a local PDE in the open octants; the unweighted divergence identity uses the smooth currents in G59, not a regularity assertion at the singular coefficients of (60.2).

## G61. Removing the curvature trace from the angular equation

One more simplification of G60 is useful. Put \(\phi=\log(d_{13}/u)\), the logarithmic spread of the normalized conormals \(v_i/u\) of the squared-coordinate surface. Then
\[
 \left[D_W+\frac{2r}{u}X\cdot\nabla
          +\frac{2u}{G}(R-v_2 I)X\cdot\nabla\right]\psi
   =d_{13}\left[ b-2H-\frac{2u}{G} X\phi\right].               \tag{61.1}
\]
In fact set \(q_*=(JX)\cdot E_{13}/d_{13}\). Then
\[
 \nabla\phi=C\left(E_{13}/d_{13}-X/u\right)
           =C(-t X/u+q_* JX)/G .
\]
Hence \(X\phi=-t(\kappa-r)/u+q_*(\eta-\xi)\). Also
\(-ur+q_*\xi=E_{13}\cdot RX/d_{13}=u(\sum\nu_i^2 v_i-v_1-v_3)\),
so \(q_*\xi=u(v_2-s)\). Substitute these into (60.2) to obtain (61.1). In particular at every interior minimum of \(\psi\),
\[
                   X\phi\le -G(H-b/2)/u.
\]
The right side is strictly negative when \(2H>b\). Extension to arbitrary boundary minima, or proof of a global radial derivative bound with the opposite direction, is not supplied by this formula.

Internal audit: angular derivatives, area ratio, weighted gradient current and both drift rearrangements were checked. The interior necessary signs are not a global rigidity or boundary theorem.
