## R136. A curvature-free lower price for affine motion

Use the R135 assumptions. A new tradeoff removes the unknown center altogether. For \(\eta>0\) write
\[
 v=\nu+\eta ux,\quad W=u(2u-b),\quad
 R=(I+\eta B)^{-1},\quad C_\eta=E(uR)/U.
\]
Define the geometric least-squares number
\[
 \mathcal R_\eta=\min_{C=C^\top} E\,\frac{W}{|v|^2}
   \left(2|\nu-Cv|^2-\big((\nu-Cv)\cdot\widehat v\big)^2\right),
           \qquad \widehat v=v/|v|.
\]
It is the minimum of a finite nonnegative quadratic in a constant symmetric matrix, so exists by orthogonal projection onto a finite-dimensional range. The functional uses only position, normal and b, not inverse curvature, and vanishes only for the round stationary core. Then
\[
 \begin{aligned}
 \mathcal K &\ge16\sup_{\eta>0}\mathcal R_\eta,\\
 \mathcal K &\ge6\int_0^\infty\mathcal R_\eta\,\frac{d\eta}{\eta}.
 \end{aligned}                                                     \tag{136.1}
\]
Indeed \(R v=\nu\); if \(Cv=\nu\) everywhere, the range of C contains every normal, hence C is invertible and \(ux=(C^{-1}-I)\nu/\eta\). Then \(h_K(\nu)^2=\nu^\top(C^{-1}-I)\nu/\eta\), which forces an ellipsoid and roundness by R130. For the actual resolvent one has the chain
\[
 \mathcal R_\eta\le E W\|R-C_\eta\|^2\le E u^2|d R|^2.
\]
The first inequality uses \(\|Z\|^2\ge2|Z\widehat v|^2-(\widehat v^\top Z\widehat v)^2\) for a symmetric matrix Z, and the second is ordinary even stability on \(u(R-C_\eta)\). In a B eigenbasis the derivative energy coefficient at positive eigenvalues a,c is
\(\eta^2/[(1+\eta a)^2(1+\eta c)^2]\).
Multiplication by 16 bounds this by \(1/(ac)\). So does integration against \(6\,d\eta/\eta\), by Cauchy and \(\int_0^\infty 6\eta\, d\eta/(1+\eta a)^4=1/a^2\). Equation (135.1) proves both assertions.

**A direct pairwise bound.** For independent x and y sampled from E, write
\(a_x=u_x|x|,\ \Delta_{xy}=u_y y\cdot\nu_x-u_x x\cdot\nu_y\). Then
\[
       \mathcal K\ge \frac{2}{E W}\,
       E_{x,y}\frac{W_x W_y\Delta_{xy}^2}{(a_x+a_y)^2}.             \tag{136.2}
\]
In fact \(v_y^\top(R_x-R_y)v_x=\eta\Delta_{xy}\), so
\[
 E u^2 |dR|^2\ge\frac{E_{x,y}W_xW_y\|R_x-R_y\|^2}{2EW}
 \ge\frac{1}{2EW}E_{x,y}\frac{\eta^2 W_xW_y\Delta_{xy}^2}
           {(1+\eta(a_x+a_y)/2)^4}
\]
by minimizing the W-weighted variance and using \(|v_x|\le1+\eta a_x\). Integrate as in (136.1). This pairwise form tests the failure of the linear relation \(ux=B_0\nu\) for a constant symmetric \(B_0\). It need not improve the single-parameter regression.

**Exact matrix constraint on the actual center.** Under the additional free-line hypothesis, \(K_0=E[ux\zeta^\top]\) is symmetric positive semidefinite by the odd quadratic form \(Q_1\) on the components of \(ux\), with \(\operatorname{tr}K_0=K\). Then
\[
 \eta^2\operatorname{tr}(C_\eta^2 K_0)=
 E\operatorname{tr}\left[(R-C_\eta)^2
       \big((I+\eta B)A^2(I+\eta B)-qvv^\top\big)\right].           \tag{136.3}
\]
Indeed \((R-C_\eta)v=(I-C_\eta)\nu-\eta C_\eta ux\), and the \(Q_1\) pairing with each component of \(\nu\) vanishes. Also \(d_i R\,v=-\eta R(d_iB)\nu=0\), so differentiating this residual gives just \((R-C_\eta)d_i v=(R-C_\eta)(I+\eta B) A e_i\). The term \(B A=u\Pi+x(AX)^\top\) here has no inverse. This relates the matrix-center cost to the same strict sign without introducing derivatives. It is not an exclusion of the moderate-pressure sector.

## R137. A dual-direction transport identity

For any smooth compact strictly positively curved stationary core put \(Z=D X\) with D the tangent inverse of A. Then
\[
     2E\sum_i A(\nabla_i Z,\nabla_i Z)
          =E\left[(3-q)D(X,X)-bG+2A(X,X)\right].                 \tag{137.1}
\]
Indeed \(D_\gamma X=-X-A^2X\) intrinsically, from \(\nabla X=\Pi-uA\), \(\operatorname{div}_\gamma A=0\). Invert the Simons identity to get
\(D_\gamma D=(q-1)D+b\Pi+2\sum_i(\nabla_iD)A(\nabla_iD)\).
Now integrate \(D_\gamma[D(X,X)]\). The derivative terms involving \(\nabla D,\nabla X\) combine into the left side since \(\nabla_i Z=(\nabla_iD)X+D\nabla_i X\). With free-line stability, independently
\[
                E|\nabla Z|^2\ge E[q|Z|^2+3G].
\]
This is the T67 odd test \(Z+t\nu\), with the optimal normal derivative \(2A Z=2X=\nabla t\). The two derivative estimates do not directly compare because one uses curvature weight A and the other does not.

**Internal scope check.** The coordinator independently checked the positive weight, resolvent metric constants, pairwise midpoint bound, odd null-shift identity and dual-tensor drift. R136.3 and the last R137 inequality require a free line; the other displayed lower prices require ordinary stability as specified. No strict converse needed to exclude moderate-pressure cores is claimed.
