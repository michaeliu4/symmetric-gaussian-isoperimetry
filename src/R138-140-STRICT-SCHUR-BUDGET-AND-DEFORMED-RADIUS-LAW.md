# R138–140. Strict Schur budgets and a deformed radius law

This file works on a compact smooth strictly positively curved origin-symmetric Gaussian core in rank \(n=d+1\ge 2\), outward \(A=D\nu\), \(u=x\cdot\nu>0\), \(H=\operatorname{tr}A=u-b,\ b>0\). Use the normalized Gaussian surface expectation E, \(D_\gamma=\Delta_\Sigma-x^\top\cdot\nabla,\ q=\operatorname{tr}A^2,\ L=D_\gamma+1+q\). Ordinary even volume stability is assumed, i.e. \(Q(f)=-E[fLf]\ge0\) for even mean-zero f. Free-line stability is **not** required. Some statements additionally assume a finite tilt; the exact distinction is below.

Write
\[
 \begin{gathered}
 T=E x\nu^\top=EA+b M\succ0,\qquad M=E\nu\nu^\top,\qquad
 N=E A^2=E q\nu\nu^\top,\quad Q_0=Eq,\\
 U=Eu=\operatorname{tr}T,\quad V=\operatorname{Var}u,\quad
 P=E u x\nu^\top,\quad M_u=E u\nu\nu^\top .
 \end{gathered}
\]
The label M here denotes the matrix N of Stability S95 and S98c. T follows by integration of the tangential projections, N from \(D_\gamma\nu=-q\nu\). P is symmetric by pairing \(L(x\nu^\top)=2A+b\nu\nu^\top\) with u and using \(Lu=2u-b\). None of these matrices are assumed to commute.

## R138. The Schur slack is strictly positive on nonround cores

For even matrix fields C,D use the row Gram
\[
 [C,D]_a{}_{ij}=\sum_k\{Q(C_{ik},D_{jk})+a E(C_{ik})E(D_{jk})\}.
\]
Omit the subscript at \(a=0\). For the following fields
\[
 X=x\nu^\top,\quad Z=(\nu-M T^{-1}x)\nu^\top,\quad Y=I-T^{-1}X ,
\]
the latter two are centered. Put
\[
 S=N-M+b MT^{-1}M,\qquad
 J_0=(3-Q_0)I-b(T^{-1}+T^{-1}M+MT^{-1}).
\]
Then
\[
 [Z,X]=0,\quad [Z,Z]=S,\quad [Z,Y]=[Z,I]=-S,\qquad [Y,Y]=J_0 .
\]
Indeed \(Q(f\nu,g\nu)=E[\nabla f\cdot\nabla g-fg]\) after summing components. For \(R=\nu\nu^\top\) this gives \([X,X]=-bT,\ [R,X]=-bM,\ [R,R]=N-M\) by \(D_\gamma x=-x+b\nu\). Also \([X,I]=-2T+bM,\ [R,I]=-N-M\). This proves all formulas. Ordinary stability on Z and \(Y+Z\) gives
\[
                         J_0\succeq S\succeq0 .
\]
In fact **\(S\succ0\) on every nonround core.** Suppose a unit e has \(e^\top S e=0\). For \(w=T^{-1}M e,\ g=\nu_e-x_w\) the vector \(g\nu\) is an even centered row of zero summed energy. Each component is then a constrained null function; polarizing against all even mean-zero tests gives a constant L-image, and the pairing \([Z,I]=-S\) shows that all these constants are zero. The tangential projection of \(L(g\nu)=0\) is \(2A\nabla g=0\); hence g vanishes by connectedness, strict positive curvature and oddness. At the point \(\nu=e\), \(\nabla \nu_e=0\) forces w parallel to e, say \(w=\rho e\), with \(\rho>0\) by evaluating \(1=x_w\) there. In support coordinates this gives
\(\partial_e h_K(v)=v_e/(\rho |v|)\) for every nonzero v. Thus the even one-homogeneous function \(h_K(v)-|v|/\rho\) is independent of the e coordinate and is smooth on the perpendicular complement at zero (translate by e). It is linear by homogeneity, hence zero by evenness. This proves roundness.

**Finite restricted tilt, including at half.** On any nonround core the two vector-row families X and I admit a finite tilt regardless of whether the full analytic profile has a second derivative. Indeed with \(A_0=2I-bT^{-1}(I+M)\),
\[
 [T^{-1}X,T^{-1}X]_a=a I-bT^{-1},\qquad [T^{-1}X,Y]_a=-A_0.
\]
Consequently the block Gram on X and I is positive semidefinite precisely when
\[
 a\ge a_*:=\lambda_{\max}\!\left(
    bT^{-1}+ A_0 J_0^{-1} A_0^\top\right)<\infty .                    \tag{138.1}
\]
This is a statement about these **summed vector rows** only. It does not yield a finite tilt for arbitrary even scalar functions at an exceptional mass. In particular it is not a proof of \(a_*<2\), nor of a uniform numerical bound on \(a_*\) at a hypothetical half cusp.

## R139. Full regular-mass tilt

Now suppose \(Q_a(f)=Q(f)+a(Ef)^2\ge0\) on **all** even f for finite a, e.g. \(a=-I I''\) at a regular mass in R107. Set
\[
 \begin{gathered}
 \epsilon=a-1-Q_0,\quad \lambda=2-a,\quad
 \eta=b-\lambda U,\quad \theta=U\eta-2V,\\
 D_a=aT^2-bT,\qquad F=-\lambda T+bM,\qquad
 B=(aU+b)T-2P,\qquad R=2(MT^{-1}P-M_u).
 \end{gathered}
\]
Taking rows \(X,Z,I+Z,uI\), the Gram condition is exactly
\[
 \begin{pmatrix}
 D_a&0&F&B\\
 0&S&0&R\\
 F&0&\epsilon I-S&\eta I+R\\
 B&R^\top&\eta I+R^\top&\theta I
 \end{pmatrix}\succeq0 .                                                \tag{139.1}
\]
This follows from R138 and \(Lu=2u-b\); in particular \([Z,uI]_a=R\), which need not be symmetric. The subspace of centered rows is legitimate without a finite tilt. For example the block on \(Z,Y+Z,(u-U)I\) is obtained by substitution, with
\[
 [Z,(u-U)I]=R+US,\quad
 [Y+Z,(u-U)I]=(b-U(1-Q_0))I+R+US-T^{-1}(B-UF),
\quad [(u-U)I,(u-U)I]=[(1-Q_0)U^2-bU-2V]I .
\]
No a remains because \(B-UF=b(T-UM)-2(P-UT)\).

Schur complementation gives, in particular,
\[
 \epsilon I\succeq S+F D_a^\dagger F,\qquad
 \theta I\succeq B D_a^\dagger B+R^\top S^\dagger R,                \tag{139.2}
\]
with the corresponding range conditions if a block is singular. On a nonround core both \(S,D_a\) are positive definite: for the latter, equality in the direction e of a T eigenvector of eigenvalue \(b/a\) would give \(L(x_e\nu)=b e\) by unrestricted polarization, or \(A\Pi e=(b/2)\Pi e\). Thus \(\nu_e-(b/2)x_e=0\) and the support argument again gives a sphere. In particular \(\epsilon>0\) on any such nonround core.

A useful scalar contraction is
\[
 (\epsilon-\operatorname{tr}MS)(a-b\operatorname{tr}MT^{-1})
                      \ge(\epsilon+\operatorname{tr}S)^2.            \tag{139.3}
\]
Indeed contract the first three block rows in (139.1) after replacing X by \(T^{-1}X\), using the positive functional \(\operatorname{tr}(M\,\cdot)\). The scalar cross is \(-\lambda+b\operatorname{tr}(MT^{-1}M)=\epsilon+\operatorname{tr}S\). Ordinary stability on \(Y+Z\) alone also gives
\[
       (3-Q_0)U\ge(n+2)b+\operatorname{tr}(T S).
\]
In particular the cap slack of B044 strictly pays for S on nonround cores.

## R140. Deformed S95 sandwich even without commuting mean matrices

Here only the two-row family X and I must admit \(Q_a\), and \(\epsilon>0\). Thus the formulas apply to *every* nonround ordinarily stable core at any \(a>a_*\) of R138, as well as at the true finite profile tilt in R139. Set
\[
       D=(1-Q_0)/b,\qquad K=2/b+D,\qquad Z_0=T^{-1/2} M T^{-1/2},
       \qquad \beta=b/\epsilon .
\]
Then
\[
 \boxed{\quad[K I-2Z_0-\beta(Z_0-DI)^2]^{-1}
             \preceq T\preceq[Z_0+Z_0^{-1}-bI]^{-1} .\quad}          \tag{140.1}
\]
The upper bound follows by the covariance matrix \(E xx^\top=I-M+bT,\ Ex\nu^\top=T\), or S95. For the lower, the Gram on X and I is \(\left(\begin{smallmatrix}D_a&F\\F&\epsilon I\end{smallmatrix}\right)\). Conjugate its Schur complement by \(T^{-1/2}\). One gets
\[
               aT-\epsilon^{-1} H T H\succeq b I,\qquad
               H=(2-a)I-bZ_0 .
\]
In an eigenbasis of H, the diagonal inequalities give \(|H|_{\rm op}^2<a\epsilon\). Iterating the matrix inequality and discarding the positive remainder gives the geometric series lower bound \(T\succeq b[aI-H^2/\epsilon]^{-1}\), which simplifies to the first expression in (140.1). This is a Loewner bound, not an entrywise substitution. Thus every actual eigenvalue z of \(Z_0\) satisfies
\[
             3z+1/z+\beta(z-D)^2\le K+b .                            \tag{140.2}
\]

**Law and tangent caution.** The nonlinear interval (140.2) alone does *not* license S95's second interpolation. A rigorous affine substitute is to choose any y with
\[
 K_y=K+\beta(y^2-D^2),\quad C_y=2+2\beta(y-D)>0.
\]
Tangency gives \(T\succeq(K_y I-C_y Z_0)^{-1}\), and hence
\[
 K_y U\ge n+C_y,\quad
  w\in[l_y,W_y]\quad\text{where } l_y+W_y=K_y+b,\quad l_y W_y=1+C_y.
\]
Specifically, there is a probability law on that w interval for which
\[
 E_\pi w=U,\qquad E_\pi w^2=d+bU,\qquad E_\pi(1/w)\ge D,\quad
 \|(T-\zeta M)^\circ\|^2\le E_\pi\frac{(w-\zeta)^2}{w^2-bw+1}-(U-\zeta)^2/n
\]
for every real shift \(\zeta\). To verify, in the \(Z_0\) basis put \(t_i=T_{ii}\) and lower/upper functions \(l(z)=(K_y-C_y z)^{-1},\,g(z)=(z+1/z-b)^{-1}\). For diagonal \(J=I-\zeta Z_0\) use \(\operatorname{tr}(JTJT)\le\operatorname{tr}(|J|T|J|T)\le\sum J_i^2[(l_i+g_i)t_i-l_i g_i]\); the second step follows from the nonnegative trace product of the two conjugated positive slacks. Split each pair \((t_i,z_i)\) linearly between \(l_i,g_i\). Split each lower atom again in l between the endpoint values, preserving \(lz=(K_y l-1)/C_y\). Convexity of \((lz)^2/l\) and of \((l-\zeta lz)^2\) means both upper estimates can only increase. The new atoms satisfy \(t=g(z)\); weighting them by \(tz\) and setting \(w=1/z\) yields exactly the law above as in S95, since \(\operatorname{tr} MT^{-1} M\ge D\) by R138.

For this law S98c's natural-shift method is available with \(\zeta=C_y/K_y\) and \(\xi=(w-l_y)(W_y-w)\), since \(K_y(w-\zeta)=w^2-bw+1+\xi\). In particular for \(0<b\le1\) the direct two-point (pairwise) ratio bound is
\[
 \|(T-\zeta M)^\circ\|^2\ \le
 \frac{(K_y+b)^2-4(1+C_y)}{K_y^2}\,\frac{d+bU-U^2}{n}                 \tag{140.3}
\]
whenever \(l_y\ge b,\ \zeta\ge b/2\). Indeed apply the S98c.2 angle proof to these two endpoints. In detail put \(\gamma=\sqrt{1-b^2/4},\ \theta_w=\arctan(\gamma/(w-b/2)),\ \phi=\arctan((\zeta-b/2)/\gamma)\). The endpoint cross numerator \(l_y W_y-\zeta(l_y+W_y)+b\zeta-1\) vanishes. Equivalently \(\cos(\theta_l+\theta_W+\phi)=0\), so the sum is \(\pi/2\) by the angle ranges. The variance formula with the probability weighted by \(w^2-bw+1\) expresses the price as \(1/(2n)\) times the pair expectation of
\((w-w')^2\cos^2(\theta_w+\theta_{w'}+\phi)/\cos^2\phi\), bounded by \((w-w')^2\sin^2(\theta_l-\theta_W)/\sin^2(\theta_l+\theta_W)\) inside the expectation, giving (140.3). The endpoint-angle proof does not automatically imply the separate sign conditions of the sharper three-point S98c.1 after deformation.

All estimates are necessary moment conditions. In particular no uniform aperture for \(a_*\), no control across a cusp by a finite profile tilt, and no elimination of all half cores follow from these calculations.

**Internal review.** The coordinator independently checked the centered null argument, row-Gram signs, Schur contraction, noncommuting Stein iteration, two interpolation steps, and angular feasibility assumptions. Positivity for a chosen row tilt is not a curvature bound for the actual profile at half.
