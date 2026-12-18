# V129. Tangent compression meets the Gauss–Jacobi test at pressure .20

Use R159: a hypothetical positive T133 maximizing paired-hazard contact on its smooth convex essential core, with the stability, moment and free-line inputs there, \(.15\le b\le.20\). In the V117 notation this gives a support bound
\[
                 \boxed{\quad \ell^2=da^2<1.375,\qquad \ell^2\le2y .\quad}
\]
Here \(a=1/Eu,\ y=a/b\), d is the hypersurface dimension, not the ambient rank. This is not a pressure exclusion. The method retains a coupling between the **same** third-moment projection and tangent variance, instead of bounding each of them on its own.

## 1. Angular variation and the negative part of the Gauss budget

Let \(k=EK/b^2\) (not the knot index), \(T=b^{-1}E\operatorname{tr} A(A-a\Pi)^2,\ L=\Lambda/b^2,\ B=ab,\ Q=1-B-\Lambda,\ m=Es,\ V_A=E|A-a\Pi|^2=\ell^2-1+B-\Lambda\). Use R159, in particular
\[
 0\le k\le T<.610,\quad h<1.26,\quad T+y<1.4,\quad L\le 1.35T,\quad
 Q>.934,\quad m>.942,\quad\mathcal Y<3.50,\quad Z\preceq1.28M,\quad Z\prec.342 I.
\]
As in V118, S80 gives \(\ell^2\le 2y-b^2y(2y-L)\le2y\) since \(y\ge.5\). Thus we need only consider \(y\ge.68\).

Put \(t=\sqrt{1-B}, H_*=E(s-t)^2(s+t)/b^2,\ v=\operatorname{Var}s/b^2,\ R=T-k,\ u=\sqrt{LR/.96}\). B116 §1 and V119 §1 give
\[
 H_*\le L+u,\qquad v\le R/1.92+L/2+u,\qquad
 s^3\le1.25t q+(s-t)^2(s+t).
\]
Write \(D=.62 k-EG/b^2\ge0\) by V93. The new point is to apply G170 **before** discarding D:
\[
 b^{-2}E q|\nabla x|^2\le .371 k+2D .
\]
Consequently the V95 ground test on \(s(x-Esx/m)\), and the V117 test for \(j=J(sx,sx)/b^2\), imply
\[
 \begin{aligned}
 \mu&=Eqx/Q,\quad N_x=Eq(x-\mu)^2/b^2\le(.371 k+2D+.20H_*)/1.75,\\
 j&\le .371 k+2D+.20H_*+.25\,[.2(1.754)^3+1.702N_x]\\
   &\le .465 k+2.50D+.25H_*+.270 .
 \end{aligned}                                                     \tag{129.1}
\]
Indeed R159 §3 with its final bounds gives \(N_x<.609,\ \mu/b\le [1.4+.2\sqrt{.609\cdot1.26/.934}]/(2\cdot.934-\sqrt{.934})<1.754\). Expand \(Eqx^3\le Q\mu^3+(1+2\mu)b^2N_x\) and use the displayed bound on \(s^3\); the negative \(x^2K\) and centering in (117.2) can be dropped.

Let \(W_0=\alpha+x\nu\nu^\top,\ C=EsW_0/m,\ N=Eq|W_0-C|^2/b^2\). We have
\[
 |C|^2\le1+Esx^2/m<1.24,\quad
 \|C\|_{\rm op}\le\sqrt{.342+.04\cdot3.50}/.942<.738 .
\]
For the first use \(Esx^2\le b^2(\mathcal Y+\sqrt{\mathcal Y h})\). For the second, write \(S=E\nu\nu^\top\). For every unit e, the tangent projection \(A\nu=0\), Cauchy in expectation and ordinary two-variable Cauchy give
\[
 m C_{ee}=E[\langle Ae,\Pi e\rangle+sx(\nu\cdot e)^2]
 \le \sqrt{Z_{ee}(1-S_{ee})}+\sqrt{b^2\mathcal Y S_{ee}}
 \le\sqrt{\|Z\|_{\rm op}+b^2\mathcal Y}.
\]
G170 gives \(N\le(2.611k+.648H_*)/1.75\), now using the sphere-centered bound on \(s^3\).

## 2. Combined scalar residual

Let \(V_*=\min_{R'=R'^\top} E|A-\Pi R'|^2\) as in T157. In the proof of (157.3), take the **fixed** \(\Omega=2.49>1+|C|^2+2\mu^2\), before doing weighted Cauchy; \(R_0=(\|C\|_{\rm op}+\mu)^2\le(.738+.352)^2\) gives \(\Omega R_0/(\Omega-R_0)<2.28<3.41\). Specifically,
\[
 (D_1-\mu^2-U_1)^2\le2.49 U_1+(D_1-\mu^2)^2\le2.49(U_1+U_2)+3.41(x-\mu)^2
\]
in that notation, since \(U_1\le1+|C|^2-D_1\), and \(|D_1-\mu^2|\le\sqrt{R_0}(\sqrt{U_2}+|x-\mu|)\).
Use Young \(\sqrt{vD'}\le v+D'/4\). Thus
\[
 V_*/b^2\le1.6225N+.8525N_x+2.125v
 \le 2.6015 k+.699 H_*+.975D+2.125v .
\]
On the other hand V117 §1 with the exact signed pair and (129.1) gives
\[
 T\le\sqrt{V_A(.62k-D)}+b\sqrt{L j}+B L
 \le .41V_A+\frac{.62k-D}{1.64}+.17 L
       +\frac{.465k+2.50D+.25H_*+.270}{13}.
\]
Multiply the last inequality by 4.44 and combine with the bound on \(V_*\). Both k and D now have **negative** coefficients after substituting \(T=k+R\). Using the bounds on \(H_*\) and v gives
\[
 V_*/b^2 \le 1.821V_A+.093+2.602 L +2.91u-3.333R
             \le1.821 V_A+.093+3.264 L.                            \tag{129.2}
\]
The last inequality is completion of a square, \(2.602+2.91^2/(4\cdot.96\cdot3.333)<3.264\).

## 3. One moving tangency

In T157 use \(g=.484\). The needed floor is only \(M\succeq gb(I-S)\), not \(M\succeq gbI\): the eigenvalues in its proof are the quotients \(M_{ii}/(1-S_{ii})\). S80 gives \((2+1-Q)M\succeq b[I-(1-Q)S]\succeq b(I-S)\), so this floor holds.

Take \(w=2.45-2.55y\),
\[
 e=(1/g+b)(1-w)^2,\qquad \epsilon=(1+by)(y/g-1)w^2,\qquad
 D_0=1+2w(y/g-1)+w^2[1-(2+by)y/g], 
\]
\[
 C_1=(1+gb)^2,\qquad J_1=C_1D_0+ e(y-g)[2+b(g+y)].
\]
T157 (157.2), valid for **any real w**, and R159 (159.1) yield, with \(X_*=\ell^2-1\),
\[
 C_1[X_*+B-\epsilon(1-B)-e(1+b/\omega)(1-y)-(D_0b^2-be/\omega)L]\le J_1 V_* .
\]
Thus (129.2) rules out \(X_*\ge.375\) by a short polynomial test. To reproduce it take \(y\in[.68,1], b\in[.15,.20]\). The ordinary tensor Bernstein coefficients of \(J_1\) and \(C_1-1.821 b^2 J_1\) at bidegrees \((4,3),(4,5)\) exceed .741 and .900 respectively on that whole rectangle. The difference at \(X_*=.375\),
\[
 C_1[.375+B-\epsilon(1-B)-e(1+b/\omega)(1-y)-(D_0b^2-be/\omega)L]
 - J_1 b^2[1.821(.375+B-b^2L)+.093+3.264 L],
\]
is separately affine in \(1/\omega,L\). Use \(L\le 2.284(1-y)\) by (159.4), \(.657\le\omega\le.76\), and cut y only at .75. With bidegree \((5,7)\) the minima exceed
\[
\begin{array}{cc|rr}
 \omega& L & [.68,.75]&[.75,1]\\\hline
 .657&0&.03769&.01668\\
 .657&2.284(1-y)&.01232&.01101\\
 .76 &0&.04371&.02481\\
 .76 &2.284(1-y)&.00460&.00058
\end{array}
\]
The rule in each variable on its affinely rescaled unit interval is \(t^i\mapsto\binom ji/\binom ni\) at index j of degree n. These signs contradict (129.2) since the difference strictly increases with \(X_*\). This proves the asserted bound.