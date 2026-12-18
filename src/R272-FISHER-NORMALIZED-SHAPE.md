# R272. A Fisher identity for H-normalized shape, and its power scale

Let E be normalized Gaussian surface measure on a smooth compact convex stationary boundary of tangent dimension d with $H=\operatorname{tr}A=u-b,\ b>0$, $u=\langle X,\nu\rangle$. All derivatives on tangent endomorphisms are covariant unless otherwise specified. Write $\Pi$ for tangent identity, $q=s^2=\operatorname{tr}A^2,\ a=1/Eu,\ B=ab,\ p=au,\ \Lambda=1-B-Eq$ and
\[
 V_A=E|A-a\Pi|^2,\quad bT=E\operatorname{tr}A(A-a\Pi)^2,\quad K=|\nabla A|^2-|\nabla s|^2 .
\]
No mass, symmetry, or stability assumption is used in §§1–2. For simplicity assume $A>0$. This holds for the bounded convex cores under consideration: at a farthest point $u A\succeq\Pi$, by the Hessian of $|X|^2$. Along each local parallel-frame extension at an eigenvector of the least eigenvalue, the corresponding Rayleigh quotient touches from above, and $(\mathscr D-1)A=-qA-bA^2\preceq0$. Consequently the least eigenvalue is a viscosity supersolution of $(-\mathscr D+1)f\ge0$ (test from below against the smooth upper support, chosen with vanishing first frame derivative at that point); the strong minimum principle applies.

### 1. The exact gap to the angular derivative budget

Write $C=A/H,\ \mathscr D_H=\mathscr D+2\nabla\log H\cdot\nabla$ for the drift conjugated by H. This notation C is unrelated to a constant affine matrix. The Simons equations give
\[
 \mathscr D_H C=bH(\operatorname{tr}(C^2) C-C^2).
\]
Since $H^2dE$ is invariant, pairing with C yields
\[
 E H^2|\nabla C|^2= b E(\operatorname{tr}A^3-q^2/H).
\]
Consequently
\[
 \boxed{\quad b^2T=EK+EH^2|\nabla(s/H)|^2+bE(q-p+B)^2/H .\quad}          \tag{272.1}
\]
Indeed $C=(s/H)(A/s)$ splits its derivative orthogonally, while $p-B=aH$. Thus both the angle between the mean and curvature lengths and the magnitude defect are paid **together**, not as independent charges. Also
\[
 V_H:=E H|A-a\Pi|^2=(1/a-b)V_A+\Lambda/a-2a\operatorname{Var}u .         \tag{272.2}
\]
Here $E p q=1-B$ by integrating the support drift, hence $\operatorname{Cov}(H,q)=\Lambda/a$.

### 2. A whole power scale

For $0<\gamma\le1$,
\[
 \boxed{\quad
 EH^2|\nabla C^\gamma|^2
 \le \gamma^2 b E H^{1-2\gamma}\sum_{i<j}(\kappa_i\kappa_j)^\gamma(\kappa_i-\kappa_j)^2
 \le \gamma^2 b (d V_H)^{1-\gamma}(bT)^\gamma .
 \quad}                                                             \tag{272.3}
\]
At $\gamma=1/2$ this comes from the entropy of the trace-one positive matrix C. As $\gamma\downarrow0$, divide by $\gamma^2$ to obtain the corresponding bound for $\nabla\log C$.

Indeed set $F_\gamma'(t)=(t^{2\gamma-1}-1)/(2\gamma-1)$ with the logarithm at $\gamma=1/2$. In the principal frame put $\lambda_i=\kappa_i/H$ and write divided differences with their continuous diagonal convention. The invariant drift, applied to $\operatorname{tr}F_\gamma(C)$, gives
\[
 E H^2\sum_{\ell,i,j}F_\gamma'[\lambda_i,\lambda_j]|(\nabla_\ell C)_{ij}|^2
 = b E H^3\sum_{i<j}\lambda_i\lambda_j(\lambda_i-\lambda_j)
          (F_\gamma'(\lambda_i)-F_\gamma'(\lambda_j)).
\]
This is the spectral derivative formula for a scalar matrix function, which follows for polynomials by the product rule and here by smooth approximation on a compact spectral interval. By Cauchy applied to $r^{\gamma-1}$ on the joining segment,
\[
 ((t^\gamma)[x,y])^2\le\gamma^2 F_\gamma'[x,y].
\]
Conversely $F_\gamma'[x,y]\le(xy)^{\gamma-1}$ since at $v=\tfrac12\log(x/y)$ the ratio is $\sinh((2\gamma-1)v)/((2\gamma-1)\sinh v)\le1$. This proves the first inequality. For the second apply Hölder over the surface and unordered pairs between exponents zero and one. The two endpoint sums reduce to
\[
 \sum_{i<j}(\kappa_i-\kappa_j)^2=d|A-a\Pi|^2-(H-da)^2,\qquad
 \sum_{i<j}\kappa_i\kappa_j(\kappa_i-\kappa_j)^2
 =H\operatorname{tr}A(A-a\Pi)^2-(q-aH)^2 .
\]
In particular the last two factors in (272.3) may, more sharply, be replaced by
$[d V_H-EH(H-da)^2]^{1-\gamma}[bT-E(q-aH)^2/H]^\gamma$.

### 3. Ambient square-root lift

Now assume central symmetry and ordinary even stability. Turn the square root into an ambient matrix by
\[
 W=\sqrt C+(s/H)\nu\nu^\top,\qquad W_0=E(HW)/EH .
\]
The extension uses $s/H$, so W is scalar for spheres and parallel on round cylindrical factors. The intrinsic and normal-derivative slots of the ambient derivative are orthogonal. In particular with $c_0=s/H$,
\[
 |\nabla^{\rm amb}W|^2
 =|\nabla\sqrt C|^2+|\nabla c_0|^2+
   2\sum_i\kappa_i^2(\sqrt{\lambda_i}-c_0)^2 .
\]
Applying even stability entrywise to $H(W-W_0)$ and using $\mathscr D H=(1-q)H-bq$ gives
\[
 E(2H^2-bqH)|W-W_0|^2\le EH^2|\nabla^{\rm amb}W|^2 .
\]
The first slot is bounded by (272.3), the second by (272.1). The last slot, after multiplication by $H^2$, is at most
$2(H\operatorname{tr}A^3-q^2)$ by rationalizing the square root and dropping the second positive term in the denominator. This last rough bound does **not** give a uniform contraction; the large-radius cost, possible sign change in $2H^2-bqH$, and non-scalar mean $W_0$ must still be controlled. These are exact structural estimates, not a contact exclusion.
