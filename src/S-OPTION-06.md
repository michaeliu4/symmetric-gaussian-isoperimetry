# S-OPTION-06. Clip curvature as a tensor, take variance as a scalar

An optional **alternative**, not an additional negative variation, to S-OPTION-05 in T245. The additional input it requires comes for free from T245 §2. The weak mode is now just the ordinary centered square of one coordinate. No pressure weighting of the test speed is needed.

Use T245 and S-OPTION-05 notation. Thus \(B=ab,\ P=au-1,\ L=a^2(|Y|^2-E|Y|^2),\ Z_*=P-L/4,\ c=1-B/4,\ t=a-b/2,\ q=|A|^2,\ Q=Eq\). Assume a smooth compact centrally symmetric convex stationary core with ordinary centered even stability. Set
\[
  W=|A-a\Pi|,\quad m=EW,\quad \eta=W-m,\quad
  \Lambda=1-B-Q,\qquad D=da^2+B-1.
\]
Then
\[
                   q=1-B-D+2P+W^2,\qquad EW^2=D-\Lambda .       \tag{1}
\]
Indeed \(aH=p-B\). In particular the first-order variation of the Jacobi potential is precisely the pressure perturbation \(2P\); its exact residual is a **convex square**.

### 1. An intrinsic scalar gain

Write \(s=|A|,\ H_c=\min(s,1),\ K=|\nabla^\Sigma A|^2-|\nabla s|^2\), taking the clipped tensor to be zero at \(s=0\). The even scalar Poincaré inequality gives
\[
 \sqrt{\operatorname{Var}W}\le
 \sqrt{E|\nabla H_c|^2+EK}+\sqrt{E(s-H_c)^2}.                    \tag{2}
\]
To see this, use \(|H_c A/s-a\Pi|\) as the scalar approximation to W. The \(L^2\) distance of the two scalars is at most \(\|s-H_c\|_2\). The derivative of the new scalar is bounded in norm by the **intrinsic** derivative of its tensor. The square of the latter norm is \( |\nabla H_c|^2+(H_c/s)^2K\), since the tangent identity is intrinsically parallel. The assertions hold almost everywhere by the Lipschitz chain rule. No price for rotating the tangent frame is necessary.

In T245 §2, (245.5) and the clip test immediately before (245.7) therefore imply
\[
               \operatorname{Var}W=O(b^2D).                       \tag{3}
\]
The corresponding estimate for all ambient components of \(A-a\Pi\) was \(O(bD)\); this saving of a factor b will permit summing an unbounded number of quadratic modes. This does **not** replace the matrix estimate for constructing the weak subspace.

### 2. Exact centered quadratic variation

Fix an orthonormal family of axes indexed by i. Put
\[
 r_i=Y_i,\ n_i=\nu_i,\ f_i=n_i-br_i/2,\quad
 F_i=r_i^2-E r_i^2,\qquad S=\sum_i F_i^2,\quad \mathcal V=E S.
\]
Then for \(c>0\),
\[
 \boxed{\begin{split}
 \sum_i\mathcal Q(F_i)+E[\eta^2 S]={}&
     (\Lambda+\operatorname{Var}W-2t^2-at B/(2c))\mathcal V
      +2E\sum_i F_i f_i^2\\
   & -2E[(m\eta+Z_*/c) S]
       +\frac{2a}c E\sum_i r_i F_i(f_i+P n_i).
 \end{split}}                                                   \tag{4}
\]
Both terms on the left are nonnegative. To prove (4), first complete the coordinate square as in S-OPTION-05 (3):
\(\mathscr L r_i^2=2(1-b^2/4)r_i^2+2f_i^2-2\).
By (1), summing the test on \(F_i\) then gives
\[
 \sum_i\mathcal Q(F_i)
 =(B-b^2/2+\Lambda+\operatorname{Var}W)\mathcal V
   +2E\sum_i F_i f_i^2-E[(2P+2m\eta+\eta^2)S].
\]
Now \(\mathscr L L=2(L-BP)\), \(\nabla L=2a^2 X\), \(\nabla S=4\Pi\sum_i r_iF_i e_i\), and \(a X_i=t r_i-f_i-Pn_i\). A single differentiation yields
\[
 c E P S=E Z_* S+a t\mathcal V-a E\sum_i r_i F_i(f_i+Pn_i).
\]
Substitute and use \(B-b^2/2-2at/c=-2t^2-at B/(2c)\).

### 3. Consequence

In the asymptotic setting of T245 after (245.11), let \(\ell\) be the number of weak axes. There \(a/b\to1,\ \ell b^2\sim 4D\to0,\ \Lambda=O(b^2D),\ v=EP^2=O(b^2D)\) and \(E Z_*^2=o(\ell b^4)\). Use only \(E\sum f_i^2=o(\ell b^2)\) from (245.12). By S-OPTION-05 §3 (the centered scalar test on \(r_i n_i\) and the moment recurrence), \(\mathcal V\sim 2\ell,\ E\sum F_i f_i^2=o(\ell b^2)\). Alternatively use the original weighted estimate in T245 §4. Since sixth moments are bounded, \(E\sum r_i^2 F_i^2=O(\ell)\). Thus the last term in (4) is \(O(a\sqrt\ell)(o(\sqrt\ell b)+\sqrt v)=o(\ell b^2)\), by \(\sum n_i^2\le1\). Moreover
\[
 \operatorname{Var}S\le E|\nabla S|^2=O(\ell),\quad
 \|m\eta\|_2=O(bD)=o(\sqrt\ell b^2),\quad
 \|Z_*\|_2=o(\sqrt\ell b^2).
\]
Here (3) and \(m\le\sqrt D\) are crucial. Both coefficients in the last two norms are centered, so their contribution is \(o(\ell b^2)\) as well. Hence (4) gives
\[
                    0\le -2(a-b/2)^2\mathcal V+o(\ell b^2)
                        =(-1+o(1))\ell b^2,
\]
a contradiction. This is a conceptual replacement for the final test, not a quantitative assertion about any specified finite-pressure interval.


### 4. Shorter route when the shell comparison is saturated

There is also a shortcut that bypasses even (2)–(3) in this final step. It is the preferable proof in the T245 limit. One can use it separately when measuring a finite defect.

By the support equation and ordinary centered even stability,
\[
 E[(q-Q-2P) S]=\mathcal Q(P,S-ES),\qquad
        \mathcal Q(P)=\Lambda-2v .                                \tag{5}
\]
Consequently, writing \(\mathcal H=E\sum r_i^2 F_i^2\), one has the finite bound
\[
 \left|\mathcal Q(P,S-ES)+2 E Z_* S/c\right|
 \le 4\sqrt{\mathcal H}\sqrt{\Lambda-2v+4 E Z_*^2/c^2}.
\]
In fact Cauchy on the nonnegative form and on the centered second moment, followed by Cauchy in two dimensions, gives this since
\(\mathcal Q(S-ES)+\operatorname{Var}S\le E|\nabla S|^2\le16\mathcal H\).
Substitute (5) directly into the completed coordinate square and perform the same single radial differentiation in §2. This gives
\[
\begin{aligned}
 (2t^2+atB/(2c)-\Lambda)\mathcal V\ \le{}&
  2 E\sum_i F_i f_i^2+
  \frac{2a}c\sqrt{\mathcal H}\left(\sqrt{E\sum_i f_i^2}+\sqrt v\right)\\
 &+4\sqrt{\mathcal H}\sqrt{\Lambda-2v+4 E Z_*^2/c^2}.               \tag{6}
\end{aligned}
\]
Now T245 §3 gives both \(\Lambda-2v=o(b^2D)\) and \(E Z_*^2=o(b^2D)\). This again contradicts (6) since \(b^2D\asymp\ell b^4,\ \mathcal H=O(\ell)\), the right side is \(o(\ell b^2)\), and the left side is asymptotic to \(\ell b^2\). Thus a single near-null support mode controls the potential in every weak coordinate at once. In particular neither the estimate of \(\operatorname{Var}W\) nor the expansion of (1) is necessary for **this** route; no change is made to the upstream argument producing a weak subspace.
