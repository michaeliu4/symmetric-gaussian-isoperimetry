# R166. Compressed directional support through one-quarter pressure

Under the same T133 maximizing-contact hypotheses and notation as R162 and R165, take \(.22\le b\le p=.25\). The following are **necessary** estimates for this higher band:
\[
\begin{gathered}
 0\le k\le T<.534,\quad T+y<1.293,\qquad \zeta/b<1.221,\quad
 L\le1.385T,\qquad L\le2.109(1-y),\\
 H_*<1.051,\quad v<.926,\qquad h<1.114,\quad Q>.911,\qquad m>.923,\qquad
 \mathcal Y<2.823,\quad N_\chi<.538,\quad\sqrt{v N_\chi}<.582,\\
 Z\prec.355 I,\qquad Z\prec1.10 M,\qquad M\succ.471 bI,\qquad M-bZ\succ .346 b I,\\
 R=T-k<.099+.242L<.279,\qquad E(s-mau)^2\le b^2 R/1.875 .
\end{gathered}
\]
This is not an exclusion.

## 1. A directional compression that improves the endpoint

In V117 §4 and R165 §4 suppose \(Z e=c_*M e,\ c_*\ge c>p,\ |e|=1\), and put \(r'=|Me|^2/(e^\top Z e)\). Take the unit vector \(f=M^{1/2}e/\sqrt{e^\top M e}\). In the spectral basis in T134 (134.2) this vector has eigenvalue \(c_*\) and mass \(f^\top M f=c_*r'\); the basis can be chosen to contain f also at repeated eigenvalues. Therefore
\[
 bT=W(0)\ge c_*r'(c_*-a)^2 .
\]
Also from (162.2) with \(r_0=1-p^2=.9375,\ G_0=2.09(1+p/.597)\), we have
\[
 T\le G_0(1-y)+b[-1.75L+\sqrt{LR/r_0}]
 \le G_0(1-y)+pT/(7r_0),
\]
so \(T\le3.10(1-y)\). Hence the spectral secant test can replace \(r'\le z_0/c^2\) by
\[
 r'\ \le\ \frac{pT_+}{c(c-p+pT_+/3.10)^2},                         \tag{166.1}
\]
provided \(pT_+/3.10\le c-p\), by monotonicity for \(0\le T\le T_+\). This avoids charging the largest curvature eigenvalue in a direction where the generalized quotient itself consumes the centered cubic price.

## 2. Interpolating the rank and trace budgets

The projection and Young cancellation of R165 §1 still apply at this p. This time use R163 and S80 together:
\[
 V_A\le(1-\alpha)(.43+b^2(y-L))+\alpha(2y-1),\qquad 0\le\alpha\le1.
\]
As before \(L\le lT,\ L\le m_0(1-y),\ \mu\le\mu_+\). Keeping \(B L\) through the interpolation gives
\[
 (1-C)T\le I+J L+D\sqrt{LR/r_0}-CR,\quad
 C=\frac{c_0}{4xw},\quad F=\frac p{4xw},\quad D=F+p\mu_+,
\]
\[
 \begin{aligned}
 I&=x[(1-\alpha)(.43+p^2)+\alpha]+.0484\cdot.36/m_0,\\
 J&=\frac{2xwp^2}{2-1.25p}+F+p^2[1-x(1-\alpha)]-
 \{x[(1-\alpha)p^2+2\alpha]+.0968\cdot.60\}/m_0 .
 \end{aligned}                                                     \tag{166.2}
\]
Indeed after payment of \(x V_A\), \(b^2[y-(1-\alpha)x] L\) is at most \(p^2[1-(1-\alpha)x]L-.0484L^2/m_0\). Use \(-L^2\le.36-1.2L\).

Use \(x=.42,w=3.2,c_0=2.198\) and \(\lambda\ge\sqrt{l/r_0}\). These two rows enter in sequence, with §3 between them. The first inputs are R162. The last six columns are strict upper bounds.
\[
\begin{array}{rrrrr|rrrrrr}
 \alpha&l&m_0&\mu_+&\lambda&T&H_*&v&N_\chi&N&\sqrt{N_\chi v}\\\hline
 .45&1.545&2.410&.486&1.284&.565&1.218&1.042&.578&.912&.660\\
 .40&1.425&2.190&.410&1.233&.534&1.051&.926&.538&.859&.582
\end{array}
\]
Here \(N=b^{-2}\sup_{|e|=1}E q|(W_0-C_0)e|^2\) as in R165. For verification use precisely the six quadratic tests of R165 §2 with (166.2): for \(\rho\in[0,1]\), \(A_0=l+\lambda\rho,\ U_0=l/2+\lambda\rho+\rho^2/(2r_0),\ f_j=[j(1-\rho^2)+pA_0]/(2-1.25p)\), multiply the last six columns by \(g=1-C-Jl-D\lambda\rho+C\rho^2\) and subtract I times
\[
 1,\quad A_0,\quad U_0,\quad f_{4/3},\quad f_{2.374},\quad
 (1.2f_{4/3}+U_0/1.2)/2
\]
respectively. Both J coefficients are positive, between .0056 and .0072. Each minimum by endpoints and interior vertex when present is above .00026. Also \(Q\ge 1-p^2[1+(1-1/m_0)lT]\), yielding \(Q>.905,.911\).

Separately take \(\alpha=0\) in both rows. With \(\gamma=(1-1/G_0)/(1-C)\) and (166.2), complete the square as in R165 §2:
\[
 T+y\le1+\gamma I+\left[\gamma J-.385/G_0+
              \frac{(\gamma D+p/G_0)^2}{4r_0\gamma C}\right]L .
\]
The intercepts are below \(1.24002,1.24083\), slopes below \(.07858,.06814\). This gives \(T+y<1.293\) on the second row. For \(y\le y_0=.665,.680\) respectively use T directly; otherwise subtract at least \(.0484 y_0(y_0+2L)\) from these affine bounds. Thus \(\zeta/b<1.232,1.221\).

## 3. Operators and residual

Use R165 §§3–4 with the following numbers, where \(g_0\) is a lower bound for \(M/b\).
\[
\begin{array}{rr|rrrrr}
Q&g_0&\mathcal Y&\mu&z_0&\epsilon&c\\\hline
.905&.465&3.025&.410&.375&.408&1.18\\
.911&.470&2.823&.396&.355&.360&1.10
\end{array}
\]
In detail the V119 estimates for \(\mathcal Y\), using the last column in §2, are below 3.003 and 2.822. The corresponding \(\mu\) estimates are below .4092 and .3958. The projection on the normal and shape gives at \(t=z_0\)
\[
 p\big[\sqrt{.62T}\,(\sqrt{(1-p^2v)(1-2z_0)}+p\sqrt{2v z_0})+\sqrt{\mathcal Y z_0}\big]
 <.37051,\ .35463
\]
respectively. The endpoint check applies because at the input upper bounds
\(\sqrt{\mathcal Y/z_0}-\sqrt{.62 T/(1-2z_0)}>1.65\).
The V117 §4 affine upper test
\[
 \frac{p N}{g_0\sqrt{z_0}}\left[\frac{\sqrt{z_0}+pg_0}{c}-r'\right]
 +\frac{(Q-p^2v)r'/(1-\epsilon)+p^2v(1-r')/\epsilon}{Q-z_0}
\]
is below \((.796,.994),(.787,.991)\) respectively at \(r'=0\) and the (166.1) endpoint (below .126 and .153 respectively). Thus \(c=1.18,1.10\) successively give the next \(l,m_0\) through (159.4). The first \(g_0\) is R162, the next follows from \(1/[2+.089/(1-.25\cdot1.18)]>.470\), and the final coefficient using \(1.10\) is above .471.

Young with .75 in the final V117 comparison gives
\[
 Z\preceq \frac{.859 b^2 I+1.75\cdot .911 M^2/(.911-.355)}
 {1-(1+1/.75)\cdot .0625\cdot .926/(.911-.355)} .
\]
After dividing \(M-bZ\) by b the corresponding concave quadratic in \(M/b\) at each fixed b has lower endpoint value \(>.3468\) at .470. For the upper endpoint \(M/b\preceq(\sqrt{.355}/b)I\), its value is at least \(\sqrt{.355}/p-.071-3.788\cdot.355>.966\). Also \(m^2>.911-.0625\cdot.926\) and
\(h\le1.051+y(1-m)<1.114\)
as in R165 §4, since \(L\le2.109(1-y)\) implies \(y(y+L+.926)\le1.926\).

Finally (166.2) with \(x=.16,\ w=7,\ c_0=4.48,\ \alpha=0,\ m_0=2.109,\ \mu_+=.396\) gives \(C=1,\ I<.087062,\ J<.158986,\ D<.154804\). Complete with \(D\sqrt{LR/r_0}\le.12R+D^2L/(.48 r_0)\); this proves \(R<.099+.242 L\), and \(L<1.385\cdot.534\) finishes the stated residual via V119 §1.