# S98zk. A quantitative odd Jacobi gap by weighted truncation

Under S98zj's bottom contact hypotheses let
\[
 {\cal J}=-\mathscr D-q=L-q,\qquad {\cal Q}_1(f)=(f,{\cal J}f)
\]
on odd functions; write \(\mu_j\) for its increasing eigenvalues with multiplicities. Then
\[
 \mu_1=\cdots=\mu_n=0,\qquad
 \boxed{\quad \mu_{n+1}>
     \begin{cases}.14& (b\le .12),\\ .05&(b\le .15).\end{cases} \quad} \tag{zk.1}
\]
In particular the kernel consists exactly of the linear normal components. Here \({\cal J}\) is shifted by one compared with the even Jacobi form. The nonnegativity of \({\cal Q}_1\) is from the free-line test for genuine dimension-free attainment. Unlike the drift gap S98zj, the estimate concerns the very operator for which normal components are null.

## 1. The two input forms

Put \(p=au,\ B=b/a,\ S=E|x-U\nu|^2,\ F=(u-U)/a\) as in S98zh. Then
\[
 p>0,\quad Ep=1,\quad (\mathscr D+q)p=p-ab,\quad
 {\cal Q}(p g)\ge-2(E p^2 g)^2
                                                                    \tag{zk.2}
\]
for every even g, with \(\mathcal Q\) the ordinary Jacobi form. Indeed \(p g-p E(pg)\) is admissible, and stability gives
\[
 {\cal Q}(p g)\ge -4E(pg) E(p^2g)+(2E p^2+ab)(E pg)^2\ge -2(E p^2g)^2.
\]
Two needed ancillary bounds are
\[
 E|\nabla p|^2\le4.33\cdot .62\,a^4,\qquad \lambda_1(L|_{\rm odd})\ge .797.
\]
For the first, \(E|\nabla p|^2\le a^2{\cal Q}_1(x)\le a^2J_0\le a^4(B+l)S\) by S98zh §§2,6. For the second, take a unit first eigenfunction y, whose eigenvalue is below one by S98zj. Its low spectral bound there gives \(\|y\|_4^2\le3.6\). Thus
\[
 \lambda_1\ge E qy^2\ge1-a^2(B+S+2\sqrt{vS}\cdot3.6)>.797
\]
by (zh.1), \(v\le1.65,\ S<.62,\ a\le.15\).

## 2. Weighted moments of the low Jacobi modes

One has \({\cal J}\nu=0\), with n independent entries by Gauss surjectivity. Let \(\mu=\mu_{n+1}\), suppose \(0\le\mu\le.14\), and take the space spanned by \(\nu\) and one orthogonal unit eigenfunction \(\phi\) at \(\mu\). Write a unit function in that space as \(f=p g\), \(E p^2g^2=1\). Its exact drift identity is
\[
 -(\mathscr D+2\nabla\log p\cdot\nabla)g
                 =(1-b/u)g+\mu(f,\phi)\phi/p.
\]
Let M be the maximum of \(E p^2g^4\) over these functions. Pairing the identity with \(g^3\) in the \(p^2\)-weighted law, Hölder gives
\[
 3E p^2 g^2|\nabla g|^2\le E p^2(1-b/u)g^4+\mu M.
\]
The ordinary form in (zk.2) at \(p g^2\) gives
\[
 -2\le4 E p^2 g^2|\nabla g|^2-E p^2(2-b/u)g^4.
\]
At an M-maximizer the two bounds imply
\[
                  M\le3/(1-2\mu).                                 \tag{zk.3}
\]
In particular \(E p^2 g^2|\nabla g|^2\le(1+\mu)M/3\) throughout the space. This uses only weighted norms, so no comparison of pointwise curvature to its mean is necessary.

## 3. Transfer to the drift

In this space choose f orthogonal to the first n odd modes of L. Put \(h=\max(-K,\min(g,K))\), \(f_*=p h\), \(D=\sqrt{4.33\cdot .62}\,a^2\).
Since
\((s^2-K^2)_+\le s^4/(4K^2)\),
\((|s|-K)_+^2\le s^4/(16K^2)\), we have
\[
 T=E f_*^2\ge1-M/(4K^2),\qquad E|f-f_*|^2\le M/(16K^2).
\]
If \(\lambda_{n+1}>1+\sigma\) as in S98zj, then
\[
 E|\nabla f_*|^2\ge(1+\sigma)T-(\sigma+.203)M/(16K^2).
\]
Indeed the lower n modes of \(f_*\) are those of \(f_*-f\). On the other hand, test the weighted g equation with h, noting that
\(gh-h^2\le(27/256)g^4/K^2\) by maximizing \((x-1)/x^4\) on \(x\ge1\). It gives
\[
 E p^2|\nabla h|^2\le T+(27/256)M/K^2+\mu,
\]
where \(\nabla g\cdot\nabla h=|\nabla h|^2\) almost everywhere. In expanding \(|\nabla(ph)|^2\), use (zk.3) on the cross term and the uniform clipping bound only on the last term. Hence
\[
 \sigma(1-M/(4K^2))\le
 \frac{(\sigma+.203)M}{16K^2}+\frac{27M}{256K^2}+\mu+
                2D\sqrt{(1+\mu)M/3}+K^2D^2.                         \tag{zk.4}
\]
All truncations are odd Lipschitz tests in the form domains; their even squares and powers are admissible in (zk.2) by approximation.

For \(a\le b\le.12,\ \sigma=.25,\ K=6,\ \mu\le.14\), the left side exceeds .2427 and the right side is below .235. For \(a\le b\le.15,\ \sigma=.19,\ K=4.5,\ \mu\le.05\), the left side exceeds .1821 and the right side is below .1792. These are direct substitutions of \(M\le3/(1-2\mu)\), proving (zk.1).

## 4. Two regression inequalities

For either lower bound \(\mu_*\) in (zk.1) and any odd vector y, denote its least-squares residual after regression on \(\nu\) by
\[
 {\cal R}y=y-E(y\nu^\top)(E\nu\nu^\top)^{-1}\nu .
\]
The spectral theorem gives \(\mu_* E|{\cal R}y|^2\le {\cal Q}_1(y)\) and \(\mu_*^2 E|{\cal R}y|^2\le E|{\cal J}y|^2\) for smooth y. In particular
\[
 \begin{split}
 \mu_* E|{\cal R}(x+u\nu)|^2&\le
 a^4 S\,(1.5+18l),\\
 \mu_*^2 E|{\cal R}(p x)|^2&\le a^2 E|(2A-b\Pi)X|^2.
 \end{split}
\]
For the second use \((\mathscr D+q)(p x)=a(2A-b\Pi)X\). For the first,
\({\cal Q}_1(x+u\nu)={\cal Q}_1(x)-E|\nabla h_0|^2\), with \(h_0=u-U\). From the first two displays in S98zh §6 and (zh.8),
\[
 {\cal Q}_1(x+u\nu)/(a^2 S)
 \le B-2z-\tfrac12(2+B-3S)a^2 l+2a^2(.08+6l).
\]
The proof of (zh.5) works with \(\gamma=B/2-.07a^2\) in place of \(m_1\): the upper comparison is .515 instead of .512, the multiplier is \((1+x)^2(3.515-2x)_+^3/108<.34\), and the high-y comparison at \(x=1.79\) still has negative discriminant. Thus
\(z\ge B/2-a^2(.664+3.10l)\).
Combining gives the displayed order \(a^4 S\) estimate. These are necessary estimates only; neither is asserted alone to exclude a contact.
