# S98zj. An odd drift gap without a curvature cap: Reilly and a Gaussian radial lift

**Statement.** Under S98zh's T133 bottom contact hypotheses, order the eigenvalues on *odd* functions of the positive surface drift operator \(L=-\mathscr D\), counting multiplicities, in essential dimension \(n=d+1\). Then
\[
 \lambda_n<1,\qquad
 \lambda_{n+1}>
 \begin{cases}
 1.25 & (b\le .12),\\
 1.19 & (b\le .15),\\
 1.075 & (b\le .17).
 \end{cases}                                                        \tag{zj.1}
\]
No upper bound on any individual curvature or the circumradius is needed. The Reilly and lift identities below use only a smooth compact symmetric convex core; the numerical application uses S98zh (thus the true dimension-free contact, not an arbitrary prescribed-ambient minimizer). This is a spectral necessary condition, not a contact exclusion.

Use \(E\) for Gaussian surface probability on \(\Sigma=\partial K\), \(\langle\cdot\rangle=P_*^{-1}\int_K(\cdot)\,d\gamma_n\) for the *bulk* integral divided by the surface perimeter \(P_*\), and \(v_*\) for the mass of K. Keep S98zh notation; in particular \(u=x\cdot\nu,\ X=x-u\nu,\ G=|X|^2,\ t=|x|^2,\ H=u-b,\ A=d\nu,\ a=1/U,\ B=bU,\ U=Eu\). Write \(\Sigma_x=Exx^\top\).

## 1. Bulk bounds

For a smooth odd f on the surface, let p be its odd bulk Neumann extension:
\(\mathscr D_{\rm bulk}p=0,\ p_\nu=f\), and put \(g=p|_\Sigma,\ T_f=Efg=\langle|\nabla p|^2\rangle\). Here \(\mathscr D_{\rm bulk}=\Delta-x\cdot\nabla\); the smooth Neumann problem has the required compatibility by oddness. For \(Ef^2=1\), one has
\[
 3T_f\le b+2 E g L f+2(P_*/v_*)|Ex f|^2.                             \tag{zj.2}
\]
Indeed, weighted Reilly for a smooth bulk w reads
\[
 \langle(\mathscr D_{\rm bulk}w)^2-|\nabla^2 w|^2-|\nabla w|^2\rangle
 = E[-b w_\nu^2-2w_\nu L(w|_\Sigma)+A(\nabla_\Sigma w,\nabla_\Sigma w)].
\]
This follows by integrating the Euclidean Gaussian Bochner identity: the boundary integrand before tangential integration by parts is
\(w_\nu \mathscr D_{\rm bulk}w-\partial_\nu|\nabla w|^2/2\).
The convex Neumann gap is at least 1 by this formula, and at least 2 on nonconstant even functions: for an even Neumann eigenfunction the gradient components are odd, so applying the gap 1 to them in the same formula gives the second bound. Apply the even gap to each centered component of \(\nabla p\). Its bulk integral is \(E x f\) by Green's formula; dropping the boundary curvature term proves (zj.2).

When \(E x f=0\),
\[
 E u g^2\le (n/3+1)T_f .                                              \tag{zj.3}
\]
To see this, take the odd Neumann inverse \(-\mathscr D_{\rm bulk}w=p,\ w_\nu=0\). Reilly and the even gap imply
\(3\langle|\nabla w-\bar v|^2\rangle\le\langle p^2\rangle\),
where \(\bar v\) is the bulk *mean* gradient. As
\(\langle p^2\rangle=\langle(\nabla w-\bar v)\cdot\nabla p\rangle\),
one gets \(3\langle p^2\rangle\le T_f\). Finally use the Gaussian divergence of \(p^2 x\) and \(2p x\cdot\nabla p\le t p^2+|\nabla p|^2\).

## 2. A reciprocal Steklov estimate on the same boundary data

For \(d>1\), still with \(Ef^2=1\),
\[
 \boxed{\quad
 \frac{d-1}{T_f}\ \le\
 E\frac{t}{u}|\nabla_\Sigma f|^2+
 E\left[\frac{G}{u}+\frac{(d+bu)^2}{4u}\right] f^2 .
 \quad}                                                              \tag{zj.4}
\]
The radial Gaussian conjugate lift is
\[
 F(r x)=\exp(-(1-r^2)t/4)\, f(x),\qquad x\in\Sigma,\quad 0<r\le1 .
\]
By Green's formula \(1=\langle\nabla p\cdot\nabla F\rangle\), so \(1/T_f\le\langle|\nabla F|^2\rangle\). The radial singularity at zero is harmless by \(d>1\), or cut F off in an \(\varepsilon\)-ball with squared gradient cost \(O(\varepsilon^{d-1})\).
Writing \(V=\nabla_\Sigma f\) and suppressing the common factor \(r^{-1}\exp(-(1-r^2)t/4)\), the two orthogonal gradient pieces are
\[
 V-(1-r^2)Xf/2,\qquad
 \nu\left[(t f/2-X\cdot V)/u-(1-r^2)uf/2\right].
\]
Their squared norms sum to
\[
 |V|^2+(tf/2-X\cdot V)^2/u^2-(1-r^4)t f^2/4 .
\]
Thus the cross terms involving \(1-r^2\) cancel. The volume Jacobian \(u r^d\), together with the Gaussian and the conjugating factor, leaves \(u r^{d-2}\,dr\) against E. Integrate and use \((X\cdot V)^2\le G |V|^2\). The remaining cross term is exactly
\[
 -E (t/u) f X\cdot V
 =E f^2\left[G/u-tA(X,X)/(2u^2)+t(d-t+bu)/(2u)\right],
\]
by surface Gaussian divergence of \((t/u)X\). Drop the nonpositive curvature term and use \(t^2+2t(d-t+bu)\le(d+bu)^2\). This proves (zj.4).

## 3. Input sizes and low frequency transfer

From S98zh, 
\(S<.62,\ EF_{\rm supp}^2<1.65S\), writing \(F_{\rm supp}=(u-U)/a\) to distinguish it from the lift. Also \(1\le B<1.03,\ d=a^{-2}+S-B,\ E\ell^2\le2.01S\) for \(\ell=t-d-B\). We use \(\sqrt{EG^2}\le1.779\), from
\[
 E|x-U\nu|^4\le5S^2+2S\le5.1S,
\]
the elementary stability step in S98zi §1 (independent of its projected matrix argument).

For a unit direction let \(z=x\cdot e,\ \xi=\nu\cdot e,\ N_e=E\xi^2\).
Then \(E z^2=1-N_e+b E z\xi\le1/(1-b^2/4)<1.01\) by completing a square; hence \(\sqrt{N_e}\le a(\sqrt{1.01}+\sqrt{.62})<1.8a\). Thus
\[
 \Sigma_x\succeq (1-3.24a^2) I,\qquad E z\xi\ge .49 b
\]
by (zh.2). In fact \(u>h_0\) everywhere with \(h_0=2,1.8,1.7\) for the respective rows of (zj.1). To prove this, suppose \(|z|\le h_0\) in some direction. Pair the drift with \(z^4\) and \(\exp(z^2/2)\):
\[
 E z^4=3E z^2(1-\xi^2)+bE z^3\xi,\qquad
 E e^{z^2/2}=E e^{z^2/2}[(1+z^2)\xi^2-b z\xi].
\]
With \(\alpha=.12,.15,.17\) respectively, let
\(N=3.24\alpha^2,\ C=\sqrt{1.01N},\ M_4=3(1-N+.49\alpha^2-h_0^2N)-\alpha h_0^2 C\).
Then \(Ez^2\ge1-(3.24-.49)\alpha^2\), \(Ez^4\ge M_4>0\), and Taylor with moment interpolation yields
\[
 \begin{split}
 E e^{z^2/2}&\ge1+(1-N+.49\alpha^2)/2+
 M_4/8+M_4^2/(48\cdot1.01)+M_4^3/(384\cdot1.01^2),\\
 E e^{z^2/2}&\le(1+h_0^2)e^{h_0^2/2}N+
             \alpha(e^{h_0^2/2}-1)C-.49\alpha^2 e^{h_0^2/2}.
 \end{split}
\]
For the second line use \(b^2\ge a^2\) in the negative term before bounding a by \(\alpha\) in the resulting positive coefficient (and use \(b\le\alpha\) in the middle term). The lower bounds exceed \(1.88,1.81,1.76\) respectively and the upper bounds are below \(1.84,1.68,1.66\), impossible. For instance the exponential bounds follow by Taylor to order 16 with twice the next term. Symmetry of the convex core gives the asserted support.

Suppose for contradiction that \(\lambda_{n+1}\le\lambda_*\) with \(\lambda_*=1.25,1.19,1.075\) respectively. Every f in the odd spectral subspace through \(\lambda_*\) satisfies
\[
 \|f\|_4^2\le e^{.181}3^{\lambda_*}\|f\|_2^2\le M\|f\|_2^2,
 \qquad M=4.75,\ 4.45,\ 3.94
\]
respectively. This is the Brendle entropy bound in S98zh §5: differentiate \(\log\|\exp(-t L)f\|_{p(t)}\) with \(p(t)=1+e^{2t}\). The derivative is at most \(.362p'/p^2\). Integrate from 2 to 4 and apply to \(\exp((\log3)L/2)f\) in the finite spectral subspace. The displayed numeric bounds use \(e^{.181}<1.2\).

Now assume \(Ef^2=1\). Since \(\|(L-1)f\|_2\le1\), integration by parts gives
\[
 E t|V|^2=(d+B)E fLf+E\ell f(L-1)f+b E(u-U)f^2
 \le(d+B)\lambda_*+M(1.117+1.043 a^2).
\]
Also
\(E f^2/u\le a+(a^2/h_0)1.012 M\) by \(1/u-a=-a^2F_{\rm supp}/u\), and \(E u f^2\le1/a+a\cdot1.012 M\). Insert these in (zj.4), using \(d\le a^{-2}\), to get \(a/T_f\le D_*\) with
\[
 \frac{\tfrac14(1+1.012 aM/h_0)
 +\tfrac a{h_0}[(1+1.03a^2)\lambda_*+a^2 M(1.117+1.043a^2+1.779)]
 +.515a^2+.266a^4(1+1.012a^2 M)}
 {1-2.03a^2}
 \le D_*,
 \qquad D_*=.431,\ .506,\ .541 .
\]
The fraction is increasing and its endpoint values are below .43022, .50443, .54055 respectively.

## 4. Orthogonal projection and closing the gap

Write \(\lambda=\lambda_{n+1}\). The n-dimensional x-space has Rayleigh quotients \((1-E\xi^2)/Ez^2<1\), proving \(\lambda_n<1\). On the odd functions satisfying \(E f\nu=0\), ordinary even stability gives \(E(|\nabla f|^2-f^2)=\mathcal Q(f\nu)\ge0\); hence \(\sigma=\lambda-1\ge0\).

Let \(P_H\) project onto the high odd modes starting at \(\lambda\), and \(P_L=I-P_H\) on odd functions. From \(Lz=z-b\xi\), pair with \(P_H z\) to get
\[
 (\sigma+ab)\|P_H z\|_2\le b\|\xi-a z\|_2\le ab\sqrt S.
\]
For \(\sigma\ge s_0\ge0\) the map \(e\mapsto P_L(x\cdot e)\) therefore has squared least singular value at least
\[
 m_* = 1-3.24\alpha^2-.62\left(\frac{1.03\alpha^2}{s_0+1.03\alpha^2}\right)^2>0 .
\]
This map is square of order n. Choose a unit f among the first \(n+1\) odd modes with \(Ex f=0\). Then \(r=(L-\lambda)f\) belongs to the first n modes and
\[
 \sqrt{m_*}\,\|r\|_2\le |E x r|
 = b |E(\nu-a x) f|\le ba\sqrt S .
\]
Thus (zj.2) and (zj.3) give
\[
 \begin{split}
 (1-2\sigma) T_f &\le b+2\sqrt{(n/3+1)T_f/h_0}\, ba\sqrt{S/m_*},\\
 1-2\sigma &\le J(s_0):=1.03 D_*+
    2.06\sqrt{\frac{(1+4\alpha^2)\alpha\cdot .62 D_*}{3 h_0 m_*}} .
 \end{split}                                                        \tag{zj.5}
\]
Here we used \(n=d+1\le1+a^{-2}\) and the estimate on \(a/T_f\).

An alternative is to use a unit eigenfunction f at \(\lambda\) itself. The \(P_H\) bound above gives
\(|Ex f|\le ab\sqrt S/(\sigma+ab)\). With \(2P_*/v_*<2.26\) since \(v_*>1/2\) and \(P_*<1/\sqrt\pi\), (zj.2) now yields for \(s_0\ge .12,\ \sigma\ge s_0\)
\[
 1-2\sigma\le J_e(s_0):=1.03 D_*+
       \frac{2.26\cdot .62\cdot1.03^2\alpha^3 D_*}
                     {(s_0+1.03\alpha^2)^2}.                        \tag{zj.6}
\]
Indeed \(b\le1.03a\), and \(a^3/(s_0+1.03a^2)^2\) increases over the range.

Successive substitution proves the contradictions; the following upper bounds use only squaring at rational arguments.
- \(\alpha=.12:\ J(0)<.713,\ J(.13)<.604,\ J_e(.18)<.474\). Hence successively \(\sigma>.13,.18,.25\).
- \(\alpha=.15:\ J(0)<.884,\ J(.05)<.738,\ J_e(.12)<.646,\ J_e(.16)<.597\). Hence \(\sigma>.05,.12,.16,.19\).
- \(\alpha=.17:\ J(0)<.988,\ J(.005)<.900,\ J(.04)<.816\). Hence \(\sigma>.005,.04,.075\).

This proves (zj.1). In particular the Schur estimate R145 (Reflections) applies with \(\sigma_*=.25,.19,.075\) instead of a gap depending on a pointwise upper bound for curvature. In S98zh notation its trace consequence reads
\[
 \sigma_* E|\nu-T\Sigma_x^{-1}x|^2
 \le b\,\operatorname{tr}(N T^{-1}N)-(1-Eq),
 \qquad T=Ex\nu^\top,\quad N=E\nu\nu^\top .
\]
The eigenvalue count and lower gap concern \(-\mathscr D\), not the Jacobi operator. No nonround-contact exclusion follows from these estimates alone.
