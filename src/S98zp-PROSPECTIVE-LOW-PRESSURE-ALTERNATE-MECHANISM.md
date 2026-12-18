# S98zp. An independent bottom-rank obstruction by a moving-frame square

**Scope.** This is a different mechanism inside already covered B115 territory, **not an extension of the known contact range**. Assume an actual positive maximizing paired-hazard contact as in T133, bottom effective rank \(n=k+1\), with \(.10\le b\le .115\). On the smooth compact centrally symmetric convex essential core use S98zh, S98zj–zm including both ordinary even and spare-line odd stability, not arbitrary prescribed-ambient stability. We obtain a contradiction without a pointwise curvature cap, long pole bound, or integrals of spherical harmonics.

Keep S98zo notation. Below \(\epsilon=a^2,\ t=\epsilon |x|^2,\ D=\epsilon G,\ S=E|x-U\nu|^2,\ U=Eu\). Thus
\[
 t=1+\epsilon S+L,\quad D=t-p^2,\quad
 p=1+\epsilon F,\quad L=\epsilon\ell,\quad Z=F-B\ell/4 .
\]
Choose the reciprocal support comparison
\[
 r=1+B L/4,\quad \theta=(2/B)(1-r^{-2}),\quad w=r^{-3},
 \quad h=p^{-2}-p/r^3,\quad \phi=(r^{-2}-p^{-2})/(2\epsilon).
\]
The proof will combine (zo.3) with the ordinary tests \(p\ell,p\phi\). The geometric reason is that the moving frame can fail to be coercive near the resonance \(\nabla F=BX/2\), but precisely there the ordinary test \(p\ell\) has a negative index. The mixed derivative terms cancel to first order around this resonance.

## 1. Inputs and selected frame

By S98zh, S98zl and S98zm,
\[
 .0986<a\le.115,\quad 1<B\le1.014,\quad
 \epsilon S<.009,\quad S\in(0,.62),\quad p>2a>.197,
\]
\[
 EF=E\ell=0,\quad EF^2\le.285S,\quad
 1.99S<E\ell^2\le2.01S,\quad .419<\xi=EF\ell/S<.758,\quad
 E|\nabla Z|^2<.48 S .
\]
The lower bound on \(E\ell^2\) is from \(E\ell^2=2(S-\epsilon EF^2)+B\epsilon EF\ell\); the upper bound on \(\xi\) is Cauchy. Take the new constant matrix
\[
 \Sigma=Exx^\top,\qquad K=a^{-1}E[\nu x^\top/p]\,\Sigma^{-1},
 \qquad H_0=Kx-\nu/(ap)
\]
so \(E H_0 x^\top=0\). We claim
\[
 \|K\|_{\rm op}<1.45,\quad\|K^{-1}\|_{\rm op}<2.15,\qquad
 E|\nabla H_0|^2\ge1.287 E |H_0|^2.                                  \tag{zp.1}
\]
Indeed \((1-3.24\epsilon)I\preceq\Sigma\preceq1.01I\) by S98zj. Write \(T=E\nu x^\top\). In unit directions \(z=e\cdot x\) use \(Ez^4\le3.36,\ Ez^8\le137\), as in S98zm. Thus
\[
 E z^4/p^2\le3.36+\tfrac12\sqrt{137\cdot .285\cdot .62},
\]
using \((1-p^2)_+\le 2\epsilon F_-\) and \(p^2\ge4\epsilon\). By (zk.3) at eigenvalue zero \(E\nu_i^4/p^2\le3(3.24\epsilon)^2\) in all directions. Cauchy twice gives
\(\|K\Sigma-T/a\|\le \epsilon\sqrt{.285\cdot.62}\,[3(3.24)^2 E(z^4/p^2)]^{1/4}\le1.55\epsilon\)
with the supremum over z understood. By (zh.2),(zh.10), the spectrum of \(T/a\) lies in
\([.497,1+a\sqrt{.62(2.3+21.1\cdot.57)}+.014\cdot3.24\epsilon]\).
This proves the two operator bounds by multiplication.

For the last claim of (zp.1) the first n odd drift modes have eigenvalues below 1 and all others above 1.29, by S98zj and S98zl. For their orthogonal projections \(P_l,P_h\), S98zj §4 gives \(\|P_h z\|_2\le1.014\epsilon\sqrt S/.29\le j_0:=1.014(.115)^2\sqrt{.62}/.29\). Hence \(e\mapsto P_l z\) has squared least singular value at least \(m_0=1-3.24(.115)^2-j_0^2\). By \(E H_0 x^\top=0\), the squared fraction of \(H_0\) in the low modes is at most \(j_0^2/m_0\). Now \(1.29(1-j_0^2/m_0)>1.287\).

## 2. The combined form

In (zo.3) integrate the potential using
\[
 wD_1-2\epsilon w'G=-\operatorname{div}_\gamma(wX).
\]
The last term there cancels. The full residual quadratic block after scaling by \(\epsilon\) becomes
\[
 \mathcal H=E\big[|\nabla H_0|^2-|H_0|^2
          +B\epsilon(|H_0|^2/p-p^2w H_0\cdot(\nabla H_0)X)\big].
\]
It pays for the two independent errors:
\[
 \mathcal H\ \ge\ \rho E|\nabla H_0|^2+\tau E|H_0|^2,\qquad
                         \rho=.101,\quad \tau=.074 .                 \tag{zp.2}
\]
In fact
\[
 p^2 w \sqrt D\le\frac{2}{3\sqrt3}\frac{(1.009+L)^{3/2}}{r^3}
        \le .615 .
\]
For \(L\le0\) bound r below by \(1+.2535L\); for \(L\ge0\) use \(1+L/4\) and maximize the rational function. Thus (zp.2) follows from
\(1-1.074/1.287-.115\cdot1.014\cdot .615/\sqrt{1.287}>.101\).

Add to \(\epsilon\) times the zero expression left minus right in (zo.3) the terms
\[
 -\epsilon[\alpha {\cal Q}(p\phi)+\beta {\cal Q}(p\ell)],\qquad
 \alpha=.60,\qquad\beta=.19.
\]
Here \({\cal Q}\) is the ordinary Gaussian Jacobi form with potential \(-(1+q)\). By (zk.2) the resulting quantity is bounded above by
\[
           2\epsilon[\alpha(E p^2\phi)^2+\beta(E p^2\ell)^2].            \tag{zp.3}
\]
Write \(X_* = aX,\ \mathcal W=a\nabla Z/p^2,\ z=\epsilon p\phi=(p/r^2-1/p)/2\). For calculations the two new terms, without their coefficients, are respectively expectations of
\[
 (2-B\epsilon/p)z^2/\epsilon-|\mathcal W+(B/2)h X_*|^2,\quad
 4p^3 L X_*\cdot\mathcal W+Bp L[2\epsilon S+L-2(p-1)] .
\]
Indeed \(\mathcal Q(pg)=E[p^2|\nabla g|^2-(2-B\epsilon/p)p^2g^2]\); for the second integrate \(\nabla\ell=2X,\ \mathscr D\ell=-2\ell+2B\epsilon F\). Drop the term \(2B\epsilon S E p L\ge0\). Finally add the **zero integral** of \(-B\mathcal W\cdot p^2 K^{-1}\nu\), by (zo.1).

On the good region \(p\ge.5,\ L\le.52\), complete the squares using (zp.2). The \(\nabla H_0\) term costs at most \(c|h X_*-\theta p^2\mathcal W|^2\), with \(c=B^2/(4\rho)\). As \(p X_*=a p H_0\) after applying \(K^{-1}\) to \(H_0\) and adding \(K^{-1}\nu-p^2\nu\), the other linear terms involving \(H_0\) cost at most
\[
 d_0|p^3K^{-\top}\mathcal W-phKX_*|^2,\qquad d_0=B^2\epsilon/(4\tau).
\]
In particular the mixed coefficient uses **exactly** \(K^{-1}K=I\). The following is therefore a pointwise lower bound for the combined expression on this region, with the integrated substitution (zp.2) understood:
\[
 \mathcal A|\mathcal W|^2+\mathcal C X_*\cdot\mathcal W+\mathcal D,
\]
\[
\begin{aligned}
 \mathcal A&=2+B\theta p^2-\alpha-c\theta^2p^4-d_0(2.15)^2p^6,\\
 \mathcal C&=B(1-p^5+B\theta p^2/2)+4\beta p^3L
               -\alpha Bh+2c h\theta p^2+2d_0 p^4 h,\\
 \mathcal D&=\beta B p L[L-2(p-1)]+\alpha(2-B\epsilon/p)z^2/\epsilon
            - D h^2(c+d_0(1.45)^2p^2+\alpha B^2/4).
\end{aligned}                                                        \tag{zp.4}
\]
