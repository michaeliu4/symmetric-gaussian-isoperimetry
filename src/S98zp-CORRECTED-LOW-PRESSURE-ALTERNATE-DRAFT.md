# S98zp. An independent bottom-rank obstruction by a moving-frame square

**Correction.** This is the revised version: (zp.4) includes the missing divisor \(p^2\) in the leading mixed coefficient. Sections 3–4 below use that correction.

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

On the good region \(p\ge.5,\ L\le.52\), complete the squares using (zp.2). The \(\nabla H_0\) term costs at most \(c|h X_*-\theta p^2\mathcal W|^2\), with \(c=B^2/(4\rho)\). As \(p X_*=a p K^{-1}H_0+K^{-1}\nu-p^2\nu\), the other linear terms involving \(H_0\) cost at most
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
 \mathcal C&=B(p^{-2}-p^3+B\theta/2)+4\beta p^3L
               -\alpha Bh+2c h\theta p^2+2d_0 p^4 h,\\
 \mathcal D&=\beta B p L[L-2(p-1)]+\alpha(2-B\epsilon/p)z^2/\epsilon
            - D h^2(c+d_0(1.45)^2p^2+\alpha B^2/4).
\end{aligned}                                                        \tag{zp.4}
\]

## 3. An elementary two-square comparison

On the good region the expression (zp.4) is at least \(.04 L^2\). Here are detailed scalar bounds so the numerical margins can be checked by hand.

Set
\[
 z=Z_0(p-r),\quad Z_0=(1+r/p)/(2r^2),\quad
 h=-T_0 z,\quad T_0=2/p+2p/[r(p+r)] .
\]
In particular
\[
\begin{split}
 \mathcal C &= C_0 L+C_1 z,\qquad C_0=.76r^3-B^2(1+r+r^2)/4,\\
 C_1&=-2B/p-(B-.76L)(p^2+pr+r^2)/Z_0
       +T_0(\alpha B-2c\theta p^2-2d_0p^4).
\end{split}
\]
These identities use \(p^{-2}-r^{-2}=-2z/p\) and the cubic divided difference, so they keep the full reciprocal coefficient. Also \(|C_0|<.25\) by \(.807\le r\le1.132\) and monotonicity. Note
\[
 c\le2.55,\quad d_0\le.046,\quad
 d_0(2.15)^2<.214,\quad d_0(1.45)^2<.098,\quad
 \alpha(2-B\epsilon/p)/\epsilon>89.45.
\]

For completeness the following short interval arithmetic uses only endpoints. On each \(p\in[i,j]\) put \(e=1\) for \(L\le0\), \(e=0\) for \(L\ge0\). Define
\[
\begin{aligned}
 d_*&=1.009+.52(1-e)-i^2,\qquad
 r_-=1-.193e,\quad r_+=1+.132(1-e),\\
 z_-&=(1+r_+/j)/(2r_+^2),\quad
 T(r')=2/i+2i/[r'(i+r')],\quad
 t_*= .33e+.44 j^2(1-e).
\end{aligned}
\]
Thus \(D\le d_*,\ Z_0\ge z_-,\ T_0\le T(r_-),\ |\theta|p^2\le t_*\).
For the last claim on \(L\le0\), put \(v=-L\). Then
\(2(1.009-v)[(1-.254v)^{-2}-1]<.33\)
on \(0\le v\le.759\), by clearing the denominator and differentiating the resulting cubic. For \(L\ge0\), \(\theta\le 2(1-1/1.13^2)<.44\) by decreasing in B at fixed L.
Moreover \(D T_0^2\le d_*T(1+.13(1-e))^2\): at fixed p, \(D T_0^2\) is increasing in L, since
\[
 |\partial_L\log T_0|\le \frac{B}{2r}\frac{p^2}{p^2+pr+r^2}<.32,\qquad
 D\le1.279 .
\]
Both \(Z_0,T_0\) decrease in p and in r.

Define bounds \(A_*\le\mathcal A,\ C_*\ge|C_1|\):
\[
\begin{aligned}
 A_*&=1.40-.214j^6+\min\{0,\ [1-2.014e]t_*-2.55 t_*^2\},\\
 R_*&=2.028/i+(1.014+.577e)(j^2+j r_++r_+^2)/z_-,\\
 C_*&=\max\{R_*+T(r_-)[.093j^4+5.1(1-e)t_*-.60]_+,\ 
             T(r_-)(.61+5.1e t_*)-2/j\}.
\end{aligned}
\]
These follow by bounding both signs of \(C_1\) separately. After subtracting \(.04 L^2\) and completing the square in \(\mathcal W\), what remains is bounded below by
\[
 g_* L^2+y_* z^2-2k_*|Lz|-\frac{d_*}{4A_*}(.25|L|+C_*|z|)^2,
\]
\[
 g_*= .0949i-.04,\quad k_*=.193j/z_-,\qquad
 y_*=89.45-d_*T(1+.13(1-e))^2(2.55+.098 j^2+.155).
\]
Indeed \(L-2(p-1)=(1-B/2)L-2z/Z_0\).

For rows with \(j<r_-\) and \(i=.50\) or \((e,i)=(0,.60)\), use
\[
 |L|\le m|z|,\qquad m=2(.52+.239e)/(1/j-j/r_-^2)
\]
and check \(M_*=y_*-2k_*m-d_* (C_*+.25m)^2/(4A_*)>0\). For all other rows the two-dimensional Schur test is
\[
 M_*=4A_*(g_*y_*-k_*^2)
      -d_*(.0625 y_*+g_* C_*^2+.50 k_* C_*)>0.
\]
The latter implies \(g_*y_*>k_*^2\) since \(g_*,y_*>0\). Here are direct lower bounds by substitution; \(p^2\le1.009+L\) justifies the endpoints.
\[
\begin{array}{c|c|ccc}
 e &[i,j]&A_*&y_*&M_*\\\hline
 1&.50,.65&.77&44&23\\
 1&.65,.80&.73&65&.76\\
 1&.80,1.005&.56&77&3.46\\
 0&.50,.60&1.39&17&4.26\\
 0&.60,.80&1.34&39&13\\
 0&.80,1&1.13&63&.19\\
 0&1,1.10&.83&77&5\\
 0&1.10,1.17&.52&82&4.32\\
 0&1.17,1.21&.31&86&3.68\\
 0&1.21,1.237&.15&88&2.18
\end{array}
\]
This proves the good-region estimate.

## 4. Exceptional tails without a shell assumption

Use \(\lambda=\max\{1,L/.52,2(1-p)\}\) (unrelated to any spectral gap). On the remaining region \(\lambda>1\),
\[
 D\le t\le1.53\lambda,\quad |L|\le1.01\lambda,\quad
 |\theta|\le2,\quad |h|\le p^{-2}\le4\lambda^4.
\]
Indeed \(r>.743\) and \(p^3/r^3<2\) by §2's rational maximization. For \(p\in[.197,.5]\), \(p^2[2(1-p)]^4\ge 1/4\) by checking endpoints.

Here use (zp.2) differently: retain the integral subtraction
\(-B p^2 K^{-1}\nu\cdot\mathcal W\), do not extract \(p X_*\), and put
\((\nabla H_0)^\top\nu=\Pi K^\top\nu+a\nabla F/p^2\) in the term containing \(\theta\), eliminating the corresponding quadratic term on the left. Complete the \(\nabla H_0,H_0\) squares paying just
\(c h^2D+d_0 p^2 h^2(1.45)^2 D\). What remains is at least
\[
\begin{split}
 &(2-\alpha)|\mathcal W|^2
 -\Big[(B/p^2+\alpha B|h|+4\beta p^3|L|)\sqrt D
                  +B p^2(2.15+1.45|\theta|)\Big]|\mathcal W|\\
 &\qquad+\beta Bp L[L-2(p-1)]
       -D h^2(c+d_0 p^2(1.45)^2+\alpha B^2/4).
\end{split}
\]
The linear coefficient in brackets is at most \(14\lambda^{9/2}\): for \(p\le .75\) use the three bounds \(8.04\lambda^{9/2},.41\lambda^{3/2},2.89\) on the first two terms times \(\sqrt D\), the cubic times \(\sqrt D\), and the last term respectively. For \(p\ge .75\) use \(3.58\sqrt\lambda,1.81\lambda^3,7.84\lambda\), using \(p^3\sqrt D\le3\sqrt3\,t^2/16\) for the middle bound. Also the final loss is at most \(70\lambda^{10}\); the preceding term minus \(.04 L^2\) is at least \(-\lambda^3\). Thus the lower bound is at least \(.04 L^2-108\lambda^{16}\).
It suffices to check
\[
 108 E\left[(L_+/.52)^{16}+(2\epsilon F_-)^{16}\right]
       <.025\epsilon^2 S ,\qquad
 2\epsilon[\alpha(E p^2\phi)^2+\beta(E p^2\ell)^2]<.012\epsilon^2 S .
                                                                    \tag{zp.5}
\]
Indeed (zp.3) would imply \(.04 E L^2<.037\epsilon^2 S\), impossible.

## 5. Moment details

First
\[
 E F\ell^2\ge-1.274 S,\quad E\ell G\le(1+4\epsilon\cdot .48/.23)S.
\]
The first estimate is the lower bound before (zm.2), using §1. For the second use
\(E\ell G=(2-B)EG+\mathcal Q_1(ux)\), by R152 or direct divergence of GX, and (zm.3)'s preceding estimate
\(\mathcal Q_1(px)\le4\epsilon^2 E|\nabla Z|^2/.23\)
since normal components are in the kernel. The drift of \(\ell\) gives \(E\ell^3=4E\ell G+B\epsilon EF\ell^2\); thus \(G\le S+\ell-2F\) yields
\[
 E G\ell^2 \le S E\ell^2+4E\ell G-(2-B\epsilon)E F\ell^2
       <8.25 S .                                                     \tag{zp.6}
\]

Let \(R_0=S/.62\le1,\ f=F_-\). By (zh.8), \(\|f\|_3\le1.051\sqrt{R_0}\). The same entropy argument gives
\[
 \|f\|_j\le(j-1)\exp[.362(1/3-1/j)]
 \left[\|f\|_3/2+(S/2)(1/2-1/(j-1))\right],\qquad j\ge3 .
\]
Indeed apply the differential inequality of S98zh §5 with \(-\mathscr D f\le 2f+S\) and use Hölder. Consequently \(\|f\|_4\le1.8\sqrt{R_0},\ \|f\|_{16}\le11\sqrt{R_0}\).
Also \(F_+\le (\ell+S)_+/2\), so
\(\|F\|_4\le\|\ell\|_4/2+2.11\sqrt{R_0}\).
From \(E\ell^4=6EG\ell^2+B\epsilon EF\ell^3\) and (zp.6),
\[
                         E\ell^4\le51 S.
\]
To check divide by \(E\ell^4\) if it exceeds \(51 S\); the resulting upper bound \(49.5/51+1.014(.115)^2[.5+2.11/(51\cdot .62)^{1/4}]\) is below one.

For \(4\le j\le16\) we have \(\|f\|_j\le .90(j-1)\sqrt{R_0}\) by the preceding argument. Apply the same entropy inequality to the weak subsolution \(-\mathscr D\ell_+\le2\ell_++2B\epsilon f\); the inhomogeneous term in the derivative of \(\|\ell_+\|_j\) is now bounded by \(B\epsilon\|f\|_j/(j-1)\). Integration gives
\[
 \|\ell_+\|_{16}\le
 15e^{.362(1/4-1/16)}[(51\cdot.62)^{1/4}/3+.0135\cdot .90\log5]\ R_0^{1/4}
 <13.05 R_0^{1/4}.
\]
This proves the first bound in (zp.5); after division by \(\epsilon^2 S\) the maximum is at \(\epsilon=(.115)^2,\ R_0=1\), giving \(<.0243\).

Finally \(E Z^2/S\le .285-.419/2+1.014^2(2.01)/16<.205\), so
\[
 |E p^2\phi|=\big|E[ Z/r+\epsilon Z^2/(2r^2)]\big|
 \le\epsilon S\left[\frac{.2535\sqrt{.205\cdot2.01}}{.743}
                      +\frac{.205}{2(.743)^2}\right]<.41\epsilon S
\]
by \(EZ=0\). Similarly \(\|F\|_4\le3.30 R_0^{1/4}\) gives
\[
 |E p^2\ell|\le 2\epsilon \xi S +\epsilon^2\|F\|_4^2\sqrt{2.01S}
          <1.8\epsilon S .
\]
The second inequality of (zp.5) follows since
\(2(.115)^2\cdot.62[.60(.41)^2+.19(1.8)^2]<.012\).
This completes the contradiction.


**Review status.** Rank cold-passed the amended cross-term denominator and downstream checks. This is a separate bottom-rank mechanism in a pressure band already covered by B115; it is not a stronger global result.