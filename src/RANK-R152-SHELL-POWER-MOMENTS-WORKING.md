# R152. A self-improving third-moment bound on the displaced normal, and a lower shell

**Hypotheses.** Smooth compact centrally symmetric stationary convex hypersurface in dimension \(d+1\), \(H=u-b\) with \(u=x\cdot\nu\), ordinary even volume stability, and odd free-line stability. E denotes normalized Gaussian surface probability. Write
\[
 U=Eu,\quad a=1/U,\quad B=bU,\quad X=x-u\nu,\quad G=|X|^2,\quad
 R=|x-U\nu|^2=G+(u-U)^2,\quad S=ER=d+B-U^2 .
\]
Assume
\[
               a\le.03,\qquad 1\le B\le1.011,\qquad 0<S\le .62.       \tag{152.0}
\]
In particular these hypotheses apply to the bottom effective rank at a T133 positive maximizing hazard contact with \(b\le.03\), by S98ze. We prove
\[
            S>.22,\qquad ER^2\le3.10 S^2,\qquad ER^3\le129 S^3.          \tag{152.1}
\]
If \(a\le.02\), the last constant can be replaced by 93; if \(a\le.01\), by 72. Neither this statement nor its application is a complete exclusion. It does not assume uniform principal curvature control or any perimeter Taylor expansion.

## 1. Exact shell identities

Put \(t=|x|^2,\ L=t-Et,\ h=u-U,\ F=h/a,\ A=d\nu,\ \Pi=I-\nu\nu^\top,\ q=|A|^2,\ Q=Eq,\ W=|A-a\Pi|^2/a^2\), and \(T=|\nabla\sqrt R|^2\) (zero on the zero set, a.e.). With the Gaussian surface drift \(\mathscr D\),
\[
 R=S+L-2F,\quad q=1+a^2(W+L-R-B),\quad
 \mathscr D L=-2L+2bh,\quad \nabla L=2X .
\]
Also \(\mathscr D(x-U\nu)=-(x-U\nu)+U(q-1+ab)\nu\), whence
\[
 \tfrac12\mathscr D R=-R+auW+2a^2F^2-a^2 S F,\qquad
 T\le(1-h^2/R)W,\quad |\nabla R|^2=4RT.                               \tag{152.2}
\]
Here \(\nabla(x-U\nu)=\Pi-UA\) takes values tangent to the surface. In particular for \(j=1,2\)
\[
 ER^{j+1}=E R^j[auW+2jT+2a^2 F^2-a^2 S F].
\]
For the even stability form \(\mathcal Q\), and any centered even test Y,
\[
 \mathcal Q(F,Y)=E W Y,\qquad
 ERW=(EW) S+\mathcal Q(F,L)-2\mathcal Q(F)
             \le S^2+\mathcal Q(L)/8.                                \tag{152.3}
\]
Indeed \((\mathscr D+1+q)h=2h+U(1-q)-b\). Also \(EW\le S\) by \(\Lambda=1-Q-ab\ge2a^2 Eh^2\) from the centered dilation test. The last step uses \(\mathcal Q(F-L/4)\ge0\).

Let \(P=EG=S-Eh^2\). Then
\[
 EL^2=2P+bE hL\le2.05S,\qquad
 EL^3=4E LG+b E hL^2,\qquad E LG=(2-B)P+J\ge .989P ,
\]
by the drift and \(J=E u(bG-2A(X,X))\ge0\) from odd stability on \(ux\) (R151). In particular the \(EL^2\) bound follows by Cauchy and \(Eh^2\le S,\ b\le .03033\). Similarly \(EL^4=6E GL^2+bE hL^3\) gives
\[
              \|L\|_4^2\le6.10\sqrt{ER^2},\qquad E RL^2\le6.10 ER^2.  \tag{152.4}
\]

## 2. Third moment without a curvature-tail assumption

Define \(\mu=ER^{3/2},\ K=ER^3,\ D=E R^2W\). Ordinary stability on centered \(R^{3/2}\) implies \(K\le9D+\mu^2\). We use a second centering as well: on any even f take \(g=f-au Ef\), then
\[
 E[|\nabla f|^2+(1-q)f^2]-ab(Ef)^2=\mathcal Q(g)+2Eg^2 .
\]
This is immediate by integration against \(\mathscr D u=(1-q)u-b\). At \(f=R^{3/2}\) it gives
\[
 4.5 E R^2 T\ge\tfrac12 E(1+q)R^3-M,\quad
 M=2\mu E[au R^{3/2}]-(a b/2+E (au)^2)\mu^2
       \le\mu^2+2a^2\mu\sqrt{2.05 S K}.
\]
Indeed \(au=1+a^2(S+L-R)/2,\ ER^{5/2}\ge S\mu\); we used a relaxed factor 2. Now in (152.2) with \(j=2\), increase the coefficient 4 of T to 4.5, then subtract \(\frac12 T\le (1-h^2/R)W/2\). The remaining coefficient of W after the q expansion is
\[
 au-\tfrac12+\frac{h^2}{2R}+\frac{a^2R}2
        =\tfrac12+\tfrac12(a\sqrt R+h/\sqrt R)^2\ \ge\tfrac12.
\]
Since \(2F^2-SF+FR=LF\), this yields
\[
              \tfrac12 D\le M+\tfrac12 a^2(B+S)K-a^2 E R^2 LF .        \tag{152.5}
\]

To control the last signed moment put \(I=E R^2 L_+^2\). Pairing the drift of L with \(R^2 L_+\) gives
\[
 I\le b\sqrt{IK}+2K+4\sqrt{I D},
      \qquad \sqrt I\le1.47\sqrt K+4\sqrt D.
\]
Indeed \(|X\cdot\nabla R|\le2 R\sqrt W\). On \(L<0<F\) one has \(-LF\le S^2/2\); on \(L>0>F\), \(|F|\le\sqrt W/a\) by the trace of \(A-a\Pi\), namely \(a(F-S)\), and \(da^2=1+(S-B)a^2\le1\). Thus \(S^2 ER^2\le S K\) and (152.5) give
\[
 \tfrac12 D\le\mu^2+2a^2\mu\sqrt{2.05 S K}+
                 1.126a^2 K+4aD+1.47a\sqrt{D K}.
\]
Use \(K\le9D+\mu^2\) and divide by D if positive. At \(a=.03,.02,.01\), taking \(D/\mu^2=4.5,3.2,2.45\), respectively, makes the right side after division less than .49, .49, .496, respectively. Larger ratios only decrease the bound. In particular
\[
 D\le4.5 S ER^2,\qquad K\le41.5 S ER^2
\]
and the latter coefficient improves to 29.8 and 23.05 in the two smaller regimes.

## 3. Closing the second moment and the lower shell

Write \(K_2=ER^2\). In (152.2) with \(j=1\), keeping the correction \(-2h^2 W\) gives
\[
 K_2\le3 ERW+a^2D/8+\frac{a^2}2 E R[(L-R)^2+S(L-R)]
       \le 3 ERW+.028 K_2 .
\]
Indeed \(R F-2F^2\le R^2/8\), and the last expectation is at most
\([(\sqrt{6.10}+\sqrt{41.5 S})^2+\sqrt{6.10 S}]K_2\)
by (152.4) and the third moment. For the radial form, \(EhL=EA(X,X)+bEh^2\ge0\); therefore
\[
 \mathcal Q(L)=E(1-q)L^2-2b EhL\le
      a^2[B EL^2+E RL^2-EL^3]
      \le a^2[6.11 K_2-.55 S].
\]
For the relaxed last bound one may replace B by \(B+S\): use
\(Eh^2\le a^2(EL^2+K_2)/2\) and
\[
 EL^3\ge3.956(S-Eh^2)-6.10 b\sqrt{K_2 Eh^2}.
\]
Indeed \(6.10 b\sqrt{K_2 Eh^2}\le.004(1.025 S+K_2)\).
By (152.3),
\((1-.028-3\cdot6.11a^2/8) K_2\le3S^2\), hence \(K_2\le3.10 S^2\). This proves the stated upper moments. Finally \(Eh^2\le.0018 S\), so
\[
 (.989\cdot.9982)^2 S^2
 \le (E LG)^2 \le EL^2\operatorname{Var}(G)
 \le2.05 S[3.10-(.9982)^2] S^2.
\]
Thus \(S>.22\). At a bottom T133 maximizing knot with \(b\le .03\), this gives \(n-r>.22/.62>.354\), by S98ze.

## 4. Exact signed reduction for possible further use

No claims of exclusion from the following identity alone. Let \(p=2/(3-Q)\), \(c=b/(2a)+2p\) and \(Z=(1+pau)L^2\). Then
\[
 \begin{aligned}
 \mathcal Q(L-cah)
  ={}&(1-Q+p\Lambda)EL^2-2c E qL+16pEh^2\\
   &+8pa E h^3-4pab ELh^2-2pa^2 Eh^2 L^2\\
   &-a^2\operatorname{Cov}(W,Z)+c^2a^2\mathcal Q(h).
 \end{aligned}
\]
Indeed pair \(\mathscr D L^2=-4L^2+4bLh+8G\) with h and use
\(\mathscr D h=-(1+Q)h-a(W-EW)-h(q-Q)+U\Lambda\);
also \(E hG=E hL-2U E h^2-E h^3\) and
\(\mathcal Q(h,L)=U E qL-2E hL\). The chosen c cancels \(E hL\). For the one-sided covariance in this form, \(Z\ge0\) allows the replacement
\(-\operatorname{Cov}(W,Z)\le2(E\sqrt W)\operatorname{sd}(\sqrt W)\operatorname{sd}Z+(\operatorname{Var}\sqrt W) EZ\).
