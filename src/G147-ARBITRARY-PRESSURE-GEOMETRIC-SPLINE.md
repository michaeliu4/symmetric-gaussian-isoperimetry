# G147. Geometry and primitive for an all-angle absolute pressure test

This is the geometric counterpart to G145–146 at arbitrary realized pressure, **not** just a maximizing knot. We use compact smooth convex ordinarily stable chambers under the hypotheses of G145–146 and V94's regression inequality with the clipping correction (105.5), \(0<b\le.001\). Use the same symbols as G145–146 and V94, \(B=b/Eu\le3.04 b^2,\ \delta=q-1+bsx,\ d_4(t)=1-b\min(4,t)\). All constants below are rational except those indicated. The scalar sign in (147.1) below is a separate task.

### 1. Delaying the right derivative by a common short interval

Write \(\bar h,\bar f,\bar P\) for V91's *unmodified* splines, \(e=.607,\ \bar h(1)=.93,\ \bar f(1)=e,\ \bar P(1)=.1351\). Thus \(\bar P'=\bar h'^2+\bar f'^2\). Use the same central values for \(h,f,P_0,P_1\); keep the same h and f derivatives except on \(1<s<1+\lambda,\ \lambda=.0003\), where we take \(h'=-.61,\ f'=.215\). In full, outside this delay interval these derivatives are
\[
 (\bar h',\bar f')=
 \begin{cases}
 (-g,.43g),\quad g=.90s-.40s^2-.24s^3+.24s^4,&s<1,\\
 (\min(0,-.36+.15(s-1)),.607),&s>1.
 \end{cases}
\]
Define \(P_0'=h'^2+f'^2,\ P_1'=h'^2/d_4(s)+f'^2\).
Let \(\pi(x)\) be a Lipschitz angular shift, constant on \(x\ge .012\), with \(|\pi|\le .00006,\ |\pi'|\le .0081\), and take \(P=P_1+\pi(x)\). Finally put \(f_*=f(\sqrt{1-B})\) and
\[
 F_B(s)=(q-1)(f^2-f_*^2)+2Bf_*(f-f_*).
\]
The goal is the pointwise sign
\[
 4(1-Y)-\delta[h^2/d_4(sx)+sP]+F_B
      \ \ge\ W G+.0005\mathcal D,                             \tag{147.1}
\]
with W as in G146. Here \(Y\) is the tilted true normal integral, specified in G148; this section works for any Y satisfying the sign.

Some bounds used repeatedly are
\[
\begin{gathered}
 h>0,\quad h\le1.235,\quad
 0\le\bar h-h\le .251\min(\lambda,(s-1)_+),\qquad
 \bar f-f=.392\min(\lambda,(s-1)_+),\\
 0\le\bar P-P_0\le.081\min(\lambda,(s-1)_+),\quad
 |P_1-P_0|\le
  \begin{cases}
   .000080,&s\le1,\\
   .000168,&s\ge1 .
  \end{cases}
\end{gathered}
\]
For the last bounds integrate \(t h'(t)^2\) from 1 to s with factor \(b/.996\), obtaining at most .00007879 on the left and \(.00016656+.00000012\) on the right. Also \(|P_1-P_0|\le.0004|s-1|\) since \(s h'^2<.374\). For \(1\le s\le1.10\) the change **before** adding \(P_1-P_0\) and \(\pi\) satisfies
\[
 (f^2-\bar f^2)-(h^2-\bar h^2)+s(\bar P-P_0)\ge0 .
\]
Indeed, per unit delay, the debit is at most \(.784 e s\); the gains are at least \(.25(2\bar h-.000076)+.079s\), which pay it even at 1.10. Elsewhere on the right the change is bounded below by both \(-.000144s\) and \(-.00018(s-1)\), using \(\bar h\ge .93-.36(s-1)\) in the same per-unit inequality.

### 2. The Kato and clipping accounts

Whenever \(\pi'\ne0\), \(x\le .012\). Then \(K\ge k_x|\nabla s|^2,\ k_x=2(1-x^{2/3})/(1+2x^{2/3})\), and \(s|\nabla x|\le 3\sqrt V\sqrt K,\ V\le x^{4/3}-x^2\). Thus \(\pi'\langle\nabla x,\nabla s\rangle\ge-.00095 K/s\) by substitution. With \(\tilde w=.00601+.055\min(q,1)\) one has
\[
 (P-.00095)/s\ \ge\ .003+.62\cdot.00601+
 \begin{cases}1.781\cdot.055 q,&s\le1,\\ .62\cdot.055,&s\ge1.\end{cases}
\]
On the left use \(P\ge\bar P-.000140\), where
\[
 \bar P=.00191724+ .319923s^3-.213282s^4-.06445856s^5+
 .1232296s^6-.02275008s^7-.01706256s^8+.00758336s^9 .
\]
Equivalently use \(\bar P=.1351-1.1849\int_s^1 g^2\); the degree-nine Bernstein check for
\(\bar P-.00109-s(.003+.62\cdot.00601+1.781\cdot.055q)\) splits at \(.10,.2,.5\). On the right use \(P(1)\ge.13504,\ P_1'\ge.215^2\). By V93 used once with constant weight and once with \(.055\min(q,1)\), this pays \(E[\tilde w G+.003K]\). The differentiated h term costs exactly at most \(h'^2|\nabla s|^2/d_4(s)\) by V105, since \(h'=0\) for \(s\ge3.4\).

The clipped error in (94.1) is bounded by
\[
                        D_L\le .00001G+.0004\mathcal D.
\]
Indeed \(b^2h^2/.996^3<.000002\). Write \(Z_h=Eq h\nu\nu^\top,\ D_M=M-bZ\); then \(0\preceq Z_h\preceq1.235 Z\preceq.129 D_M\) by G145. Hence \(\operatorname{tr}(Z_h D_M^{-1}Z_h)\le.129\cdot1.235\), and \(b^2\|Z_hD_M^{-1}\|_F^2\le.32 b\) by G145. Use \(s(s-4)_+\le .1\mathcal D\) and, for \(s>4\), \(h\le.498,\ (q-1)(sx-4)_+\le\mathcal D\). This pays both remaining terms.

### 3. Conditional integral implication

Add the Simons zero with P to V94's clipped Young inequality and the centered ordinary stability inequality on \(f-(u/Eu)Ef\) as in V105, discarding both favorable squares. Thus
\[
 4(1-EY)\ge
 E[4(1-Y)-\delta(h^2/d_4(sx)+sP)+F_B+\tilde w G+.003K-D_L]
     -f_*^2\Lambda.
\]
By (147.1) and G146, the right hand side is at least
\(.006 E[(w+W)G+.003K+.0001\mathcal D]\).
Equality therefore implies \(G=K=\mathcal D=0\). At a farthest point every principal curvature is positive, and \(G=0\) forces equality of these curvatures there. Since \(K=0\) makes \(A/s\) parallel and the convex boundary is connected in rank at least two, it follows that \(x=1/\sqrt d\) and \(s=S(x)\) everywhere. Thus \(A\) is constant scalar on the tangent spaces, and the core is a centered sphere.
