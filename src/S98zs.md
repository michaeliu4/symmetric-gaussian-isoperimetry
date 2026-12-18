# S98zs. The bottom-rank moving-frame exclusion up to .17

**Scope.** This extends S98zr from .16 through .17: for the T133 positive maximizing contact, with free-line stability and \(n=k+1\), the entire interval \(.10\le b\le.17\) is impossible. No statement for other ranks, or merely ordinary stability, follows from this proof.

Here are the changes, using S98zr formulas and notation. The only new idea needed is to keep the two fourth moments on disjoint supports, and spend the resulting centering gain on a stronger scalar test. All cited geometric bounds already hold through .17.

## 1. Spectral and centering constants

Now \(\epsilon\le.0289,\ \epsilon S<.018,\ p>1.7a,\ B\epsilon/p<.10\). In S98zr §1 use
\[
 \|F\|_4\le (2^4+1.81^4)^{1/4}(S/.62)^{1/4}<2.28(S/.62)^{1/4}
\]
from the two disjoint parts, by the same argument. Use
\[
 .92I\preceq\Sigma\preceq1.01I,\qquad \|M-I\|<.546,
 \qquad \|K\|<1.74,\quad\|K^{-1}\|<2.27,\quad
 \|\Pi K^\top\nu\|<.74,\quad\|\Pi K^{-1}\nu\|<1.08 .
\]
For the last bound shift by \(1.33I\) rather than \(1.4I\): the two error terms are \(.08/.497+1.01\cdot1.76\epsilon/[.497(.497-1.76\epsilon)]\) as in S98zr. S98zq gives the drift shift .295; \(j\le1.03\epsilon\sqrt{.62}/.295\), so the last constant of (zr.1) is now \(1.286\), by \(1.295(1-j^2/(.92-j^2))>1.286\).

Use \(\theta=(2/B)(1-r^{-2})-.24,\ \sigma=1-.12B\in[.876,.88]\), and replace the .60 test coefficient by **.67**, keeping .17 for \(p\ell\). Still \(r>.738\) since \(p^2>1.7^2\epsilon>\epsilon S\). In (zr.2), \(|Ep^2\phi|<.546\epsilon S,\ |Ep^2\ell|\le1.912\epsilon S\), the latter from \(2\sqrt{.335\cdot2.01}+.0289\cdot2.28^2\sqrt{2.01/.62}\). The right side is thus \(<.030\epsilon^2 S\). The new pointwise target is \(.016 L^2\), still sufficient.

Use the split
\[
 \rho=.142-.166 p^4w^2 D,\qquad
 \tau=.103+B\epsilon/p-B^2\epsilon/.664 ,
\]
since \(.858(1.286)-1>.103\). For \(p\le1.233\), \(d_0\le.088\) by using \(B^2\epsilon=b^2\le.0289\) in the numerator and
\(\tau\ge.103+.0289[1/(1.03\cdot1.233)-1/.664]\).
The same mixed square and gradient square of S98zr §2 apply, and (zr.3)–(zr.4) change only as indicated.

## 2. Bulk

Use \(p\ge .8,\ L\le.5\), hence \(p\le1.233,\ L\ge-.378\). In (zr.5) use
\[
 \mathcal A=1.33+B\theta p^2-c\theta^2p^4-.352p^6,
\qquad
 \mathcal D\ge45.49 z^2-Dh^2(c+.267p^2+.178)+\mathscr B-.68p^3\Omega L X_*\cdot\mathcal W .
\]
For these bounds use \(.088\cdot.88^2(2.27)^2<.352,\ .088(1.74)^2<.267,\ .67(2/.0289-1.03/.8)>45.49\). Change .60 to .67 in \(\mathcal C,C_1\).

In (zr.6) the new polynomial is
\[
                 J(L)=2.72 L^2(69L^2-10.05L-.36-162L^4).
\]
Indeed \(2/.0289-1.03/.8+20/16>69\). For \(L\in[0,.2],[.2,.35],[.35,.5],[.44,.5]\) use \(J_*=-.026,.014,.714,1.18\), respectively. The derivative divided by \(2.72L\) is \(276L^2-30.15L-.72-972L^4\) with roots in \([.137,.138]\) and \([.44,.5]\), no others on the positive axis. At the first root use \(J(.137)>-.02547\) and \(|J'|<.02\) on this short interval.

The S98zr §3 endpoint definitions apply with the following substitutions:
* Replace \(1.016\) by \(1.018\), and .15 by .24 in the definition of \(\theta_b\); use \(V_*=\min(.438,[-\theta_{1.03}(l)]_+j^2)\), since \(-\theta_{1.03}(L)(1.018+L)\) decreases from below .437 on \([-.378,0]\). For monotonicity of \(D T_0^2\) at fixed p note that \(2p/[r(p+r)]\le T_0/2\) since \(p/r<1.4\); hence \(|\partial_L\log T_0|\le B/(4r)\).
* For \(c_*\) change \((.16,.18)\) to \((.142,.166)\). For \(A(y)\) change \(1.4-.343y^6\) to \(1.33-.352y^6\). For \(c_0\) change \(.922,.925\) to \(.876,.88\).
* In \(R_*,c_1\) change \(.953,.147,.60,.618\) to \(.907,.155,.67,.691\) respectively.
* In \(g_*,y_*\) change \(.020,46.08,.229,.16\) to \(.016,45.49,.267,.178\) respectively; \(k_*\) does not change.

Direct substitution then gives the following strict lower bounds for the same binary square test:
\[
\begin{array}{cc|rrrr}
[l,u_0]&[i,j]& A(\sqrt{1.018+u_0})&g_*& y_*&M_*\\\hline
[-.378,0]&[.8,1.01]&.068&.051&33&1.58\\
[0,.20]&[.8,1]&.30&.033&16&.88\\
 &[1,1.17]&.092&.040&20&1.86\\
[.20,.35]&[.8,1]&.36&.044&11&.53\\
 &[1,1.17]&.33&.062&16&2.58\\
[.35,.44]&[.8,.9]&.23&.45&12&11.89\\
[.44,.50]&[.8,.9]&.098&.73&10&3.15\\
[.35,.50]&[.9,1]&.098&.56&14&6.97\\
 &[1,1.12]&.098&.69&14&7.46\\
 &[1.12,1.233]&.098&.87&18&20.76
\end{array}
\]
This gives the claimed sign on the bulk.

## 3. Normal-column regions

The equivalent of (zr.7), with \(M=.74|\theta|+.951,\ c_x=.34p^2w+.68p^4 L_-\), is now
\[
 \frac{.318}{\epsilon}J^2+\mathscr B_*-.016p^2L^2
  -\left[
  .763|I|\sqrt D+.531p^2 M\sqrt D
  +3.03d_0 I^2D+.178p^4w^2D
  +\frac{(1.03 p^3 M+c_x\sqrt D)^2}{5.32}
  \right]
\]
with \(\mathscr B_*\) unchanged. Indeed \(B(1-.67)<.34\), and \(.67(2-B\epsilon/p)/4>.318\). This time \(.318/\epsilon>11\).

For \(p\le.8,\ L\le0\) we still have \(J\ge.21+.39 D\), using \(1.018\) instead of \(1.016\) and splitting at \(D=.378\). Keep \(\sqrt D/J\le1.75,\ \sqrt D/J^2\le5.41,\ p^2w<.89,\ p^4 L_-\le.16\). Use \(p^2|\theta|\le.445\), by maximizing the same rational function as in S98zr but with .24 in place of .15 (critical point \(L\in[-.469,-.467]\), value \(<.44473\)). The five costs in units of \(J^2\) are now below
\[
                2.01,\quad 2.70,\quad .62,\quad .44,\quad 3.65 .
\]
The remaining \(-\mathscr B_*+.016p^2L^2\) costs \(<.43J^2\) by the same comparison.

For \(p\le.8,\ 0\le L\le.5\), use \(\sqrt D/J<2.61,\ \sqrt D/J^2<7.24,\ |\theta|\le.24\). The five costs are below
\[
               2.99,\quad 2.79,\quad .92,\quad .50,\quad .94 .
\]
The target and first line of \(\mathscr B_*\) cost \(<.39 J^2\); the last line costs at most
\[
 \frac{2.72 L^4(20.36+20.21L-65L^2)^3}{2700\cdot.36^2}J^2<1.42 J^2
\]
by differentiation (maximum in \(L\in[.479,.480]\), value \(<1.417\) before \(J^2\)), using \(2 B\epsilon S/p<.124,\ 2/\epsilon-B/p>65\).

For \(L\ge.5\) use \(M\le1.307\) up to 1, and \(M<2.26\) above 1. By \(p>1.7a\) one has
\[
 \mathscr B_*-.016p^2L^2
 \ge p^4 L^2\left[\frac{.17\cdot1.90-.016/1.7^2}{.0289}
                  -.17\cdot .124/.5\right]-.68p^4D
 > 10.94 p^4L^2-.68p^4D.
\]
By the same square split as before, losses four and five plus this .68 term cost at most
\(p^4[.803D+(1.5/5.32)(1.03 M)^2p^2]\le4.90p^4L^2\).
Indeed \(.68+.178/2+3(.34)^2/(2\cdot5.32)<.803\) and \(1.018+L\le6.072L^2\) below 1 or \(\le2.018L^2\) above. Retain \(5.99p^4 L^2\).

For \(p\ge.8\) we have \(y=p/r<1.17,\ |I|\le1.66|J|,\ |J|\le1,\ d_0<4.5\epsilon\). The second loss costs \(<4.10 p^4 L^2\), using \(D\le.378+L\). Put \(v=\epsilon\sqrt D\). It suffices that
\[
 .318J^2+25\epsilon^2 L^2\ge 1.30|J|v+38J^2v^2,
\]
since \(1.89p^4/\epsilon>25\). Up to \(L=2\), \(38v^2<.076,\ 25L^2>1.75 D\), so complete the square. Above 2, \(25L^2>40 D\), so use \(|J|\le1\) and complete again.

Finally for \(p<.8\), \(J\ge.49,\ |I|\le1.30J,\ d_0<3.1\epsilon\), and losses one through three times \(\epsilon/J^2\) are at most
\[
                 (1/J+1.21p^2/J^2)v+16v^2.
\]
For \(L\le2\) this is \(<.305\) by \(v\le.0289\sqrt{3.018}\). Above 2, \(D<1.509L\). For \(p\le.5\), use \(J\ge8/9,\ 5.99\epsilon p^4L^2>750v^4\) by \(p>1.7a\) (non-strict if \(v=0\) suffices); for \(p>.5\), use \(J>.71,\ 5.99\epsilon p^4L^2\ge6800v^4\). Thus it suffices to check
\(.318+750v^4>1.52v+16v^2\) and \(.318+6800v^4>3v+16v^2\).
Both follow by spending .08 on the linear term with Young's inequality. The contradictions are now exactly as in S98zr.
