# R153. Bottom-rank shell rigidity via a radial selection and one Hermite sign

**Scope.** There is no smooth compact centrally symmetric convex hypersurface satisfying the hypotheses of R152 with \(a\le .01\). Thus in particular there is no nonround bottom-rank T133 obstruction for \(b\le .01\), conditional on S98ze. This is a conceptual alternative on a range already handled by other methods, **not** a larger proved phase interval. No angular Jacobian comparison or cubic matrix root selection is needed here. The proof does need ordinary even **and free-line odd** stability. The latter supplies the low eigenvalue by a single radial covariance.

Retain all R152 notation, in particular \(R=|x-U\nu|^2,\ F=(u-U)/a,\ W=|A-a\Pi|^2/a^2,\ B=bU\in[1,1.011],\ a=1/U\), \(0<S=ER\le.62,\ d a^2=1+(S-B)a^2\). Constants in this note are rounded outwards.

## 1. Ambient dispersion

Use R144 §1 and S98ze §§1–3; details of changed constants follow. Write
\[
 N=E\nu\nu^\top,\quad M=EA,\quad T=Ex\nu^\top=M+bN,\quad Z=EA^2,\quad C=M+aN,
\]
\[
 e=A-a\Pi,\quad D=E|e|^2=a^2S-\Lambda,\quad L_0=Ee=C-aI,\quad D_e=E(e-L_0)^2.
\]
We first have
\[
 .499 aI\preceq C\preceq1.79 aI,\quad
 \Lambda\le2a^2D,\quad E F^2\le S.                                    \tag{153.1}
\]
Indeed \(|L_0|\le\sqrt D\le a\sqrt S\), \(T=C+(b-a)N\), so \(E xx^\top=I-N+b T\preceq1.001I\), \(N\preceq a^2(\sqrt{1.001}+\sqrt S)^2 I\preceq3.21 a^2 I\). The R27 bound \((3-Q)T\succeq b(I+2N)\), \(1-Q=ab+\Lambda\le1.631a^2\), gives the lower bound (also for M). As \(Z=C^2+D_e-a^2N\), one has \(M-bZ\succeq.998 C\). Hence the R144 §1 inverse regression gives
\[
 \Lambda\le b\operatorname{tr}[(Z-aM)(M-bZ)^{-1}(Z-aM)].
\]
In fact \(Z-aM=CL_0+D_e\), and in a C eigenbasis \(c_i=a t_i\),
\[
 \operatorname{tr}[(Z-aM) C^{-1}(Z-aM)]
 \le a\sum_i\left[t_i (L_0)_{ii}^2+
       \left(2(t_i-1)+\frac{\operatorname{tr}D_e}{a^2t_i}\right)(D_e)_{ii}\right]
 \le1.79 aD .
\]
Here \(D_e^2\preceq(\operatorname{tr}D_e)D_e\) and \(\operatorname{tr}D_e/a^2\le S-(t_i-1)^2\) make the bracket at most \(t_i\). This is the sharpened inverse step suggested by Stability. Finally \(2a^4 EF^2\le\Lambda\).

We also need
\[
 \|e-L_0\|_2\le3.5 a^2\sqrt S,\qquad
 \operatorname{sd}\,\Omega\le1.03 a\sqrt S,\qquad
 \Omega=|A-(H/d)\Pi|/a .                                            \tag{153.2}
\]
Indeed write \(B_0=A-(H/d)\Pi,\ w=|B_0|,\ m=Ew,\ v=\operatorname{sd}w,\ s_1^2={\cal P}(w)\) for the nonnegative form on the left of the second-centering identity in R152 §2. Put \(z=s_1/(a\sqrt D), y=v/(a\sqrt D), g=\sqrt{\Lambda/(a^2D)}\le\sqrt2\) (if D vanished, (153.1) would force \(S=0\)). Exactly as in S98ze §3, independent of its contradiction assumption,
\[
 y\le (z+.01g)/\sqrt2,\qquad
 z^2\le1.011[1+.0001y^2+1.001(1+.0001g^2+.01gz+.0142gy)].
\]
Here the second inequality also bounds \([bE\operatorname{tr}(A^2 B_0)-abm^2]/(a^2 D)\) by its right side. This follows immediately by the trace-free Simons equation and
\(E(w^3+h^2w/d)\le(D+\Lambda)m+\sqrt\Lambda s_1+2a\sqrt{Eh^2}\,v\), as in S98ze. Therefore \(z\le1.45,\ y\le1.04\); to obtain the stated tighter bounds use \(m/a\le\sqrt S\le.788\) in the first cubic term, so \(1+.0001g^2\) inside the parentheses can be multiplied by .788. This gives \(z\le1.42,\ y\le1.03\) by the same quadratic test.

Clip \(B_*=\min(1,m/w)B_0\) as in R144 §2. Since \(\|(1-q)_+\|_2\le a^2(B+S+2\sqrt S)<3.3a^2\), the intrinsic gradient square expectation is at most \(a^2D[1.42^2+.01g\cdot1.42+.01\cdot1.03\cdot3.3]\) by the clipped Simons test in S98ze. The ambient correction is at most \(2m^2(\sqrt{Q/d}+\sqrt D)^2\le2a^2 D(1.001+\sqrt S)^2\) since \(A=B_0+(H/d)\Pi\). By centered stability and \(|B_*-E B_*|\le2m\), the standard deviation divided by \(a\sqrt D\) is at most 2.1: twice its square is bounded by the preceding two coefficients plus .066 times itself. Thus \(\operatorname{sd} B_0\le3.13 a^2\sqrt S\). For the remaining term \((h-aS)\Pi/d\) the second moment is at most \(1.621 a^4 S\); the cross term of means is at most \(2\sqrt D\sqrt{\|N\|_{\rm op}E(h-aS)^2}/d\le.047a^4 S\), using \(\operatorname{tr} EB_0=0\). This proves (153.2).

## 2. Radial eigenvalue selection

By R152, \(\|R\|_2\le1.761 S,\ \|R\|_3\le4.17 S,\ \|L\|_3\le2.5\sqrt S\), the last by (152.4) and Cauchy on \(E|L|^3\). Thus \(\|F\|_3\le3.5\sqrt S\) since \(2F=S+L-R\).
Let \(\rho a\) be the minimum eigenvalue of C. Pair \(-\mathscr D L/2=L-bh\) with R and use \(\nabla R=2(\Pi-UA)X\):
\[
 E LR=b E h R+2 E X^\top(I-C/a)X-2 E X^\top(e-L_0)X/a.
\]
But \(E LR=E LG+E Lh^2\ge .989 EG-a^2\|L\|_3\|F\|_3^2\) by R151. Consequently
\[
 (.989-2(1-\rho)) EG
 \le S^{3/2}[a^2(2.5\cdot3.5^2+1.011\cdot1.761)+7a\cdot1.761].
\]
As \(EG\ge(1-a^2)S\), we have
\[
                               .499\le\rho\le.56 .                   \tag{153.3}
\]

## 3. One-direction estimates

Fix a unit \(\rho a\)-eigenvector, with \(z=x_i,\ \xi=\nu_i,\ c=\rho a,\ y=\xi-cz,\ \mu=E z^2,\ f=z^2-\mu\). Here z and y are new variables. The R144 odd regression estimates applied to y give
\[
 \|y\|_2\le 2.8 a^2,\qquad \|zy\|_2\le6.9a^2,\qquad
 \|z^2 y\|_2\le5.3a .
\]
Indeed \(\|\nabla y\|_2\le3.5a^2\sqrt S\), and the remainder term in (144.1) is at most \(2.03\|N\|_{\rm op}\|y\|_2^2\). Pairing \(-\mathscr D z=z-b\xi\) with \(z y^2\) gives
\(\|zy\|_2^2\le\|y\|_2^2+(b\|y\|_2+2\|\nabla y\|_2)\|zy\|_2\); then \(\|z^2 y\|_2^2\le\|zy\|_2\|z^3y\|_2\) and \(|y|\le1+c|z|\).

For arithmetic detail, \(E z^{2j}\le1.0002(2j-1)!!\) up to \(j=8\), by completing \(-(2j-1)\xi^2+bz\xi\le b^2z^2/[4(2j-1)]\) in
\(E z^{2j}=(2j-1)E z^{2j-2}(1-\xi^2)+bE z^{2j-1}\xi\).
Combining with the preceding y estimates gives
\[
 \|z\xi\|_2\le1.06a,\quad \|z^2\xi\|_2\le7.5 a,\quad
 \|\xi^2\|_2\le3.6a^2,\quad \|z\xi^2\|_2\le17.1a^2.
\]
For the last two expand \(\xi=cz+y\) and use \(|y|^2\le(1+c|z|)|y|\) only on the quadratic y term. In particular \(.9996\le\mu\le1.0002,\ E z^4\ge2.997,\ E z^6\ge14.95\), by the same recurrence (for the final step use \(E z^4\xi^2\le(7.5a)^2\), \(|E z^5\xi|\le\sqrt{E z^6}\cdot7.5a\)). It follows by expanding powers that
\[
 1.996\le E f^2\le2.003,\qquad \|f^2\|_2\le8,\qquad
 K=z^4-6z^2+3:\quad |EK|\le.005,\quad\|K\|_2\le5,\quad \|K\|_4\le61 .
\]

The leading moment satisfies
\[
 E F z^2= E z(AX)_i/a+b E F z\xi-E F \xi^2
               \ge \rho(1-\rho)-.040 .                           \tag{153.4}
\]
Indeed the identity follows by pairing the drift of \(z^2\) with F. Replacing \(AX\) by \(CX\) costs at most
\(3.5a\sqrt S\sqrt{E G z^2}\le3.5a S\sqrt{1.761\cdot1.734}\).
Moreover \(E z X_i=\mu-T_{ii}/a-E h z\xi\), with \(T_{ii}/a=\rho+(B-1)N_{ii}\), \(N_{ii}\le3.21 a^2\). The remaining losses are bounded by
\(.56(.0004+.011\cdot3.21 a^2+1.06a^2\sqrt S)+\sqrt S(1.011\cdot1.06+3.6)a^2\).

## 4. Signed fourth-mode cancellation

Write \(w_0=E\Omega,\ D_0=W-w_0^2-2w_0(\Omega-w_0)=(\Omega-w_0)^2+(F-S)^2/d\ge0\); then
\[
 0\le E D_0\le 2.69 a^2 S,\qquad E[au D_0]\le4.72 a^2 S.
\]
For the second estimate note \(E FW=\mathcal Q(F)=\Lambda/a^4-2EF^2\le2S\), \(au=1+a^2 F\), and use (153.2). Hence
\[
 E(W-EW)f^2\ge-2\cdot1.03\,a S\cdot8-2.69a^2S\cdot2.003\ge-.103 .    \tag{153.5}
\]

To estimate \(E F K\) without an absolute curvature fourth moment, use
\[
 \mathscr D K=-4K+K_0,\qquad K_0=4b\xi(z^3-3z)-12\xi^2(z^2-1),
 \qquad \mathscr D F=-(1+q)F+S-W.
\]
Pairing yields, with \(K^\circ=K-EK\),
\[
 (3-Q) E F K
   =E\{[au(W-EW)+2a^2F^2] K^\circ\}+E F K_0 .                 \tag{153.6}
\]
This is the useful sign: the high residual square \(D_0\) is multiplied by the **positive** support \(au\) and \(K^\circ\ge-6.01\). Also \(\|au K^\circ\|_2\le5.82\) by \(au\le1+a\sqrt R\) and \(\|K^\circ\|_4\le61.01\). Thus the first expectation in (153.6) is at least
\[
 -2\cdot1.03\,a S\cdot5.82-6.01(4.72+2)a^2 S
                  -2.69a^2 S\cdot5.82>-.079.
\]
The last expectation obeys
\[
 |E F K_0|
 \le4b\|Fz\|_2(\|z^2\xi\|_2+3\|\xi\|_2)
      +12(\|Fz\|_2\|z\xi^2\|_2+\|F\|_2\|\xi^2\|_2)<.122 ,
\]
using \(\|Fz\|_2\le\|F\|_3\|z\|_6\le4.4\), \(\|\xi\|_2\le1.80a\). Consequently \(E F K\ge-.101\).

## 5. Final sign

Since \(E F=0\), \(E F f^2=E F K+(6-2\mu)E F z^2\). Also, putting \(p=\rho(1-\rho)\ge.2464\), we have
\[
 2 E f(bz\xi-\xi^2)/a^2\ge 2p E f^2-.04 .
\]
Indeed \(c(b-c)\ge a^2p\), \(|b-2c|\le.13 a\), and the absolute remainder is bounded by
\(2[.13 a\|f\|_2\|zy\|_2+\|zy\|_2^2+\mu\|y\|_2^2]/a^2\).
Now ordinary stability and the exact \(z^2\) drift imply
\[
 \begin{split}
 0&\ge-\mathcal Q(f)/a^2
 =E[(W-EW+2F-B-\Lambda/a^2)f^2]+2 E f(bz\xi-\xi^2)/a^2\\
 &\ge -.103+2[-.101+3.999(.2464-.040)]
   -(1.011+.000124)\,2.003+2\cdot.2464\cdot1.996-.04> .23 .
 \end{split}
\]
This contradiction proves the assertion.
