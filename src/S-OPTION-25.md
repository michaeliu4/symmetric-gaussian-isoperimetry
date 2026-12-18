# S-OPTION-25. The even parity pays the overlap, without another moving threshold

**Conditional interior bound.** Assume S-OPTION-24a on the upper subinterval \(.20\le b\le.22\), so
\[
 D\le.315,\quad\lambda\le.35,\quad\gamma\le.675,\quad
 k:=\kappa\le.80,\quad 1-y>.579\gamma D .
\]
Assume additionally \(y\ge.75\). Then \(\boxed{k<.46}\).
This is an adaptation of G307, using the *zero-shift* version of V276 instead of spending a square-root loss on the odd/even overlap. No further claim about the upper pressure range is made here. Use S23, G306–307 notation and the pressure-independent T224 and R251 arguments.

## 1. Two regression prices

As \(d=(1+D-ab)/a^2\le (1.315-.75(.20)^2)/(.75\cdot .20)^2<58\), use R262 with \(\sigma=.40\). Put \(g=.492,\ e_b=b^2 k,\ S=\Sigma^{1/2},\ U=S^{-1}FS^{-1}\), \(s_*=\|\Sigma\|\le1.013\). By S24a and R27, \(U\succeq gbI,\ b\|F^{-1}\|\le 3-Q\le 2.055\). Let
\[
 R=\gamma-g+(2-g)e_b,\qquad
 R\ge r=\frac{I((u-gb)(u-a)^2)}{bD}
      \ge D(g-.0484\cdot.80)^2/(1-g)>.404D,\qquad R<.242
\]
by S23 (1). We have
\[
 \|U\|\le a+.193\le \rho=.413,\quad
 \|\Sigma^{-1}\|\le K=1.10,\quad \|N\|\le.186.
\]
Indeed for \(h=(\|U\|-a)_+\), \(K_h=[1+(.22+h)h]/(1-c)\) bounds \(\|\Sigma^{-1}\|\), as in R263. Translate by \(\omega a=.22a\): the first cubic comparison
\(2\omega(g-.0484(.80))+(g+.579(.675))\omega^2>.675-g+(2-g).0484(.80)\)
has margin \(>.00078\). At \(h=.193\), \(K_h<1.10\) and
\((h+.22(y-g))(h-.22y\omega)^2-.22(1-g)K\omega^2\)
exceeds \(.000182,.000422\) at \(y=.75,1\). Use log concavity in y, divide by b to handle smaller b, and note that this numerator before subtraction grows faster than \(1+(.22+h)h\) above that h. Thus the top summand gives the assertions as in R263, with \(\|N\|\le s_*\rho^2+c\).

Write \(G=NF^{-1}-aI,\ L_0=M(I-N)^{-1},\ w=-G:\mathcal R/(bD),\ V=.193+.145k,\ \mathcal N=E|G\nu|^2/D\). The Sylvester estimate in G307 bounds \(F\Sigma^{-1}-U\) in operator norm by \(s_*K\rho c/4<.116c\). Hence
\[
 \begin{gathered}
   \|L_0\|<.42,\qquad \operatorname{Sym}L_0\succeq0,
 \qquad \|G\|\le V,\quad |G|_{\rm HS}^2\le 1.39D,\\
 w\le b^2(.508+.23D)(\gamma-\lambda),\qquad
 \mathcal N\le .0484g^2+.115R+.0484kV^2<.211^2 .
 \end{gathered}
\]
Indeed \(\|L_0-U\|\le(.116+.22/.814)c<.0048\);
\(G=F\Sigma^{-1}-aI+C_0F^{-1}\), with \(C_0F^{-1}\) costing at most \(2.055c/b\), and only one eighth as much on the lower symmetric side by the Jordan bound. Here
\(.22(.315)(2.055+.116(.22))<.145\),
\((2.055/8+.116(.22))(.80)<.23\).
The trace estimate follows from \(2.055(.675)<1.39\) and \({\rm tr}GFG^\top=b\gamma D\). The final inequality is R251 §3, retaining \(R-r\) to pay the two mixed traces together, with \(b(\rho+gb)<.115\).

## 2. Center the covariance and cancel the pressure

Use S-OPTION-18 (3), \(H=G^\top G,\ \Delta=E(A/p)-M,\ s_0=.05\sqrt D\). V271 gives \(E(q/p^2)-Q\le\Lambda-[3/(1+D)-.5]v\), \(v=E(p-1)^2\le\Lambda/2\); the coefficient in brackets exceeds \(1/.814\ge |L_0|_{\rm HS}^2\). Thus the \(L_0\) square is free; \(-v H:L_0\le0\). With \(|H|_{\rm HS}^2\le1.39 V^2D\) and \(E|A-L_0\Pi|^2\le\epsilon(k+\gamma-\lambda)\), the result is
\[
 \frac{H:\Delta}{bD}\le W\sqrt D+J\sqrt{\lambda/2},\qquad
 W=.011(k+.675)+\frac{.22(1.39)(.35)}{.40} V^2,\quad
 J=.42(.211)V+.05(.177).
\]
For the covariance use \(|\nu^\top H L_0\nu|\le.42V |G\nu|\) and center \(|L_0\nu|^2\) by subtracting \(.177/2\) before Cauchy; the second covariance carries multiplier \(2s_0\).

As in G307, from the unsheared T246 shell \(2s=.5(1-v/D)+\gamma-2X\),
\[
 s+.10\gamma\le .25-.40\gamma+\mathcal N+2w
                     -.50 b^2\lambda+H:\Delta/(bD)
\]
since \(y(\Lambda-v)+v/4\ge .50\Lambda\). The combined gamma coefficient is at most \(-.40+2(.0484)(.508+.23(.315))<-.343\); the lambda coefficient at most \(-.04(.50+2(.508))<-.060\). Use \(\gamma\ge g-.073k+R\), \(R>.404D\). As \((.343-.115)(.404)>.092\), completing the two scalar squares gives
\[
 s+.10\gamma\le P(k)=.25-.343(g-.073k)+.0484(g^2+kV^2)
                                +W^2/.368+J^2/.48.               \tag{25.1}
\]

## 3. Compare to the same unshifted shell

V276 (276.3) at \(\omega=0\) has \(h=1-b^2/4,\ \ell=1,\ \tau=1+b^2/4,\ d_*=\tau+b^2/8\). The bounds just proved give
\(\delta<.029,\ \Psi>.1109,\ M_*\le\gamma+.508 b^2k\).
The negative square term divided by \(b^2k\) costs at most
\(.40[2(1.0121)(1.029)+.11]^2/32<.061\). Its preceding positive compensator together with the \(M_*\) loss costs at most another \(.004 b^2k\), since \(h\tau/d_*\le1\) and \(.508/2-.25=.004\). Therefore
\[
  5s+.50\gamma\ge [(1-.0484/4)^2-.065(.0484)]k+.110
                     >.972k+.110.
\]
In (25.1) the upper polynomial is convex for \(k\ge0\). At \(k=.46,.80\) the values of P are below \(.11063,.12417\) respectively, strictly less than the affine lower bounds \(.111424,.17752\). Thus \(k<.46\), as claimed.
