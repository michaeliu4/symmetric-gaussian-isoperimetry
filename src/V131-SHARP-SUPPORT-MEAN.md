# V131. The radial Jacobi residue controls the mean of a support blend

**Scope.** V130, \(.15\le b\le.20\), retaining the T133 positive maximizing contact and all cited regularity and stability assumptions. The first conclusion is independent of any trial; the second bounds a **proposed trial**, without proving its derivative or scalar tests.

## 1. Strong alignment without a support tail estimate

Keep \(R=T-k,\ m=Es,\ p=au,\ Ep=1,\ L=\Lambda/b^2\). Then
\[
 R<.073+.190 L<.158,\qquad
 E(s-mp)^2\le b^2 R/1.92,\qquad
 w=sz-.97=p-1+.03-B,\quad
 E(s-.975(1+w))^2<.019^2+b^2(.044+.10L).
 \tag{131.1}
\]
In particular a fluctuation of the support need not be decoupled from a fluctuation of s. Use exactly V130 §1, but choose the two Young parameters \(.166,.45\), rather than \(.42,.40\), in order to control R. Substituting (161.1) gives the coefficients \(.62/.664+.477/9<.987\) on k and \(-1/.664+2.575/9<0\) on D. Discarding them after \(T=k+R\) gives
\[
 (1-1.16/9)R\le.166\cdot.37+
 [.09+.04(1-.166)]L+(.258/9)H_* .
\]
Use \(H_*\le L+(L/4+R)/\sqrt{.96}\), giving \(R<.07296+.18928L\), and \(L<.447\) by V130. The Jacobi inequality follows directly from \(2E(s-mp)^2\le J(s,s)\le b^2R/(1-B)\); similarly \(2E(p-1)^2\le\Lambda\).

Since \(m^2=1-B-b^2(L+v)\) with \(v<.525\), \(.963<m<.995,\ .01125\le B\le.04\). Therefore
\[
 |m-.975(1.03-B)|<.019.
\]
Indeed the upper bound is \(-.00425+.475B\); the lower one is
\(-.00425+(.975-1/1.963)B-.04(.447+.525)/1.963\).
For the variance, use
\[
 b^{-2}\operatorname{Var}(s-.975 p)\le
 \left(\sqrt{R/1.92}+.020\sqrt{L/2}\right)^2
 \le (.073+.190L)/1.92+.020\sqrt{.158\cdot.447/.96}+.0002\cdot.447.
\]
This proves the third bound.

## 2. A quadratic majorant costing at most .5137

Suppose
\[
 \begin{aligned}
 f_L&=.27+.22s+.075(1-s/.7)_++ .35(s-1.015)_++ .08(s-1.18)_+,\\
 f_H&=.345+.735s,\qquad
 \beta=\operatorname{clip}((z-.20)/(Z_0-.20),[0,1]),\\
 r&=\beta^2[1+(.18+.40\beta+.30\beta^4)(1-\beta)],\qquad f=r f_L+(1-r)f_H,
 \end{aligned}
\]
where \(.20<Z_0\le.96\) may vary arbitrarily by point. Then
\[
                    E f<.5137 .                                      \tag{131.2}
\]
It suffices to bound the choice \(Z_0=.96\) since \(r\) is increasing on the unit interval (its derivative divided by \(\beta\) is \(2.36+.66\beta-1.60\beta^2+1.80\beta^4-2.10\beta^5\)) and \(f_H\ge f_L\). Use
\[
 f\le P=.512+.31(s^2-1)-.30 w+.43w^2+3.15[s-.975(1+w)]^2 .
\]
Here are elementary checks. For \(z\in[.20,.96]\), \(w=s(.20+.76\beta)-.97\). Take each of the four affine pieces l of \(f_L\), and expand \(P-rl-(1-r)f_H=As^2+Cs+F\) with \(A>0\). As polynomials in \(\beta\), \(4AF-C^2\) have ordinary degree at most 14 with positive Bernstein coefficients on each eighth of \([0,1]\); their minimum exceeds .00057. Use ordinary degree and the rule in V130 §1; the companion V131.py stops bisecting earlier on already positive subintervals. Below .20 the derivative of P in w at \(w=.20s-.97\) is negative for all \(s\ge0\); use convexity and the endpoint. Above .96, \(P-l>0\) for all \(s,w\), since four times its leading coefficient in w times its minimized value over w is a quadratic in s with positive leading coefficient and minimum above .0017 in all four cases.

By \(Ew=.03-B,\ Ew^2\le(.03-B)^2+\Lambda/2\), (131.1) and \(Q-1=-B-\Lambda\), this yields
\[
 Ef<.503-.010B+.43(.03-B)^2+3.15(.019)^2+b^2[.1386+.220L]
 \le .503-.010(.01125)+.43(.01875)^2+3.15(.019)^2+.04[.1386+.220\cdot.447]<.5137.
\]
All bounds remain true for any pointwise smaller trial.