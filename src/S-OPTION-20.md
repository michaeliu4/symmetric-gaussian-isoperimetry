# S-OPTION-20. Shape control by the same untranslated excess r

Under S-OPTION-18, use the notation and prices of S-OPTION-19. A second pair, useful for small r, holds on the **whole** same core:
\[
 \begin{split}
 \kappa &<.590+.275r+.321D+.760\sqrt{d_0}-(1.63+1.30\sqrt{d_0})\Delta,\\
 U_*+.75\zeta_N&<1.752+.973r+.422D+1.518\sqrt{d_0}
                         +1.10\lambda-(.18+2.60\sqrt{d_0})\Delta ,
 \end{split}                                                       \tag{1}
\]
where \(d_0=D/(1+D),\ \Delta=.29-\lambda,\ r=I((u-gb)(u-a)^2)/(bD)\) and \(g=.495\). The first price remains valid subtracting \(.309(\gamma-.447-r)\) as well. There is no extra pressure assumption or curvature test. The uniform prices of S-OPTION-19 can still be used where stronger.

**Use the top spectral atom only for the angular derivative.** Put
\[
 h=\min(.119,.015+1.56r).
\]
Then \(\|U\|-a\le h\). Indeed .119 is S-OPTION-19. If a top excess \(x>0\) occurs, its contribution alone to r gives \(x^2(x+.305b)\le1.098 b D r\), since \(y\ge .80,\ K\le1.098\). Use \(D\le r/.424\) by the same note. At \(b=.18,\ x=.015+1.56r\),
\[
 x^2(x+.305b)-1.098 br^2/.424
 \ge .0000157+r(.00362-.22302r+3.7964r^2)>0
\]
by negative discriminant. Smaller b only improves the sign after division by b.

In the S-OPTION-17 §3 tangents keep the parameters of S-OPTION-19 except for
\[
 L_*=.183+h,\qquad F_*=1.229(h+.0929)+.0041 .
\]
These are valid by \(h\) in place of the top spectral excess \(P_0\); keep the negative endpoint \(-.0909\), since h need not bound both sides. The additive term in the derivative price is at most \(.302(.166)(.986)(.18)\sqrt{.20}<.00398\). Denote
\[
 h_1=4L_*^2+2L_*F_*/.29,\qquad h_2=1.961-.197/.70 .
\]
Then
\[
 \frac{h_1}{h_1+h_2}<.354,\quad
 \frac{(.598)^2 h_2}{h_1+h_2}<.297,\quad
 \frac{F_*^2+2L_* F_*(.29)+.197(.35)/2+.237h_1}{h_1+h_2}
 \le .075+.65(h-.015).
\]
For the first two use the endpoints .119 and .015 respectively. For the third, clear the denominator and put \(h=.015+.104x,\ 0\le x\le1\); the four degree-three Bernstein coefficients of the margin exceed .00145, .00413, .00137 and .00227, respectively. Equivalently its power coefficients exceed .001457, .008040, \(-.016344\), .009121 in increasing order, giving the same positivity. Thus
\[
 Z\le .075+1.014r+.354(n-.237)+.297D,\qquad n\ge .237+.99r .
\]

**Reprice.** Use the S-OPTION-19 calculation with the new Z. For \(\kappa\), retain the tangent in \(\gamma\) before bounding \(\gamma-p_0\) from below by a multiple of D. Namely
\[
 p_0=.495-1.505(.0324)(.986)=.446920668,\qquad
 (1-\mu/\sqrt{8p_0})(\gamma-p_0)\ge .309(\gamma-p_0)\ge .309r
\]
by the upper r bound, with \(\mu=1.3055\). Put \(a_0=.99(.903),\ A_0=a_0^2/(a_0-.1512)\). The constant, r coefficient and D coefficient in (1) may therefore be bounded by
\[
 \begin{split}
 &.720338+.075A_0-.237a_0<.590,\\
 &1.014 A_0-.99(a_0-.354A_0)-.309<.275,\\
 &.297 A_0+.079113-.18(.541+.18(.29))/1.20+.0162(.29)(2(.722)+.725)<.321 .
 \end{split}
\]
The extra \(\gamma\) improvement follows by retaining \(\gamma-p_0\) instead of r. For the second price put \(a_1=1.04544,\ A_1=a_1^2/(a_1-.3024)\). The same three coefficients are now bounded by
\[
 1.84998-.067 A_1<1.752,\quad
 1.014 A_1-.99(a_1-.354A_1)<.973,\quad
 .26774-A_1(.354(.420)+.232)+a_1(.420)+.297 A_1-.36(.541)/1.20<.422 .
\]
The last expression backs out the former normal slope before inserting the new one. All \(\lambda,\sqrt{d_0}\) terms remain exactly as in S-OPTION-19. This proves (1).