# G214. One signed radial barrier and a support-independent lower arm at 16/17

**Scope.** Assume the actual V174 normalization on the T133 k16 tie. The radial barrier applies to the real equal-angle function on \(.30\le x\le.38,\ s\ge0,\ .25083\le b\le.25342\). The lower-arm conclusion uses additionally \(.94\le s\le1,\ .5\le y\le1,\ B=b^2 y\), the k16 offset
\[
 u=1/\sqrt{15},\qquad D_f=D_u-.035(.30-u)
\]
with V174's actual \(D_u\), and precisely
\[
 h_L=1.28-.155s-.235s^2,\quad f_L=.27+.22s,\quad
 P_L=s(.128-.024s+.1039s^2+D_f),\qquad f_*=.27+.22\sqrt{1-B}.
\]
Write \(\delta=s^2-1+bsx,\ S^2+buS=1,\ S>0,\ \mathcal D=(1+s)(s-S)^2\). Then
\[
\begin{split}
 4(1-Y_x)-\delta[h_L^2/(1-bs x)+sP_L]
 +(s^2-1)(f_L^2-f_*^2)+2Bf_*(f_L-f_*)-.003\mathcal D&\ge R,\\
 R=.000035+.22(x-.30)^2+(1-s)[.007+.55(x-.30)]+.10(1-s)^2 .      \tag{214.1}
\end{split}
\]
This unblended estimate has no claim on the remaining signed price; see G215.

## 1. The radial operator

By V174, taking \(\bar C=.5702068025,\ \bar\gamma=.252127725\) gives
\(\bar C\pm\bar\gamma/2\ge C\pm\gamma/2\) on both sides. Use the barred constants in the normalized integral and write \(F=4(1-\bar Y_x)\). Thus \(4(1-Y_x)\ge F\). R176 §2, as used in G186, gives
\[
 -x^2(s^2 F'/p)' +[p/s+xb(s^2-1)/p]F'+(1+bR_*)F=4[1+(b-\bar\gamma)R_*],
 \quad p=1+s^2,\quad R_*=b/p+2xs/p^2 .
\]
The equation is valid also without a nodal normalization constraint on the barred constants.

The G214-data array divided by \(10^{13}\) gives one C¹ subsolution P on the half-line. Use standard Bernstein coordinates in order \(X=(x-.30)/.08,\ W=(b-.25083)/.00259\), branch 0 and 1, and radial \(t=s\) to 1 or \(t=(s-1)/(s+1)\) above 1. The degrees are \(4,2,20\). At 0 use
\[
 F(0)\ge4[1-2.506628275\bar C(1+b^2/2+b^4/8+.021 b^6)
   +\bar\gamma (b+b^3/3+b^5/15)]
\]
by integrating the signed normal weight (the positive exponential remainder is bounded by \(b^6/[48(1-b^2/8)]<.021 b^6\)). Also \(F(\infty)=4\). The indicated endpoint differences from P exceed \(3.99\cdot10^{-6}\) and \(3.99\cdot10^{-6}\), respectively. P has zero derivative at zero, both pieces agree at 1, and their t-derivatives match after multiplying the left derivative by two. After clearing \(p^2\) on the left or \((1+t)((1+t)^2+(1-t)^2)^2\) on the right, the operator applied to \(F-P\) has all Bernstein coefficients above \(4.22\cdot10^{-6}\) on the left and \(1.67\cdot10^{-5}\) on the right. Use one full X,W interval and eighths in t; degrees \(6,4,24\) and \(6,4,27\). The positive reaction coefficient therefore gives \(F\ge P\) by the minimum principle. A negative minimum at the C¹ join would also violate the one-sided second derivative inequality there.

## 2. Eliminate the unknown true offset

Using (174.2) at \(y=.5,1\) and \(\partial_B D_u>.21\), valid since \(S\in[.967,.969]\) in the V174 derivative formula, we have
\[
 -.055641-.045(.258199)-.0105+.21 b^2(y-.5)
 \ \le D_f\le\
 -.048384-.045(.258198)-.0105-.21b^2(1-y).
\]
In particular \(-.07777<D_f<-.0705\). Replace \(f_*\) in its two terms by \(e=.49-.11B-.0275B^2-.01375B^3\), and subtract \(10^{-7}\). Indeed \(B<.06423\), the binomial remainder on the height is at most \(.22(5/128)B^4/(1-B)<1.6\cdot10^{-7}\), and the absolute coefficient derivative of these terms with respect to the height is less than .20. Replace \(.003\mathcal D\) by \(.006[(1-s)^2+.033^2]\), which is larger since \(1-S\le.033\). Use both affine endpoints for \(D_f\), without a δ-sign decision, and replace \(4(1-Y_x)\) by P.

Multiply the difference in (214.1) by \(1-bs x>0\). In Bernstein coordinates \(X,W,2y-1,(s-.94)/.06\) on the **whole** box the degrees are \(5,15,7,21\); at the two offset endpoints the coefficient minima exceed \(4.53\cdot10^{-5},9.27\cdot10^{-6}\), respectively. This proves (214.1). For reproducibility use G214-replay with G214-data as its one argument; see G214-output. Each univariate Bernstein transform of a polynomial \(\sum c_jv^j\) on \([0,1]\) in degree n has coefficient i equal to \(\sum_{j\le i} c_j\binom ij/\binom nj\). The companion takes these linear maps one coordinate at a time, after exact affine substitution. G214-design was only a floating-point proposal for the integer barrier and is not a proof dependency.
**Endpoint rounding correction.** At .25342 the inequality \(1/[48(1-b^2/8)]<.021\) in §1 is not true; the right side must be .02101. Read the displayed lower bound for F(0) with .02101 as well. In the G214-replay endpoint computation (which prints at .021) subtract at most \(4(2.506628275)\bar C(.00001)(.25342)^6<1.54\cdot10^{-8}\) from that numerical minimum; its corrected bound is \(>3.98\cdot10^{-6}\), enough. Equivalently rerun with the one literal .021 changed to .02101. Neither the operator polynomial nor any subsequent bound uses the rounded endpoint after this positivity check.