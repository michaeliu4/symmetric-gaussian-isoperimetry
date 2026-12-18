<!-- Higher-pressure/structural continuation, separate from V105. Verify the scope and standalone audit before using in a profile conclusion. -->

# G145. Exterior pressure budget without paired-knot or maximality hypotheses

Let a prescribed-profile or dimension-free minimizer on the larger side of half have an ordinarily stable smooth compact convex centrally symmetric essential core of surface dimension d and pressure \(H-u=-b,\ 0<b\le .005\). Assume the supergradient, T129 §4, S80 and R27 hypotheses on that core. Write E for surface probability, \(s=|A|,\ q=s^2,\ Q=Eq,\ X=1-Q,\ a=1/Eu,\ \Lambda=X-ba,\ x=\operatorname{tr}(A/s)^3,\ H_0=E(s+1)(s-1)^2,\ K=|\nabla A|^2-|\nabla s|^2\). Also write \(M=EA,\ Z=EA^2,\ G=\operatorname{tr}A^4-s^4x^2,\ \zeta=Es^3x\) (so \(EG\le.62 EK\), V93). Then
\[
\begin{gathered}
 b/2\le a<3.04b,\quad X<3.47b^2,\quad \Lambda<2.97b^2,\quad
 H_0<5.9b^2,\quad \zeta<3.27b,\quad EK<2.78b^2,\\
 E q x^2<14 b^2,\quad \|Z\|_{\rm op}<.009,\quad
 Z\prec .104 M,\quad M-bZ\succ .498 b I.
\end{gathered}
\]
No assumption that this is a maximizing T133 hazard knot is used. This does not on its own give the rank bound in T142 or a perimeter comparison.

### 1. The replacement exterior angle

Let \(D(\xi,b)\) be the exterior normal ratio of T131–134. For actual mass v and perimeter P, \(D(a,b)\le (1-v)/P\le\sqrt\pi/2\), by T134's exterior Jensen inequality and the T129 §4 chord. Use \(e^t\ge1+t\) relative to \(e^{-z^2}\) in the exterior integrand; the gain exponent is
\[
 -bz+\tfrac12 b\xi z^2+(1-b\xi)\xi z^3\int_0^1 y^2/(1+\xi z y)\,dy .
\]
Jensen over the product weights \(z^3e^{-z^2},y^2\) gives
\[
 6(D(\xi,b)-\sqrt\pi/2)\ \ge\
 -3b+3\sqrt\pi\,b\xi/4+(1-b\xi)\xi/(1+.998\xi)
\]
since the mean of \(zy\) is \(9\sqrt\pi/16<.998\). At \(\xi=3.04 b\) the right side exceeds \(.014 b\) (after dividing by b differentiate, taking the endpoint .005). Thus there is a unique \(\xi\in[a,3.04b)\) satisfying \(D(\xi,b)=(1-v)/P\); existence uses \(a\le1/b\) and T131 strict increase on this range. R27 gives \(a\ge b/2\). If \(\xi=a\) use non-strict bounds in (134.1); no division by \(\xi-a\) is needed.

### 2. Two directional estimates

T129 §4 gives \(H_0<17.67b^2,\ X<9.31b^2,\ \zeta\le7.5b\), hence \(Q>.9997,\ m=Es>.9996\). T124.2 gives \(EK\le b(\zeta-m^2a)\). By V95,
\[
 \begin{split}
 Y_x=Eqx^2/b^2&\le [(4/3)K_*+b H_*]/(2-1.25b)
          +[\zeta/b+b\sqrt{H_*Y_x/2}]^2/Q,\\
 N_*&\le (3.574 K_*+4b H_*)/(2-1.25b),\\
 z=\|Z\|_{\rm op}&\le b(\sqrt{.62K_*}+\sqrt{Y_x z}),
 \end{split}
\]
where \(*\) denotes division by \(b^2\), and N is the corrected angular variance of V95. The factor 1/2 keeps \(s<1\) in \(Eq x(1-s)\). S80 gives \(M\succeq bQ/(3-Q)I\succ .499 bI\). In V95 §2 take \(\epsilon=.05,\ \mu=.499\). The first two columns after \(\zeta/b\) in the next display are inputs; the subsequent columns follow by substitution:
\[
\begin{array}{c|cc|cccc}
 \zeta/b&H_*&K_*&Y_x&N_*&z& Z\preceq c M:\ c\\\hline
 7.5&17.67&7.5&65&13.7&.016&.15\\
 3.27&5.9&2.78&14&5.1&.009&.104
\end{array}
\]
At the proposed \(Y_x,z\) the right sides are below \((63.15,.01589),(12.79,.00834)\) and their ratios to the respective unknown decrease. The c comparison is the maximum of
\[
 \frac{1.05(\sqrt z+\mu b)}{Q-z-21H_0},\qquad
 \frac{N_* b/\mu+1.05\mu b/(Q-z)}{1-21H_0/(Q-z)},
\]
bounded by .142 and .10352 on the respective rows.

### 3. Bootstrap to row two

In T134 the upper \(\omega\) bound improves to 1.11 since \(a\le.0152\); Jensen likewise uses \(W(1.11)\). With \(A_0=a/b,\ L=\Lambda/b^2\), (135.2–3) hold with 1 replaced by 3.04 on the right, since only \(\xi\le b\) used the knot bracket. Thus
\[
 W(1.11)/b\le 3.04-A_0+\tfrac b\omega(3.04-A_0-L),\qquad
 L\le (3.04-A_0)(1+1.11\cdot.15)/(1-b^4).
\]
This gives \(L<2.97,\ X<3.47 b^2\). To avoid ambiguity put \(T=b^{-1} E\operatorname{tr}[A(A-aI)^2]=\zeta/b-A_0(1-ba)+2A_0\Lambda\). From V96.1 and
\[
 E q(x-a)^2/b^2\le[(4/3)K_*+bH_*]/(2-1.25b)+(T+.120)^2/Q
\]
we obtain
\[
 T+A_0\le3.04+b[1.46K_*+1.01 H_*+1.111(T+.120)^2+2.54/.586].
\]
Indeed \(E q(x-a)\le bT+\sqrt{H_0 E qx^2/2}\le b(T+.120)\) using row one; the lower bound \(Eqx\ge a m^3\) from V96 gives \(E q(x-a)\ge-.004 b\). The two coefficient checks use
\(1.11[.62(1+1.11\cdot.0152)^2+(4/3)/1.99375]<1.46,\ 1+1.11\cdot.005/1.99375<1.01\).

Initially \(T\le7.5\) by its exact formula. Thus \(T+A_0<3.54\), so \(T<3.04\); substituting this again gives \(\zeta/b\le T+A_0<3.27\). Hence \(K_*<2.78\) by T124.2, and
\[
 H_*\le L+\tfrac12ba(X+H_0)/b^2+
      \sqrt{L(\zeta/b-m^2 A_0)}
 <2.97+\tfrac12\cdot.005\cdot.0152(3.47+17.67)+\sqrt{2.97\cdot2.78}<5.9.
\]
Use row two now. The lower bound on \(M-bZ\) follows immediately. This argument does not infer \(a<b\) or \(\xi<b\) at an arbitrary pressure.
