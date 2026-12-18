# G123. Elimination of the upper pressure sector by a directional mass bound

Under G122, necessarily
\[
                         b\sqrt d<.438 .                            \tag{123.1}
\]
The stronger restriction uses the **original** T127 scalar and the global supersolution from V87 §1; no reoptimization or alteration of either is necessary. We do not settle the remaining lower pressure band or the regularity/orientation hypotheses.

### Angular reserve for \(\alpha\le b\)

For \(0<b\le .06454,\ 0\le\alpha\le b,\ s\ge0\), the T127 score satisfies
\[
                       \Xi_{\rm T127}(s,\alpha,b)\ge .27 b^2 .      \tag{123.2}
\]
Use \(p=1+s^2,\ F=\sqrt{2/p},\ v=s^2/p,\ Z=.065\). Before V87 replaces the quartic coefficients by bounds on its central interval, its supersolution applies on the whole half-line:
\[
 Y\le F+\sum_{i=0}^2 f_i\alpha^{2-i} b^i+
             \sum_{i=0}^4 J_i\alpha^{4-i}b^i+3.1 b^6
\]
since \(\alpha\le b\). The first coefficients are \(f_0=Fv^2(-3/4+5v/6), f_1=s^3(1-F)/p^2,\ f_2=(F/2-3/2)/p\). The sum of the positive parts of \(J_i\) is \(<3\) globally:
* \(J_0=Fv^3[-5/2+(329/32)v-(105/8)v^2+(385/72)v^3]\) is \(<1.32\), by the cubic Bernstein coefficients of the bracket (each \(<.928\)).
* \(J_1=v^{5/2}(1-v)^{1/2}[F(-3+35v/4-35v^2/6)+12/5-6v+32v^2/9]\) is \(<.74\), since the prefactor is at most .26, the first quadratic at most .282 and the second at most 2.4.
* \(J_2=v^2(1-v)[F(-15/8+35v/12)+3-4v]<.67\), by \(v^2(1-v)\le4/27\). Finally \(J_3=(s/p)^3(2-5F/6)\le1/4,\ J_4=(F/8-1/2)/p^2\le0\).

Consequently, with original \(h,k,H_*,P\) of T127, set
\[
 D=(1-s^2)H_*-4(F-1),\qquad
 B_C=s^2(C s h^2+P),\qquad
 g=(6-2F)/p-4s^3[1-F]_+/p^2 .
\]
For \(C\ge 1.015/(1-b\min(\alpha s,4))\),
\[
 \Xi_{\rm T127}-.27 b^2\ \ge\
 D+b^2\big(g-4[f_0]_+-B_C-.015\big) .                            \tag{123.3}
\]
Indeed \(.307-.27-4(3Z^2+3.1Z^4)>-.015\).

For \(s\le1\), \(D\ge0\) by the T127 sign at \(\alpha=0,\ b\downarrow0\). Also \(g\ge2\), since \(F\le3-p\) on \([1,2]\) by convexity in p. Here \(f_0\le0,\ B_{1.026}\le B_{1.026}(1)<1.687\), by monotonicity of \(P,s h^2\). This proves (123.2) there.

On \(1\le s\le2\), put \(t=s-1\). We have \(f_0\le0\) and
\[
 g\ge4/p-2s^3 t/p^2\ge2-2.65 t,
\]
since \(F\ge1-t/2\), \((4/p)'\ge-2\), and \(2s^3/p^2\le3\sqrt3/8<.65\). Put \(F_u=1-t/2+t^2/8+t^3/16\), an upper bound as in V87, and \(D_l=(1-s^2)H_*-4(F_u-1)\). Direct polynomial signs, tabulated below, give \(D_l\ge.325 t^2,\ B'_{1.026}\le6.1\) through \(s=1.65\), and \(D_l\ge.325 t^2,\ B'_{1.026}\le7.3\) on the rest. Thus (123.3) is nonnegative up to 1.65 by
\[
 .325 t^2+b^2(.298-8.75t)\ge0
\]
(the discriminant is nonpositive since \(8.75^2 Z^2<4\cdot.325\cdot.298\)). Thereafter \(t\ge.65\) gives \(.325 t^2-9.95 Z^2 t>0\).

On \(2\le s\le5\), \(F<1.415/s\), \(g\ge-4/s\ge-2\), \(4[f_0]_+\le1/3\), and we have \(D>.28,\ B_{1.04}<56\) by the bounds below. Since \(Z^2(56+2+1/3+.015)<.28\), this suffices. On \(s\ge5\), \(h=.508,\ k>.046\) are constant. Thus \(D\ge(s^2-1)(.046s-.052)>.034s^3,\ B_{1.372}<.55s^3\), more than sufficient with the same bounds for g and \(4[f_0]_+\). The chosen \(C=1.026,1.04,1.372\) are valid on their respective ranges by \(b\alpha\le Z^2,\ b\le Z\).

Here are the short polynomial details, using V87 §3's elementary Bernstein formula in each indicated degree. For \(s\ge1\), start at \(h=1.215,\ k=.2692\) at 1 and on each interval starting at l use \(h=h(l)+h'(s-l),\ k=k(l)-(h')^2(I(s)-I(l)),\ I(s)=s+.0445s^2\), with the T127 slopes.
\[
\begin{array}{c|r|r}
 \text{interval}&\min\mathrm{coeff}(D_l-.325t^2),\ \deg 5\ {\rm lower}
             &\max\mathrm{coeff}(B'_{1.026}),\ \deg 4\ {\rm upper}\\
 [1,1.03]&0&3.78\\
 [1.03,1.65]&.0010&6.08\\
 [1.65,2]&.0430&7.29
\end{array}
\]
Here \(D_l\) uses the same \(F_u\) in all three pieces; the first two coefficients of the first row are zero.
\[
\begin{array}{c|r|r}
 \text{interval}&\min\mathrm{coeff}(s[(1-s^2)H_*+4-.28]-5.66),\ \deg 6\ {\rm lower}
             &\max\mathrm{coeff}(B_{1.04}),\ \deg 5\ {\rm upper}\\
 [2,2.5]&.016&12.28\\
 [2.5,3]&1.72&18.13\\
 [3,4]&4.39&33.59\\
 [4,5]&14.59&55.67
\end{array}
\]
These are univariate coefficient bounds, not curvature or rank enumeration.

### How much angular mass has \(\alpha_i\le b\)?

By the pressure cap \(b\le2/\sqrt{d+2}\), it remains to exclude \(1.659\le x=b\sqrt d\le2\). Let \(y=(U-b)/\sqrt d,\ Q=E\sum_{\alpha_i\le b}\alpha_i^2\), where \(\alpha_i=\kappa_i/s\). From T126, \(Es>.94\), whence \(Ef>.784\). G122 gives
\[
 y\ge\frac{.614656x}{.22254+.307x^2}-b^2/x>.844,
\]
using the first fraction at 2 (it decreases on this interval) and \(b^2/x\le .06454^2/1.659\).
Let \(a=1/\sqrt d\). By \(Es\le1\), Cauchy, and the pointwise trace identity,
\[
 y-\frac1x\ \le\ E\sum_{\alpha_i\le b}\alpha_i s(a-\alpha_i/x)
 \ \le\ \sqrt{Q}\left(E s^2\sum_{i=1}^d(a-\alpha_i/x)^2\right)^{1/2}.
\]
In the first inequality we only dropped nonpositive summands, since \(a x=b\). For the square, use \(s\ge H/\sqrt d\) pointwise and \(Es^2\le1\):
\[
 E s^2\sum_i(a-\alpha_i/x)^2
 \le1+x^{-2}-2E(sH/\sqrt d)/x
 \le1+x^{-2}-2y^2/x<.538 .
\]
The last upper estimate follows by taking \(y=.844,\ x=2\), since the bound then increases with x on this interval. This argument is nonsingular even with zero curvatures.

Keep (123.2) in (122.2) on this set of principal directions and retain the original nonnegative T127 remainder elsewhere. We obtain
\[
 .22254>.614656x-.307x^2+.27 x^2 Q
 \ \ge\ .614656x-.307x^2+\frac{.27}{.538}(.844x-1)^2 .
\]
This is impossible: after multiplying by .538 and subtracting \(.538\cdot.22254\), the quadratic has positive leading coefficient and negative discriminant (minimum \(>.0063\)). Thus (123.1) holds.

**Internal check.** The coordinator checked the global ODE error envelope, the angular-mass Cauchy step and the final quadratic. All seven univariate coefficient rows were independently recomputed exactly. The critical quadratic minimum after multiplication by .538 exceeds .00630, and the normalized support lower bound exceeds .84497 before rounding.
