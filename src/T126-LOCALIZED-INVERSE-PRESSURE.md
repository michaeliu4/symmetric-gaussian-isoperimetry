# T126. Localizing the inverse pressure and suppressing the high curvature tail

Assume precisely T124–125: a finite dimension-free half winner in the compact convex essential factor, \(0<b\le b_*=.06454\), \(H=u-b\), \(P\le1/\sqrt\pi\), with the width bound there. In the same probability convention set \(q=s^2=|A|^2,\ \zeta=E\operatorname{tr}A^3,\ G=E(s-1)^2(s+1),\ X=1-Eq\). Then for every smooth even scalar \(h\),
\[
 E(1-q)h^2\le E|\nabla h|^2+
 1.015 b E\sum_i\frac{h^2\kappa_i^3+\kappa_i|\nabla_i h|^2}
                        {1-b\min(\kappa_i,4)}.                       \tag{126.1}
\]
Here i is a principal frame; no pointwise curvature restriction occurs. The coefficient in the pressure term is smaller than T125's for all \(\kappa_i\le2.8\) at \(b=b_*\), though not uniformly smaller for all b or on the high curvature tail. At \(h=1\) a resulting uniform estimate is
\[
                 X<1.155 b\zeta,\qquad G<2.230 b\zeta .             \tag{126.2}
\]

### Preliminary budget (coordinator's B052 argument)

Write \(x=X/(b\zeta)\), \(p=x+\sqrt x\); by T124.2 and T125.2,
\[
 0<x<1.241,\qquad G\le b p\zeta.
\]
Indeed \(X\ge b/U>0\), and \(Es^3-Es\le\sqrt{Xb\zeta}\) is the estimate before discarding \(\zeta\). As \(\operatorname{tr} A^3\le s^3\), Cauchy gives
\[
 E\sum_i\frac{\kappa_i^3}{1+\kappa_i}
 \ge E\frac{\operatorname{tr}A^3}{1+s}
 \ge \frac12(\zeta-\sqrt{\zeta G}).
\]
By (124.4), \(3.093 b>\zeta [1.329 b x+(1-\sqrt{b p})/2]\). Here are elementary constants so the input is explicit: for \(x\le .9\), \(p<1.85\) and the bracket is \(>.327\); for \(.9<x<1.241\) it is at least \(1/2-p/(16\cdot1.329 x)>.403\) by completing the square in \(\sqrt b\), and \(p<2.356\). Thus
\[
                     G<18.23 b^2,\qquad X<9.60 b^2 .              \tag{126.3}
\]

### Localized pressure via weighted regression

Use \(M=EA,\ Z=EA^2,\ Z_h=E(qh\nu\nu^\top)\) as in T125 and set \(B=M-b Z,\ R=Z_h B^{-1},\ J=\operatorname{tr}R B R^\top\). The regression inequality before the final trace Schur step gives
\[
 E(1-q) h^2\le E|\nabla h|^2+b J.
\]
The exact variational identity \(J=2\langle R,Z_h\rangle-\operatorname{tr}RBR^\top\) and \(Z_h=E(hA^2+\nu\otimes A\nabla h)\) give
\[
 J=E\sum_i\kappa_i\{2(R e_i)\cdot(h\kappa_i e_i+\nu\nabla_i h)
                 -(1-b\kappa_i)|R e_i|^2\}.
\]
In the negative quadratic term replace \(\kappa_i\) **inside** the parentheses by \(\min(\kappa_i,4)\), then complete squares. Even if \(1-b\kappa_i<0\) originally, the replacement has positive coefficient and the error is bounded above by \(b\|R\|_F^2 E[s(s-4)_+]\). No prior curvature maximum is needed.

For \(s\ge4\), \(s(s-4)\le .075(s-1)^2(s+1)\): the difference (right minus left) decreases from 4 to 5, equals 2.2 at 5 and has second derivative at least .10 thereafter; at 7 the value is .6 and derivative is −.1, giving lower bound .55 on the latter interval. By (124.5) and the arbitrary-direction lower bound on \(\alpha\) in T124a,
\[
 B\succeq(1-3b)M\succeq
       \frac{b(1-3b)^2}{2+X-6b}I .
\]
Thus the error is at most
\[
 .075 G\frac{2+X-6b}{(1-3b)^2}J
 \le .075\,(18.23 b_*^2)
 \left(\frac{2}{1-3b_*}+
       \frac{9.60 b_*^2}{(1-3b_*)^2}\right) J<.01448 J.
\]
Absorb it and use \((1-.01448)^{-1}<1.015\) to prove (126.1).

### Uniform trace corollary

Put \(a=19/16\). For every \(s\ge0\),
\[
 s^3(\min(s,4)-a)_+\le4(s-1)^2(s+1).
\]
Indeed for \(a\le s\le4\) the difference equals \((4-s)(s^3-a s^2-3s/4+1)\), nonnegative directly up to \(4/3\) and by the positive derivative of the second factor thereafter. For \(s\ge4\) divide by \(s^3\) and use that \((1-1/s)^2(1+1/s)\) increases. Applying (126.1) to \(h=1\) and subtracting the value of the inverse factor at \(a\) gives
\[
 x\le\frac{1.015}{1-ab}\left[1+\frac{4 b}{1-4b}\frac G\zeta\right]
 \le\frac{1.015}{1-a b_*}\left[1+\frac{4b_*^2}{1-4b_*}(x+\sqrt x)\right].
\]
The right side is increasing; evaluating it first at \(1.241\) gives \(<1.158\), then at \(1.158\) gives \(<1.155\). Thus \(p<2.230\), proving (126.2).

The weighted estimate and its trace version leave unresolved the conversion of a cubic moment price into a simultaneous signed tube inequality. Neither pressure closure nor a pointwise curvature bound is inferred.
