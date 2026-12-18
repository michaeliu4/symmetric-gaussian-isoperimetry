# T135. Uniform mean-curvature-direction bound on the hazard aperture through pressure .10

**Scope.** Retain T133, T134 at a hypothetical positive maximizing hazard knot. Use R139, so \(b/2\le a=1/U<x=1/R<b\). In this note assume \(0<b\le.10\). No principal-curvature cap is assumed or concluded. Put
\[
 M=EA,\ Z=EA^2,\quad q=s^2,\ s=|A|,\ X=1-Eq,\ 
 G=E(s-1)^2(s+1),\quad \zeta=E\operatorname{tr}A^3,\quad\Lambda=X-ba.
\]
Then
\[
 \boxed{\ Z\prec1.6 M,\quad M\succ.485b I,\quad
    \Lambda<1.389 b^2,\quad X<1.89 b^2,\quad
     G<2.92 b^2,\quad\zeta<2.10 b .\ }                               \tag{135.1}
\]
This is a moment and regression packet, not an exclusion of positive-pressure chambers.

## 1. Coupled moment variables

Use T134's same notation and write \(c_{\max}=\lambda_{\max}(M^{-1/2} Z M^{-1/2})\). The number 1.2 in both the \(\omega\) upper bound and \(W(1.2)\) of (134.1) can here be replaced by 1.11. Indeed \(p(\sqrt6)<.2\) since \(a\le .10\), so
\(\tfrac34\sqrt{4/(2-5\cdot .2/6)}<1.11\).
Write \(W=W(1.11),\ A_0=a/b\in[.5,1]\), and use normalized quantities
\[
        L=\Lambda/b^2,\qquad F=G/b,\qquad
        T=E\sum_i\kappa_i(\kappa_i-a)^2 .
\]
Thus
\[
 W/b < 1-A_0+\frac b\omega(1-A_0-L),\qquad
 .586<\omega<1.11 .                                                    \tag{135.2}
\]
If \(c_{\max}\le C\) with \(bC<1\), then
\[
 L\le(1-A_0)\frac{1+1.11 C}{1-b^4},\qquad
 X\le b^2(A_0+L).                                                      \tag{135.3}
\]
In fact (134.2) gives \(\Lambda\le b\nu W,\ \nu=(1+1.11 C)/[(1-b^2a^2)(1-b C)]\).
Eliminating W gives
\(L\le(1-A_0)\nu(b+\omega)/(b\nu+\omega)\). This increases with \(\omega\); at \(\omega=1.11\) the denominator after clearing factors is at least \((1-b^4)(b+1.11)\), giving the stated bound.

A starting bound \(c_{\max}<2.3\) follows already from (135.2). Indeed
\(X<b^2+1.11 b/2\le.0655\), so \(M\succeq b(1-X)I/(2+X)\succ .45 b I\) by S80/T129. By (134.2) any \(c_{\max}\ge2.3\) gives
\[
       W/b>.45(2.3-.1)^2/(1+1.11\cdot2.3)
         >.60>\tfrac12(1+.1/.586)
\]
contrary to (135.2).

## 2. Cubic and radial budgets

We have
\[
 T\le 2.25 W+G,\qquad
 G\le \Lambda+\tfrac12ba(X+G)+
        \sqrt{\Lambda b(T+aG)} .                                        \tag{135.4}
\]
Indeed \(H=\operatorname{tr}A\le\sqrt{n-1}\,s\le2s/b\) by R27, and
\(\sum\kappa_i(\kappa_i-a)^2\le s^3+.2s\).
Since \(\kappa_i\le s\), the first inequality is automatic when \(1+1.11s\le2.25\). Otherwise \(s\ge1\); it follows from
\[
 (1-2.25/(1+1.11s))(s^3+.2s)\le(s-1)^2(s+1).
\]
After clearing denominators the difference is \(1.14s^3-2.332s^2+.36s+1\), with second derivative \(>2\) on \([1,\infty)\), value \(>.0308\) and derivative in \((-.007,0)\) at 1.28.

For the second inequality write \(m=Es\). The T124.2 two-vector comparison, valid at general mass with the same ordinary stability, gives
\[
 G\le X-mba+\sqrt{\Lambda b(\zeta-m^2 a)} .
\]
Here \(1-m=[X+E(s-1)^2]/2\le(X+G)/2\). Exactly
\[
 T=\zeta-a(1-ba)+2a\Lambda,\qquad
 \zeta-m^2a=T+a(\operatorname{Var}s-\Lambda)\le T+a G .
\]
These equalities yield (135.4).

## 3. Two directional improvements

Combining (135.2) and (135.4), whenever \(L\le L_0,\ 1\le L_0\le1.8\), gives
\[
 .995 F\le .1 L_0+.0005(1+L_0)
       +.1\sqrt{L_0\left[2.25\left(.5+\frac{.1}{1.11}(.5-L_0)\right)+1.1F\right]} .
                                                                         \tag{135.5}
\]
To check the simultaneous substitutions, start before rounding with
\(F\le b L+b(X+bF)/2+b\sqrt{L[2.25 W/b+(1+b)F]}\).
First **maximize in \(\omega\)**: for \(L\le.5\) substitute .586, and for \(L\ge.5\) substitute 1.11. Then the two increasing branches meet, their derivative lower bounds being \(.5-.05/.586>0\) and \(.5-.31/1.11>0\) respectively. Finally \(b^2[.5+b(.5-L_0)/1.11]\) increases through .10 since \(1+3b(.5-L_0)/1.11>0\). This proves (135.5).

For any \(c=c_{\max}>1\) one has
\[
             F\ge \frac{1-X}{2+X}(c-1)^2(1+1/c).                       \tag{135.6}
\]
Indeed along a unit maximizing generalized eigenvector e, put \(v=E|Ae|^2=c\,EA(e,e),\ w=|Ae|^2/s^2,\ l=E s w\le EA(e,e)\). As in T124, Cauchy twice gives
\(G\ge v^2/l-v-l+l^2/v\), decreasing in l up to \(v/c\). Use S80's \(EA(e,e)\ge b(1-X)/(2+X)\).

Here are the exact rounded constants for the two improvements and the final pass. Each row assumes \(c_{\max}\le C\). Substitute (135.3), then plug the proposed F bound into (135.5); the left minus right is strictly positive and increasing thereafter. All entries check by squaring positive quantities.
\[
\begin{array}{c|c|c|c|c}
 C& L_0 &\text{lower bound on }(1-X)/(2+X)& F\text{ upper}&
 \text{gap in (135.5) at upper}\\\hline
 2.3&1.777&.479&.329&>.00054\\
 1.66&1.422&.482&.278&>.00020\\
 1.60&1.389&.482&.274&>.00096
\end{array}
\]
The first two rows of (135.6) exclude \(c_{\max}\ge1.66\) and \(c_{\max}\ge1.60\) respectively since \(.479(.66)^2(1+1/1.66)>.334\) and \(.482(.60)^2(1+1/1.6)>.281\). The last row then applies. Keeping \(A_0\) in (135.3) shows \(X/b^2<.5+1.389<1.89\), giving \(M\succ.485 b I\).

Finally \(T/b\le 2.25(1+.1/.586)(1-A_0)+F\), hence
\[
 \zeta/b\le A_0+T/b<.5+1.317+.274<2.10 .
\]
The second bound in (135.4) gives
\[
 G/b^2\le1.389+(1.89b^2+.274b)/2+\sqrt{1.389(1.317+1.1\cdot.274)}
 <2.92 .
\]
No inversion of a directionwise principal curvature or numerical eigenvalue search is used.
**Internal check.** Rank and Variations independently passed the coupled moment and direction bootstrap. This is only for the stated T133 contacts with (b\le .10).
