# V130. Damping after Jacobi trace matching, pressure through .20

Retain R159 and R161 hypotheses and notation (a positive T133 maximizing contact on a smooth compact convex essential core, with all their even stability, free-line and moment hypotheses). These are **necessary bounds**, not an exclusion. For \(.15\le b\le.20\),
\[
 \boxed{\begin{gathered}
 k\le T<.380,\quad T+y<1.187,\quad T<2.05(1-y),\qquad\zeta<1.174b,\\
 H_*<.586,\quad h<.636,\quad v<.525,\quad Q>.949,\quad m>.963,\quad
 \mathcal Y<2.07,\quad N_x<.343,\quad \sqrt{N_x v}<.340,\\
 Z\prec .238 I,\quad Z\prec .73 M,\quad M\succ .485b I,\quad
 M-bZ\succ .437 b I,\quad L\le1.174T.
 \end{gathered}}
\]
Here x is the normalized cubic moment (R161's \(\chi\)), \(R=T-k,\ D=.62 k-EG/b^2,\ v=\operatorname{Var}s/b^2,\ t=\sqrt{1-B},\ H_*=E(s-t)^2(s+t)/b^2,\ h=E(s-1)^2(s+1)/b^2\). As usual \(m=Es,Q=Eq,\ N_x=Eq(x-\mu)^2/b^2,\ \mu=Eqx/Q,\ \zeta=Es^3x,\ \mathcal Y=Eqx^2/b^2\). All decimals are exact rationals.

## 1. A curved budget trading the angular and radial costs

Use V117's signed projection, \(V_A\le .33+B-b^2 L\) by R161, and Young with parameters .42 and .40. Thus
\[
 T\le.42 V_A+(.62k-D)/1.68+.12L+.125j
\]
where more accurately replace \(.12L\) by \((.08+B)L\). Substitute (161.1). The D coefficient is negative. Use
\(H_*\le L+\sqrt{LR/.96}\) and \(b^2(y-.42)\le.04(1-.42)\) for the total coefficient on L. This yields
\[
 T\le .42(.33+.04 y)+.428673k+.145R+.13545L+.03225\sqrt{LR/.96}.          \tag{130.1}
\]
Thus \(T\le .273+.517(1-y)\): after substituting \(k=T-R\), the coefficient on L after square completion is at most .136405, and \(L\le2.284(1-y)\).

For two passes use \(L\le l T\), first \(l=1.35\) from R159, then \(l=1.185\) from §3. Put \(r=\sqrt{R/T}\) or zero if \(T=0\), and use \(\lambda\ge\sqrt{l/.96}\) from the table. Then
\[
 H_*\le T A,\quad v\le T U,\quad
 A=l+\lambda r,\quad U=l/2+r^2/1.92+\lambda r .
\]
These are B116 as in V129. Also
\[
 N_x\le T F,\quad
 b^{-2}E q|(W_0-C_0)e|^2\le T F_1,\qquad
 F=\frac{(4/3)(1-r^2)+.2 A}{1.75},\quad
 F_1=\frac{2.611(1-r^2)+.2 A}{1.75}
\]
for every unit e, where \(W_0=\alpha+x\nu\nu^\top,C_0=E(sW_0)/m\) as in V117 §4. Use the ground tests of V95 with \(s^3\le1.25q+(s-t)^2(s+t)\), and G170's joint derivative for the second. Set \(N\) to be the supremum of the second left side. The following are strict upper bounds.
\[
\begin{array}{cc|rrrrrr}
 l&\lambda&T&H_*&v&N_x&N&\sqrt{N_xv}\\\hline
 1.35&1.186&.402&.687&.585&.371&.663&.382\\
 1.185&1.1111&.380&.586&.525&.343&.619&.340
\end{array}
\]
Indeed (130.1) gives \(gT\le.1554\), \(g=1-.428673(1-r^2)-.145r^2-.13545l-.03225\lambda r\).
Multiply each first five bound by g and subtract .1554 times \(1,A,U,F,F_1\) respectively. Each quadratic exceeds .00011 on \([0,1]\) by its endpoints and interior minimum if present. For the final bound P, \(P^2g^2-.1554^2 FU\) has degree-four Bernstein coefficients above .00017 on the eight equal subintervals of \([0,1]\); equivalently on interval j put \(r=(j+w)/8\), expand and replace \(w^i\) at index k by \(\binom ki/\binom4i\). The companion V130.py reproduces the arithmetic.

## 2. The damping remainder recentered at the pressure sphere

Set
\[
 \mathcal R=b^{-2} E\sum \kappa_i^2(\kappa_i-a)^2/(1+\kappa_i).
\]
Use V107 §1, but take the second tangent at \(t\mu\), not at \(\mu\). The convex remainder estimate uses
\[
 (sx-t\mu)^2/(1+sx)\le t^2(x-\mu)^2+x(s-t)^2/s.
\]
The affine part is at most the value at \(Eqsx/Q\), giving
\[
 \mathcal R\le(1+a)^2(.62k-D)
 +\left(\frac{1+a}{1+t\mu}\right)^2(t^2N_x+H_*)
 +\frac{(T-y\Lambda)^2}{Q(1+a)+b(T-y\Lambda)} .
\]
Here \(Q(1+a)>1\) by R159, \(0\le T-y\Lambda\le T\), and
\(\mu\ge am^3/Q\) by the V96 argument (\(H x\ge s\), Cauchy and \(EH<1/a\)). By §1's first pass \(m^2=1-b^2(y+L+v)>1-.04(1+1.35\cdot.402+.585)\). Thus \(m>.956,\ t\ge\sqrt{.96}\) imply the middle coefficient is at most 1.06. Now use the **coupled** G170 bound \(N_x\le(.371 k+2D+.20H_*)/1.75\) from V129, **before** estimating the prefactors. The total coefficient on D is again negative: after factoring out \((1+a)^2\), it is \(-1+(2/1.75)t^2/(1+t\mu)^2\), with \(t^2\le.98875,\ t\mu\ge\sqrt{.96}\cdot.075\cdot.956^3\), hence at most \(-.0022\). Then
\[
 \mathcal R\le 1.12k+1.185H_*+T^2
 \le 1.12T+1.512L+T^2
\]
by completing in \(\sqrt R\). Hence (159.1) gives
\[
 T<1.305(1-y)+.20[(1.12+.402)T+(1.512-1/.76)L].
\]
Using \(L\le1.35T\) gives \(T<2.05(1-y)\), and intersecting with §1's affine bound yields \(T+y<1.187\). More precisely this last upper bound is \(1+1.05\cdot.273/(2.05-.517)<1.187\). For \(y\le.77\) use \(T<.402\), and otherwise subtract \(.15^2\cdot.77^2\) from 1.187 to obtain
\(\zeta/b=T+y-b^2 y(y+2L)<1.174\).

## 3. Operators and second pass

With the two table rows, use the following bounds in order. In this table Q and \(\mu_0\) are lower inputs (\(M\succeq\mu_0b I\)), z and \(\mathcal Y\) are upper bounds, and c is the **output** \(Z\prec c M\).
\[
\begin{array}{c|rrrrrr}
 &Q&\mathcal Y&z&\mu_0&\epsilon&c\\\hline
 1&.946&2.13&.246&.478&.16&.77\\
 2&.949&2.07&.238&.485&.145&.73
\end{array}
\]
First \(Q\ge1-.04[1.187+(l-1)T]\). Use V119 §3:
\[
 \mathcal Y\le N_x+\left[\frac{1.174+.2\sqrt{N_xv/Q}}{2\sqrt Q-1}\right]^2 .
\]
The bounds are below 2.127 and 2.064, and each \(z>.2(\sqrt{.62k}+\sqrt{\mathcal Y z})\) gives \(Z\prec z I\) by (95.2). The first \(\mu_0\) is R159; on the second row use \(M\succeq bI/[2+.051/(1-.2\cdot.77)]\) via S80. The V117 §4 centered projection, using v directly instead of h, gives \(Z\prec c M\). Indeed the necessary upper test
\[
 \frac{.20 N}{\mu_0\sqrt z}\left[\frac{\sqrt z+.20\mu_0}{c}-r'\right]
 + \frac{(Q-.04v)r'/(1-\epsilon)+.04v(1-r')/\epsilon}{Q-z}
\]
at \(r'=0,z/c^2\) is below \((.64,.972),(.624,.981)\), respectively; as in V107 the use of upper \(b^2v\) is valid since \(z/c^2<1-\epsilon\). Therefore (107.2) gives \(l=1.185\) after the first row and \(l=1.174\) after the second.

Finally by V117 §4 with Young .35 on the last row,
\[
 Z\preceq\frac{.619 b^2 I+1.35\cdot .949 M^2/(.949-.238)}
                  {1-(1+1/.35)\cdot.04\cdot.525/(.949-.238)} .
\]
The comparison quadratic for \(M-bZ\) increases over \([.485 b,\sqrt{.238}]\); divided by b its value at \(.485 b\) exceeds .4379. Also \(m^2=Q-b^2v\) yields \(m>.963\), and the identity
\[
 h-H_*=y[1-m+\Lambda/(1+t)]
 \le .04[(1+L+v)/(1+m)+L/(1+t)]
\]
gives \(h<.636\) using \(L<.451\).