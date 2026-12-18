# R209. Quartic exposure of the tube deficit

Use R207–208. This supplies exact, non-enumerative reductions for a weighted angle estimate; it does not establish a new pressure interval.

## 1. Finite-support reduction for estimates with both signs of t

Fix integer d, c and x. For an integrable nonnegative density w, constants A,B and continuous \(\phi\), consider
\[
 \mathcal P(\alpha)=\int_{\mathbb R} w(t)P_\alpha(t)\,dt + A V+B\sum_i\phi(\alpha_i).
\]
Suppose \(\phi\) is piecewise polynomial of degree at most seven. Then there is a maximizer with at most three distinct positive values in each *open* polynomial piece; include the breakpoints separately. In particular if B is zero there is a maximizer with at most three distinct positive values and possibly zeros. This gives a reduction also for \(\phi(u)=u(u-x)g(u)\), with g from T151. The same argument allows arbitrary finitely many radius weights.

Take a maximizer followed by the least V. If four distinct positive values lie in the same open piece, perturb their monic quartic by \(\epsilon\) of either sign, keeping the four roots distinct and in that piece. Their largest root decreases and their second largest increases with \(\epsilon\), by implicit differentiation. For \(t\ge0\) the product is affine in \(\epsilon\); for \(t<0\) it is convex. Indeed on a sufficiently short interval the largest root always exceeds the maximum of the second root. When \(-1/t\) is below this maximum there is clipping throughout, and otherwise the product is the positive part of the affine expression, times the fixed nonnegative product of unselected slots and an exponential factor independent of \(\epsilon\). Newton's identities imply all power sums up to degree seven are affine in \(\epsilon\): the first dependence is in degree four and the recurrence multiplies that power sum by the varied constant only starting in degree eight. Thus \(\mathcal P\) is convex on a two-sided interval. Since it is maximized at the interior, it must be constant there. Positive \(\epsilon\) reduces V, a contradiction. This proof does not require strict convexity or an exposed largest entry.

When the four chosen entries are in different polynomial pieces and distinct, the exact derivative of the last sum is minus the third divided difference \([u_1,u_2,u_3,u_4]\phi'\). This matters: a uniform estimate by \(\|\phi^{(4)}\|_\infty/6\) is typically too costly, and it cannot cross a derivative jump.

## 2. The whole-support residual

Allow \(M\ge d a^2\) in the support envelope R199; equivalently use \(d'=M/a^2\) instead of d by adding a mass at zero. Let P and Q denote the support pair with matching first three moments under this enlarged occupancy. More explicitly,
\[
 P+Q=(d'x-c)/(d'-c^2),\qquad
 PQ=(cx-1)/(d'-c^2),\qquad n_P P+n_Q Q=c,\quad n_P+n_Q=d'.
\]
We may assume \(cx>1\), otherwise every nonzero entry agrees. Then \(0<Q<x<P\le\max\alpha_i\). The last inequality follows by testing \(\sum_i (u-\alpha_i)(\alpha_i-Q)^2\ge0\) at \(u=\max\alpha_i\), with the additional mass at zero included, on the matching two-point rule. Write \(P_0(t)=\psi(Pt)^{n_P}\psi(Qt)^{n_Q}\), \(V_0=n_P P^4+n_Q Q^4-x^2=(cx-1)^2/(d'-c^2)\).
Let \(d\omega\) be the enlarged counting measure and introduce
\[
 d\eta(v)=(v-P)^2(v-Q)^2\,d\omega(v),\qquad
 \Delta=\eta([0,T])=V-V_0 \in [0,V^+-V_0] .
\]
T and \(V^+\) come from R208, hence are independent of the enlargement.

For \(t>-1/P\) set
\[
 \Phi(t,v)=\int_0^t\frac{y^3\,dy}{(1+yv)(1+yP)^2(1+yQ)^2},
\]
declared \(+\infty\) if \(1+tv\le0\). Then exactly
\[
 P_\alpha(t)=P_0(t)\exp\!\left[-\int \Phi(t,v)\,d\eta(v)\right].               \tag{209.1}
\]
Indeed the cubic Hermite remainder for \(1/(1+yv)\) at \(P,P,Q,Q\) is \((v-P)^2(v-Q)^2 y^4/[(1+yv)(1+yP)^2(1+yQ)^2]\); use
\(\partial_y\log\psi(yv)=-yv^2/(1+yv)\) and integrate, noting the first two moments cancel. The identity holds by the clipping convention even when some selected slots vanish in the product. At and below \(-1/P\), both original and upper envelope are zero. In precisely the same notation, for any continuously differentiable hinge function \(\phi\),
\[
 \sum_i\phi(\alpha_i)-\big[n_P\phi(P)+n_Q\phi(Q)\big]
 =\int [P,P,Q,Q,v]\phi\,d\eta(v)
\]
provided \(\phi(0)=0\); the bracket here is the ordinary cubic Hermite remainder divided by \((v-P)^2(v-Q)^2\), with arbitrary values at P,Q because those atoms carry zero weight. At a nonsmooth node one can use either one-sided first derivative to define the cubic.

Set \(D=V^+-V_0>0\). By convexity of the exponential, for all t (writing both sides zero where \(P_0=0\)),
\[
 P_\alpha(t)\le (1-\Delta/D)P_0(t)
  +D^{-1}\int P_0(t)e^{-D\Phi(t,v)}\,d\eta(v).                    \tag{209.2}
\]
Thus the integral objective of §1 is no greater than the maximum of its value on the support rule and the supremum of
\[
 \int w(t)P_0(t)e^{-D\Phi(t,v)}\,dt
 +A V^++B\Big(n_P\phi(P)+n_Q\phi(Q)+D[P,P,Q,Q,v]\phi\Big)
\]
over **one** \(v\in[0,T]\) for the two signs together (exclude P,Q). The case \(D=0\) is immediate. If the divided difference near a nonsmooth node causes a loss, the simultaneous R208 bound on V,J remains available.

## 3. A variance-sensitive hinge cap

In the setting of R208 take \(3R\le 2x\) and assume merely that \(g\ge0\) with \(g(u)/u^2\) nondecreasing. Then
\[
 J\le J^+-
 \frac{g(T)}{T^2}\min\!\left(1,\frac{T(T-x)}{(T-R)^2}\right)(V^+-V).
\]
Indeed on \(u>x\), the function
\(h(u)=(u-x)u^2/(u-R)^2\)
has derivative \(1+R[(2x-3R)u+R^2]/(u-R)^3\ge1\). Thus the gap in the quadratic majorant of R208 §1 is at least \([g(T)/T^2](T-u)(u-R)^2\). On \(u\le x\), use the sign and \(T-u\le T\) instead, obtaining the other multiplier. Summing after multiplication by u proves the claim.

The envelope of §2 is exact prior to Jensen. The integer maximizer of §1 is a structural reduction, not a claim that a handful of integer checks alone imply the open profile.
