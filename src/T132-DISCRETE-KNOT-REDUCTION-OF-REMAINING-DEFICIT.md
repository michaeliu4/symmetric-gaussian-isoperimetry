# T132. A discrete-knot reduction of the entire remaining positive deficit

**Inputs and claim.** Use the dimension-free off-half attainment, regularity and larger-side orientation G029, the checked upper arcs through rank seven, T129's pressure cap, and the half value of B053. Write
\[
 J(m)=\inf_j j_j(m),\quad I=I_\infty,\quad
 m=\tfrac12+\delta,\quad 0\le\delta\le D_0=\tau_{78}-\tfrac12<.075 .
\]
Then every positive maximum of
\[
                  g(m)=\frac{J(m)-I(m)}{1-8\delta}                         \tag{132.1}
\]
is at a rank knot \(m=\tau_{k,k+1}\), \(k\ge8\), and **every** actual minimizing chamber there has effective rank \(n\ge k+1\) and mean support \(U>R_k(m)=F_k^{-1}(m)\). In particular proving only the knot values \(I(\tau_{k,k+1})=J(\tau_{k,k+1})\), \(k\ge8\), would prove the full dimension-free value formula. Even without using the non-effective central window of B046, the maximum exists by continuity, with zero endpoint gaps. The rank restrictions below are on the hypothetical maximizing knot, not on arbitrary chambers of positive deficit.

## 1. A support comparison valid at either type of maximum

Fix a positive maximum at \(m_0\), with value \(g_0>0\). We have \(I(m)\ge J(m)-g_0(1-8(m-1/2))\), equality at \(m_0\). Let k be the active rank there, taking the smaller rank at a knot, and \(b_k=R_k-(k-1)/R_k\) evaluated at \(m_0\). In both cases the right derivative of J there is \(-b_k\). For any smooth compact convex essential winner, write \(P=I(m_0)\), \(H=u-b\), \(u=x\cdot\nu,\ U=Eu,\ q=|A|^2\). Here E is normalized Gaussian area. Its dilation family gives a two-sided upper comparison for I with first derivative \(-b\) in mass. Consequently
\[
             0<b\le b_k-8g_0,\qquad
 b\ge b_{k+1}-8g_0\quad\text{at a knot},                                \tag{132.2}
\]
with \(b=b_k-8g_0\) on a smooth arc. The strict positivity is T129. On all remaining arcs \(b_k<.38\) by monotonicity of the candidate pressures up through the left side of \(\tau_{78}\), whose rank-eight pressure is bounded in T129 §1. Also \(x_*=1/R_k<1/\sqrt{k-1}\le1/\sqrt7<.378\).

For \(x>0,\ \beta\ge0,\ \beta x<1\), use the exterior integral of T131:
\[
 D(x,\beta)=\int_0^\infty e^{-\Psi}\,dt,\qquad
 \Psi=\tfrac12 t^2+\beta t+(1-\beta x)t^2\int_0^1\frac{y}{1+xty}\,dy .
\]
It is strictly increasing in x by differentiation. As \(\partial_\beta\Psi=\log(1+xt)/x\), for \(x=x_*,\,0\le\beta\le b_k\),
\[
 -\partial_\beta D\ge
 \int_0^\infty t e^{-t^2}\{1-(.38+.189)t\}\,dt
 =\tfrac12-.569\sqrt\pi/4>.247 .
\]
Indeed \(e^{-\Psi}\ge e^{-t^2-\beta t}\); for \(z\ge0\) the ratio \(\log(1+z)/z\) is in \([0,1]\) and at least \(1-z/2\), so multiplying by \(e^{-\beta t}\) decreases it by at most \(\beta t\). Gaussian domination justifies differentiation.

The exterior Jensen step of T120 gives
\[
 \frac{1-m_0}{P}\ge D(1/U,b).
\]
It applies to this positive-pressure convex chamber since \(Eq\le1-b/U\) by ordinary stability and \(U>b\). Explicitly, on the principal curvature measure weighted by \(\kappa_i\), Jensen gives
\(E\sum\kappa_i^2/(1+t\kappa_i)\le Eq/(1+t Eq/(U-b))\).
Use the upper bound on Eq, multiply by \(-t\), integrate in t from zero, and apply Jensen to the exponential of the log normal Jacobian. On the exact sphere \(D(x_*,b_k)=(1-m_0)/j_k(m_0)\).

If \(1/U\ge x_*\), we obtain
\[
 \frac{(1-m_0)g_0(1-8\delta_0)}{P j_k(m_0)}
  \ \ge\ D(x_*,b)-D(x_*,b_k)\ >\ .247\cdot 8 g_0.
\]
But \(P\ge I(\tau_{78})>.549\) by monotonicity of I, so the left side is at most \(.5g_0/.549^2<1.66 g_0\). This contradiction proves \(U>R_k\). The rank assertion follows since \(U^2\le E|x|^2=n-1+bU\) by the radial drift and \(b<b_k\); if \(n\le k\), even the positive root of \(R^2=n-1+bR\) is strictly below \(R_k\).

## 2. The smooth alternative is impossible

If \(m_0\) is a smooth active mass, the same two-sided comparison gives a bound on the second variation in the support direction \(v=u/U\). Namely the upper dilation family as a function of its mass lies above \(j_k(m)-g_0(1-8(m-1/2))\) near \(m_0\), with equality and matching first derivatives there. Its second derivative is \(Q(v,v)/P\), where \(Q=-E v(\mathscr D+1+q)v\), \(\mathscr D=\Delta_\Sigma-x^\top\cdot\nabla\). Since \(Lu=2u-b\) and \(Ev=1\),
\[
 -2-2\operatorname{Var}(v)+b/U
   =Q(v,v)\ \ge\ P j_k''(m_0)
   =-\frac{P}{j_k(m_0)}(2-b_k x_*).
\]
Thus \(b/U>b_kx_*\), contradicting \(U>R_k\) and (132.2). No second derivative of I is assumed. This closes the reduction. The same proof excludes a **local** positive smooth maximum of (132.1), but gives no second-order estimate across the corner of J.

At a maximizing knot a further one-sided estimate is \(D(1/U,b)\le D(x_*,b_k)+(1-m_0)g_0(1-8\delta_0)/(P j_k(m_0))\). It does not force equality or preclude an actual chamber with \(n\ge k+1\); the remaining discrete comparison is still required.

## 3. Explicit upper effective rank

A further bound, using the curved concavity of T129 §1 and B053, is
\[
                  b\ \ge\ b_{\rm min}
    :=(1-8\delta_0)b_{k+1}+8\big(c-J(m_0)+1.5\delta_0^2\big)>0,
 \qquad k+1\le n\le4/b_{\rm min}^2-1,
 \quad c=1/\sqrt\pi .
\]
Indeed \(-b\) from the smooth family is a supporting slope for I. The corresponding slope \(-b+3\delta_0\) supports the concave function \(I(1/2+\delta)+1.5\delta^2\), whence \(P\ge c-b\delta_0+1.5\delta_0^2\). Substitute into \(b\ge b_{k+1}-8g_0\) and clear the positive denominator. Use monotonicity of J and \(b_{k+1}>0\) at the knot. Finally R27 gives \(b\le2/\sqrt{n+1}\).
**Internal check.** The coordinator independently verified the smooth contact slopes and second variation, the support comparison and signed derivative estimate, and the two-sided rank aperture at a maximizing knot. This is a reduction to adjacent-rank knots, not their perimeter comparison nor a fixed-dimension solution.
