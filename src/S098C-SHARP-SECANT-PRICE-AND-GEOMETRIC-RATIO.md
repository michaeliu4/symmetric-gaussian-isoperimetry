# S98c. A secant-coordinate formula for the optimal scalar price; a uniform geometric ratio

Under S95 (same compact core, no commuting assumption), let \(K=2/b+D,\ D=(1-Eq)/b,\ J(w)=w^2-bw+1,\ l+W=K+b,\ lW=3,\ l\le W\). Write \(s=d+bU-U^2\), \(g(w)=(w-\zeta)^2/J(w)\). The S95 law has \(E_\pi w=U,\ E_\pi J=n,\ E_\pi(1/w)\ge D\) and
\[
 a_\zeta=\|(T-\zeta N)^\circ\|^2\le E_\pi g-(U-\zeta)^2/n .
\]
The next formula computes the **exact supremum for the scalar law**, not necessarily attainable by a surface. It uses no verification over a continuum. S98's stronger reciprocal lower bound can replace D in this moment constraint without changing the prescribed support interval.

## 1. Secant measure

Take \(0<s<(U-l)(W-U)\); the omitted cases are the unique one-point or endpoint laws of S95. Put
\[
 y_0=U-s/(W-U),\quad y_1=U+s/(U-l),\quad
 \xi=(w-l)(W-w),\quad m=E_\pi \xi=K U-n-2>0.
\]
Let the affine interpolant of g at l and W be \(\ell(w)=A w+v\), and put \(B=(v-\zeta^2)/3\). Comparing roots and highest and lowest coefficients gives
\[
  g(w)=\ell(w)+\xi\,\frac{Aw+B}{J(w)}.
\]
For \(A>0\), write \(\rho=B/A,\ H(z)=(z+\rho z^2)/J(z)\). With the probability \(d\mu=\xi\,d\pi/m\) pushed to \(z=1/w\),
\[
 E_\pi g=\ell(U)+A m E_\mu H,\qquad
 \frac1{y_1}\le E_\mu z=\frac{K+b-U-3E_\pi(1/w)}m
 \le z_{\max}:=\min\left(\frac1{y_0},\frac{K+b-U-3D}m\right).
\]
The endpoint restrictions follow from S95's two reciprocal interpolants.

Suppose \(1+b\rho\ge0\), \(H''(1/W)\le0\), and the positive root \(z_*\) of \(N(z)=1+2\rho z-(1+b\rho)z^2\) satisfies \(z_*\ge1/y_1\). Then
\[
 \boxed{\quad a_\zeta\le \ell(U)-\frac{(U-\zeta)^2}n+
               A m H\big(\min(z_{\max},z_*)\big) .\quad}                \tag{98c.1}
\]
Indeed \(J^2H'=N\), \((J^3 H'')'=-6N\). Thus clipping the function at its first maximum makes a nondecreasing concave majorant throughout \([1/W,1/l]\). Jensen gives the upper bound. It is attained in the scalar relaxation by the S95 three-point law on \(l,1/z,W\) at the displayed choice of z: its secant measure is a point, and the interval \([1/y_1,z_{\max}]\) guarantees nonnegative weights and the required reciprocal lower bound.

## 2. Natural shift, automatic hypotheses

Assume \(0<b\le1,\ d\ge6\) and choose
\[
 \zeta=2/K,\qquad a=1/W,\quad c=1/l.
\]
Now \(w-\zeta=(J(w)+\xi)/K\), and \((98c.1)\) takes the form
\[
 a_\zeta\le K^{-2}\{m H_0(\min(z_{\max},z_*))-m^2/n\},\qquad
 H_0(z)=\xi/J(w)=-1+\frac{Kz-2z^2}{J(z)}.
\]
This follows directly by expanding \(E_\pi g\). Here \(\rho=-2/K\), \(1+b\rho\ge0\), and \(K N(z)=K-4z-(K-2b)z^2\). Since \(y_1\ge\sqrt{d+bU}\) (upper endpoint of the two-point law), \(z_*\ge1/y_1\) follows from
\(K(1-1/d)-4/\sqrt d>0\). Finally
\[
 \tfrac12 J(a)^3 H_0''(a)= bK-2-3Ka+6a^2+(K-2b)a^3
 \le -2-2a^2+3a^4+ba(3-a^2)<0 .
\]
Use \(bK\le3,\ Ka=1+3a^2-ba,\ a\le1/\sqrt3\). Thus no sign hypothesis remains for this choice, beyond the stated geometric domain. If only the lower bound \(D\) is known and the core has additional reciprocal slack, (98c.1) stays valid with the given lower bound.

## 3. Simpler universal ratio

For this shift \(\zeta=2/K\) and \(0<b\le1\) (no dimension restriction), a second estimate is
\[
 \boxed{\quad a_\zeta\le \frac{(K+b)^2-12}{K^2}\,\frac{s}{n} .\quad}    \tag{98c.2}
\]
In fact the factor on \(s/n\) lies strictly below 1: \(2bK+b^2\le7\). Let \(w,w'\) be independent with law \(\pi\). The variance identity weighted by J yields
\[
 E_\pi g-\frac{(U-\zeta)^2}{n}
  =\frac1{2n} E\left[(w-w')^2
        \frac{[ww'-\zeta(w+w')+b\zeta-1]^2}{J(w)J(w')}\right].
\]
To bound the last ratio, let \(\gamma^2=1-b^2/4,\ \theta_w=\arctan(\gamma/(w-b/2)),\ \phi=\arctan((\zeta-b/2)/\gamma)\), taking \(\gamma>0\). The angles are positive since \(bK\le3\) and \(l\ge b\) (insert b into the quadratic with roots \(l,W\)). The ratio is
\(\cos^2(\theta_w+\theta_{w'}+\phi)/\cos^2\phi\).
At \(l,W\) the numerator of the original ratio vanishes identically, and
\(\theta_l+\theta_W+\phi=\pi/2\). This follows also from
\((l-b/2)(W-b/2)-\gamma^2=2-bK/2>0\).
Thus the maximum is at the two equal-endpoint pairs. It is
\(\sin^2(\theta_l-\theta_W)/\sin^2(\theta_l+\theta_W)=(W-l)^2/K^2\), proving (98c.2). The endpoint variances and zero variance case require no division by m in this proof.

This is an estimate for the angular price, not a claim of universal exclusion. For fixed-strip use one may widen the sandwich as in S96: replace \(b\) in J and the law moments by \(b_1\), \(K\) by \(2/b_0+D_1\), using the still larger valid interval and the true lower reciprocal constraint. Recheck the signs when \(b_1K>3\).

**Internal scope check.** The coordinator independently checked the secant/variance identities, clipping and reciprocal feasibility, sign ranges for the natural shift, and angular endpoint maximum. This gives a scalar relaxation and geometric estimate, not a new universal contact exclusion.
