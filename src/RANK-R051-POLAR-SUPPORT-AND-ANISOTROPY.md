# R51. Pressure .913–.932 in rank three: polar support and a curvature-weighted variance budget

Under R47's compact convex hypotheses with \(.913\le\mu\le.932\), write \(\Delta^2=(\kappa_1-\kappa_2)^2=2q-H^2\) and \(R=R_3(\mu)\). Then
\[
 m_1>.1909,\quad b<2.5763,\quad U>1.7719,\quad P<.523,\quad
 1.21<u\le r<3.45,\qquad
 .039 E(u-R)^2+.013 E\Delta^2<.0051.
 \tag{51.1}
\]
The last assertion is an anisotropy budget, not a pointwise bound.

In the quartic of R47 substitute \(.913\) for \(.95\) and put \(y=.1909-z\); the ascending coefficients exceed
\(.00044,7.92,44.46,106.04,96.77\). As before, \(m_1>.1909\), hence \(b\le2/(1-2f(.1909)-f(.6182))<2.5763\). Consequently \(\mu\le .51526 U\), \(1.7719<U\le R_3(.932)<1.956\), and \(P\le .926/U<.523\). Write \(w=.48474\).

**Moment and curvature budget.** For \(V=\operatorname{Var}u\), R47 supplies
\[
 V\le V_1=(.5763U^2-.913U)/2,\qquad
 (1+4/U^2)V+E\Delta^2\le 2-(U-\mu)^2-2\mu/U
 \le 2w-w^2U^2=:Z.
\]
Indeed \(E\Delta^2=6-2b-(U-\mu)^2-V\), and \(b\ge 2+\mu/U+2V/U^2\); the last scalar expression is increasing in \(\mu\) through \(.51526U\) since \(wU>1/U\). Also \(0\le R-U\le D(U)=R_3(.51526U)-U\) with \(D\) decreasing. Thus the left side of the last bound of (51.1) is at most
\[
 .039D^2+.013 Z+(.026-.052/U^2)V .
\]
For \(U\le1.78\) insert \(V_1\). The expression decreases: its derivative is at most
\[
 -.026w^2(1.7719)+.00959\cdot.57+.104\cdot .101/(1.7719)^3<0,
\]
and at \(1.7719\) the value is below .005054. For \(U\ge1.78\) use \(V_2=ZU^2/(4+U^2)\) in place of \(V\), yielding \(.039(D^2+V_2)\). This decreases since \(Z'<-.83\), \(Z<.225\) and \((U^2/(4+U^2))'<.28\); at 1.78 it is below .00495.

**Shifted center for the long pole.** We need
\[
                        E(u-1.6)^2<.135.
\]
This follows by proving
\[
 (4+U^2)[.135-(U-1.6)^2]-U^2[2-(U-\mu)^2-2\mu/U]>0
\]
using the preceding bound with \(E\Delta^2\) dropped. For \(U\le1.81\) replace \(\mu\) by \(.51526 U\) and write \(y=1.81-U\in[0,.04]\); the expression exceeds \(.007+.663y-5.057y^2+2.338y^3-.766y^4>0\). For \(U\ge1.81\) replace \(\mu\) by \(.932\) and put \(y=U-1.81\ge0\); it exceeds \(.0085+.440y-.302 y^2+1.336y^3>0\).

Initially \(L\le2/\sqrt{m_1}<4.6\). If \(L\ge3.45\), the rolling ball of R47 gives
\[
 (u-1.6)^2\ge(3.056z-1.206)_+^2,\qquad z=|\nu\cdot e|,
\]
since \(1/(3.45-.913)>.394\) and \(Lz+(1-z)/(L-.913)\) increases for \(L\ge3.45,\ z\ge1.206/3.056\).
In (47.2) set \(r_0=\mu/2.5763,\ \lambda=.229,\ Q(y)=.316-.0369y+.00431 y^2,\ (l,k)=(3.056,1.206)\), changing .067 to .135. Both \(Q\) and \(Q_1\) are positive by discriminants. Here are lower bounds on the smallest coefficients in R47's basis conventions:

| polynomial | degree | interval and basis | \(\mu=.913\) | \(\mu=.932\) |
|---|---:|---|---:|---:|
|\(D_0\)|10|[0,.65], Bernstein|.010|.044|
|\(S\)|5|[.65,4.6], Bernstein|.053|.045|
|\(D_1\)|10|[.65,1.4], Bernstein|.009|.112|
|\(D_1\)|10|[1.4,2.1], Bernstein|.012|.109|
|\(D_1\)|10|[2.1,2.23], Bernstein|.012|.109|
|\(D_1\)|10|\(s\ge2.23\), powers of \(s-2.23\)|.00035|.00035|

The contradiction in R47 applies unchanged.

**Short pole.** Use R49's notation and Reflections R55 §1. If the inradius were at most 1.21, then \(T_e/U\ge g(1.21)J_0(2+.913U)\), with \(g(1.21)>.60008\). The lower bound exceeds \(.4630,.4685,.4707\) at \(U=1.7719,1.82,1.84\), respectively, by the R43 series. But \(T_e\le U-2(.913)(1+2\cdot .1909)/2.5763 < U-.97937\), hence \(T_e/U<.46189\) for \(U\le1.82\), and \(<.46774\) for \(U\le1.84\). For \(U\ge1.84\), coordinate Cauchy and \(\mu/U\le.51526\) give
\[
 T_e/U\le \tfrac12\big[.51526M_e+\sqrt{(.51526M_e)^2+4M_e(1-M_e)/U^2}\big]<.46763,
\]
since \(M_e\le.6182\) and the radicand increases in \(M_e\) on this interval. This proves (51.1). 


Independent audit checked the two pressure-endpoint polar certificates, moment budget and short-pole constants. These estimates are inputs for R60, not a direct profile comparison.
