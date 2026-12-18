# R54. A short-pole Stein test for pressure .896 in rank three

Under R47's rank-three compact convex hypotheses with \(.896\le\mu\le.913\), one has
\[
                 u>1.2,\qquad E[uJ_0(r^2)]\ge U J_0(2+\mu U)+.039(2+\mu U-U^2).
\]
Here \(J_0\) is as in Reflections R55 §1. The second-order Jensen correction and a test on the *shortest* axis avoid assuming that the extreme eigenvalues of \(M\) are close to \(1/3\).

R47's quartic with \(.896\) in place of .95 has ascending coefficients above \(.00062,9.59,52.51,117.61,99.71\) at \(y=.1747-z\); hence \(m_1>.1747,\ b<2.5947,\ 1.7265<U<1.943\). In every unit direction \(e\) we have \(M_e<.6506\) and \(T_e<U-2(.896)(1+2\cdot.1747)/2.5947<U-.9319\).

**Second-order projection.** Set \(t=r^2,\ t_0=Et=2+\mu U>3.54,\ s=t_0-U^2=EG+V\). By the series \(J_0(t)=\sum_{j\ge0}t^j/(2j+3)!!\), on \(t\ge0\)
\[
 J_0(t)\ge J_0(t_0)+J_0'(t_0)(t-t_0)+.022(t-t_0)^2.
\]
Indeed the second divided difference of a monomial of degree \(j\ge2\) is at least \((j-1)t_0^{j-2}\); the terms \(2\le j\le6\) already suffice at \(t_0=3.54\). Also \(J_0'(t_0)>.19\). As in Reflections R55,
\[
 C=\operatorname{Cov}(t,u)=\mu V+E A(X,X)\ge\mu V,\qquad
 \operatorname{Var}t=2EG+\mu C.
\]
Using \(u\ge\mu\) gives the stated second-order bound since
\(.19 C+.022\mu(2EG+\mu C)\ge.039(V+EG)\).

**Shortest axis.** If the inradius is at most 1.2, choose \(e\) with \(|X_e|=|x\cdot e|\le1.2\), and put \(N=\nu\cdot e\). With
\[
 \lambda=1.773,\quad Q(y)=-.339-.164y+.0138y^2-.0288y^3,
 \quad Q_1=Q+2yQ',\quad \varphi(X_e)=X_e Q(X_e^2)
\]
we claim pointwise
\[
 X_e N+\lambda(.6506-N^2)+(1-N^2)\varphi'(X_e)-(X_e-\mu N)\varphi(X_e)<.815.
\]
Indeed \(Q<0,\ 0<1+\mu Q\le1+.896Q\) on \([0,1.44]\), and the difference is bounded below by \(Az^2-\sqrt y\,Bz+C_0\) where \(y=X_e^2,\ z=|N|\), and
\[
 A=\lambda+Q_1,\quad B=1+.896Q,\quad C_0=.815-.6506\lambda-Q_1+yQ .
\]
In the R47 Bernstein convention all degree-three coefficients of \(A\) on \([0,1.44]\) exceed .266; all degree-seven coefficients of \(4AC_0-yB^2\) exceed .0027 on \([0,.75]\) and .0038 on \([.75,1.44]\), by multiplication. This proves the claim. The last two terms of the claimed inequality average to zero by the coordinate equation, and \(M_e<.6506\), giving \(T_e<.815\).

On the other hand Reflections R55 §1 and the second-order projection bound give
\[
 T_e\ge g(1.2)E[uJ_0(t)]\ge
 L(U):=.60536[U J_0(2+.896 U)+.039(2+.896U-U^2)]
\]
since \(g(1.2)>.60536\). On \(1.7265\le U\le1.943\), \(0<L'<1\) by \(.75<J_0(2+.896U)<.81,\ 0<J_0'(2+.896U)<.22\). At \(U=1.7469\), \(J_0(2+.896 U)>.7611\), so \(L(U)>.8169\). This contradicts \(T_e<\min(U-.9319,.815)\) on both sides of 1.7469, as claimed.


## R55 (Rank). Truncation of the long-pole test at pressure .896

Under R54's hypotheses, \(L<3.55\). To control the rare large-coordinate part of the test, use a truncated polynomial. First \(E(u-1.55)^2<.155\). Indeed by R51's moment elimination it suffices that
\[
 (4+U^2)[.155-(U-1.55)^2]-U^2[2-(U-\mu)^2-2\mu/U]>0 .
\]
For \(U\le1.76\) replace \(\mu\) by \(.51894U\) and put \(y=1.76-U\in[0,.034]\); this polynomial exceeds
\(.027+.930y-5.127y^2+2.310y^3-.769y^4>0\).
For \(U\ge1.76\) replace \(\mu\) by \(.913\) and put \(y=U-1.76\in[0,.183]\); it exceeds
\(.0279-.0321y-.688y^2+1.274y^3>0\), as seen by monotonicity and checking the right endpoint.

If \(L\ge3.55\), R47's support bound with \(1/(3.55-.896)>.376\) gives \((u-1.55)^2\ge(lz-k)_+^2\), \(l=3.174,\ k=1.174\). In (47.2) put
\[
 \lambda=.25,\quad r_0=\mu/2.5947,\quad
 Q(y)=q(\min(y,5.76)),\qquad
 q(y)=.302-.0502y+.01056y^2-.000837y^3 ,
\]
and replace .067 by .155. The test \(-XQ(X^2)\) is locally Lipschitz, admissible in the coordinate integration by parts. At the transition \(|X|=2.4\) either derivative can be used since \(\nabla X=0\) almost everywhere on a level set of positive measure. On \([0,5.76]\), the cubic Bernstein coefficients of \(q\) exceed .203 and those of \(q+2yq'\) exceed .012. For \(s\ge2.4\) both \(Q,Q_1\) are just \(q(5.76)>.203\). The following bounds on the least coefficients in the R47 notation prove the same contradiction:

| polynomial | degree | interval and basis | \(\mu=.896\) | \(\mu=.913\) |
|---|---:|---|---:|---:|
|\(D_0\)|14|[0,.605], Bernstein|.017|.044|
|\(S\)|7|[.605,2.4], Bernstein|.060|.054|
|\(D_1\)|14|[.605,1], Bernstein|.058|.159|
|\(D_1\)|14|[1,1.6], Bernstein|.097|.195|
|\(D_1\)|14|[1.6,2.1], Bernstein|.048|.145|
|\(D_1\)|14|[2.1,2.4], Bernstein|.269|.366|
|\(S\)|1|[2.4,∞), powers of \(s-2.4\)|1.18|1.18|
|\(D_1\)|2|[2.4,∞), powers of \(s-2.4\)|.0017|.098|

Combined with R54 this gives \(1.2<u\le r<3.55\) on the whole indicated pressure strip. This is only a support estimate.




Audit: Reflections independently recovered the two Stein pole certificates and the moment bounds. These are support inputs, with the actual corrected pressure comparison in R61.
