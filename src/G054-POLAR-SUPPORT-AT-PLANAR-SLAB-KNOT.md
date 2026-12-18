# G54. Polar support at the first slab knot under a .896 pressure cap

Use G53's compact convex geometric hypotheses, **not** the numerical assumptions (53.1). Suppose instead
\[
 m\ge \tau_{1,2},\qquad P\le j_1(m),\qquad P/(1-m)\ge1.56528,\qquad 0<\mu\le.896 .
\]
These assumptions hold at a possible first slab tie of that pressure since the disk-slab knot is \(\tau_{1,2}\in(.70626,.70627)\) and \(j_1(\tau_{1,2})/(1-\tau_{1,2})>1.56528\). They imply
\[
 .877<\mu,\quad 1.919<R<1.932,\qquad 1.22<u\le r<3.55 .
\]
This extension uses Rank R55's truncated polar test. No corrected-cost conclusion is included here.

Indeed \(A_3(.877)<1.565,\ A_3(.896)<1.57818\). The proof of G53 §1 now gives
\[
 .027D+.035V\le .00525-.27(.896-\mu),
 \qquad D=R-U,\quad V=\operatorname{Var}u .
\]
In the earlier \(M_i\) estimates use \(M_0<.435\), unchanged lower bounds on \(M_1,M_2,M_3\), and \(R\in[1.919,1.932]\). Hence \(D<.195,\ \mu\ge .8765+.1D+.129V\). As in G53, \(V\le .8D\) using \(R-\mu=2/R\). With \(r_0=\mu/(3-Q)\) we have
\[
 r_0\ge\frac{.8765+.1D+.129V}{3-(1.035-D)^2/2-V/2}
          \ge .3537-.08D+.11V.                              \tag{54.1}
\]
In fact \(U-\mu=2/R-D\ge1.035-D\). At \(V=0\) the difference after clearing the denominator, in \(w=D-.14\), is \(.00017553125+.0014215 w+.24285w^2-.04w^3>0\). The left rational function has \(V\)-derivative at least \((.129+.3381/2)/2.648>.11\), since \(3-(1.035-D)^2/2\le2.648\).

Suppose \(L\ge3.55\). The rolling support at a longest pole gives
\((u-1.55)^2\ge(3.176z-1.176)_+^2\) with \(z=|\nu\cdot e|\), since \(1/(3.55-.877)>.374\). Use (47.2) as in Rank R55, with \(\lambda=.25\), the same truncated coordinate polynomial and \(r_0\) from (54.1), center 1.55, cost \(E(u-1.55)^2\). Relative to the Rank R55 certificate at \(\mu=.896\) the coordinate term again improves in the worst sign. The smaller hinge loses at most \(.25\cdot .002\cdot 2\cdot 2=.002\), whereas
\[
 (1+2z^2)(r_0-.896/2.5947)+.25(.155-E(u-1.55)^2)>.008 .
\]
To verify, substitute (54.1) and \(E(u-1.55)^2\le (.382-D)^2+V\). The expression is affine in \(1+2z^2\in[1,3]\); at each endpoint it is concave on the triangle \(0\le V\le .8D,\ .027D+.035V\le.00525\). The vertices have \(D=0,.00525/.055,.00525/.027\), respectively, with \(V=0,.8D,0\). Thus the new polar integrand is strictly positive while its integral must be nonpositive. Finally a short pole at most 1.22 would force
\[
 T_e\ge \frac{.70626}{.4598}\frac{2(1.22)\varphi(1.22)}{2\Phi(1.22)-1}>.913
 >1/(2-.896),
\]
contrary to G53's coordinate bound. Here \(j_1(\tau_{1,2})<.4598\). This proves the support assertion.

### G54a. Sharpening to \(L<3.45\) under exactly G54's assumptions

In the preceding proof replace the hinge by \((3.062 z-1.162)_+^2\), valid if \(L\ge3.45\) because \(1/(3.45-.877)>.388\). Replace Rank R55's reference coefficients \(r_0=.896/2.5947\) and moment .155 by \(.3484,.159\), respectively. Then the comparison gains
\[
 (1+2z^2)(r_0-.3484)+.25[.159-E(u-1.55)^2]>.00018
\]
using the same three vertices and (54.1). The reference pressure remains .896, so sign comparison is unchanged; there is no hinge loss. Use \(\lambda=.25\) and the following new truncated polynomial in the coordinate test \(-X Q_*(X^2)\):
\[
 Q_*(y)=q_*(\min(y,5.76)),\qquad
 q_*(y)=.307-.0478 y+.00976y^2-.0007555 y^3 .
\]
Both \(q_*\) and \(q_*+2yq_*'\) have positive cubic Bernstein coefficients above .031 on \([0,5.76]\). The coordinate test is locally Lipschitz and the transition is treated as in Rank R55. Here are the pointwise polynomial details to verify the reference certificate at \(\mu=.896\). Put \(s=|X|,\ l=3.062,\ k=1.162,\ p=Q_*(s^2),\ p_1=p+2s^2Q_*'(s^2)\), with either choice of derivative at the transition. The worst-sign reference integrand is
\[
  A z^2-B z+C+\lambda(lz-k)_+^2,\quad
 A=2\cdot .3484+p_1,\quad B=s(1+.896p),\quad C=.3484-.159\lambda-p_1+s^2p.
\]
As in R47 let
\[
 D_0=4AC-B^2,\quad S=B-2Ak/l,\quad
 D_1=4(A+\lambda l^2)(C+\lambda k^2)-(B+2\lambda lk)^2.
\]
The minima of the Bernstein coefficients in the degrees indicated (ordinary powers of \(s-2.4\) beyond the cutoff) exceed the following bounds, by the coefficient formula given in G53 §3.

| polynomial | interval | degree | minimum exceeds |
|---|---|---:|---:|
| \(D_0\) | [0,.60] | 14 | .0066 |
| \(S\) | [.60,2.4] | 7 | .029 |
| \(D_1\) | [.60,1] | 14 | .012 |
| \(D_1\) | [1,1.5] | 14 | .072 |
| \(D_1\) | [1.5,1.85] | 14 | .011 |
| \(D_1\) | [1.85,2.15] | 14 | .019 |
| \(D_1\) | [2.15,2.4] | 14 | .265 |
| \(S\) | \([2.4,\infty)\) | 1 | 1.18 |
| \(D_1\) | \([2.4,\infty)\) | 2 | .011 |

The first line suffices before .60. After that \(S>0\) makes the integrand decreasing on \(0\le z\le k/l\), and \(D_1>0\) makes it positive above the hinge. Thus the integral of the original coordinate certificate would be strictly positive, a contradiction. This gives \(1.22<u\le r<3.45\), independent of pressure-width methods or the corrected-cost estimate.


Audit: the nine exact polynomial rows in the refined polar reference certificate were separately reproduced. This is the rank-three support estimate under the high-hazard contact assumptions, not a cost exclusion on its own.
