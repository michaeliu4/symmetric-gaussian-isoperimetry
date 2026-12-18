# R53. A rank-four pressure exclusion down to .884, without a mass restriction

Suppose \(\partial K\subset\mathbb R^4\) is smooth, compact, convex, centrally symmetric and stationary with \(H=u-\mu\), \(u=x\cdot\nu\) in the **outward** orientation of \(K\); assume ordinary even volume-preserving stability and
\[
                   .884\le\mu\le 2/\sqrt5 .
\]
For \(m=1-\gamma(K)\) and \(P=P_\gamma(K)\), put \(W=P-\mu(m-.5)\). Then
\[
             B_4(\mu)-W<.00413,\qquad B_4(\mu)-B_2(\mu)>.00449 .
\]
In particular the exterior cannot be an ordinary minimizer even after splitting, since the rank-two exterior of the same mass has corrected cost at most \(B_2(\mu)\). This statement uses only the ordinary-stability inputs, not forced AC recovery.

**Moments.** Write \(E\) for normalized Gaussian boundary average, \(M=E\nu\nu^\top,\ T=Ex\nu^\top,\ b=3-E|A|^2,\ U=Eu,\ r=|x|,\ G=r^2-u^2,\ V=\operatorname{Var}u\), \(R=R_4(\mu)\). By Reflections R49 in opposite orientation \(T\succeq(\mu/b)(I+2M)\) and the least eigenvalue \(y\) of \(M\) satisfies
\[
 1-3f(y)-f(1-3y)\le 2/b\le
 \frac{y+\sqrt{y^2+4y(1-y)/.884^2}}{1+2y},\qquad f(t)=\frac{t^2}{1+2t}.
\]
Hence \(y>.2365\): otherwise
\[
 (2+y-12y^2)^2-(3-6y)^2[y^2+4y(1-y)/.884^2]\le0,
\]
but the ascending coefficients at \(y=.2365-z\) exceed \(.00014,3.96,19.45,80.05,292.27\). It follows that
\[
 b<2.4019,\quad \mu/U\le 2.4019/6,\quad 2.208<U\le R\le\sqrt5,\quad
 P\le2\rho_4(2)/U<.491 ,
\]
using the trace, \(Er^2=3+\mu U\) and the maximum of \(r\rho_4(r)\) as in R45. Thus
\[
 EG\le 3-(1-2.4019/6)\cdot2.208^2<.0764,\qquad
 V\le (.4019 U^2-.884 U)/2<.01641
\]
by centered dilation and evaluation at \(\sqrt5\), so \(E(u-2.15)^2<.024\).

**Two poles.** Initially \(L=\max r\le\sqrt{5/y}<4.60\) since \(L^2 M_e\le Eu^2\le Er^2\le5\) along a furthest unit direction \(e\). If \(L\ge3.5\), use (47.2) with \(\lambda=.39,\ r_0=\mu/2.4019,\ Q(s)=.3514-.0344s+.00249s^2\), replacing .067 by .024 and setting \((l,k)=(3.118,1.768)\). Indeed \(1/(3.5-.884)>.382\), so the rolling ball gives the requisite \((u-2.15)^2\ge(lz-k)_+^2\) as in R47. Both \(Q,Q_1\) are positive by discriminants. The lower bounds on the smallest coefficients in the R47 basis are

| polynomial | degree | interval and basis | \(\mu=.884\) | \(\mu=.895\) |
|---|---:|---|---:|---:|
|\(D_0\)|10|[0,.95], Bernstein|.031|.052|
|\(S\)|5|[.95,4.60], Bernstein|.081|.074|
|\(D_1\)|10|[.95,1.5], Bernstein|.126|.232|
|\(D_1\)|10|[1.5,2.4], Bernstein|.114|.213|
|\(D_1\)|10|\(s\ge2.4\), powers of \(s-2.4\)|.00011|.00011|

This is the same contradiction as in R47 and proves \(L<3.5\).

For the short pole use Reflections R55 §1 in dimension four with \(J_0(t)=F_4(\sqrt t)/(\sqrt t\,\rho_4(\sqrt t))\); the radial projection and monotonicity proofs there are unchanged, with \(s^3\) replacing \(s^2\) in its integral. Inradius at most 1.6 requires
\[
 T_e/U\ge g(1.6)J_0(3+.884\cdot2.208)>.39863\cdot.68650>.2736 .
\]
But \(M_e\le .2905\), so the coordinate Cauchy upper bound with \(\mu/U\le2.4019/6\) as in R51 is below .27183. Thus \(1.6<u\le r<3.5\).

**Kernel bound.** In Reflections (55.4) use \(\rho_4,F_4\) and replace 2 by 3 in \(D=r^2-3-\mu r=(r-R)(r+3/R)\) and in the factor \(r^2-3\) in \(a_0\), retaining \(2r-\mu=D'\) in \(b_0\). Indeed \((\log\rho_4)'=3/r-r\), and \(\operatorname{div}_{\Sigma,\gamma}x^\top=3-r^2+\mu u\), so the proof by integration of \((J/D)x^\top\) is identical. It yields
\[
 (B_4-W)/P=E G K_0,\quad
 K_0=a_0 u/(r+u)-b_0,\qquad
 a_0=\frac{1+(r^2-3)J/D}{r^2},\quad b_0=\frac{J(2r-\mu)}{rD^2},
\quad
 J=\frac{\rho_4(R)-\rho_4(r)+\mu(F_4(R)-F_4(r))}{\rho_4(r)}.
\]
Put \(j=J/(r-R)^2\) by continuity. Then
\[
 j=\int_0^1 (1-z)\Big(1+\frac{3}{R s}\Big)\frac{\rho_4(s)}{\rho_4(r)}\,dz,\qquad s=r+z(R-r).
\]
This follows directly by integrating \(J\rho_4(r)\) from the pressure maximum. Below \(R\), \(\rho_4(s)/\rho_4(r)\ge 1-.895z(R-r)\) and \(1+3/(Rs)\ge1.6\), giving \(j>.64\). Above \(R\), \(j\) increases in \(r\) as in R55 §3: the density ratio has logarithmic derivative at least \(.884z\) and the other factor has derivative at least \(-.272(1-z)\), since \(R>2.229\). The integral of \((1-z)[.884z-.272(1-z)]\) is positive and the ratio increases in \(z\). At fixed \(r=3.5\) the numerator of \(J\) decreases in \(\mu\), by differentiation. Thus \(j<3.664/(3.5-\sqrt5)^2<2.30\), since \(J(3.5,.884)=3.663497\ldots\) by R43's series.

If \(a_0<0\), \(K_0\le0\). Otherwise use \(u/(r+u)\le1/2\). With
\[
 B=r+3/R,\qquad N=2r(2r-\mu)-(r^2-3)D
\]
we need only prove \((.22r^2-1)B^2+jN>0\) for \(K_0<.11\). The following elementary estimates suffice:

* For \(r\le R\), \(N\ge4r^2-1.79r-.84>0\), because \((r^2-3)D\le.44(3+.895\cdot1.6-1.6^2)<.84\) if \(r^2\le3\), and is nonpositive otherwise. If \(.22r^2<1\), use \(B\le r+1.346\) and \(j>.64\). The polynomial \((.22r^2-1)(r+1.346)^2+.64(4r^2-1.79r-.84)\) has positive coefficients in \(r-1.6\), constant term above .39.
* For \(r\ge R\), \(N\ge N_0=-r^4+.884r^3+10r^2-4.475r-9\). On \([2.22,3.2]\) the latter is concave with both endpoints above 3. For \(3.2\le r\le3.5\) only \(N<0\) requires checking. Use \(B\ge r+1.341\) and \(j<2.30\). The polynomial \((.22r^2-1)(r+1.341)^2+2.30N_0\) is decreasing on this interval (all nonconstant coefficients at 3.2 are negative), with value above 6.77 at 3.5.

Consequently \(B_4-W<.491\cdot.0764\cdot.11<.00413\). Finally \(B_4(.884)-B_2(.884)>.00449\); the difference increases by \(m_4(.884)<.291<.30<m_2(.895)\). This proves the claim.


Audit: the quartic, ten exact rational polar rows, both pole comparisons, radial kernel and pressure margins were independently checked. B026 gives an optional stronger independent coefficient certificate for the kernel only.
