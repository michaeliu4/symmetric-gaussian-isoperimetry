# R075. Two pole bounds in rank four at a disk departure

Assume R53's smooth compact convex centrally symmetric stationary even-stable core hypotheses in dimension four. The following **circumradius** conclusions use only pressure:
\[
 .75\le\mu\le.80\ \Longrightarrow\ L<5.4;\qquad
 .80\le\mu\le.848\ \Longrightarrow\ L<5.
\]
If the **interior** mass m also satisfies \(m\ge.67438,\ P=j_2(m),\ \mu\le r_2(m)-1/r_2(m)\), then the **inradius** is greater than 1.38 on this entire pressure range. These estimates do not assert exclusion of such a departure.

**Long pole.** Use respectively the data columns below. First apply R53's rank-four quartic with the lower pressure endpoint \(\mu_-\) and \(y=y_0-z\). The coefficients listed are strict lower bounds, so as in R53 one has \(m_1>y_0,\ b< b_0,\ 6\mu/b\le U\le R_4(\mu)\) and hence the stated brackets. Here \(b=3-Eq\), not the pressure.

| input | [.75,.80] | [.80,.848] |
|---|---:|---:|
| \(y_0\) | .109 | .142 |
| five ascending lower coefficients | .00045, 18.38, 126.44, 341.29, 363 | .00371, 10.96, 78.94, 248.85, 332 |
| \(b_0\) | 2.573 | 2.502 |
| U bracket | [1.748,2.178] | [1.918,2.208] |
| center \(c\), moment loss v | 1.74, .25 | 1.8, .22 |
| \(l,k\) | 5.185, 1.525 | 4.762, 1.562 |
| \(\lambda\) | .145 | .162 |
| \(Q(y)=a_1+a_2/(1+a_3y)\) | .13, .12, .67 | .137, .128, .57 |

In both cases \(E(u-c)^2<v\). By R56's eliminated variance bound replace \(\mu\) by the upper endpoint \(\mu_+\), valid since \(2U(U-\mu_+)>3\). The degree-four Bernstein coefficients over the entire U bracket of
\[
 (6+U^2)[v-(U-c)^2]-3U^2+3\mu_+ U +U^2(U-\mu_+)^2
\]
exceed .0379 and .0495, respectively.

Supposing \(L\ge5.4\) or \(L\ge5\), respectively, the R47 rolling-ball lower radii at those thresholds exceed .215 and .238. This gives \((u-c)^2\ge(lz-k)_+^2\), since for \(z\ge k/l\) the lower expression \(Lz+(1-z)/(L-\mu_-)\) increases with L. Use [R072](R072-MODERATE-RANK-THREE-CIRCUMRADIUS.md) with \(r_0=\mu/b_0,\ R=1+a_3s^2,\ A=R^2(2r_0+Q_1),\ B=R^2s(1+\mu Q),\ C=R^2(r_0-\lambda v-Q_1+s^2Q)\), retaining \(Q_1=Q+2s^2 Q'(s^2)\). For its same four polynomial rows, split at .50 instead of .45 and retain the upper split 1.6. At the corresponding endpoints the least coefficients are greater than:

| data column and endpoint | \(4AC-B^2\) | \(lB-2kA\) | combined discriminant, Bernstein | same, powers |
|---|---:|---:|---:|---:|
| first, .75 | .00277 | .881 | .1599 | .240 |
| first, .80 | .0860 | .761 | .908 | .241 |
| second, .80 | .0691 | .217 | .652 | .127 |
| second, .848 | .1444 | .098 | 1.325 | .128 |

These suffice exactly as in R69 since \(Q_1\ge a_1-a_2/8>0\).

**Short pole under the extra disk-contact hypotheses.** Use Stability S63–64 directly with \(p=P/m\), \(P=r_2(m)(1-m),\ r_2(m)=\sqrt{-2\log(1-m)}\). Then \(p\le p(.67438)<.724\) by monotonicity. For \(.83\le\mu\le.848\) use also \(p\le p_0(\mu)=R/(e^{R^2/2}-1)\), \(R-1/R=\mu\), from S63. This last function is convex there and bounded above by the chord joining \((.83,.724)\) to \((.848,.710)\), since its endpoint values are below .7237 and .7098 respectively. These elementary estimates follow e.g. by exponential Taylor through degree 14 with the tail bounded by twice the next term, using \(e^{1.499^2/2}>1/(1-.67438)\) for the first .724 bound. In S64 notation, the ten-degree polynomial
\[
 4Q_0(Y)F_0(Y)-[\mu P_0(Y)+p M_0(Y)]^2
\]
has every Bernstein coefficient on \([0,1.905]\) greater than .0129 for \((\mu,p)=(.83,.724)\), and greater than .034 for \((.848,.710)\). Positivity follows throughout by monotonicity below .83 and concavity on the chord thereafter. Since \(1.38^2<1.905\), S63's coordinate test proves the inradius bound. This last argument holds in arbitrary ranks satisfying its contact and stationarity assumptions.
Independent check: all two pressure-strip covariance quartics, variance bounds, four polar polynomial rows at each of the four pressure endpoints, and both rank-independent short-support rows were reproduced in exact arithmetic. No conclusion on disk departures unless combined with a cost comparison.

