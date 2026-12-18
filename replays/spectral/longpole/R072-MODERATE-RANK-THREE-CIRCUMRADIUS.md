# R072. A rational polar bound at moderate rank-three pressure

Under [R47's hypotheses](RANK-R047-POLAR-CIRCUMRADIUS.md), a smooth compact centrally symmetric convex even-stable stationary core of ambient rank three with \(.79\le\mu\le.896\) satisfies
\[
                  L=\max |x|<4.6 .
\]
This supports Stability's disk-departure work; by itself it is not a sharp cost estimate.

Use R47 with \(.79\) in place of \(.95\): the ascending coefficients of
\((2+y-6y^2)^2-(3-4y)^2(y^2+4y(1-y)/.79^2)\) at \(y=.108-z\) exceed \(.0048,22.8,108,191,122\), respectively. Thus \(m_1>.108,\ b=3-Eq<2.70,\ U=Eu\ge5\mu/b>1.46\). Also \(U\le R_3(\mu)<1.932\). We have
\[
 E(u-1.5)^2<.19 .
\]
Indeed R47 gives \(V=\operatorname{Var} u\le [1-(U(U-\mu)-1)^2]/(4+U^2)\). For \(U\le1.59\) retain only the numerator bound 1; for \(U\ge1.59\) bound by replacing \(\mu\) by .896. In the two ranges the polynomials
\[
 (4+U^2)[.19-(U-1.5)^2]-1
\]
with respectively zero or \((U(U-.896)-1)^2\) added have every degree-four Bernstein coefficient greater than .155 and .029 respectively on \([1.46,1.59]\), \([1.59,1.932]\).

Suppose \(L\ge4.6\). Along the longest pole R47 gives \(u\ge Lz+(1-z)/(L-\mu)\), \(z=|\nu_e|\), hence
\((u-1.5)^2\ge(4.338z-1.238)_+^2\); only \(z\ge1.238/4.338\) matters, where the lower expression is increasing in L. Use (47.2) with \(r_0=\mu/2.70,\ \lambda=.2\), moment budget .19, and
\[
 Q(y)=.135+.115/(1+.75y),\quad Q_1(y)=Q+2yQ',\quad
 l=4.338,\quad k=1.238 .
\]
For clarity, put \(s=|x_e|,\ y=s^2,\ R=1+.75 y\), and scale by \(R^2\):
\[
 A=R^2(2r_0+Q_1),\quad B=R^2 s(1+\mu Q),\quad
 C=R^2(r_0-.19\lambda-Q_1+yQ).
\]
Then \(A>0\) since \(Q_1\ge.135-.115/8\). At \(\mu=.79,.896\) respectively the following rational polynomial lower bounds for the smallest coefficients in the R47 conventions hold:

| polynomial | degree | basis | .79 | .896 |
|---|---:|---|---:|---:|
| \(4AC-B^2\) |10| Bernstein on \([0,.45]\) |.015|.160|
| \(l B-2 k A\) |5| powers of \(s-.45\) |.463|.269|
| \(4(A+\lambda l^2 R^2)(C+\lambda k^2 R^2)-(B+2\lambda l k R^2)^2\) |10| Bernstein on \([.45,1.6]\) |.182|1.579|
| same |10| powers of \(s-1.6\) |.378|.381|

The sign comparison of R47 therefore yields
\(A z^2-B z+C+\lambda R^2(lz-k)_+^2>0\) for all \(z,s\ge0\), first at the two endpoints and then by affinity in \(\mu\). As in (47.2), its expectation after division by \(R^2\) is nonpositive by using the odd coordinate test \(-x_e Q(x_e^2)\), a contradiction.

**R072a: continuation to .77.** On \([.77,.79]\) the same conclusion \(L<4.6\) holds. In the R69 quartic put \(.77\) in place of \(.79\) and \(y=.0995-z\): the five coefficients exceed .00236, 25.93, 121.26, 206.93, 127.94. Thus \(m_1>.0995,\ b<2.715,\ 1.418<U<1.864\). The analogous bound \(E(u-1.46)^2<.17\) follows by using
\((4+U^2)[.17-(U-1.46)^2]-1\) on \([1.418,1.48]\) and the same plus \((U(U-.79)-1)^2\) on \([1.48,1.864]\); their degree-four Bernstein coefficients exceed .0112 and .0503 respectively. The rolling bound now uses \(l=4.34,\ k=1.2\) since \(1/(4.6-.77)>.26\). Finally take \(r_0=\mu/2.715,\lambda=.22,\ Q(y)=.128+.115/(1+.75y)\), moment loss .17, and split at .42 instead of .45, keeping the upper split at 1.6. The four polynomial rows of R69 then have least coefficients greater than .0095, .371, .0736, .402 at pressure .77 and .0348, .336, .3596, .402 at pressure .79 respectively. This proves the extension.

Internal check: all exact arithmetic coefficient signs were recomputed, including both normal-moment quartics, both pairs of variance Bernstein bounds, and the four polar rows at each endpoint. The circumradius bound is standalone in the stated pressure strip; it does not exclude a disk-profile contact by itself.

