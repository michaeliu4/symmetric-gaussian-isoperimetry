# R077. Uniform long-pole bounds at ranks five and six

Under [R075's](R075-RANK-FOUR-SUPPORT-AT-DISK-CONTACT.md) smooth compact convex centrally symmetric ordinary even-stable stationary hypotheses, without any mass restriction, these are the strict upper bounds on \(L=\max|x|\):

| rank \(n\) | pressure range \([\mu_-,\mu_+]\) | \(L_0\) | \(y_0,b_0\) | \(U\) bracket |
|---|---|---:|---|---|
| 5 | [.73,.77] | 6 | .119, 2.44 | [2.094,2.422] |
| 5 | [.77,.817] | 5.1 | .153, 2.371 | [2.273,2.45] |
| 6 | [.707,.756] | 6.5 | .126, 2.332 | [2.425,2.646] |

Indeed with \(d=n-1,\ b=3-Eq,\ y=\lambda_{\min}(E\nu\nu^t)\), R53's bound becomes
\[
 1-df(y)-f(1-dy)\le2/b\le
 [y+\sqrt{y^2+4y(1-y)/\mu_-^2}]/(1+2y),\qquad f(y)=y^2/(1+2y).
\]
Thus \((2+y-ndy^2)^2-(3-2dy)^2(y^2+4y(1-y)/\mu_-^2)\le0\). Its ascending coefficients at \(y_0-z\) exceed, row by row,
\[
(.010,12.54,111.94,444,816),\quad(.007,7.47,61.23,277,767),\quad(.0054,9.30,92.61,473,1600).
\]
Consequently \(y>y_0,\ b<b_0,\ (n+2)\mu/b\le U\le R_n(\mu)\), giving the listed brackets. As a simpler backup at \(\mu\ge.77,\ n=5\), \(L^2y\le Eu^2\le6\) already gives \(L<6.27\).

Centered dilation and \(dq\ge(u-\mu)^2\) imply \(E(u-c)^2<v\) using the next table: as \(2U(U-\mu_+)>d\), the degree-four Bernstein coefficients on the respective \(U\) brackets of
\[
 (2d+U^2)[v-(U-c)^2]-dU^2+d\mu_+U+U^2(U-\mu_+)^2
\]
are respectively above .0788, .0140, .1044.

| row | \(c,v\) | \(\eta\) | \(\lambda\) | \(a_1,a_2,a_3\) | lower endpoint, four coefficient minima exceed | upper endpoint, same |
|---|---|---:|---:|---|---|---|
| 1 | 2, .29 | .189 | .108 | .130, .127, .57 | .0046, 1.49, .327, .113 | .096, 1.37, .986, .114 |
| 2 | 2.06, .22 | .230 | .140 | .141, .146, .44 | .026, .222, .260, .040 | .104, .078, .986, .041 |
| 3 | 2.2, .30 | .172 | .114 | .123, .129, .59 | .058, 1.46, .729, .172 | .136, 1.27, 1.785, .173 |

If \(L\ge L_0\), R47's rolling support bound gives \((u-c)^2\ge(lz-k)_+^2\) with \(l=L_0-\eta,\ k=c-\eta\); here \(\eta<1/(L_0-\mu_-)\) and the bound is increasing in L for \(z\ge k/l\). Apply [R075](R075-RANK-FOUR-SUPPORT-AT-DISK-CONTACT.md) with \(r_0=\mu/b_0,\ Q(y)=a_1+a_2/(1+a_3y)\) and the listed parameters. For precision the last columns are, in order, minima lower bounds for the coefficients of \(4AC-B^2\) in Bernstein basis on \([0,.58]\), \(lB-2kA\) in powers of \(s-.58\), the combined discriminant \(4(A+\lambda l^2R^2)(C+\lambda k^2R^2)-(B+2\lambda lkR^2)^2\) in Bernstein basis on \([.58,1.6]\), and this last polynomial in powers of \(s-1.6\). All four polynomials use the R70 scaled convention \(R=1+a_3 s^2\). Thus R69's affinity and signed-test contradiction proves \(L<L_0\). As before this is a support bound only, not a mass-departure exclusion.

**R71a.** For \(n=7,\ .704\le\mu\le2/\sqrt8\), the first R71 quartic at \(y=.135-z\) has coefficients greater than \((.0461,8.23,71.07,252,2782)\), so \(L^2<8/.135\) by the simple bound; in particular \(L<7.7\).

Two independent checks reproduced the three covariance quartics, the variance polynomials, all six endpoint quartets of polar coefficients, and the last rank-seven quartic, including all one-sided radius and pressure endpoints. These are support bounds; any sharper profile conclusion requires the separate disk-contact exclusion.

