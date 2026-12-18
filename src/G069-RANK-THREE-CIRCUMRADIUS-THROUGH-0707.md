# G69. Rank-three support through pressure .707, retaining the covariance denominator

Assume a smooth compact convex centrally symmetric stationary core in ambient rank three, evenly volume-stable, \(H=u-\mu\), \(.707\le\mu\le.77\). Then
\[
                               L=\max |x|<4.6 .
\]
Neither a contact hypothesis nor a free dimension is needed. This continues [R072a](R072-MODERATE-RANK-THREE-CIRCUMRADIUS.md) and supports the disk comparison below pressure .77. It is a radius estimate, not by itself a classification.

Use \(q=|A|^2,\ U=Eu,\ V=\operatorname{Var}u,\ r_0=\mu/(3-Eq)\). By the R27/R47 trace and coordinate inequalities and the centered dilation bound,
\[
 U\ge5r_0,\qquad E[x_e\nu_e]\ge r_0(1+2E\nu_e^2),\qquad
 V\le V_*(U,\mu)=\frac{1-(U(U-\mu)-1)^2}{4+U^2}
\]
for each unit axis \(e\), with the positive denominator \(3-Eq\) as in R47. In particular \(U\le R_3(\mu)<1.86\) by the first radial moment, and \(3-Eq\le 3-\frac12[(U-\mu)^2+V]\) by \(2q\ge H^2\). Starting at \(U\ge5\mu/3\), this gives \(3-Eq\le3-2\mu^2/9<2.89\), hence \(U\ge5\mu/2.89>1.22\). Reinsertion gives \(3-Eq<2.87\), so \(r_0>.245\).

The useful **joint** bound is
\[
 r_0-.2 E(u-1.22)^2\ge r_*:=.221+.15(\mu-.707).                \tag{69.1}
\]
Take \(a=2.67\) and use \(1/z\ge2/a-z/a^2\) on the denominator above. It suffices to prove
\[
 \mu[2/a-3/a^2+(U-\mu)^2/(2a^2)]
 -.2(U-1.22)^2 +[\mu/(2a^2)-.2]V_*(U,\mu)-r_*>0.
\]
Here the coefficient of \(V_*\) is negative. At fixed \(U\) the expression increases with \(\mu\): on the rectangle \(1.22\le U\le1.86,\ .707\le\mu\le.77\),
\(V_*>-.05,\ \partial_\mu V_*<.6\) by the displayed formula and \(2U/(4+U^2)\le1/2\).
The derivative is therefore at least
\(2/a-3/a^2-(.77^2+.05)/(2a^2)-.2\cdot.6-.15>0\).
At \(\mu=.707\) multiply by \(4+U^2\): the degree-four Bernstein coefficients on \([1.22,1.86]\) are respectively greater than \(.003,.025,.025,.015,.009\). These numbers and those below use the elementary binomial convention of R47: for \(P(l+(h-l)x)=\sum_j c_j x^j\) the coefficient of index \(i\) at degree \(d\) is \(\sum_{j\le i} c_j\binom ij/\binom dj\).

Suppose \(L\ge4.6\) and let \(e\) be a longest pole. The rolling-ball bound in R47 gives
\[
 (u-1.22)^2\ge(l z-k)_+^2,\qquad z=|\nu_e|,\qquad
 l=4.344,\quad k=.964 .
\]
Indeed \(1/(4.6-.707)>.256\), and \(L z+(1-z)/(L-.707)\) increases for \(L\ge4.6\) and \(z\ge k/l\). By (69.1) and \(2r_0>.49\), for \(\lambda=.2\) we now have
\[
 E[r_*+.49 z^2-x_e\nu_e+\lambda(lz-k)_+^2]\le0 .
\]
Apply the R47 coordinate integration by parts to \(\varphi(X)=-XQ(X^2)\), \(X=x_e\), with
\[
 Q(y)=.118+.085/(1+.68y),\qquad Q_1=Q+2yQ'.
\]
Since \(Q>0\), the worst sign is \(X\nu_e\ge0\). Put \(s=|X|,\ y=s^2,\ R=1+.68y\), and
\[
 A=R^2(.49+Q_1),\quad B=R^2 s(1+\mu Q),\quad C=R^2(r_*-Q_1+yQ).
\]
Adding the zero-mean Stein test from R47 gives
\[
 E[(A z^2-Bz+C)/R^2+\lambda(lz-k)_+^2]\le0.
\]
But \(A>0\) since \(Q_1\ge.118-.085/8\), and the integrand is strictly positive by the following small polynomial check. Since the integrand is affine in \(\mu\), use only the two endpoints. Write
\(D_0=4AC-B^2,\ S=lB-2kA,\ D_1=4(A+\lambda l^2 R^2)(C+\lambda k^2 R^2)-(B+2\lambda lk R^2)^2\).
The smallest coefficients exceed the tabulated rational numbers:

| polynomial | degree | basis | .707 | .77 |
|---|---:|---|---:|---:|
| \(D_0\) | 10 | Bernstein on \([0,.36]\) | .0021 | .032 |
| \(S\) | 5 | powers of \(s-.36\) | .57 | .59 |
| \(D_1\) | 10 | Bernstein on \([.36,1.65]\) | .0013 | .25 |
| \(D_1\) | 10 | powers of \(s-1.65\) | .19 | .18 |

For \(s\le.36\) drop the hinge. For \(s\ge.36\), positivity of \(S\) means the expression is decreasing through \(0\le z\le k/l\), while \(D_1>0\) proves strict positivity on \(z\ge k/l\). This contradicts the last expectation. All decimal inputs here are exact rationals, and the support bound is independent of mass.

Independent check: support/rolling and joint-budget signs were reviewed; the variance quartic's smallest Bernstein coefficient exceeds .0030022324, and all eight polar row signs were reproduced exactly. This supplies a bounded support aperture, not the remaining pressure comparison below .78.
