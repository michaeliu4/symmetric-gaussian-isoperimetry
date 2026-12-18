# G112. An explicit premium for support below the geometric-mean scale

Use G111. Suppose \(u\ge h\ge R/3,\ h\ge b_1,\ C_*\ge3-Eq,\ C_*\le3\). Set
\[
 L=(n+2)b_0/C_*,\qquad A=L\big(1-\tfrac12(C_*-2-b_0/R)\big).
\]
By R27, \(U\ge L\). Centered dilation gives \(2\operatorname{Var}(u)/U^2\le bD-b/U\le C_*-2-b_0/R\).
For \(x\ge1/3,\ \log x\ge x-1-(x-1)^2\) by differentiating and checking \(x=1/3,1\). Apply this at \(x=u/U\) and use the exponential tangent at zero: \(a=\exp(E\log u)\ge U(1-\operatorname{Var}(u)/U^2)\ge A\).

Take \(h<a_0<A\le R,\ k\ge0\). A sufficient one-variable test for a low-support correction is the following, only on \(h\le u\le a_0\), with \(J=d+(R+b_1)^2,\ \Delta=d-(u-b_1)(R+b_1)\):
\[
 4u(A-u)^2[\Delta^2+2d(A-u)^2/3]\ \ge\
 kJd(a_0-u)(R-u)^2(u+R)^2.                                    \tag{112.1}
\]
Then in (111.2) **add inside C's parentheses**
\[
                    \frac{k(a_0-u)(R-u)^2}{b_1u}.
\]
Indeed \(\log^2(u/a)\ge4z^2(1+2z^2/3)\), \(z=(u-a)/(u+a)\), by the power series of \(\operatorname{arctanh}\). The identity
\[
 J\left(1+\frac{(u-b_1)^2}{d}\right)=(u+R)^2+\frac{\Delta^2}d
\]
now leaves, beyond \(4(u-a)^2/J\), at least
\[
 \frac{4(u-a)^2}{Jd(u+R)^2}\left[\Delta^2+\frac{2d}3(u-a)^2\right]
\]
in \((1+q)\log^2(u/a)\). On \(u\le a_0\), use \(a\ge A\) and (112.1); otherwise the asserted correction is nonpositive. To divide by \(b_1\) in this argument, first use \(D-E(1/u)\ge E[(1+q)\log^2(u/a)]/b_1\) by nonnegativity of the full logarithmic energy; the correction need not itself integrate positively. The trace compensation is identical to G111. The cleared radial contribution from the entire reciprocal in G111 becomes
\[
 -C\,r^3(r+4)^{20}\left[1+\frac{k(a_0-u)(R-u)^2}{b_1}\right],
\]
still of low degree, independently of the actual pressure b inside a row. This is an analytic refinement, not a universal improvement for every support law.

**Internal review.** The coordinator checked the support ratio threshold for the log tangent, the geometric-mean floor from ordinary dilational stability, the squared Cauchy remainder, and the order of the positive-energy and pressure divisions. A conditional scalar test is established, not any new complete rank exclusion here.
