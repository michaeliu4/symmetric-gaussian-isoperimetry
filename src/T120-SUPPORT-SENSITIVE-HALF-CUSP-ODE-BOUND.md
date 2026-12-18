# T120. A support-sensitive ODE bound: finite half attainment forces pressure below .065 and rank at least 41

Retain B048's hypotheses and normalization; this is a necessary condition, not an exclusion of the remaining ranks. Put \(P(x)=I_\infty(\tfrac12+x), c=1/\sqrt\pi\), \(D=\tau_{78}-\tfrac12\), \(p=P(D)=j_7(\tfrac12+D)\). Use only \( .0742937<D<.0743,\ p>.5497335,\ c<.56419\) from that interface. Write \(b(x)=-P'_+(x)\), a nondecreasing right-continuous function; the positive multiplier \(b_0\) of a true finite winner at half (signed mean curvature \(H-u=-b_0\)) satisfies \(b_0\le b(0)\). The proof bounds \(b(0)\) itself, regardless of attainment. For \(0<x<D\) actual winners are smooth compact convex cores of rank \(r\ge8\), after splitting (G029 and B048 §1). At differentiability points of \(P\), their pressure is \(b=b(x)>0\). With \(U=E u\), \(a=1/U\), \(q=|A|^2\), B048's dilation formula yields
\[
 P''\le-3,\qquad
 b'(x)\ge (2-ba)/P(x)\quad\text{a.e.}
\]
Indeed \(ba\le3/(r+2)\le.3\), and \(P\le c\). The first inequality is distributional (or use concavity after adding \(1.5x^2\)); the second follows at twice differentiability points by the dilation upper support. The singular derivative of \(b\) is nonnegative.

## Sharp first-order use of the exterior tube

We keep the actual mean support in S10. Jensen on the curvature-weighted measure gives \(E\sum_i\kappa_i^2/(1+t\kappa_i)\le Q/(1+tQ/(U-b))\), \(Q=Eq\le1-ba\) by centered dilation. Use the latter bound in the increasing rational function and integrate against \(-t\); then Jensen for the exponential in the tube formula gives
\[
 \frac{.5-x}{P(x)}\ge
 \int_0^\infty e^{-t^2}
 \exp\!\left(-bt+\frac{ba}2t^2+\frac{1-ba}{a^2}R(at)\right)\,dt,
\quad R(z)=\log(1+z)-z+z^2/2.
\]
Here \(R(z)=\int_0^z s^2/(1+s)\,ds\ge z^3/[3(1+3z/4)]\), by Jensen with weight \(s^2\). Apply log-Jensen with weight \(e^{-t^2}\) and Jensen to \(1/(1+3at/4)\) with weight \(t^3e^{-t^2}\), whose mean \(t\) is \(3\sqrt\pi/4\). Since \(9\sqrt\pi/16<1\), we obtain
\[
 3b+3\sqrt\pi\log\!\left(\frac{(1-2x)c}{P(x)}\right)
 \ge a\left[\frac{3\sqrt\pi}4 b+\frac{1-ba}{1+9\sqrt\pi a/16}\right]
 \ge a\left[1.329 b+\frac{1-ba}{1+a}\right].                    \tag{120.1}
\]
In particular the right side strictly increases with \(a>0\), since it equals \(.329ba+(1+b)a/(1+a)\).

## Scalar barrier

Suppose \(b(0)\ge.065\). Integrating the initial curvature floor from zero and backwards from \(D\) yields
\[
 m=.56283-.065x-1.5x^2\ \le\ P(x)\ \le\
 M=.56419-.065x-1.5x^2;
\]
the lower constant follows from \(p+.065D+1.5D^2>.56284\). Set \(g=.065+3.49x,\ A_*=.24-.3x\). At each relevant point with \(b\le g\), (120.1) forces \(a<A_*\). Indeed at \(a=A_*\) the difference RHS minus LHS decreases in \(b\), and at \(b=g\) its product with \((1+A_*)m\) is at least
\[
 W=m\{A_*[1.329g(1+A_*)+1-gA_*]-3g(1+A_*)
      +5.317(1+A_*)(2x+2x^2+8x^3/3)\}
      -5.318(1+A_*)(.56419-m).
\]
This uses \(\log(1-2x)\le-2x-2x^2-8x^3/3\), \(\log(c/P)\le(.56419-m)/m\). The coefficients of \(W\) in ascending order are
\[
 .00238072797808,\ .19819223968748,\ -3.3715747128097,\
 8.130050181837,\ -20.709327364833\ldots,\ -21.46554435,\ 6.3804.
\]
Thus \(W''<0\) on \([0,.0743]\) by retaining just its constant and positive coefficients, and \(W(0)>.00238,\ W(.0743)>.00114\). This proves the claim. Consequently on \(b\le g\)
\[
 2-ab-3.49P\ge 2-A_*g-3.49M
 =6.282x^2-.59125x+.0153769>0
\]
by the negative discriminant. Hence \(b'>3.49\) a.e. on \(b\le g\). Since \(b-g\) has only nonnegative singular derivative and begins nonnegative, it cannot become negative: on any open interval of negativity it is increasing, with nonnegative right limit at the left endpoint. The negativity set is open by right continuity and absence of downward jumps. Integrating \(b\ge g\) gives the contradiction
\[
 c\ge P(0)\ge p+.065D+\tfrac{3.49}2 D^2>.564194.
\]

For a finite half winner B048 rules out multiplier zero. By (48.2) and monotonicity of modal densities its rank must be at least 41: \(\rho_{40}(\sqrt{39})/c=\sqrt\pi\,39^{19}\sqrt{39}\,e^{-19.5}/(2^{19}19!)>\exp(.065^2/2)\). For example square both sides, take \(\pi>3.14159\), and use \(\exp(39+.065^2)\le [\sum_{j=0}^{14} y^j/j! + y^{15}/(15!(1-y/16))]^{64}\) with \(y=(39+.065^2)/64\); the squared comparison has factor \(>1.000046\). The proof uses no rank search and the shape-dependent coefficient in (120.1) specifically requires the genuine even stable convex winner.

**Independent replay and audit.** Rank and the coordinator independently checked both Jensen steps, the sign of each directed logarithmic bound, the positive singular derivative in the pressure comparison, and the exact modal-density exclusion. The [rational replay](T120-half-cusp-polynomial-check.py) verifies the polynomial concavity and endpoint signs, the strict quadratic, the contradiction with the seven/eight anchor, and the rank-40 comparison. This strengthens B048 but leaves the high-rank, positive-pressure half scenario open.
