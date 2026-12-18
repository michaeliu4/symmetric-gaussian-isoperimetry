# Three-dimensional positive-pressure support estimate

Internally reviewed circumradius estimate using the inball at a farthest pole and explicit polynomial signs. Used by [R55](R055-056-RANK-THREE-PRESSURE-AND-STRIP-RANGE.md). Later variants in the notes are additional working material and are not needed for the checked R55 conclusion.

## R47. A polar test bounds the circumradius throughout the three-dimensional high-pressure strip

Keep the compact convex hypotheses and notation of R45 but assume only \(19/20\le\mu\le1\). Then
\[
               m_1>.236,\qquad b<2.536,\quad U>1.873,\quad
               E(u-1.8)^2<.067,\qquad L:=\max |x|<3.1.               \tag{47.1}
\]
No additional Gaussian dimension or symmetry beyond central symmetry is required. The pole test below couples the rolling ball to the directional covariance budget; the support conclusion is substantially better than the crude bound from \(L^2m_1\le Eu^2\).

**Moments.** R49 as used in R45, with \(.987\) changed to \(.95\), forces
\[
 1-2f(m_1)-f(1-2m_1)\le2/b
 \le[m_1+\sqrt{m_1^2+4m_1(1-m_1)/.95^2}]/(1+2m_1).
\]
For \(0\le y\le.236\) this would imply
\[
 (2+y-6y^2)^2-(3-4y)^2[y^2+4y(1-y)/.95^2]\le0 .
\]
But substituting \(y=.236-z\) gives a polynomial whose ascending coefficients exceed \(.003,4.79,27.61,79.46,90.91\) respectively. Thus \(m_1>.236\), and \(b<2.536\) follows by monotonicity as in R45. In particular \(L\le2/\sqrt{m_1}<4.2\) and \(U\ge5\mu/b>1.873\).

For \(V=\operatorname{Var}u\) the centered dilation test gives \(2V\le(b-2)U^2-\mu U\), and \(H^2\le2q\) gives \(b\le3-\tfrac12[V+(U-\mu)^2]\). For \(U\le1.885\) use
\[
 V+(U-1.8)^2\le (.536 U^2-.95 U)/2+(U-1.8)^2<.065 .
\]
Otherwise eliminate \(b\) and use \(\mu\le .5072U\) to get
\[
 V\le\frac{U^2}{4+U^2}\big[2-(U-\mu)^2-2\mu/U\big]
 \le\frac{U^2}{4+U^2}\big[.9856-.4928^2U^2\big].
\]
Indeed the first bracket increases in \(\mu\) to the indicated cutoff since \(U-\mu>1/U\). Adding \((U-1.8)^2\) to the right side gives a decreasing function from \(U=1.885\) through 2: on \([1.885,1.95]\) its derivative is at most \(.27\cdot.123-.47\cdot2\cdot.4928^2\cdot1.885+.3<0\), and on \([1.95,2]\) it is at most \(.27\cdot.063-.487\cdot2\cdot.4928^2\cdot1.95+.4<0\). The initial value is below \(.065\), proving the stated conservative budget.
**The support at a long pole.** Suppose \(L\ge3.1\) and choose a unit vector \(e\) with \(Le\in\partial K\). Write \(X=x\cdot e,\ N=\nu\cdot e\). Since both principal curvatures are bounded by \(H=u-\mu\le L-\mu\), an interior ball of radius \(\eta=1/(L-\mu)\) rolls at this pole. Equivalently, along a great circle of normal directions starting at \(e\), the support \(h\) satisfies \(h''+h\ge\eta\) with \(h(0)=L,\ h'(0)=0\). Integration against the positive sine kernel and symmetry give \(u\ge L|N|+\eta(1-|N|)\). Here the positive principal curvatures for the support parametrization follow as in Stability S26: the least curvature is a nonnegative viscosity supersolution of \(D\kappa\le(1-q)\kappa-\mu\kappa^2\), and it is positive at a furthest point. In particular, writing \(z=|N|\),
\[
                   (u-1.8)^2\ge (2.64 z-1.34)_+^2.
\]
Only \(z\ge1.34/2.64>1/2\) needs checking: \(Lz+(1-z)/(L-.95)\) increases for \(L\ge3.1\), and \(1/(3.1-.95)>.46\).

**Polar certificate.** Set the odd test
\[
 \varphi(X)=-X Q(X^2),\quad Q(y)=.349-.035y+.00325y^2,\qquad \lambda=.35.
\]
Weighted integration by parts on the coordinate \(X\), using \(D X=-X+\mu N\), gives
\[
 E[(1-N^2)\varphi'(X)-(X-\mu N)\varphi(X)]=0.
\]
But, with \(r_0=\mu/2.536\), \(T\succeq(\mu/b)(I+2M)\) gives \(E[r_0(1+2N^2)-XN]\le0\). The support and moment estimates show
\[
 E\left[r_0(1+2N^2)-XN+
 (1-N^2)\varphi'(X)-(X-\mu N)\varphi(X)
 +\lambda\big((2.64z-1.34)_+^2-.067\big)\right]\le0.               \tag{47.2}
\]
In fact the integrand is strictly positive pointwise. Here is an elementary polynomial check. It is affine in \(\mu\), so only \(.95,1\) are needed. Since \(Q>0\), the worst sign is \(XN\ge0\). Put \(s=|X|\in[0,4.2],\ y=s^2,\ Q_1(y)=Q(y)+2y Q'(y)\). The expression becomes
\[
 A z^2-Bz+C+\lambda(lz-k)_+^2,\quad
 A=2r_0+Q_1(y),\quad B=s(1+\mu Q(y)),\quad C=r_0-.067\lambda-Q_1(y)+y Q(y),
 \quad (l,k)=(2.64,1.34).
\]
Here \(A>0\). For \(s\le.85\), drop the hinge and use \(D_0=4AC-B^2>0\). For \(s\ge.85\), \(S=B-2Ak/l>0\), so this convex expression is decreasing up to \(z=k/l\), and on \(z\ge k/l\) use
\[
          D_1=4(A+\lambda l^2)(C+\lambda k^2)-(B+2\lambda l k)^2>0 .
\]
For clarity the following table gives rational lower bounds for the **smallest coefficient**, using the indicated Bernstein or ordinary power basis. For a polynomial \(P\) of degree \(d\), the Bernstein coefficients on \([a,b]\) are
\[
 \sum_{j=0}^i \frac{\binom{i}{j}}{\binom{d}{j}}
               \frac{P^{(j)}(a)}{j!}(b-a)^j,\qquad 0\le i\le d .
\]
This identity follows by expanding the monomials in \((s-a)/(b-a)\). Thus the signs require only polynomial multiplication; all data are terminating decimals.

| polynomial | degree | interval and basis | \(\mu=.95\) | \(\mu=1\) |
|---|---:|---|---:|---:|
| \(D_0\) | 10 | \([0,.85]\), Bernstein | .009 | .099 |
| \(S\) | 5 | \([.85,4.2]\), Bernstein | .066 | .040 |
| \(D_1\) | 10 | \([.85,1.5]\), Bernstein | .018 | .334 |
| \(D_1\) | 10 | \([1.5,2.2]\), Bernstein | .043 | .339 |
| \(D_1\) | 10 | \(s\ge2.2\), powers of \(s-2.2\) | .00020 | .00020 |

This contradicts (47.2), proving the circumradius assertion. The support bound is a geometric estimate; it does not by itself rule out high-pressure three-dimensional minimizers or extend the conclusion of R46.

## R47a. A reserve polar test at \(\mu\ge.955\)

In R47, for \(.955\le\mu\le1\) the bound sharpens to
\[
 m_1>.2443,\quad b<2.530,\quad U>1.887,\quad E(u-1.8)^2<.062,\quad L<3 .
\]
Replace \(.95\) by \(.955\) in the first quartic and put \(y=.2443-z\); the ascending coefficients exceed \(.00048,4.39,25.24,75.31,90.17\), so the first three inequalities follow (\(2/(1-2f(.2443)-f(.5114))<2.52998\)). For \(U\le1.9\) one has
\[
 V+(U-1.8)^2\le(.53U^2-.955U)/2+(U-1.8)^2\le.0594 .
\]
For \(1.9\le U\le2\), eliminate \(b\) as before, using \(\mu\le.506U\) to get
\[
 V+(U-1.8)^2\le[U^2/(4+U^2)](.988-.494^2U^2)+(U-1.8)^2 .
\]
The right side starts below \(.06078\), and its derivative is at most
\(.27\cdot.108-.474\cdot2\cdot.494^2\cdot1.9+.4<0\).

Supposing \(L\ge3\), use \(1/(3-.955)>.488\) as in R47 to replace the polar hinge by \((2.512 z-1.312)_+^2\). In (47.2) set \(\lambda=.355,\ Q(y)=.3545-.0331y+.00285y^2,\ r_0=\mu/2.530\), and replace \(.067\) by \(.062\). With all other definitions unchanged and \((l,k)=(2.512,1.312)\), the lower bounds for the smallest coefficients are as follows:

| polynomial | degree | interval and basis | \(\mu=.955\) | \(\mu=1\) |
|---|---:|---|---:|---:|
| \(D_0\) | 10 | \([0,.85]\), Bernstein | .004 | .085 |
| \(S\) | 5 | \([.85,4.2]\), Bernstein | .027 | .003 |
| \(D_1\) | 10 | \([.85,1.4]\), Bernstein | .0037 | .274 |
| \(D_1\) | 10 | \([1.4,2.15]\), Bernstein | .006 | .263 |
| \(D_1\) | 10 | \(s\ge2.15\), powers of \(s-2.15\) | .000154 | .000154 |

The same contradiction proves the assertion.

