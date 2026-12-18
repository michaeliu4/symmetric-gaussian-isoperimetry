# T137. A discrete chord for the conjugate normal potential, without focal restrictions

Let \(s^2=q=\sum \kappa_i^2>0\) with \(\kappa_i\ge0\), write \(a_i=\kappa_i/s,\ x=\sum a_i^3\), and take the nodes \(\beta=(j+1)^{-1/2},\alpha=j^{-1/2}\) with \(\beta\le x\le\alpha\), \(j\ge1\). Define \(L_A=V_A^*\) as in T136, and write \(L_j\) for the conjugate with j equal positive curvatures \(s/\sqrt j\). If \(q\ge1/8\), or more generally if
\[
 j\ge2,\qquad q\ge\frac{j+1}{64j(j-1)^2},
\]
then for **all** \(p\in\mathbb R\), including inward slopes beyond mismatched primal cutoffs,
\[
 L_A(-p)\le \frac{\alpha-x}{\alpha-\beta}L_{j+1}(-p)
          + \frac{x-\beta}{\alpha-\beta}L_j(-p).                        \tag{137.1}
\]
The inequality is strict for \(p\ne0\) and \(\beta<x<\alpha\). For \(p\le0\) (outward), no lower bound on q is needed. By the same calculation the primal normal **product** has the upper chord for both signs, without any q restriction (R116). The conjugate statement is intended for R158's tangent formulation; R158's concavity runs in the opposite direction for a naive composition, so (137.1) is not by itself a comparison of the integrated signed widths.

## Extremizing spectrum

For completeness, fix \(x\) and maximize \(\prod_i\psi(-u a_i)\) with \(\sum a_i^2=1,\ \sum a_i^3=x,\ a_i\ge0,\ \psi(v)=(1+v)_+e^{-v}\), at a fixed real \(u\ne0\). A positive maximum exists if the given spectrum has positive product; zero product requires no comparison. Retain the positive coordinates of a maximizer. If not all equal, the two constraints have independent differentials there, so every positive coordinate is a root of
\[
 g(y)=-u^2/(1-uy)-c-dy=0
\]
for two multipliers c,d, by differentiating the logarithm and dividing by y. The function g is strictly concave on the common positive domain. Thus there are two roots, and \(g'\) is strictly positive at the smaller. If that root repeats, opposite variations of two such coordinates give a tangent direction on which the constrained second variation of the logarithm is positive (the diagonal is \(y g'(y)\)), impossible. Thus the maximizing positive spectrum consists of j copies of A and one B, where
\[
 0<B<A,\qquad jA^2+B^2=1,\quad jA^3+B^3=x.
\]
Indeed as \(B\) increases from 0 to \((j+1)^{-1/2}\), x decreases strictly between the stated two nodes. At nodes use the equal spectrum or its zero-padded limit. The needed coordinate count is always available by \(\sum a_i^3\ge(\#i)^{-1/2}\).

## Curvature of the extremal value

In \(L_A(-p)\) write \(u=-st\). By the preceding argument we may bound from above, for \(x\in(\beta,\alpha)\), by the value
\[
 \ell(x)=\max_{u<1/A}
 \left\{\frac{pu}{s}-\frac{u^2}{2q}
       +j[uA+\log(1-uA)]+uB+\log(1-uB)\right\}.
\]
The optimizer is unique by strict concavity, has the sign of p, and is smooth in x. The value extends continuously to either endpoint: the maximizing u remain bounded because the objective is at least zero there (test u=0) and at most \(|p||u|/s-u^2/(2q)\); the logarithm prevents a collision with a finite cutoff. Set
\[
 h=1-uA,\quad R=1-uB,\quad r=B/A,\quad X=R+h+hR,\quad
 Y=rR-jh=r(1-r)-(j-r^2)h,\quad S=jA^2R^2+B^2h^2+h^2R^2/q .
\]
Primes denote derivatives in x. Differentiation gives
\[
 A'=\frac1{3jA(A-B)},\quad B'=-\frac1{3B(A-B)},\quad
 \ell'=-\frac{u^3}{3hR},\quad u'=-\frac{u^2 X}{3S},
\]
\[
 \ell''=\frac{u^4}{9h^2R^2}
       \left[\frac{X^2}{S}-\frac{BR-jAh}{jAB(A-B)}\right].
\]
Thus for \(p\ne0\), its sign is that of
\[
 j r(1-r)(X^2-R^2)+j(j-r^2)hR^2
           -Yh^2\left[r^2+\frac{(j+r^2)R^2}{q}\right].                \tag{137.2}
\]
This is positive if \(Y\le0\), covering all \(p<0\). If \(Y>0\), then \(0<h<R\); the first term strictly dominates \(Yh^2r^2\). For the second use
\[
 Yh\le\frac{r^2(1-r)^2}{4(j-r^2)}.
\]
It suffices that \(q\ge(j+r^2)r^2(1-r)^2/[4j(j-r^2)^2]\). For j=1 this is at most \(1/8\) since \(r/(1+r)\le1/2\); for \(j\ge2\) use \(r(1-r)\le1/4\). This proves (137.1).

The corresponding product check at fixed u is even shorter. On the positive domain its second derivative divided by its value is
\[
 \frac{u^4}{9h^2R^2}\left[u^2-\frac{BR-jAh}{jAB(A-B)}\right].
\]
The bracket has the sign of
\[
 (j-1)r(1-r)+[j-r^2-2jr(1-r)]h+jr(1-r)h^2,
\]
positive for every \(0<r<1,\ h>0\), since \(j-r^2-2jr(1-r)\ge(1-r)^2\). If a cutoff occurs as x increases, the product decreases to zero there and continues as zero, preserving convexity.

**Integrated consequence and review.** The primal arithmetic chord holds even when the right-most rank node's product has already cut off. The convex function obtained on the positive domain is decreasing to zero at that x-endpoint and continues as zero; if the entire domain has cut off the claim is trivial. At an exact x-node, the positive maximizer must be equal, since any nonuniform positive maximizer is confined to a strict rank interval by its one-small curvature form. Consequently pointwise arithmetic interpolation gives the exact full signed tube comparison after integration with *any nonnegative weights* for which the integrals converge. It is not a consequence of composing the conjugate chord with R158. The coordinator cold-read the Lagrange reduction, both second derivatives, the sign estimates and the cutoff extension. No comparison at varying normal norm s or integrated knot sign follows.
