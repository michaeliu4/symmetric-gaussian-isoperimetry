# R208. The opposite two-point extremal and the joint price of curvature concentration

Assume R207's integer spectrum notation with \(c=\sum\alpha_i,\ x=\sum\alpha_i^3,\ \sum\alpha_i^2=1,\ V=\sum\alpha_i^4-x^2\). The cases \(x=1\) and \(cx=1\) are trivial: Cauchy forces all positive entries equal. Otherwise define T as the unique point of \((x,1)\) satisfying
\[
  x=T^3+\frac{(1-T^2)^2}{c-T},\qquad R=\frac{1-T^2}{c-T}=\frac{T-x}{cT-1}.
\]
For a nonzero largest entry \(t=\max\alpha_i\), Cauchy on the remaining entries gives \(x\ge t^3+(1-t^2)^2/(c-t)\). On \([x,1]\) this last function increases strictly: its derivative is \((3t-h)(t-h)\) with \(h=(1-t^2)/(c-t)<t\). Its value at x is below x, proving \(t\le T\). In particular \(R<x<T\). The formal two-level measure with one copy of T and \((c-T)/R\) copies of R has the same first three sums. Its occupancy is at most d, since at the largest feasible t for just c and the second sum, \(t=c/d+\sqrt{(1/d-c^2/d^2)(d-1)}\), the function is \(X_0(d,c)\ge x\) in R207 notation. Pad with zero mass-points to dimension d; the occupancies need not be integers.

## 1. A single upper payment for variance and hinge

Write
\[
 V^+=T^2(1-T^2)(T-R)^2=(T-x)(x-R),\qquad J=\sum_i\alpha_i(\alpha_i-x)g(\alpha_i).
\]
The following claims are **simultaneous**, with no aperture on the unknown individual curvatures:
\[
 V\le V^+,\qquad
 J\le J^+:=T(T-x)g(T)\quad\text{if }R\le.32,                    \tag{208.1}
\]
for T151's \(g(t)=2.4(t-.32)_+^3+10(t-.60)_+^3\) through .73, followed by \(g(.73)(t/.73)^2\). The first statement is immediate from
\[
 V^+-V=\sum_i\alpha_i(\alpha_i-R)^2(T-\alpha_i).
\]
For the second, \((u-x)g(u)/(u-R)^2\) is increasing on \(u>\max(x,.32)\). Indeed through .73 the log derivative of g is at least \(3/(u-.32)\), and above .73 use \(2/u+1/(u-x)-2/(u-R)\ge 2/u-1/(u-R)>0\) since \(2R\le.64\). Thus
\[
 (u-x)g(u)\le (T-x)g(T)\left(\frac{u-R}{T-R}\right)^2,\quad 0\le u\le T,
\]
also when \(u\le x\) by signs. Multiply by u and sum; the right side depends only on the three given moments and can therefore be evaluated on the formal two-level measure. This proves (208.1) without separately bounding a fourth moment or assuming that slots other than the largest are small.

## 2. Trapping the entire tube integral

For every real t, including both focal cutoffs,
\[
 \psi(tT)\psi(tR)^{(c-T)/R} \le P_\alpha(t)\le P_\beta(t),
\]
where \(\beta\) is R207's integer extremal. For the lower bound assume \(1+tT>0\) and interpolate \(\log\psi(tu)\) cubically at \(0,R,R,T\). The interpolant is below the function by \(f^{(4)}\le0\) and \(u(u-R)^2(u-T)\le0\); its sum is fixed by the moments. The left product is zero otherwise. In particular one can lower-bound \(4(1-Y_\alpha)-W s^4 V-bs^3\nu J\) for nonnegative weights by evaluating the tube term at \(\beta\) and **both** subtractions at \((T,R)\), when \(R\le.32\). These opposite extremals coincide at a single large spike with d−1 equal smaller entries, so no strict improvement is possible there.

## 3. Sharpening the surplus of R207

The estimate (207.1) can also be strengthened near that edge. Let p be the largest entry of \(\beta\), and for \(d\ge4\) put
\[
 m=(c-p)/(d-1),\quad H=1-p^2-(c-p)^2/(d-1),\qquad
 h_\pm=\left[m\pm\sqrt{\frac{d-4}{3(d-1)}H}\right]_+ .
\]
On \(-1/p<t<0\) use \(D(t)=(1+tp)(1+t h_-)^3\) instead. For \(t>0\) use \(D(t)=(1+tp)(1+t h_+)^3\) provided \(p\ge c/d+\sqrt{(1/d-c^2/d^2)(d-4)/4}\).

Indeed in the four-root motion the largest chosen entry \(u\) is the actual maximum, hence \(u\ge p\). The other three have mean in \([h_-(u),h_+(u)]\) by Cauchy on these three and the remaining d−4 entries; for d=4 this is equality. AM–GM bounds the four-factor product by \((1+tu)(1+t h_\pm(u))^3\). For the negative branch, \(h_-(u)\le u\), \(h_-'(u)\ge-1/3\) since \(H(u)\) decreases; the product is nonincreasing in u. For the positive branch the stated extra hypothesis gives \(h_+(u)\le u\) and \(h_+'(u)\le-1/3\) by differentiation (the threshold is exactly equality for the former, and for d=4 take equality of the slope). The product is again nonincreasing. The same lexicographic optimization as R207 works: if equality in the derivative bound cannot be excluded, first reduce its exponential multiplier by an arbitrary positive factor close to one, then take the limit. This refinement prices \(V-V_*\) only.

These reductions are independent of the ambient high-pressure estimates and do not assert a new profile interval.
