# B049. Curved support barrier: half-profile pressure below .06454

This sharpens the numerical aperture of [T120](T120-SUPPORT-SENSITIVE-HALF-CUSP-ODE-BOUND.md) without changing its geometric mechanism. Under the same hypotheses, even without finite attainment, the right pressure of the dimension-free symmetric Gaussian profile at one half satisfies \(b(0)<.06454\). A finite dimension-free half winner would have strictly positive pressure below this number. Combined with the two-sided width estimate [T121](T121-EXTERIOR-TO-INWARD-WIDTH-RANK-LOWER-BOUND.md) alone, its effective rank would be at least 76, not a prescribed-ambient restriction. Neither assertion rules out every finite winner.

Put \(c=\pi^{-1/2}\), \(D=\tau_{78}-1/2\), \(p=I_\infty(\frac12+D)\). Write \(P(x)=I_\infty(\frac12+x)\) and \(b=-P'_+\). Suppose \(b(0)\ge B=.06454\). From T120, \(P''\le-3\) on \(0<x<D\) in the barrier sense. Fix directed constants \(c_-\le c\le c_+\), \(D_0\le D\le D_1\), \(p_0\le p\) as in the attached replay. Integrating from the endpoints gives
\[
 L=p_0+B D_0+\tfrac32 D_0^2-Bx-\tfrac32x^2
 \le P(x)\le c_+-Bx-\tfrac32x^2=M.
\]
In T120's notation \(a=1/U\), the exterior-normal inequality (120.1) gives at every differentiability mass with \(0<x<D\)
\[
 a\left(.329\,b+\frac{1+b}{1+a}\right)
        \le 3b+\frac{3}{c}\log((1-2x)c/P(x)).
\]
The left side is increasing in a. On the set \(b\le g(x)\), where
\[
 g(x)=B+3.5165x-.4875x^2+3.5x^3,\qquad
 y=2-.0001-g'M,\qquad A_*=y/g,
\]
we claim \(a<A_*\). The replay proves \(y>0\), \(g>y\) and \(g'>0\) on the entire interval. At \(a=A_*\in(0,1)\), the difference of the two sides decreases in \(b\). It suffices to verify the difference at \(b=g\), using the upper bound 
\[
 {\cal L} = -\frac{3}{c_+}\sum_{k=1}^6(2x)^k/k
             +\frac{3}{c_-}(z-z^2/2+z^3/3),
        \qquad z=(c_+-L)/L\ge0
\]
for the logarithmic term. The first bound is the truncated negative log series. The second follows by integrating the elementary inequality \((1+z)^{-1}\le 1-z+z^2\) for \(z\ge0\). The sign-specific constants \(c_+\) and \(c_-\) make both estimates outward. Thus the sufficient comparison is
\[
 .329\,y+\frac{(1+g)y}{g+y}-3g-{\cal L}>0.
\]
Multiplication by the positive \((g+y)L^3\) gives a polynomial of degree 16. The [fixed rational check](B049-curved-half-pressure-check.py) certifies every Bernstein coefficient on the *single* interval \([0,D_1]\) positive, with minimum \(>9.03\cdot10^{-5}\); no search over bodies, curvature configurations, or rank is used.

On \(b\le g\), including a.e. on every negative interval for \(b-g\), the dilation curvature inequality now gives
\[
 b'\ge (2-ba)/P > (2-y)/M=g'+.0001/M .
\]
As in T120 the singular derivative of \(b\) is nonnegative and \(b(0)\ge g(0)\). Thus \(b\ge g\), so \(P(0)\ge p+\int_0^D g(x)\,dx>c\); the rational margin is \(>3.6999\cdot10^{-6}\). This contradiction proves the pressure bound. T121 with \(v_0=.854\) then requires \(p_r/c\le\exp(B^2/(2\cdot1.854))\); the replay verifies that rank 75 already violates it, and modal density monotonicity excludes every lower rank. The improvement remains a one-sided necessary condition on the finite half alternative.


**Internal review.** Transport independently cold-read the pressure-barrier argument and reproduced the directed degree-16 polynomial signs and width arithmetic. The finite-list refinement [S98f](S098F-FINITE-CURVATURE-LIST-HALF-WIDTH.md) subsequently uses this same pressure bound to raise the effective rank floor to 79.
