# T128. A global rational supersolution closing T127 at s≥1.65

Use exactly T127 (127.1), \(p=1+s^2,\ B=.06454\). This proves its high side with no chamber enumeration, quadrature, curvature aperture, or curvature-tail input. All decimal numbers used in polynomial identities are exact rationals.

## One comparison function, all pressures and principal fractions

With \(Q_i\) given by their ascending coefficients below, put \(Q=(1-\alpha) Q_0+\alpha Q_1,\ Z=Q/p^4\).
~~~
Q0 = [1.4143,.382,2.244,9.57,-6.048,9.310,-1.065,1.668,.001]
Q1 = [1.4143,.001,5.210,-.733,4.303,3.643,-.478,1.736,.001]
~~~
Claim \(Y_\alpha(s)\le Z\) for **all** \(s\ge0,\ 0\le b\le B,\ 0\le\alpha\le1\).
Use T53 / V46 §2:
\[
 {\cal R}(Z)=Z+\left(\frac ps-\frac{2\alpha^2s}{p^2}
       +\frac{\alpha b(s^2-1)}p\right)Z'
    -\frac{\alpha^2s^2}p Z''+
       \left(\frac{2\alpha b s}{p^2}+\frac{b^2}p\right)(Z-1.5).
\]
Here \({\cal R}(Y)=0\). At \(s=0\),
\(Y=\sqrt2 e^{b^2/2}-1.5 b^2\int_0^1 e^{(1-y^2)b^2/2}dy\le\sqrt2<1.4143\)
(e.g. \(e^x-1\le x e^x\)); at infinity \(Y\to0\) by dominated convergence whereas \(Z\to.001\). As \({\cal R}(Z)>0\) from the sign check below, an interior positive maximum of \(Y-Z\) is impossible.

Set \(T=pQ'-8sQ,\ J=pT'-10sT,\ D=Q-1.5p^4\). The residual numerator is
\[
 s p^7 {\cal R}(Z)=p^3(sQ+T)-\alpha^2(2s^2 T+s^3J)
    +\alpha b s p[(s^2-1)T+2sD]+ b^2 s p^2 D.                \tag{128.1}
\]
Take Bernstein coefficients of degrees 3 in \(\alpha\), 2 in \(b/B\) on their unit intervals, then 15 in s on each specified bounded interval; in the last column instead use ordinary powers of \(s-2\). The minimum coefficients for each of the four \(\alpha\)-rows (minimum over all pressure indices and s indices) are bounded below as follows:
~~~
       [0,.5]    [.5,1]   [1,2]    [2,∞)
 i=0   .00142     .930     .241     .001
 i=1   .01148     .031     .545     .001
 i=2   .00194     .106    6.90      .001
 i=3   .001       .034     .254     .001
~~~
This verifies the strict residual sign.

## Scalar transfer

In (127.1) drop \(+.307 b^2\) and replace b by B in the negative term, also replacing \(\min(\alpha s,4)\) by \(\min(s,4)\); this lowers the expression since \(P>0\). Replacing Y by Z leaves an affine lower bound in \(\alpha\). At endpoints 0 and 1 the respective positive denominators \(p^4,\ w p^4\), \(w=1-B\min(s,4)\), leave numerators
\[
 N_0=V-4Q_0,\quad N_1=w(V-4Q_1)-B s^2 p^4(1.015s h^2+wP),\qquad
 V=p^4(4+(1-s^2)H_*).
\]
For the T127 h,k use \(h(1.65)=.943,\ k(1.65)=.137234976\), and on each consecutive interval starting at l use \(h=h(l)+d(s-l),\ k=k(l)-d^2(s-l)(1+.089(s+l)/2)\) with \(d=-.3,-.2,-.14,-.10,-.06,0\). The following are lower bounds on the minimum Bernstein coefficient of degree 14 on the bounded intervals, and on the minimum ordinary coefficient in powers of \(s-5\) through the actual degree on the last one:
~~~
       [1.65,2]   [2,2.5]  [2.5,3]   [3,4]   [4,5]   [5,∞)
 N0       .209       210     2538     16596   319664   .046
 N1       .254        30      437      3271    76458   .011
~~~
For independent arithmetic, for a degree-at-most-n polynomial f on [l,r] the normalized coefficient is
\([y^i](1+y)^n f((l+r y)/(1+y))/\binom ni\); in particular for \([0,1]\) just replace each monomial \(x^j\) by \(\binom ij/\binom nj\), zero for \(j>i\). This gives both sign tables by expansion without evaluating an integral. Hence (127.1) holds strictly on \(s\ge1.65\).
