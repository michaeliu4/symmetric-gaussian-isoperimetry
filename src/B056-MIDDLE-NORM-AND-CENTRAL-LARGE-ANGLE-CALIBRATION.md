# B056. Middle-norm complement and central large-angle reserve for G125

We retain B055's scope and the G121 shifted spline, with \(a=1/\sqrt d\), \(d\ge78\), \(.9978\le s_*\le1\), \(.3326\le b/a\le.438\), \(b\le.05\), and \(4\le L\le4.04\). Allow \(p_*/c_*-1\le.05570a^2\). Then:
1. \(S-L(Y_{\rm new}-1)\ge0\) on \(1.2\le s\le1.65\), all \(0\le\alpha\le1\).
2. \(S-L(Y_{\rm new}-1)>.00273\) on \(.8\le s\le1.2\), \(.35\le\alpha\le1\). This is enough to pay a rank-subtraction term bounded above by .0025, as in G125.

These are scalar complementary ranges, not the whole prescribed half theorem. The small-s range \(s<.8\) and the independent geometric hypotheses must be handled elsewhere.

### Comparing the exact shifted score with T127

Let
\[
 \Xi_L=(1-s^2)H_T+.307 b^2
   -b\alpha s^2\left[\frac{1.015s h_T^2}{1-b\alpha s}+P_T\right]
   -L(Y_{\rm old}-1)
\]
on these ranges, where \(Y_{\rm old}\) is the original \(C=1.5\) signed tube of T127. If \(U\ge Y_{\rm old}\) is any positive scalar upper bound, then \(Y_{\rm new}-Y_{\rm old}\le .05969a^2 U\), by B055's pointwise normalization comparison. Here \(R a\le1.00282,\ f_*∈[.80423,.805]\), and the one-sided pressure and radius relations supplied by B038 and the median bounds in G121/G122 give \(b/a\ge.3326\) in the intended setting.

On \(1.2\le s\le1.65\), the original S98k supersolutions give \(U<.913\). To verify that extra bound, in the exact S98k Chebyshev polynomials substitute \(b/.06454=(.05/.06454)t,\ t\in[0,1]\); the minima of the normalized coefficients of \(.999-U\) on the three intervals \(s\in[1.2,1.35],[1.35,1.5],[1.5,1.65]\), compactified by \(s/(1+s)\), exceed .086742 (low-angle rows) and .092065 (high-angle rows). Therefore \(Y_{\rm new}<1\) and we may use \(L=4\). As in B055 \(H_G\le H_T\) and \(P_G\le P_T+.000942\). Also \(h_G\le h_T\), so old factor 1.015 in the curvature term more than pays the increase .000942 in \(P\). The centered price less the original .307 \(b^2\) is at least
\[
 a^2\left[\frac{.3326\, .80423(1.75-.80423)}{1.00282}-.307(.3326)^2\right]>.218308a^2,
\]
because \(f\ge.875\) and the lower quadratic increases for \(.3326\le b/a\le.438\). This exceeds the change in the signed weight, \(4(.05969)(.913)a^2<.2180 a^2\). The original T127 sign thus suffices.

For the central high angles the following rough transfer is sufficient. When \(.8\le s\le s_*\), \(h_G-h_T\ge-.000583\) and \(k_G-k_T\le.002263\), by the explicit spline and \(1-s_*\le.0022\). When \(s_*\le s\le1\), \(h_G-h_T\ge-.00176,\ k_G-k_T\le.000594\), and \(1-s^2\le.0044\). Thus on the whole central range the change in the radial term is at least \(-.0014\) (above 1 it is favorable as in B055). Also \(h_G\le h_T+.003,\ P_G\le P_T+.000942\), and \(h_T\ge1.123\), so the factor \(1.015\) again pays the whole curvature/pressure change:
\[
 s h_G^2/(1-b\alpha s)+P_G\le1.015s h_T^2/(1-b\alpha s)+P_T.
\]
Now \(f\ge.735\) gives \(2f_*f-f_*^2\ge.805(1.47-.805)=.535325\). Therefore
\[
 \frac bR(2f_*f-f_*^2)-.307 b^2\ge
 a^2\big[.3326\cdot.535325/1.00282-.307(.3326)^2\big]>.143587 a^2 .
\]
S98k's high-angle supersolution gives \(Y_{\rm old}<1.2\) throughout the central range (its normalized coefficient minimum for \(1.2-U\) exceeds .0951 after the same b substitution). Thus the weight change less this centered reserve costs at most
\[
 [4.04(.05969)(1.2)-.143587]/78<.00187 .
\]
It suffices that \(\Xi_L\ge.006\) for \(L=4,4.04\), since it is affine in L. No angular term from G125 has been charged yet.

### Two scalar checks for the central reserve

Put \(p=1+s^2,\ v=s^2/p,\ F=\sqrt{2/p}\), and use the rational upper \(F_u=1-(s-1)/2+(s-1)^2/8+(s-1)^3/16\) from V87. The pressure parameter ranges over the entire interval \(0\le b\le.05\) below.

* For \(.35\le\alpha\le.6\), take the V87 global degree-four ODE supersolution \(Y\le F+\sum f_i\alpha^{2-i}b^i+\sum J_i\alpha^{4-i}b^i+\sum m_i\alpha^{6-i}b^i\) before the central upper bounds on individual \(J_i\) are taken. Its affine coefficient of \(F\) is positive (multiply by \(p^6\)); replace \(F\) by \(F_u\). Multiplying \(\Xi_L-.006\) with this upper comparison by \(p^6(1-b\alpha s)\) yields a polynomial of degrees at most \((18,7,7)\) in \(s,\alpha,b\). Use s endpoints \(.8,.9,1,1.03,1.1,1.2\) and α endpoints \(.35,.45,.55,.6\). For both L endpoints all normalized Bernstein coefficients are positive, minimum \(>.34232\). The positivity tests for the affine coefficient of F use the same boxes.
* For \(.6\le\alpha\le1\), apply R148 with its R153 repair: the normalized saving .53 for \(s^2/(1+s^2)\le5/8\) scales under the stronger \(C=1.5\) tilt by at least \((1-1.5\lambda)/(1-\lambda)>.976\) for \(\lambda=\sqrt\pi b/2,\ b\le.05\). Use saving .517 and the normalized R147 endpoint coefficients. In absolute scale this gives the corrected bound
\[
 Y_{\rm old}\le F\left[1+\frac{.501 b^2}{p}
       -\frac{.987\,s^3\alpha b}{p^2}
       +v^2(.087-.517/p)\alpha^2\right]
       -\frac{1.49505 b^2}{p}+\frac{1.0035 s^3\alpha b}{p^2}.
\]
The bracket is positive. Replace F by \(F_u\), multiply the comparison by \(p^3(1-b\alpha s)\), and use s endpoints \(.8,.9,1,1.03,1.1,1.14,1.17,1.2\) and α endpoints \(.6,.7,.8,1\). All coefficients are positive for both L endpoints, with minimum \(>.0086735\).

These are directed exact rational checks. For reproduction, for a monomial \(s^i\) on \([l,h]\) of degree n use coefficient \(\sum_{v=0}^{\min(i,j)}\binom iv l^{i-v}(h-l)^v\binom jv/\binom nv\) at index j, and take the tensor product in \(\alpha,b\) as well. In particular do **not** omit powers above the coefficient index on shifted intervals. Combining \(.006-.0014-.00187\) leaves a uniform reserve \(>.00273\) in the stated central large-angle domain.
