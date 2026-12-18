# B055. High-norm complement for the rank-matched fixed-half calibration

**Scope.** Let \(d\ge78,\ a=1/\sqrt d,\ s_*\in[.9978,1]\), and let \(b\le .05,\ b/a\ge.332\). Use the shifted spline \(h,k,H_*,P\) of G121 (the break at \(s_*\), with slope \(-.8\) until \(1.03\)), the unrounded centered price \(b(2f_*f-f_*^2)/R\), and the high-norm error \(-2.8b s(s-4)_+\). Use tilt \(\ell=1.5b\) and sphere pressure scale \(p_*=\rho_{d+1}(\operatorname{med}\chi_{d+1})\). We prove the G125 auxiliary inequality
\[
                 S-L(Y_{\rm new}-1)\ge0
        \quad\text{for }s\ge1.65,\quad 0\le\alpha\le1,\quad L\ge4 .
\]
No claim is made about the rank-subtraction term, the central comparison, or actual existence of L satisfying every part of G125. In the intended half setting B038 and G122–123 give the stated pressure range, but this is a scalar lemma.

### Cancelling the changed density scale

Let \(Y_{\rm old}\) be the T127 signed integral, with weight \(c_*+.75 b\operatorname{sgn}t\), \(c_*=\pi^{-1/2}\). Let \(Z=(1-\alpha)Q_0/p^4+\alpha Q_1/p^4\) be T128's global supersolution, \(p=1+s^2\). Changing just the constant weight to \(p_*\) gives
\[
 Y_{\rm new}\le Z\left(1+\frac{p_*/c_*-1}{1-.75b/c_*}\right)
             \le (1+.05966 a^2) Z .
\]
Indeed G122 gives \(\log(p_*/c_*)\le a^2/18+a^4/162\); \(e^u-1\le u/(1-u)\) gives \(p_*/c_*-1\le .05568a^2\) for \(d\ge78\). In this domain the exact signs below give \(Z\le.999\), so \(Y_{\rm new}\le1\). Thus \(L(1-Y_{\rm new})\ge4(1-Z)-.23864 a^2\). The retained centered score pays all this change:
\[
 \frac bR(2f_*f-f_*^2)
 \ge\frac{.332a^2}{1.00367}[\,2(.80423)(.875)-(.80423)^2\,]>.251a^2 .
\]
Here \(R/\sqrt d\le1.00367\), \(f_*\ge.80423\), \(f\ge.875\), and the tangent expression increases with \(f_*\le f\).

### Two angular endpoints

Write \(h_T,k_T,H_T,P_T\) for the unshifted T127 spline. For \(s\ge1.65\), \(e=1-s_*\in[0,.0022]\),
\[
 h_G=h_T-.8e,\qquad
 k_G-k_T=.2692(1/s_*-1)-.64\{I(1)-I(s_*)\}\in[-.000942,0],
 \quad I(s)=s+.0445s^2 .
\]
Indeed the magnitude of the negative shift is at most \((.64(1.089)-.2692)e\). In particular \(P_G\le P_T+.000942\) and \(H_G\le H_T+.000942s\). For \(s\le2.5\) the stronger \(H_G\le H_T\) follows from \(h_T\ge.738\) there and
\((H_G-H_T)/e\le-1.6h_T+.64e+.42776s<0\) if \(e>0\).

The centered bound above reduces the desired inequality to the nonnegativity of the affine lower bound
\[
 (1-s^2)(H_T+\epsilon s)+4(1-Z)
  -.05\alpha s^2\left[\frac{s h_T^2}{1-.05\min(s,4)}
                     +P_T+.000942\right]
  -.14s(s-4)_+ ,
\]
with \(\epsilon=0\) on \(s\le2.5\) and \(\epsilon=.000942\) above. All discarded corrections have the indicated sign; in the pressure bracket we used \(h_G^2\le h_T^2,\ b\le.05\), and \(\min(\alpha s,4)\le\min(s,4)\).

Let \(A=p^4[4+(1-s^2)(H_T+\epsilon s)-.14s(s-4)_+]\), \(w=1-.05\min(s,4)\). At the two endpoints, multiply by \(p^4\), respectively \(w p^4\). The numerators to check are
\[
 N_0=A-4Q_0,\qquad
 N_1=w(A-4Q_1)-.05s^2p^4[s h_T^2+w(P_T+.000942)] .
\]
For \(Z\le.999\), use \(Z_i^\#=.999p^4-Q_i\). With the T128 \(Q_0,Q_1\), start at \(h_T(1.65)=.943,\ k_T(1.65)=.137234976\). On subsequent pieces take
\(h_T=h_T(l)+j(s-l),\,k_T=k_T(l)-j^2(I(s)-I(l))\), \(j=-.3,-.2,-.14,-.10,-.06,0\).
The rational lower bounds for the minimum normalized Bernstein coefficients (degree 14 for N, degree 8 for \(Z^\#\)) are:
\[
\begin{array}{c|rrrr}
 &N_0&N_1&Z_0^\#&Z_1^\#\\\hline
[1.65,2]&.2097&16.156&37.548&54.859\\
[2,2.5]&210.91&108.88&189.90&230.68\\
[2.5,3]&2504.42&977.81&1161.61&1269.28\\
[3,4]&16370.88&6239.84&5058.31&5272.96\\
[4,5]&314943.91&125997.09&51769.19&52017.34
\end{array}
\]
For \(s\ge5\), the ordinary shifted-power coefficients at \(s=5\) of \(N_0,N_1\) are all nonnegative (allowing zeros); those of \(Z_i^\#\) are at least .998. All these checks are exact rational polynomial expansions via the binomial coefficient formula of T128. This proves the high-norm auxiliary bound alone.
