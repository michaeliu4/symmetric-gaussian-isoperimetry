# R49. Polar and variance bounds down to pressure .932 in ambient rank three

Under the hypotheses of R47 but with \(.932\le\mu\le.95\), put \(R=R_3(\mu)\), \(V=\operatorname{Var}(u)\). We have
\[
  m_1>.2122,\quad b<2.5552,\quad U>1.8237,\quad P<.508,
 \qquad E(u-R)^2<.095,\qquad 1.28<u\le r<3.36.
 \tag{49.1}
\]
These bounds are intended for the refined rank-three pressure cost comparison. They do not rely on the improved indefinite-sector exclusion of Reflections R57. The lower bound on \(u\) uses Reflections R55 §1.

In R47's quartic replace \(.95\) by \(.932\) and set \(y=.2122-z\). The ascending coefficients exceed
\[
 .00062,\ 6.21,\ 35.65,\ 92.68,\ 93.67 ,
\]
so the first two bounds follow as there, since \(2/(1-2f(.2122)-f(.5756))<2.55506\). Hence \(\mu\le .51104 U\), \(U\ge.932/.51104>1.8237\) and \(P\le .926/U<.508\) by radial projection as in R45. Also \(U\le R\le R_3(.95)<1.967\).

**Moment budget.** We claim
\[
             E(u-1.8)^2<.082,\qquad E(u-R)^2<.095 .
\]
As in R47 we have both
\[
 V\le V_1(U)=(.5552U^2-.932 U)/2,\quad
 V\le V_2(U)=\frac{U^2}{4+U^2}\,[2w-w^2U^2],\qquad w=.48896.
\]
For the second inequality the eliminated expression increases up to \(\mu=.51104U\) since \(wU>1/U\). Also \(0\le R-U\le D(U)=R_3(.51104U)-U\), with \(-1<D'(U)<0\) and \(D(1.8237)<.132\). Split at \(U_0=1.8345\). On the lower interval \(V_1(U)+(U-1.8)^2\) and \(V_1(U)+D(U)^2\) both increase, the latter since \(.5552\cdot1.8237-.466-2\cdot.132>0\). On the upper interval \(V_2(U)+(U-1.8)^2\) has derivative at most
\[
                  .28\cdot.174-.456\cdot2w^2\cdot1.834+.334<0 ,
\]
and \(V_2(U)+D(U)^2\) decreases as well. At the split both \(V_i(U_0)<.07936\) and \(D(U_0)<.1242\), proving the two estimates.

**The long pole.** The initial bound is \(L\le2/\sqrt{m_1}<4.4\). If \(L\ge3.36\), R47's rolling-ball argument gives
\[
                   (u-1.8)^2\ge(2.949z-1.389)_+^2,\qquad z=|\nu\cdot e|,
\]
using \(1/(3.36-.932)>.411\) and monotonicity of \(Lz+(1-z)/(L-.932)\) for \(L\ge3.36,\ z\ge1.389/2.949>.47\). Use (47.2) with \(\lambda=.3,\ Q(y)=.336-.0365y+.00365y^2,\ r_0=\mu/2.5552\), replacing \(.067\) by \(.082\) and \((l,k)\) by \((2.949,1.389)\). The degree and basis conventions are those of R47; here are lower bounds for the smallest coefficients:

| polynomial | degree | interval and basis | \(\mu=.932\) | \(\mu=.95\) |
|---|---:|---|---:|---:|
| \(D_0\) | 10 | \([0,.78]\), Bernstein | .010 | .044 |
| \(S\) | 5 | \([.78,4.4]\), Bernstein | .061 | .052 |
| \(D_1\) | 10 | \([.78,1.4]\), Bernstein | .00019 | .116 |
| \(D_1\) | 10 | \([1.4,2.24]\), Bernstein | .061 | .169 |
| \(D_1\) | 10 | \(s\ge2.24\), powers of \(s-2.24\) | .00025 | .00025 |

This gives the same strict contradiction as in R47.

**The short pole.** If the inradius is at most 1.28, then Reflections R55 §1 gives along a shortest axis
\[
 T_e/U\ge g(1.28)J_0(2+.932U),
 \quad g(a)=a\rho_1(a)/F_1(a),\quad J_0(t)=F_3(\sqrt t)/(\sqrt t\rho_3(\sqrt t)).
\]
Here \(g(1.28)>.56309\), and the right side exceeds \(.4440,.4470,.4497\) at \(U=1.8237,1.85,1.875\) respectively, by the R43 series. But \(T_e\le U-2\cdot .932(1+2\cdot.2122)/2.5552<U-1.039\), giving \(T_e/U<.4384\) for \(U\le1.85\) and \(<.4459\) for \(U\le1.875\). For \(U\ge1.875\), use \(M_e\le.5756\) and the coordinate Cauchy comparison as in R55:
\[
 T_e/U\le\frac{.51104 M_e+\sqrt{(.51104 M_e)^2+4 M_e(1-M_e)/U^2}}2<.4490 .
\]
The radicand increases in \(M_e\) throughout that interval, as seen by differentiation at its endpoints. All three ranges contradict the lower bound. This proves (49.1).

## R50. Conditional scalar induction through rank fourteen

This is a scalar continuation criterion, subject to a stronger rank-three input than R48. In R48 replace its two hypotheses by
* ordinary indefinite \(T\) with \(V>0\) impossible for \(\mu>.932\) through rank 14 (follows from Reflections R57);
* ordinary stable rank-three compact convex exteriors with \(.932<\mu\le1\) have corrected cost strictly above \(B_2(\mu)\). This is Reflections R55 on \([.95,1]\); on \([.932,.95]\) use the sharper calibrated kernel of Reflections R58, with (49.1) above. The support estimates R49 alone are **not** sufficient.

Since \(2/\sqrt5<.932\), the remaining reductions in R48 use no stronger pressure input. Use exactly R48's construction with 13 replaced by 14 and .955 replaced by .932. Set
\[
 (p_3,\ldots,p_{14})=(2.4117,\ 2.7315,\ 2.9814,\ 3.1878,\ 3.3636,\ 3.5166,\ 
 3.6516,\ 3.7723,\ 3.8812,\ 3.9801,\ 4.0708,\ 4.1542).
\]
Now \(a_3<.841<b_4\), and \(a_{n-1}<b_n<\sigma_n<b_{n-1}\) for \(4\le n\le14\). In the disk comparison \(G_3(.932)<.44777<.45809<\rho_2(R_2(.932))\); on \([.932,\sigma_3]\) the tangent at .99 yields
\[
 B_2(\mu)-L_3(\mu)>.44015-.44777+.932(.28241-.27327)>.00089 .
\]
Beyond \(\sigma_3>1\), \(L_3=B_1\le B_2\) as before.

The following enclosures use the same columns and radii as R43 §5 and R48. All \(J_n<.993\), \(M_n<.599\); the join rounding loss is below \(24\cdot10^{-7}\).

| n | \(\sigma^*\) | left | right | \(T^*\) | \(D^*\) |
|---:|---:|---:|---:|---:|---:|
|3|1.0748980|−60.1|36.1|.2824204|−.0000240|
|4|.9196320|−13.8|5.3|.2911281|−.0000241|
|5|.8312605|−4.6|9.7|.3125276|−.0000240|
|6|.7667006|−8.1|3.3|.3292065|−.0000238|
|7|.7161081|−5.2|4.2|.3426362|−.0000241|
|8|.6747688|−3.9|4.1|.3537329|−.0000237|
|9|.6400391|−4.7|2.3|.3630937|−.0000241|
|10|.6102632|−2.3|3.8|.3711239|−.0000240|
|11|.5843367|−1.7|3.7|.3781089|−.0000238|
|12|.5614800|−1.4|3.6|.3842557|−.0000242|
|13|.5411209|−1.2|3.3|.3897187|−.0000238|
|14|.5228323|−1.8|2.4|.3946151|−.0000239|

The endpoint values, each within .000005, have centers
\[
   m_{0,14}(0)=.5455100,\qquad m_{0,14}(.1573)=.4999602,\qquad G_{14}(.1573)=.5642083.
\]
Thus with the two inputs and the same R44a dependencies, the pressure comparison yields
\(I_{14}(.5)>.56420>1/\sqrt\pi\). This is again finite-rank nonattainment, not the sharp value or a universal result.

Internal check: Reflections separately recovered the quartic and pole certificates, variance budgets, disk gap, all pressure joins, and the endpoint. The kernel comparison in R58 was in turn cold-read by Rank. Geometric stationary inputs and pressure framework are unchanged; the exact rank-fourteen target remains unproved.
