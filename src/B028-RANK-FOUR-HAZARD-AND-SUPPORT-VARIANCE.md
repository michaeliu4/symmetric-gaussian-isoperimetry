# B028. Rank-four exterior hazard with support and variance costs

Take a smooth compact convex centrally symmetric stationary core of rank four with \(H=u-\mu\), ordinary even volume stability, and \(.870\le\mu\le.884\). Write \(m=\gamma(K)\), \(P=P_\gamma(K)\), \(U=Eu\), \(V=\operatorname{Var}(u)\), \(R=r_4(\mu)\le 2.23\), and \(A_4(\mu)=\rho_4(R)/(1-F_4(R))\). Probability normalization is used. Then
\[
 \frac{1-m}{P}\ \ge\frac{1}{A_4(\mu)}
                  +.0217(R-U)+.029\,V .
\]

**Derivation.** The centered support test gives \(Q_0=E|A|^2\le (U-\mu)/U-2V/U^2\), and \(U\le R\) by the rank-four trace inequality used in S10. At \(h=U-\mu>0\), the curvature-weighted Jensen inequality from S10 gives
\[
 E\sum_i \frac{\kappa_i^2}{1+t\kappa_i}
    \le \frac{Q_0}{1+tQ_0/h}
    \le \frac{h}{U+t}-\frac{2V}{(U+t)^2}.
\]
The last comparison follows by integrating the derivative \((1+tq/h)^{-2}\) in \(q\le h/U\). The case \(h=0\) has \(V=0\) and follows by the same comparison or continuity. Integrate the display after multiplication by \(-t\) (as in S10) and apply Jensen to the exponential in the exact convex exterior normal formula. With
\[
 K_{\mu,U}(t)=(1+t/U)^{U(U-\mu)}
                \exp(-Ut-t^2/2)
\]
this gives
\[
 \frac{1-m}{P}\ge
 \int_0^\infty K_{\mu,U}(t)
 \left[1+2V\int_0^t\frac{v}{(U+v)^2}\,dv\right]dt.
\]
At fixed \(\mu\), the negative \(U\) derivative of \(\log K_{\mu,U}(t)\) is \(\int_0^t v(\mu+v)/(U+v)^2\,dv\). As \(U\le R\le2.23\), \(K_{\mu,U}(t)\ge(1+t/2.23)^3 e^{-2.23t-t^2/2}\); use the same bounds while integrating the derivative from \(U\) to \(R\). The variance and mean-support coefficients are bounded below by the integrals of that latter kernel times, respectively,
\[
 2\int_0^t\frac{v}{(2.23+v)^2}\,dv,\qquad
 \int_0^t \frac{v(.870+v)}{(2.23+v)^2}\,dv .
\]
For each inner integral apply Jensen to the convex inverse square, using the means \(2t/3\) and \(3t/4\) for weights \(v\) and \(v^2\). For \(x\ge0\), \(0\le\alpha\le1\), the elementary bound \((1+x)^3/(1+\alpha x)^2\ge1+(3-2\alpha)x\) follows by multiplying out; the remaining coefficients are nonnegative. Write \(J_i=\int_0^\infty t^i e^{-2.23t-t^2/2}\,dt\). The two resulting lower bounds are
\[
 c_V=\frac{J_2+(5/3)J_3/2.23}{(2.23)^2}>.029,\qquad
 c_U=.870\,c_V/2+\frac{J_3+(3/2)J_4/2.23}{3(2.23)^2}>.0217 .
\]
These scalar signs can use \(J_0=e^{2.23^2/2}\sqrt{2\pi}\,\overline\Phi(2.23)\) and the recurrence \(J_1=1-2.23J_0,\ J_i=(i-1)J_{i-2}-2.23J_{i-1}\). For example the values from the exponential series with alternating Gaussian Taylor remainder are \(J_0\approx.387833704\), \(J_2\approx.086491975\), \(J_3\approx.077384542\), \(J_4\approx.086908397\); the bounds on \(c_V,c_U\) have margins greater than .000022 and .000030 respectively.

**Use and limit.** If a putative slab contact has \(P/(1-m)\ge 1.58079\), the combined penalty \(.0217(R-U)+.029 V\) is at most \(1/1.58079-1/A_4(\mu)\), about .00362 at \(\mu=.884\) and zero near .871. This is an analytic supplementary bound, not a pressure exclusion or a full replacement for the rank-four pole estimates.
