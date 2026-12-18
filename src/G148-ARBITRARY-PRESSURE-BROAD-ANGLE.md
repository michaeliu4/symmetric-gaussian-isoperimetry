# G148. All-angle pressure comparison: broad angular region

Under G145–147 let \(0<b\le.001,\ c=1/\sqrt\pi,\ c\le C\le c+.3b^2,\ \gamma=b\), and
\[
 \psi(y)=(1+y)_+e^{-y},\qquad
 Y=\int_{\mathbb R}(C+\tfrac b2\operatorname{sgn}t)
       e^{-t^2/2-bt}\prod_i\psi(sa_i t)\,dt,\qquad
 x=\sum a_i^3,\quad a_i\ge0,\quad \sum a_i^2=1.
\]
Then (147.1) holds for \(x\ge x_0=.012\), for **any** shift satisfying G147. No node-height sign is needed here.

### 1. Odd pressure cancellation

On \(x\le.1\) replace the product in Y by \(\psi(sxt)^{1/x^2}\), and denote the result by \(Y^*\); for \(x>.1\) keep \(Y^*=Y\). By V97, \(4(Y^*-Y)\ge WG\). Write \(Y_0^*\) for the corresponding zero-pressure integral with \(C=c\). Then
\[
              4(Y^*-Y_0^*)\le .000006+.000046 x s^3.                \tag{148.1}
\]
Indeed the weight before the Gaussian has upper bound
\(c+b(\operatorname{sgn}t/2-ct)+b^2(.3+.283t^2)e^{.001|t|}\):
in the term with the sign one may use the constant exponential since its change is nonpositive. The last term times four integrates to at most \(6 b^2\), using \(.001|t|\le.0005(1+t^2)\). The difference of the products at \(t\) and \(-t\) for positive t lies in \([0,.736 x s^3t^3]\) by telescoping, or by the mean-value theorem for the single real power. Indeed \(0\le\psi(y)-\psi(-y)\le .736 y^3\) for \(y\ge0\): through 1 divide its positive-coefficient odd series by \(y^3\) and use \(2/e<.736\) at 1; beyond 1 use monotonicity. Pairing the first-order term now costs at most
\(4\cdot.736 b x s^3\int_0^{\sqrt\pi/2}t^3(1/2-ct)\,dt<.046b x s^3\).

Put \(q=s^2,\ F=\sqrt{2/(1+q)},\ v=q/(1+q)\). By V91's angular argument,
\[
 4(1-Y_0^*)\ge4(1-F)+a x^2-\eta(s+1)(s-1)^2,
\]
where one may take \(a=4F v^2(.84-v)\cdot.53,\ \eta=0\) to \(s=2.29\) and \(a=0,\ \eta=.00285\) thereafter. For the true product this uses the two Legendre majorants and R116; for the real kernel V91's row \(j=2\) works directly since \(x^2\le1/2\) and the ODE comparison uses only the signs at 0 and 1/2. The function giving a on the left is unimodal by logarithmic differentiation in v.

### 2. Radial spline and perturbations

Use the unmodified G147 splines. On each row below the tabulated a is a permissible lower bound, and the indicated m satisfies
\[
 U=(1-q)(\bar h^2-\bar f^2+e^2+s\bar P)+4-m(s+1)(s-1)^2\ge4F .
\]
Equivalently,
\[
 \bar T(s)=\frac4{\sqrt{1+s^2}(\sqrt{1+s^2}+\sqrt2)}
              +\bar f^2-e^2-\bar h^2-s\bar P,\qquad
 \bar T(s)/(s-1)\ge m .
\]
The equality at \(s=1\) is interpreted by one-sided derivatives. Define
\[
 \begin{split}
 L&=.000085+.0008|s-1|\quad(.9\le s\le1.15),\qquad
        L=.0005\ \text{otherwise},\\
 N&=(m-\eta-.0005)(1+s)(s-1)^2-.000006
  -.0005(1+s)(.000001+.001(s-1)_+)-|q-1|(sL+.000002),\\
 J&=.000046s^3+.00101|q-1|s\bar h^2+
           .001s(1.0041\bar h^2+s(\bar P+.00030)).
 \end{split}
\]
The margin over (147.1) is at least \(N-Jx+a x^2\). To see this use (148.1), \(P\le\bar P+.00030\), \(h^2/d_4(sx)-h^2\le .00101s x\bar h^2\), and bound the \(b s x\) part of \(\delta\) by the last term of J. For the \(q-1\) part use G147's delay cost (near 1, even the weaker \(-.00018(s-1)_+\) suffices) and \(|P_1-P_0|+|\pi|\), all covered by \(sL\) on the right. On the left there is no delay. Also \(0\le e^2-f_*^2\le.00000045\) and \(2B f_* (f-f_*)\ge-.000001|q-1|\) from the left slope at most .215 and \(B\le3.04\cdot10^{-6}\). Finally \(\mathcal D\le(s+1)[(s-1)^2+.000001+.001(s-1)_+]\).

### 3. Reproducible rational signs

All that remains are short univariate polynomial inequalities. Use collected-degree Bernstein coefficients on each row, shifted powers in \(s-3.4\) on the last row. The last two columns give lower bounds on the minimum coefficient of, respectively, \((1+q)U^2-32\) (divide exactly by \((s-1)^2\) when 1 is a row endpoint) and the following positivity checks: \(N-J\) when \(a=0\); \(N-Jx_0+a x_0^2\) and \(2ax_0-J\) together on rows starting at .8, .9 or 1; \(4Na-J^2\) otherwise. Use L from the interior of each row; \(s=2.29\) may be included on either side. These imply \(U\ge4F\) by continuity from 1 and \(N-Jx+a x^2>0\) on \(x_0\le x\le1\).

|s|m|a|squared|quadratic|
|---|---:|---:|---:|---:|
|0–.5|.008|0|.0066|.00145|
|.5–.8|.008|.060|.0059|.000091|
|.8–.9|.008|.155|.00138|.000059|
|.9–1|.008|.174|.0539|.00000501|
|1–1.15|.009|.170|.1333|.00000139|
|1.15–1.3|.006|.151|.00351|.000042|
|1.3–1.5|.00325|.116|.00841|.000048|
|1.5–1.75|.00325|.072|.00608|.000213|
|1.75–2|.00325|.034|.0259|.000312|
|2–2.2|.005|.0095|.0822|.000361|
|2.2–2.29|.0075|0|.1236|.0203|
|2.29–2.5|.0075|0|.3379|.00937|
|2.5–3.4|.011|0|.3887|.0431|
|3.4–infinity|.017|0|.01269|.01248|

To verify directly, for a row \([l,r]\) collect the power coefficients \(p_i\) in \(z=(s-l)/(r-l)\). The coefficient in position k for degree n is \(\sum_{i=0}^k p_i\binom ki/\binom ni\). No roots, search over ranks, or geometric enumeration is used.