# R136. The discrete loss is two orders smaller than the variance

Let \(a_i\ge0\), \(\sum a_i^2=1\), \(x=\sum a_i^3\), \(V=\sum a_i^4-x^2\). Thus x and V are the mean and variance of the variable \(a_i\) under weights \(a_i^2\). Put \(j=\lfloor x^{-2}\rfloor,\ v_j=1/\sqrt j\). The interpolation loss satisfies
\[
     (x-v_{j+1})(v_j-x)\ \le\
       \begin{cases}
        1.5\,x^2 V &\text{always},\\
        1.04\,x^2 V &j\ge8 .
       \end{cases}                                           \tag{136.1}
\]
Here and below an x exactly at a node gives no loss and requires no further admissible rank. For the Y of R125, with \(C\) not necessarily any nodal price, and Z of R135,
\[
 Y=\int(C+(b/2)\operatorname{sgn}t)e^{-t^2/2-bt}
                         \prod_i\psi(a_i st)\,dt,
\]
there is the quantitative central estimate
\[
       Y\le Z(x,s;b,C)-.1619 V
           \ \le\ \operatorname{lin}_x Z(v,s;b,C)-.16 V,       \tag{136.2}
\]
provided \(x,|s-1|,|b|,|C-\pi^{-1/2}|\le.001\). The interpolation is between the adjacent nodes in v. No bound on individual \(a_i\) beyond those assumptions is required. The proof uses a general pointwise Jensen remainder, valid beyond this small strip.

## Minimizing the angular variance
For (136.1) fix x strictly between nodes and minimize \(\sum a_i^4\) preserving the second and third moments. A minimizer exists, and restricting to the face of its positive coordinates gives two regular constraints: equal positive values would imply a node. Hence the positive coordinates solve \(4y^2-3\lambda y-2\mu=0\) for common multipliers. There are precisely two distinct values \(A>B>0\); B is simple since splitting two equal B's by opposite increments is tangent to the constraints and gives strictly negative second variation of the Lagrangian (diagonal entry \(4B(B-A)\)). Thus the values are \(A,\ldots,A,tA\) with \(0<t<1\), and if A is repeated m times then \(x=(m+t^3)/(m+t^2)^{3/2}\). This decreases strictly from \(v_m\) to \(v_{m+1}\), giving \(m=j\).

At this spectrum \(V=j t^2(1-t)^2/(j+t^2)^3\). Rationalize the left side of (136.1); the product of the two conjugate factors \((x+v_j)(x+v_{j+1})\) is at least \(4/(j+1)\). Therefore the quotient of the loss by \(x^2V\) is at most
\[
 \frac{((2t+1)j+t^4+2t^3)((3-2t)j^2+3jt^2+(1-j)t^4)}
      {4j(j+t^3)^2}.
\]
Two short polynomial comparisons suffice. Write \(D_C\) for C times this denominator minus its numerator. For \(C=1.5\) substitute \(j=1+u,\ t=y/(1+y)\); the coefficients in \(u,y\) of \((1+y)^8 D_C\) are at least 3, except for the zeros at \((0,7),(0,8)\). For \(C=1.04\) put \(j=8+u,\ t=(\ell+(\ell+1)y)/(2+2y)\), \(\ell=0,1\); the same product has all coefficients at least \(4/25\). Degrees are 3 and 8, and these statements follow by the binomial theorem. This proves (136.1).

## Exact signed curvature remainder
Put \(\tau=st\) and \(M=\max a_i\). Whenever \(1+\tau M>0\), put
\[
 L(y)=\frac{\log\psi(\tau y)}{y^2}
      =-\tau^2\int_0^1\frac{r\,dr}{1+\tau r y}
\]
with continuous extension at zero. The exact first-order remainder is
\[
 L(x)+(a_i-x)L'(x)-L(a_i)
  =\tau^4(a_i-x)^2\int_0^1
       \frac{r^3\,dr}{(1+\tau r x)^2(1+\tau r a_i)}.
\]
The reciprocal factor under the integral is log-convex in r. By Jensen under \(4r^3dr\) and its mean \(4/5\), its integral against \(r^3dr\) is at least \(1/(4D)\), where
\(D=(1+.8\tau_+ x)^2(1+.8\tau_+ M)\).
Average with the given weights. Exponentiating and using \(1-e^{-v}\ge v/(1+v)\) gives the pointwise bound
\[
 \psi(\tau x)^{1/x^2}-\prod_i\psi(\tau a_i)
   \ \ge\ \psi(\tau x)^{1/x^2}\,
                \frac{\tau^4 V}{4D+\tau^4 V}.                \tag{136.3}
\]
It remains valid after the first factor cutoff, since the product is then zero. One may replace M by the V-weighted mean \(\sum_i a_i^3(a_i-x)^2/V\) by a second Jensen when \(V>0\).

## Explicit constants near the central node
Under the small-strip assumptions \(M\le x^{1/3}\le.1,\ V\le xM\le.0001\). Restrict (136.3) to \(|t|\le3\). Here \(D+\tau^4 V/4\le1.249\) on the positive side and \(\le1.003\) on the negative side. Moreover
\[
 (C+(b/2)\operatorname{sgn}t)e^{-t^2/2-bt}\psi(\tau x)^{1/x^2}
 \ \ge\ .970\,e^{-t^2}/\sqrt\pi,
\]
using \(L(x)\ge-\tau^2/(2(1-.003003))\), and
\(.997\exp[-.003-4.5(1.001^2/(1-.003003)-1)]>.970\).
The normalized fourth moment of \(e^{-t^2}\) on this interval exceeds .746: integrate the omitted tail by parts twice and bound \(\int_3^\infty e^{-t^2}dt\le e^{-9}/6\). Thus
\[
 Z(x,s;b,C)-Y\ \ge\
 .970\, .999^4\,(.746/8)\,(1/1.249+1/1.003)V>.1619 V
\]
for \(V>0\). To interpolate Z itself, (136.1) applies with \(j\ge10^6\), so both adjacent nodes lie in the R135 box. Linear interpolation has error at most
\(\tfrac12(2600)(1.04)\cdot10^{-6}V=.001352 V\).
This proves (136.2), with equality allowed at \(V=0\). Both (136.1) and (136.3) are global; the numerical coefficients in (136.2) are only asserted on the specified central strip.

**Internal check.** The coordinator checked the constrained-spectrum second variation, the exact reciprocal Jensen remainder through the cutoff, and the interpolation bookkeeping. The product expansions give exact positive minimum 3 in the first comparison with the two claimed zeros, and exact minimum 4/25 in both remaining comparisons.
