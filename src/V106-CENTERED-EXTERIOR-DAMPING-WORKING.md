# V106. A Gaussian comparison for the centered exterior damping

Use T134 with \(0<a=1/U\le b\le .10\). One can replace 1.11 throughout the principal damping argument by **1**, and in its parameter interval use
\[
 .702<\omega<.76,\qquad
 \boxed{\quad W(1)/b<1-a/b+(b/\omega)(1-a/b-L),\quad L=\Lambda/b^2 .\quad}
\]
Here \(W(c)=E\operatorname{tr} A(A-aI)^2/(1+c A)\), with the fraction inside the trace. This is an improvement to T135's moment transfer, not a profile conclusion.

In the comparison for the lower bound on \(\omega\) in T134 §2 replace .38 by .10, hence .76 by .20 and 1.14 by .30. The same proof gives .702735 to six places (use \(F(.1)\in(.8383618478,.8383618479),\ F(.3)\in(.7541226685,.7541226686)\) by that Taylor rule).

Put
\[
 I_j=\int_{0<t<z} t^j(1+at)^{-2} f(z)\,dt\,dz,\qquad
 f(z)=\exp\!\left(-z^2/2-\int_0^z\frac{r+b}{1+ar}\,dr\right).
\]
We check \(I_j<l I_{j-1}\) for \((j,l)=(3,1),(2,.76)\). Indeed the two ratios are the needed damping parameter and \(\omega\), respectively. Each ratio decreases with b: the conditional t mean at fixed z increases with the truncation z, while increasing b multiplies the z density by a decreasing function. Thus take \(b=a\).

Put
\[
 J(z)=z^{j+1}/(j+1)-l z^j/j,\qquad
 K(z)=(1.8-.16z)\int_0^z t^{j-1}(t-l)^2\,dt.
\]
For \(0\le t\le z\le4\),
\[
 (1+al)^2(t-l)/(1+at)^2
 =(t-l)-a(t-l)^2(2+al+at)/(1+at)^2
 \le(t-l)-a(t-l)^2(1.8-.16z).
\]
Indeed \((2+.10z)/(1+.10z)^2\ge1.8-.16z\), whose cleared difference is \(.2-.1z+.014z^2+.0016z^3\). Thus the inner integral of \((1+al)^2(I_j-l I_{j-1})\) is bounded above by \(J-aK\) up to 4, and by \(z^{j+1}/(j+1)\) thereafter. The latter tail costs less than .000012 since \(f(4)<e^{-14},\ -(\log f)'\ge6\) on that ray and \(z^4\le4^4e^{z-4}\) there.

Now
\[
 u=\log f+z^2=a\int_0^z(r^2-1)/(1+ar)\,dr,\quad h=z^3/3-z,\qquad
 -.06667\le u\le a h/(1+a).
\]
The upper bound follows by comparison at the single crossing \(r=1\); the minimum is at 1. On \(J\le0\) we also have \(u\ge a h\), since \(z\le(j+1)l/j\le\sqrt2\) and \(\int_0^z r(r^2-1)/(1+ar)\,dr\le0\) by the same crossing argument. On \(0\le z\le4\), \(e^u\ge.933\) and
\[
 (J-aK)e^u\le J(1+ah)-.933 aK+
 a^2J_+\left[\tfrac23+\tfrac12h^2 e^{2z^2/15}\right].
\]
Indeed use the exponential tangent on \(J<0\) and the quadratic Taylor remainder at \(a h/(1+a)\) on \(J>0\).

For transparency the needed bounds on the Gaussian moments over \([0,4]\), all against \(e^{-z^2}dz\), are
\[
 \begin{array}{c|rrr|rr}
 j & \int J < &\int Jh <&\int K >& \int J_+<&\int J_+h^2e^{2z^2/15}<\\\hline
 3&-.000499&.03692&.05317&.024&.208\\
 2&-.00171&.02641&.06422&.028&.115
 \end{array}
\]
These follow directly by expanding each polynomial; integrate \(z^m e^{-\lambda z^2}\) on its interval (start at \((j+1)l/j\) for \(J_+\)) using the first 90 terms of the exponential and the absolute next-term integral as error. Substitution gives a negative total even adding .000012, since already the linear coefficient plus .10 times the quadratic coefficient is negative in both rows. This proves both ratio bounds. Apply T134's Jensen step and R139's \(x<b\) to conclude.