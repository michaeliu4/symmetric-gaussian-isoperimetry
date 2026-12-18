# R279. Price one normal direction in the damped moment; a drift ODE bounds the inradius

**Scope.** At a positive T133 contact on the 16/17 tie, retain R276 and R192 §1, with \(N=\|E\nu\nu^\top\|\), \(a=1/Eu,\ d=n-1,\ .25083<b<.25342,\ a<x_{\rm ref}<.25\). The following are necessary bounds, not exclusions. The first two columns give simultaneous strict upper and lower bounds.
\[
\begin{array}{c|cc|rrr}
 n&N<&u>&m_0&c_0&a_0\\\hline
18&.175&1.530&.35839&.43441&.24290\\
19&.198&1.475&.37413&.46650&.23970\\
20&.217&1.435&.38556&.49241&.23671\\
21&.233&1.400&.39418&.51393&.23385\\
22&.247&1.375&.40103&.53258&.23114\\
23&.260&1.350&.40685&.54980&.22862\\
24&.271&1.330&.41138&.56432&.22610\\
25&.281&1.310&.41521&.57748&.22369
\end{array}
\]
In particular the \(n=20\) spectral input in R278 applies. Independently, the general \(N<.356\) of S98zzt already gives \(u>1.195\).

## 1. The damped companion to the cubic

Use \(H_0=E\operatorname{tr} A=1/a-b,\ Q=Eq=a H_0-\Lambda,\ 0\le\Lambda<.024\). Here \(bT=E\operatorname{tr} A(A-aI)^2\) and \(W=W(1)=E\operatorname{tr} A(A-aI)^2(I+A)^{-1}\). Put
\[
 m=\frac{\sqrt{4N(1-N)+b^2N^2}-bN}{2},\qquad c=m/(1-N).
\]
If \(N\ge.14,\ a\ge .19\), then
\[
 W\ \ge\ \frac{m(c-a)^2}{1+c}+
       \frac{[m(c-a)+\Lambda]^2}{H_0+Q-m(1+c)}.                      \tag{279.1}
\]
Indeed in a top normal eigendirection e write \(m_1=e^\top(EA)e,\ z_1=e^\top(EA^2)e\). Cauchy in e and again in its whole complement give
\[
 W\ge\mathcal F(w,r):=\frac{r^2}{w}+\frac{(r+\Lambda)^2}{H_0+Q-w},
 \qquad w=m_1+z_1,\quad r=z_1-am_1.
\]
The tangent to this convex perspective sum at \(w_*=m(1+c),\ r_*=m(c-a)\) has gradient
\[
 (B_0^2-A_0^2,2(A_0+B_0)),\qquad
 A_0=(c-a)/(1+c),\quad B_0=(r_*+\Lambda)/(H_0+Q-w_*).
\]
Since \(.38<c<.678,\ m<.5,\ H_0>3.74,\ Q>.91\), \(0<B_0/A_0<.31\). In that tangent the coefficient of \(z_1\) is positive. Substitute the linear lower bound of (276.2), further relaxed to
\(z_1\ge mc+\delta(m_1-m),\ \delta=.635c^2,\ m_1\le m\).
Then the tangent stays above its value at the reference point: indeed
\[
 \frac{2(\delta-a)}{1+\delta}
 \le\frac{.862c-2a}{1+\delta}
 \le\frac{.42(c-a)}{1+\delta}<.69A_0<A_0-B_0 .
\]
Use \(.442\cdot.678<1.58\cdot.19\) and \((1+c)/(1+.635 c^2)<1.32\). This proves (279.1) without commuting the ambient matrices.

## 2. Split at just one scalar

The range \(18\le n\le25\) implies \(a>.19\) from \(da^2+ba\ge1\). By T134 and B119's exterior clock bounds (equivalently its lower ratio and S98zzn's upper),
\[
 .25-a>x_{\rm ref}-a>\frac{\Lambda+\omega W}{b+\omega}>.7015W .
\]
Independently \(T<.88(da^2+ba-1)\) by R192. If \(N\) is at least the respective threshold in the table then \(m>m_0,\ c>c_0\) by taking \(b=.254\) at that threshold as in R276. Put \(h(A)=1/A-.25\). Dropping \(\Lambda\) in the two numerators and using \(H_0<h(a)\), \(H_0+Q<(1+a)h(a)\), R276 and (279.1) imply
\[
 \begin{aligned}
 T&\ge \frac{m_0(c_0-a)^2}{.254[1-m_0/h(a)]},\\
 W&\ge \frac{m_0(c_0-a)^2}{(1+c_0)[1-m_0(1+c_0)/((1+a)h(a))]} .
 \end{aligned}
\]
Here \((c-a)^2/(1+c)\) increases in c. For \(a\le a_0\) the first lower bound decreases in a (logarithmic derivative at most \(-2/(c_0-a)+.5/[(1-.25a)(1-.75a)]<0\)), so compare at \(a_0\). For \(a\ge a_0\) replace \((1+a)h(a)\) in the denominator of the second bound by its larger value at \(a_0\). This gives \(W\ge C(c_0-a)^2\) with \(C<.5\); then \(.7015C(c_0-a)^2+a-.25\) is increasing, so again compare at \(a_0\).
For clarity the two endpoint margins, in units of \(10^{-6}\), by direct substitutions in table order are larger than
\[
\begin{array}{c|rrrrrrrr}
 T_{\min}-.88(da_0^2+.254a_0-1)&96&73&151&208&147&325&302&149\\
 .7015 W_{\min}+a_0-.25&98&76&130&133&147&316&239&157 .
\end{array}
\]
Both alternatives are impossible, proving the normal bounds.

## 3. Width directly from the one-dimensional drift

In any unit direction let x denote the position coordinate and \(\nu_i\) its normal component. Consider the odd solution
\[
 F'(x)-xF(x)=1,\qquad F(x)=x\,f(x^2),\qquad
 f(t)=\sum_{j\ge0}\frac{t^j}{(2j+1)!!}.
\]
The position drift \(Lx=x-b\nu_i\), tested against F, gives **exactly**
\[
 1=E[\nu_i^2(1+x^2 f(x^2))-b\nu_i x f(x^2)].
\]
If \(|x|\le h\), write \(M_h=f(h^2)\). Relative to replacing f by \(M_h\) and \(x^2\) by \(h^2\) in its first occurrence, the excess is at most
\[
 -h^2(M_h-f(x^2))\nu_i^2+b x(M_h-f(x^2))\nu_i
 \le \frac{b^2 x^2}{4h^2}(M_h-f(x^2))
 \le\frac{3b^2}{16h^2}(M_h-1)^2 .
\]
Use \(f(x^2)\ge1+x^2/3\) in the last inequality. Since \(E\nu_i^2\le .73 E x\nu_i\) by S98zzt, we conclude for \(h^2\ge.3436\) that
\[
          1\le N[1+(h^2-.3436)M_h]+.0121(M_h-1)^2/h^2 .            \tag{279.2}
\]
At the displayed thresholds in table order the right sides are less than
\(.991,.993,.997,.993,.998,.997,.996,.991\), respectively. At \(N=.356,\ h=1.195\) the right side is below .995. In each comparison use the positive terms through \(j=10\) and twice term 11. Thus every directional width exceeds the stated bound (half-width convention), which by convexity and central symmetry gives the asserted lower bound for u.