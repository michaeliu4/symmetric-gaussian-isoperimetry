# R276. Price a heavy normal direction and its complement at the isotropic tangent

At a positive T133 contact on the 16/17 tie, retain the S98zzt, R185/R266 hypotheses. In particular
\[
 .25<b<.254,\quad a=by,\quad .5\le y\le.98614,\quad
 H_0=E\operatorname{tr}A=1/a-b,\quad
 E q=aH_0-\Lambda,\quad 0\le\Lambda=b^2 L<.024.
\]
Use
\(S=E\nu\nu^\top,\ M=EA,\ F=M+b S=E Y\nu^\top,\ \Sigma=I-S+bF=E YY^\top,\ Z=EA^2\)
for ambient position Y. Write \(N=\|S\|_{\rm op}\). S98zzt gives \(N\le.356,\ S\preceq.73 F,\ M\succeq .477 bI\).

**Claim.** For \(N\ge.14\), put
\[
 m=\frac{\sqrt{4N(1-N)+b^2N^2}-bN}{2},\qquad
 c=\frac{m}{1-N}=\frac N{m+bN}.
\]
Then
\[
 \boxed{\quad bT=E\operatorname{tr} A(A-aI)^2\ \ge\
 m(c-a)^2+\frac{[m(c-a)+\Lambda]^2}{H_0-m} .\quad}                \tag{276.1}
\]
In particular \(N<.220\) for \(T\le.1\) and \(N<.270\) for \(T\le.20,\ y\le.85\). This is a necessary bound, not a pressure exclusion.

### 1. A matrix endpoint envelope

By projection, \(F S^{-1} F\preceq\Sigma\). Writing \(G=S^{-1/2} F S^{-1/2}\), we have \((G-bI/2)^2\preceq S^{-1}-I+b^2 I/4\). By operator monotonicity of the square root (and \(G-bI/2\preceq|G-bI/2|\)) this gives
\[
 F\preceq F_*=\frac{bS+\sqrt{4S(I-S)+b^2S^2}}2 .
\]
Conversely,
\[
 F\succeq\tfrac12(.477 b I+b S+S/.73)\succeq.40 F_* .
\]
Indeed \(F_*\preceq bS/2+\sqrt S\) and \(.059625+.759r^2-.40r>0\) for all real r. The secant of the reciprocal on \([.40,1]\) now yields
\[
 F^{-1}\preceq F_*^{-1}+2.5 F_*^{-1}(F_*-F)F_*^{-1}.
\]
The conjugation by \(F_*^{1/2}\) here and in the first bound is essential: the argument does not assume \(F,S\) commute.

Fix a unit N-eigenvector e of S, and put \(m_1=e^\top M e\le m,\ z_1=e^\top Z e\). By the normal projection \(Z\succeq S-b S F^{-1}S\) of S98zze §1, we obtain the required one-sided *linear* control
\[
 z_1\ge N-bN^2\left(\frac1{m+bN}+\frac{2.5(m-m_1)}{(m+bN)^2}\right)
       =mc-2.5bc^2(m-m_1).                                     \tag{276.2}
\]

### 2. Do not discard the complement of e

Set \(r_1=z_1-am_1,\ r=m(c-a)\). By Cauchy on the e direction, and again on its **whole orthogonal complement**, using \(\operatorname{tr}(Z-aM)=-\Lambda\),
\[
 bT\ \ge\ \mathcal F(m_1,r_1),\qquad
 \mathcal F(w,z)=z^2/w+(z+\Lambda)^2/(H_0-w).
\]
This is a jointly convex function, the sum of two perspectives. Take its tangent at \((m,r)\), and put \(A_0=c-a,\ B_0=(r+\Lambda)/(H_0-m)\). The derivatives in \((w,z)\) there are \((B_0^2-A_0^2,\,2(A_0+B_0))\). Note that
\[
 .38<c<.75,\quad A_0>.126,\quad H_0>3.68,\quad m<.5,\qquad
 B_0/A_0\le (.5+.024/.126)/(3.68-.5)<.22 .
\]
For the c bounds use \(N=c^2/(1-bc+c^2)\), or the defining formula. Since \(a>.125\),
\[
 2(2.5bc^2-a)\le .9525 c-2a\le.75(c-a)<A_0-B_0 .
\]
By (276.2), \(r_1-r\ge(2.5bc^2-a)(m_1-m)\). The tangent therefore gives \(\mathcal F(m_1,r_1)\ge \mathcal F(m,r)\) as \(m_1\le m\), proving (276.1).

### 3. Useful substitutions

Dropping \(\Lambda\), one gets the explicit bound
\[
 T\ge\frac{m(c-.254y)^2}{.254(1-.25ym)} .                         \tag{276.3}
\]
On this range \(m,c\) increase with N and decrease with b (for m use \((2m+bN)m'=1-2N-bm>0\)); the right side decreases with y. For \(N\ge.220\), \(m>.38724,\ c>.49647\); for \(N\ge.270\), \(m>.41099,\ c>.56300\). Substituting the former with \(y=.98614\), the latter with \(y=.85\), gives respectively \(T>.1019,\ T>.2135\). No such test is needed when \(N<.14\).

### 4. A simultaneous affine family, with optional L credit

For every \(.08\le\tau\le.18\),
\[
 N\le\max\left\{.14,\
 \frac{3.51\tau-.3858+(.508-.25\tau)y+.254 T/\tau-.03125 y L}
      {2.7144+3.42\tau}\right\}.                                  \tag{276.4}
\]
For example discarding the last credit, \(\tau=.10,.14\) give upper bounds
\(\max\{.14,-.01138+.83105 T+.15803 y\}\) and
\(\max\{.14,.03308+.56818 T+.14813 y\}\).

Indeed, the two squares in (276.1) bound below
\[
 2\tau(c-a)-\tau^2/m+\tau^2/H_0+2\tau\Lambda/H_0
\]
by using the two dual numbers \(\tau/m-\tau/H_0,\ \tau/H_0\), respectively. Use \(H_0^{-1}\ge .25 y,\ \Lambda\ge.0625L\), retain \(m,c\) at \(b=.254\), and take
\[
 2c-\tau/m\ge q_0 N+e_0,\qquad q_0=2.7144+3.42\tau,\quad e_0=.3858-3.51\tau.
\]
For a short direct check of this last secant inequality let \(J=1-.254c,\ K=J+c^2\); then \(N=c^2/K,\ m=cJ/K,\ .3833<c<.67661\). Substitute \(c=(.3833+.67661r)/(1+r)\) and multiply by the positive denominator \(cJK(1+r)^5\). In increasing powers of r the coefficients of
\((1+r)^5[(2c-e_0)cJK-\tau K^2-q_0 c^3 J]\)
exceed the respective entries below:
\[
\begin{array}{c|rrrrrr}
\tau=.08&.00023&.051&.152&.139&.040&.00063\\
\tau=.18&.00015&.086&.259&.250&.078&.00045 .
\end{array}
\]
The intermediate coefficients follow by affinity. This proves (276.4).