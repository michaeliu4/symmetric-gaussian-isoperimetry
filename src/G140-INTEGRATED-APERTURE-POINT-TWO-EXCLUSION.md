# G140. Integrated excess and exclusion through x=.20

Retain precisely G139's hypotheses, including a positive T133 maximizing knot with \(0<b\le.06454\), and set
\[
 \mathcal I=[1/\sqrt{k},1/\sqrt{k-1}],\qquad \Delta(x)=\operatorname{dist}(x,\mathcal I),
 \qquad B(s)=.065(4.24s^{1/8}+1.113s^3).
\]
Then, if \(x\le.20\) throughout, one has the integrated estimate
\[
 \boxed{4(1-EY)\ \ge\
 E\!\left[.001 K/s+.020 V+.001(1+s)(s-\sigma_x)^2+.005\Delta(x)^2\right].}  \tag{140.1}
\]
Consequently **such a positive maximizing knot is impossible under this aperture**, since T131–133 require \(EY>1\). In particular this is an integrated defect bound under a hypothesis, not any claim that high x is impossible or negligible. Only the spatial step G139 requires ordinary minimizer estimates, not the scalar comparisons below.

## 1. The small nodes

Use R169 including its low-node ODE verification. For an integer node \(z\le .1\) write \(\sigma=\sigma_z,\ v=\sigma^2\in[.9935,1],\ t=s/\sigma,\ w=(t-1)(1+vt)=\delta_z,\ g=1+.770(t-1)+.340(t-1)^2\), and \(D=D_z\in[.998,1.003]\). By (169.1),
\[
 4(1-Y_z(s))\ge D w/g+(1-Z_z)(4-Dw/g)
             \ge D w/g+.06\Delta(z)^2 ,
\]
since \(3g>w,\ Z_z\le1,\ 4(1-Z_z)\ge.25\Delta(z)^2\) by T139. Put
\(R(t)=.014(1+t)(t-1)^2+.40(t-1)^4\).
We claim
\[
 D w/g-w[(D-lv)t^{-7/8}+lvt^2]+(.98v+v^2 t^2)(t-1)^2\ \ge\ R(t). \tag{140.2}
\]
Here \(l=.365\) as in G139. Replace \(t^{-7/8}\) by \(N/B_0=8/(1+7t)\) below 1 and \((7+t)/(8t)\) above 1 as in G136; each decreases the left side. Multiply the resulting difference by \(gB_0/(t-1)^2\), giving the polynomial
\[
 F=\frac{w[B_0 D-g((D-lv)N+lvt^2B_0)]}{(t-1)^2}
  +gB_0[.98v+v^2t^2-.014(1+t)-.40(t-1)^2].
\]
For \(D=.998,1.003\) and the degree-two Bernstein coefficients in v on \([.9935,1]\) (use endpoints and twice the midpoint minus half their sum), lower bounds for ordinary coefficients in increasing powers of y are
\[
 \begin{array}{c|rrrrrr}
 (1+y)^5 F(1/(1+y))&.502&2.91&12.99&18.87&11.05&2.21\\
 F(1+y)&.502&-1.54&5.63&7.92&3.41&.616
 \end{array}
\]
by direct expansion. The first three lower terms in the second row give a positive quadratic; D occurs affinely. This proves (140.2). Together with \(sP_z=(D-lv)t^{-7/8}+lvt^2\), it supplies the low-node comparison including all radial sizes.

## 2. Passage to general spectra

Let \([\cdot]\) denote interpolation in z at the neighboring integer nodes for \(x\le .1\); for \(x>.1\) take simply \(z=x\), with \(M=M_{.1}\) frozen and **no interpolation**. For this latter range R169 gives the same radial reserve R and an extra \(.05(x-.066)^2\ge.005\Delta(x)^2\), since the interval \(\mathcal I\) lies in \([0,.066]\) and \(x\ge.1\). For low x use convexity of \(\Delta^2\).

Write \(t_z=s/\sigma_z,\ R_1(t)=.012(1+t)(t-1)^2+.40(t-1)^4\). Retain \(.001(1+s)(s-\sigma_x)^2\) from the reserve by \((1+t_z)(t_z-1)^2\ge(1+s)(s-\sigma_z)^2\). Thus
\[
\begin{split}
 &4(1-Y)-\delta sP+(.98+s^2)f^2-.005\Delta(x)^2-.001(1+s)f^2\\
 &\qquad\ge [R_1(t_z)]+4([Y_z]-Y)-\mathcal E ,
\end{split}
\]
where \(\mathcal E=0\) above .1 and below we may take
\(\mathcal E=.012(1+s^3)\theta,\quad
 \theta=(z_+-x)(x-z_-)\le\min\{(.0005)^2/4,\ 1.04x^2 V\}\).
Indeed the two interpolation errors are bounded by
\(.065\cdot.039s^{1/8}\theta\) from the product \(sP_z\delta_z\), and
\(.00106(2+s)|.98+s^2-.001(1+s)|\theta\) from the shifted square, using G136 §4 and R163.

By T140 for \(x>.10\), and the stronger **discrete** V97 §§1,3 for \(x\le.10\),
\[
 4([Y_z]-Y)\ge A(s)V,\qquad
 A(s)=
 \begin{cases}
 .655s^4[2/(1+s^2)]^{5/2},&s\le1,\\
 .655 e^{.8(1-s^{-2})}/s,&1<s\le1.6,\\
 0,&s>1.6 .
 \end{cases}
\]
In the last range nonnegativity uses T137 or log Jensen.

It remains to pay \((B(s)+.020)V+\mathcal E\) from \([R_1(t_z)]+A(s)V\). For \(s\in[.7,1]\), \(A(.7)>.328,\ B(.7)<.289\), while the logarithmic derivatives multiplied by s are at least 1.5 for A and less than .73 for B. For \(1\le s\le1.6\), \(A\ge .655\) by the endpoint values and unimodality, while \(B<.589\). On \([.5,1.6]\) we have \(\mathcal E<.00065 V\) when \(V>0\).

On \(s\le .7\), \(R_1(t_z)\ge R_1(s/.9935)\) by monotonicity. On each interval take the left-end A and right-end B and \(s/.9935\); the following bounds follow by substitution:
\[
 \begin{array}{c|rrr}
    s & A\ \mathrm{lower}&B\ \mathrm{upper}&R_1\ \mathrm{lower}\\\hline
 0\text{ to }.5&0&.262&.0288\\
 .5\text{ to }.575&.132&.271&.0159\\
 .575\text{ to }.64&.198&.280&.0089\\
 .64\text{ to }.7&.263&.289&.00483
 \end{array}
\]
Use \(V\le.077\); on the first interval also \(\mathcal E<10^{-8}\), so all four rows have slack. For \(s\ge1.6\), \(R_1(t_z)\ge R_1(s)>.015s^3\) by dividing by \(s^3\) and using monotonicity. But \((B(s)+.020)V<.0115s^3\) by the reverse monotonicity, and \(\mathcal E<10^{-8}s^3\). This proves the payment globally. Taking the expectation and using (139.1) proves (140.1).