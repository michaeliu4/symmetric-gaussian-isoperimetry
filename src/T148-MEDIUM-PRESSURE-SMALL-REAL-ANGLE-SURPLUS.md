# T148. A paired first-moment dual through the .10–.15 transition

Assume V109/T133 and R179 with \(.065\le b\le.10,\ .10<x\le.15\), and use the **real angle** in \(Y_x\), as in T140. Thus \(C\ge1/\sqrt\pi,\ C\le.566,\ |\gamma/b-1|\le.000852\), and \(W=.710\mathcal B_{1.08}(s)\) in T146. Then
\[
 4(Y_x-Y_\alpha)\ge WG+
 \begin{cases}
  .03 G,&0<s\le1.20,\\
  .06 V,&1.20\le s\le1.70 .
 \end{cases}
\]
The two bounds at 1.20 are alternatives. This is an angular rebate, not the entire scalar sign.

### 1. The same trial sees both tilt signs

Set \(m=\sum\alpha_i^3(\alpha_i-x)^2/V\) (trivial if \(V=0\)); \(0\le m\le x^{1/3}<.532,\ V\le\min(mx,.058)\) by Cauchy and \(V\le x(.532-x)\). Use
\[
 l=\min(1,s\sqrt{2/(1+s^2)}),\quad e=l/s,\quad y=lz,\quad
 \xi=-\tfrac12\log(1-(\gamma/(2C))^2)\le.4b^2,\quad
 h=\operatorname{atanh}(\gamma/(2C))/b\in[.88,.90].
\]
In T140 §1 (or V111), change variables \(s|t|=y\), restrict to \(0\le z\le3.2\), put \(d\mu=2z^4e^{-z^2}dz/\Gamma(5/2)\), \(d=(1-1/s^2)_+\). Then
\[
 4(Y_x-Y_\alpha)/G\ge .75(l/s)^5\int e^{dz^2/2}{\cal H}(z)\,d\mu,\quad
 {\cal H}=\frac12\sum_{\epsilon=\pm1}
 \frac{\exp[-D-\xi+\epsilon T]}{(1+\epsilon .8xy)^2(1+\epsilon .8my)_++\omega mxy^4/4},
\]
where \(D=[-\log(1-x^2y^2)-x^2y^2]/(2x^2)\), \(T=[\operatorname{atanh}(xy)-xy]/x^2+b(h-ez)\). Indeed log loss on each side is at least \(Vy^4/(4B_\epsilon)\) with \(B_\epsilon\) the first denominator term, including the cutoff convention. As in T140, \(v/(1-e^{-v})\le 1+v\min(1,1/2+v/12)\). Cut m at \(0,.15,.28,.40,.532\) and z at \(0,1.75,2.10,2.60,3.20\). With right endpoints M and L take
\[
 \omega=\min\left(1,\tfrac12+
 \frac{\min(.15M,.058)L^4}{48(1-.12L)^2(1-.8ML)}\right)
\]
if \(.8ML<1\), and 1 otherwise.

The key is to test both reciprocal denominators with one sign-linked affine trial in the *actual* m. Define
\[
 J_\epsilon=1+\epsilon(.16xy^3-1.6xy-.45my)+.18x^2 y^2,\qquad
 B_\epsilon^*=(1+\epsilon .8xy)^2
 [1+\epsilon .8my+{\bf1}_{\epsilon=-1}ml(.8z-1/M)_+].
\]
The J's are nonnegative by taking endpoints in x,m after dropping the last square and minimizing a cubic on \([0,3.2]\); \(B^*_\epsilon\ge B_\epsilon\). For either sign use
\[
 W_\epsilon=\epsilon[.021z^3+.04(.89-z)]-.002z^4,\qquad
 L_\epsilon=\tfrac12\left[-.4b^2-\frac{x^2y^4}4-\frac{x^4y^6}6-.164x^6y^8+
 \epsilon\left(\frac{xy^3}3+\frac{x^3y^5}5+c_\epsilon x^5y^7+b(h-ez)\right)\right]
\]
with \(c_+=.1428,\ c_-=.186\). Taylor tails at \(xy\le.48\) give \(2L_\epsilon\le-D-\xi+\epsilon T\). Write \(E_{13}\) for the degree-thirteen Taylor polynomial of the exponential at 0. Since \(|W_\epsilon|\le1,\ 0<E_{13}(W_\epsilon)\le e^{W_\epsilon}\), the tangent lower bound for \(e^{L_\epsilon}\) remains valid with \(E_{13}(W_\epsilon)\) even when the affine factor is negative. Completing squares now gives
\[
 {\cal H}\ge\sum_{\epsilon=\pm1}\left[
 J_\epsilon E_{13}(W_\epsilon)(1+L_\epsilon-W_\epsilon)
 -\tfrac12J_\epsilon^2\left(B_\epsilon^*+\omega mxy^4/4\right)\right]=:H .
\]
No positivity of H is assumed.

### 2. Short moment check

Use \(a_j=\int H(z) z^{2j}d\mu/(2^j j!)\) over \([0,3.2]\). For \(s\le1\), \(a_0>.973\) on \(0\le l\le1,1\le e\le1.42\), and \(a_0>.996\) on \(.8\le l\le1,1\le e\le1.17\). If \(l<.8\), \(e^2=2-l^2>1.36\), so \((.75\cdot.973-.710)e^5>.03\); otherwise \(.75\cdot.996>.740\).

For \(1\le s\le1.70\), l=1. Componentwise lower bounds for \(a_0,\ldots,a_3\) are
\[
\begin{array}{cc|rrrr}
 e\ge &m&0&1&2&3\\\hline
 .83&[0,.28]&.992&1.175&.892&.520\\
 .83&[.28,.532]&1.028&1.138&.671&.216\\
 .58&[0,.28]&.985&1.163&.881&.521\\
 .58&[.28,.40]&1.016&1.142&.785&.388\\
 .58&[.40,.532]&1.043&1.121&.651&.201
\end{array}
\]
Use positivity of \({\cal H}\) **before** replacing by H to retain Taylor terms 0 through 3 in \(d\) of its weighted integral. Hence it suffices that
\[
 .75\sum_{j=0}^3 a_j d^j\ge .710 e^{1.08d}+s\cdot
  \begin{cases}.03s^4&s\le1.20,\\ .06&s\ge1.20 .\end{cases}
\]
Using respectively the first two and last three rows, bound the right exponential above by terms through order five with the fifth divided by .881 (since \(1.08d/6<.119\)). Clear \(s^{10}\); ordinary Bernstein coefficient minima on the two s intervals are at least .004, .031, .1146, .1695, .1822.

For full reproduction (companion .py), integrate each polynomial via T140's \(m_j(t)\) alternating series at each upper limit and also at \(t=1/(.8M)\) when below 3.2. Use sums through 74,75 with \(1.77245385090551602729816<\sqrt\pi<1.77245385090551602729817\); round the resulting moments outward to multiples of \(10^{-12}\) following monomial coefficient signs. For each of the four stated m intervals take tensor-product ordinary Bernstein coefficients in \(l,x,m,b,e,h\) on the stated rectangular ranges, including \(.10\le x\le.15\). Their minima strictly exceed the given lower bounds. The exact check uses no rank enumeration.