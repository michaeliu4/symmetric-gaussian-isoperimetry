# G212. A common two-node scalar envelope with one orthogonal defect

**Scope.** This is an analytic elimination of the spectrum in the moderate-angle scalar test, independent of a derivative proof. It applies in particular to the proposed T175/V176 extension at k=16 on \(u\le x\le .38,\ s\le2.5\) with the unchanged height, hinge, pressure and support calibrations there. It does not assert the resulting scalar inequality. Nothing here assumes a two-level *physical* spectrum or a continuous choice of optimal shape along a pressure curve.

## 1. The two levels and the only missing fourth moment

Let the nonnegative principal fractions \(t_i\) satisfy
\(\sum t_i=c,\ \sum t_i^2=1,\ \sum t_i^3=x\). Use any counting mass \(d\) at least the true number of slots, adding the difference at zero (real mass allowed). Thus one may use \(d=\mathcal M/a^2,\ c=z/a\). All sums here include that extra mass. Take a valid slot cap \(R<1\). In particular one may use the G208 virtual spike for the full list: if \(cx>1\) it is the unique root in \((x,x^{1/3}]\) of \(R^3+(1-R^2)^2/(c-R)=x\), by Cauchy on the other slots and monotonicity there. If \(cx=1\) all positive slots equal x, and the scalar angular terms below vanish. We assume \(cx>1\), whence \(d>c^2\).

Introduce the monic polynomial orthogonal to \(1,t\):
\[
  Q(t)=t^2-Lt+K,\qquad L=(dx-c)/(d-c^2),\qquad K=(cx-1)/(d-c^2).
\]
Its roots satisfy \(0<r<x<p\le R\): \(Q(x)=-(cx-1)^2/(d-c^2)<0\), and p exceeding R contradicts \(\sum Q(t)(t-r)=0\). Let \(\Sigma_0\) denote the two-node counting rule on \(r,p\) matching \(d,c\). Its weights are positive because integration against the squares of the Lagrange polynomials yields the same weights: orthogonality gives exactness through degree three by division by Q. Define
\[
 V=\sum t_i^4-x^2,\quad V_0=\frac{(cx-1)^2}{d-c^2}
 =\frac{(xz-a)^2}{\mathcal M-z^2},\qquad W=\sum Q(t_i)^2=V-V_0.
\]
The equality follows by polynomial division since \(\Sigma_0 t^4-x^2=V_0\). The exact virtual upper bound
\[
 0\le W\le W_*=(R-x)(x-h_0)-V_0,\qquad h_0=(1-R^2)/(c-R)
\]
follows by summing \(t(R-t)(t-h_0)^2\ge0\), with equality for the G208 virtual law on \(0,h_0,R\). Equivalently its positive t-squared weights have mean x and variance \((R-x)(x-h_0)\).

## 2. Both signed normal directions and the pressure use one resolvent

For any \(v>-1/R\),
\[
 \sum_i\frac{t_i^2}{1+vt_i}-\frac1{1+vx}
 =v^2\left[\frac{V_0}{(1+vx)(1+vp)(1+vr)}
 +\frac{\sum_i Q(t_i)^2/(1+vt_i)}{(1+vp)^2(1+vr)^2}\right].        \tag{212.1}
\]
The first term is the two-node evaluation. For the second, subtract
\(v^2Q(t)^2/[(1+vp)^2(1+vr)^2(1+vt)]\) from \(t^2/(1+vt)\); its remainder is a polynomial of degree at most three, by cancellation at \(-1/v\). The formula also holds down to the first actual inward zero if it occurs later.

Let \(P_\alpha(y)=\prod_i(1+yt_i)_+e^{-yt_i}\), let \(P_0\) be the analogous two-node product to the positive real powers just specified, and use
\[
 Y_\bullet=\int_{\mathbb R}P_\bullet(y)\,d\omega(y),\quad
 d\omega(y)=(C+\tfrac\gamma2\operatorname{sgn}y)
           e^{-y^2/(2s^2)-by/s}\,dy/s
\]
as in the paired field, with positive weights. Then
\[
 4(1-Y_\alpha)\ge4(1-Y_0)+W\mathcal A,\qquad
 \mathcal A=4\int_{-1/p}^{\infty}P_0(y)
       \frac{1-e^{-W_*\mathcal J(y)}}{W_*}\,d\omega(y),           \tag{212.2}
\]
where one may use
\[
 \mathcal J(y)=\frac{y^4}{4(1+.8yp)^2(1+.8yr)^2(1+.8y_+R)}.
\]
Use the limit at \(W_*=0\). Indeed integrate (212.1) against \(v\,dv\) from zero to y for the log ratio \(P_0/P_\alpha\), omitting its first bracketed term, which compares the real x-law to the two-node law. The integrated second bracket is bounded below by \(W\mathcal J(y)\), by \(\sum Q^2/(1+vt)\ge W/(1+v_+R)\) and Jensen against \(4u^3du\) on \([0,1]\) at \(v=uy\): each reciprocal product is log-convex. On an inward ray hitting the actual cutoff the bound stays true with zero actual product. Beyond the two-node cutoff both products vanish since \(p\le\max_i t_i\) by the orthogonality argument. The chord of \(1-e^{-W\mathcal J}\) on \([0,W_*]\) proves (212.2). It is also valid to use the unshortened integral defining the Jensen lower bound, or to subdivide that one interval.

For the V94 uncut pressure term on this patch only \(b sR<1\) is needed. The exact price beyond \(-h^2\delta/(1-bs x)\), unlike a maximum-denominator bound on the entire variance, satisfies
\[
 h^2s^2\Big[\sum\frac{t_i^2}{1-bs t_i}-\frac1{1-bs x}\Big]
 \le b^2h^2s^4\left[\frac{V_0}{(1-bs x)(1-bs p)(1-bs r)}
          +\frac{W}{(1-bs p)^2(1-bs r)^2(1-bsR)}\right].            \tag{212.3}
\]
This is precisely (212.1) at \(v=-bs\), with no derivative or second regression invoked.

## 3. A two-endpoint cubic hinge rule

For \(0<e<x,\ g(t)=c_g(t-e)_+^3,\ c_g>0,\ T(t)=t(t-x)(t-e)_+^3\) we have
\[
     J=\sum t_i(t_i-x)g(t_i)\le c_g[\Sigma_0 T+W\mathcal H].        \tag{212.4}
\]
If \(r\ge e\), take \(\mathcal H=R+2L-x-3e\). Indeed replace T above by its uncut polynomial majorant, which agrees at both nodes; division by \(Q^2\) gives precisely the quotient \(t+2L-x-3e\). For \(r<e\) put \(f(t)=T(t)/(t-r)^2\), extended by zero at r. Take
\[
   \mathcal H=\max_{t\in\{0,R\}}
       \frac{f(t)-f(p)-(t-p)f'(p)}{(t-p)^2},                     \tag{212.5}
\]
using the removable value at p. To see this suffices, subtract \((t-r)^2[f(p)+(t-p)f'(p)]\) and divide by \(Q(t)^2\). The resulting secant is the displayed function of t. It has **no strict interior maximum**. Indeed \(f'''=0\) below e; above e polynomial division gives
\[
 f'''(t)/6=1-\frac{A}{(t-r)^4}-\frac{4B}{(t-r)^5},
 \quad B=r(x-r)(e-r)^3>0,\quad A=[w(x-w)(e-w)^3]'_{w=r}.
\]
Its sign goes from negative to positive at most once, since \(u^5-Au-4B\) has exactly one positive root. The secant derivative is \(\int_0^1 v(1-v) f'''(p+v(t-p))\,dv\). This integral too changes sign at most once from negative to positive as t increases. On the right of p the unnormalized densities in w are \((w-p)(t-w)\) on \([p,t]\); on the left \((p-w)(w-t)\) on \([t,p]\). Each family orders by increasing likelihood ratio (divide at any common point), and a left interval precedes a right interval. Weighting a function with a single negative-to-positive crossing preserves the claimed sign order, since the likelihood ratio at the crossing separates its positive and negative parts. This proves the endpoint assertion, including piecewise \(C^2\) joins. Thus (212.4) retains the actual zero-hinge behavior of the smaller node, rather than forcing a polynomial continuation on it.

## 4. A single signed scalar comparison

Take the V94 scalar with T158 support shift and T175 multiplier U. Put \(q=s^2,\ S\) the nominated nodal radius, \(p_s=sz+B,\ m=Ef,\ B=ab,\ f_*=\tfrac{27}{100}+\tfrac{22}{100}\sqrt{1-B}\). Denote by \(C_0+C_1W\) the right-hand side of (212.3) plus \(bs^3\nu\) times that of (212.4). The undischarged spatial score, after allocating \(.04675G\) and \(.003\mathcal D\) **once** with \(G=s^4(V_0+W),\ \mathcal D=(1+s)(s-S)^2\), is bounded below by
\[
 \begin{split}
 A_0={}&4(1-Y_0)-\delta[h^2/(1-bs x)+sP]
   +(q-1)(f^2-f_*^2)+2B f_*(f-f_*)+2(f-p_sm)^2+B(m-f_*)^2\\
 &+bs^3 F(xz-a)+U[p_s(q-1)+B]-.003\mathcal D-C_0,\\
 \mathscr S\ \ge{}& A_0+(\mathcal A-C_1)W+.04675G-\mathscr P(G).
 \end{split}                                                     \tag{212.6}
\]
If the term \(2(.49^2-f_*^2)(p_s-1)^2\) is used it must be charged against the separate **single** ordinary dilation comparison, on disjoint patches. Nothing above assumes that credit. Use the actual field and no extra angular primitive debit; in the indicated x-range V176's active correction vanishes. The T181-type height wedge, if used, preserves the bracket and decreases (212.3) so long as \(0\le\widehat h\le h\). Any drift or derivative repair must still be proved separately. In particular (212.6) is not obtained by adding (211.4) to V94.

There is no W search. For **each required alternative**, minimize (212.6) on \(0\le W\le W_*\) separately. The price \(\mathscr P\) does not include any subtraction already accounted above:
* for \(\mathscr P(G)=G/(A+DG)\), \(A,D>0\), test endpoints and \(G=(\sqrt{A/\lambda}-A)/D\) when \(\lambda>0\);
* for \(\mathscr P(G)=\sup_{0\le v\le v_*}(2v\sqrt G-wv^2)-\phi G+J_0\), \(w>0\) and \(J_0\) independent of G, test endpoints and \(G=[v_*/(\lambda+\phi)]^2\) if \(0<\lambda+\phi<1/w\).
Here \(\lambda=.04675+(\mathcal A-C_1)/s^4\), and only interior candidates in the actual G interval are used. The rules follow by differentiation, including the linear part \(G\le w^2v_*^2\) of the second price. Thus the maximum of any finite list of required spatial prices is handled without summing them. On the low-ratio option the integrated inequality need not consume \(.003\mathcal D\), in which case retaining its debit is conservative. In the other options the bare .006K remains reserved for the integrated proof, not present as a further scalar credit.

This eliminates all principal-slot variables, including the fourth moment and hinge slope, at fixed \(s,x,z,a,b,\mathcal M\). The signed price and rank hypotheses, scalar sign, and admissible differentiated field are logically separate inputs. No numerical minimization of (212.6) is part of this proof.