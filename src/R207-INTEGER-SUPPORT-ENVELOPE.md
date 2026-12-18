# R207. Exact integer support envelopes from a four-root motion

No stationarity, curvature cap or integrality of any *effective* rank is assumed. Let \(d\ge3\) be the actual integer number of slots, \(\alpha_i\ge0,\ \sum\alpha_i^2=1\),
\(c=\sum\alpha_i,\ x=\sum\alpha_i^3,\ V=\sum\alpha_i^4-x^2\),
and set
\[
 P_\alpha(t)=\prod_i\psi(t\alpha_i),\quad \psi(u)=(1+u)_+e^{-u}.
\]
The compression below is simultaneous in both normal directions, every radius, and every positive integration weight. It can be used independently of the previous two-atom relaxations R199/R204.

## 1. Keep the integer occupancy

At fixed \(d,c,x\) the same vector \(\beta\) maximizes \(P_\alpha(t)\) for **all** real \(t\), minimizes the largest coordinate, maximizes the smallest one, and minimizes \(V\). Apart from permutation and coincident entries it is unique for the variance minimum. It has the form
\[
 \beta=(\underbrace{p,\ldots,p}_{k},q,\underbrace{r,\ldots,r}_{d-k-1}),
 \qquad p\ge q\ge r\ge0.
\]
Write \(V_*\) for its variance. More precisely, if \(t>-1/p\),
\[
 P_\alpha(t)\le P_\beta(t)
 \exp\left[-\frac{t^4(V-V_*)}{4D(t)}\right],\qquad
 D(t)=\begin{cases}
  1+tp,& t<0,\\
 (1+tr)(1+t\sqrt{(1-r^2)/3})^3,&t\ge0.
 \end{cases}                                                       \tag{207.1}
\]
For \(t\le-1/p\) the original product vanishes.

Indeed if a vector is not of the indicated form there are two strictly interior entries. Take these and one copy each of the minimum and maximum. Add a sufficiently small **positive constant** \(\epsilon\) to the monic polynomial with those four roots. Its four new roots are real and strictly inside the old extreme interval: test the signs at the extreme roots, the two negative troughs and one interior root. This applies even if the two interior roots coincide. The first three power sums are unchanged by Newton's identities; the fourth sum drops by \(4\epsilon\). The product of the four linear factors \(1+t\alpha_i\) increases by exactly \(t^4\epsilon\), and no clipping is introduced on any originally positive product.

By compactness the variance minimum has the indicated shape. Its uniqueness is shown below. Minimizing variance secondarily among the maximizers of the minimum or minimizers of the maximum gives the same shape, never worsening those objectives. Finally maximize \(P_\alpha(t)\exp[t^4 V/(4D(t))]\). At a positive maximum with two strictly interior slots the derivative of its log along the four-root motion is
\[
 t^4\left(\frac1{\prod_{\rm four}(1+t\alpha_i)}-\frac1{D(t)}\right).
\]
This is positive for \(t\ne0\). Inward, one of the four slots is at least p and another is positive. Outward, the smallest slot \(u\) is at most \(r\le1/\sqrt d\le1/2\) (there are four slots in this case); use AM–GM and Cauchy for the other three, then monotonicity of \((1+tu)(1+t\sqrt{(1-u^2)/3})^3\) up to \(u=1/2\). Strictness follows since the other three are unequal. This proves (207.1).

## 2. Explicit selection and feasibility

If all slots agree there is nothing to select. Otherwise let
\[
 \mu=c/d,\quad \sigma^2=1/d-\mu^2,\quad
 h=\frac{x/d-3\mu/d+2\mu^3}{\sigma^3},\qquad
 L=\frac d2(1-h/\sqrt{4+h^2}).
\]
At a two-level vector with occupancy j on the larger level, the standardized skew is \((d-2j)/\sqrt{j(d-j)}\), strictly decreasing, with inverse L. For \(1\le k\le d-2\) choose q between its values on the two-level vectors of occupancies k (the smaller level) and k+1 (the larger). The other two values p and r are fixed by the first two moments, with \(p\ge q\ge r\). Explicitly, with \(m=d-k-1,\ \mu'=(c-q)/(d-1),\ (\sigma')^2=(1-q^2)/(d-1)-(\mu')^2\), take \(p=\mu'+\sqrt{m/k}\,\sigma'\) and \(r=\mu'-\sqrt{k/m}\,\sigma'\). These are precisely the order constraints: for \(q\le\mu\) the only nontrivial one is \(q\ge r\), equivalent to \(q\ge\mu-\sqrt{k/(d-k)}\,\sigma\); for \(q\ge\mu\) the corresponding upper bound is \(\mu+\sqrt{(d-k-1)/(k+1)}\,\sigma\). The third sum is strictly decreasing, since its derivative at fixed c and second sum is \(3(q-p)(q-r)\), by subtracting the two constraints. Thus \(k=\min(d-2,\lfloor L\rfloor)\), and at a tied endpoint either representation is the same vector. This proves uniqueness by the existence in §1, without a nonnegativity check of any extra roots.

For later monotone relaxations we can extend the formula to **real d** in the range
\[
 1+x^{-2}<d,\qquad c_{\min}(x)<c<\sqrt d,\qquad x\le X_0(d,c),        \tag{207.2}
\]
where \(X_0\) is the third sum of the two-level vector of occupancy 1, and \(c_{\min}(x)=jP+Q\) with \(j=\lfloor x^{-2}\rfloor,\ jP^2+Q^2=1,\ jP^3+Q^3=x,\ 0\le Q\le P\). This is a genuine lower bound on c in every integer dimension: minimize c with second and third sums fixed on the positive slots of an optimizer. If not all equal the two gradients are independent and the Lagrange residual \(1-2\lambda u-3\eta u^2\) has at most two roots. With distinct positive roots its derivative at the smaller is negative, so that root is simple in the multiset by the second variation splitting two equal entries. This proves the asserted bound. In particular \(c_{\min}\ge1/x\) by Cauchy.

To check (207.2), allow the two-level occupancy L to be real. Then \(L\ge1\) because \(x\le X_0\); the smaller level is positive because \(x>1/c\) (the two-level identity is \(cx-1=P'Q'(d-c^2)\) for levels \(P',Q'\)). Thus \(L\le x^{-2}\) since \(P'\ge x\), and \(\lfloor L\rfloor\le d-1\) with strict inequality on the right. The preceding q construction works with real \(m>0\). If \(r\le0\), then \(q>0\) by \(c>\sqrt{k}\), and \(c\le\sqrt{k+1}\) forces \(k=\lfloor x^{-2}\rfloor\). Drop the r slots and normalize the remaining ones to second sum one. Their third sum is at least x, and their first sum at least c. But \(kP+Q\) at second sum one decreases as its third sum increases on \(P\ge Q\ge0\); hence \(c\le c_{\min}(x)\), impossible. All inequalities extend to admissible boundary data by continuity.

## 3. Derivatives and one-sided comparison

Let \(P_*(t)=\psi(tp)^k\psi(tq)\psi(tr)^{d-k-1}\) on these real-d cells. Put \(D_3=(1+tp)(1+tq)(1+tr)\). On the positive-product region,
\[
 D_3\,\partial_c\log P_*=-t^4pqr,\qquad
 D_3\,\partial_x\log P_*=t^3/3,\qquad
 D_3\,\partial_d\log P_*=t^4\int_0^r\frac{(p-u)(q-u)(r-u)}{1+tu}\,du .
\]
Indeed for \(f(u)=\log\psi(tu)\) take a cubic \(H\) with \(H(0)=0\) and \(H'\) interpolating \(f'\) at the three values. Then
\(f'(u)-H'(u)=-t^4(u-p)(u-q)(u-r)/(D_3(1+tu))\).
Differentiate the sum using H at that point; the varying multiplicity contributes \(f(r)-H(r)\). This gives all three identities, also by one-sided limits. Consequently the product decreases with c, increases with d, and increases with x outward but decreases inward. It is continuous through changes of k, and these signs extend through cutoff by nonnegativity and continuity.

For normalized support \(c=z/a,\ d=M/a^2\), the product **increases with a** at fixed \(z,M,x\) within (207.2): the integral is at most \(pqr^2/2\), since \((p-u)/(1+tu)\le p\) even inward. Hence \(aD_3\partial_a\log P_*\ge t^4pqr(c-dr)\ge0\). Moreover \(X_0\) increases along this path. At the two-level endpoint (levels P and R), differentiate the cubic \(F(u)=u^3-3(P+R)u^2/2+3PRu\) with derivative zero at the two levels. One gets \(aX_0'=3PR(c-dR)+dR^3\ge0\). The same calculation gives \(\partial_cX_0=-3PR,\ \partial_dX_0=R^2(3P-R)/2\). Thus on paths starting from admissible integer data, increasing d, decreasing c or increasing a under fixed M and z preserves \(x\le X_0\); the elementary rank and first-sum constraints in (207.2) must still be respected. No assertion on the feasibility of arbitrary extrapolated spectra outside those constraints is needed.

This is a support-sensitive exact reduction and does not by itself close a pressure interval. In particular (207.1) prices \(V-V_*\), not V; any use together with an existing full angular rebate must avoid double counting.
