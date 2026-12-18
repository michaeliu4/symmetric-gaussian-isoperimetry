# Reflections R153. Repair of S98g/h normalization, retaining the one-tenth obstruction

## 1. What changes

Keep S98g §2 through the normalized kernel bound for \(\Phi/W\), with \(s=\sqrt q=x^4,\ R^2=1+s^2,\ W=\sqrt2/R,\ h=s^2/R^2,\ z=a\sqrt h,\ c=b/R,\ \lambda=\sqrt\pi b/2,\ r_0=\sqrt{2/\pi}\). The displayed (g.4) in the original S98g is **false**: the final term in \(W\lambda r_0 c\) is \(b^2/R^2\), not \(b^2/R\). At \(s=1,\ a\to0\) the signed integral by dominated convergence is
\(e^{b^2/4}[1+\lambda(1-2\Phi_{\rm Gauss}(b/\sqrt2))]=1-b^2/4+O(b^4)\); the old coefficient is \(.2515-.988/\sqrt2<-.44\).
V83 and V84 inherit this error in “unchanged” (g.4): the intended coefficient there is \(.503\sqrt2/R^3-.988/R^2\). Their moment comparisons and the normalized S98g endpoint estimates are separate and do not themselves give the old unnormalized coefficient. Similarly R146–148's references to \(A_0\) are to be read with the negative term over \(R^2\), not R. This repair does not use V83 or V84. The raw normal integral (g.3) and a direct ODE evaluation of that original integral (as opposed to invoking (g.4)) have no such issue.

The replacement below proves, under S98h's hypotheses (smooth compact convex, centrally symmetric ordinary even-stable \(H=u-b,\ 0<b\le.065\), both Gaussian masses \(1/2,\ P\le1/\sqrt\pi\)), that \(\max_i\kappa_i^2>.10 q\) somewhere, hence also S98g's .03. It retains the good-region scalar margin used in S98i and V86; the other inputs of those notes are not re-audited here. It is a necessary concentration condition, **not** a solution of the half problem. S98h and the historical files should remain available with this superseding note.

## 2. Strengthened scalar bound below one tenth

For \(a^2\le .10\) one has
\[
 \Phi\le W+A_0 b^2+B_0 ab+D_0 a^2,\quad
 A_0=\frac{.501\sqrt2}{R^3}-\frac{.9967}{R^2},\quad
 B_0=\frac{x^{12}}{R^4}\left(.669-\frac{.988\sqrt2}{R}\right),\quad
 D_0=\frac{\sqrt2 x^{16}}{R^5}\left(.08425-\frac{.64}{R^2}\right).
\]
Indeed, by the endpoints in R146 §4 it suffices to replace .56 by .64 in the signed interpolation gap (146.1). For clarity the normalized bound is
\[
 \Phi/W\le1+.501c^2+.08425 h z^2-.988 h c z
       +(b/\sqrt2)(.669 h z-.9967 c)-.64 h(1-h)z^2 .
\]

Use R146 §§1–3 with the explicit Taylor terms through \(k=10\) in R147 §2 and the positive-side correction and (148.1) in R148. We use only those formulas, not the reported R148 small-z column; a separate correction to that column is given below. On the negative half-line, with \(H=\max(H_1,.5),\ \alpha=\sqrt{H/2}/3\), add one more elementary gain. For \(r'=\alpha v^2\in[1,2]\) and \(x'=zv\le1\),
\[
  1-(1-x')^{r'}\ge x'\{1+(r'-1)(1-x')\}.
\]
This is the tangent bound for the concave power \(r'-1\). In (146.2) square it and retain the linear improvement over the baseline \(v^2/H\). On \(v\in[l,u']\subset [1/\sqrt\alpha,\min(1/Z,\sqrt{2/\alpha})]\) with \(Z\ge z\), the additional contribution is at least
\[
 \frac{1.884}H\int_l^{u'} v^2(\alpha v^2-1)(1-zv)\phi(v)\,dv .
\]
No prior correction was taken on this interval. Here \(\phi\) is the standard normal density. This is an affine increment to A,B in R146 §3. For the rational lower bounds take \(\alpha_-\) the lower root bound for \(\sqrt{H/2}\) divided by 3, \(l\) the upper root bound for \(1/\sqrt{\alpha_-}\), and \(u'=\min(1/Z,\text{lower root bound for }\sqrt{2/\alpha_-})\). Use \(r'_-=\alpha_-v^2\) **in the tangent inequality itself**, permissible since \(1-(1-x')^r\) increases in r. Thus the right endpoint need not be rounded down using the upper \(\alpha\). Other moment conventions are as in R146–148, with Taylor orders 99 and 100 for the truncated Gaussian moments.

The following table gives a lower bound for every degree-14 Bernstein coefficient (R146 §3 substitution \(t=z(1+1.98Z)/(Z(1+1.98z)),\ y=1+1.98Z(1-t)\)) of
\[
 y^4\sum_{j=0}^{10}c_j t^j+(A-.64)y^2+B Z t y+C Z^2t^2.
\]
In each row \(Z^2\ge .10 H_1\), so this covers all h.

| L | \(H_1\) | Z | lower |
|---:|---:|---:|---:|
|0|.25|.160|.00471|
|.25|.40|.200|.02301|
|.40|.50|.224|.04067|
|.50|.575|.240|.03493|
|.575|.675|.260|.02246|
|.675|.75|.274|.02826|
|.75|.85|.292|.02663|
|.85|.925|.305|.04316|
|.925|1|.317|.05469|

Divide by \(y^2\) to conclude. The end cases are interpreted by continuity.

## 3. Pointwise absorption

Use S98h notation from now on (\(c=.30\) is the Codazzi parameter, not \(b/R\) in this section). Set \(r=R/\sqrt2,\ p=x^8=2r^2-1,\ m=.317,\ \chi=\sum a_i^3,\ Z=\sum a_i^4,\ \chi^2\le Z\le m\chi\); \(0<y\le1\) is the tangent center, \(K(y)^{-1}=2y^2r(y)(1+r(y))\).
Set
\[
 \begin{split}
 N_{\rm true}&=-A_0 b^2-B_0 b\chi-D_0 Z,\\
 N&=N_{\rm true}-.0001 b^2/r^2,\\
 r^7 N&=A b^2+C x^4 b\chi+D Z,\quad
 A=(.49825r-.2505)r^4,\quad C=(.988-.669r)p r^2/4,\quad D=(.32-.08425r^2)p^2/4.
 \end{split}
\]
Keep \(J,B(x),g\) from S98h (h.1), §2 and its tangent estimates. We verify (h.2) for this N; it is smaller than the available gain, retaining at least \(3.6\cdot10^{-5}b^2\) before division by K on \(x\le1.2\).

On \(x\le1.2\), \(N<.010\) since the coefficients of \(b^2,b\chi,Z\) are respectively at most .30, .09, .060. The positive polynomials to check by S98h §4 binomial substitution on \([.707,5/3]\) cut at \(.9,1,1.1,1.3\) are
\[
 .30r^3-.49835r+.2505,\quad 16(.09)^2r^{10}-(.988-.669r)^2p^3,\quad .060 r^7-D .
\]
Minimum coefficients exceed .00319, .00404, .00106, respectively.

For \(x\le1\), use S98h §3's tangent loss unchanged, leaving \(x^2 fN,\ f=2r(r+1)-.63\). Rather than the independent 1.243 upper bound, use
\[
 \chi+cZ\chi+8c(m+\chi)(Z-\chi^2)
       =\chi(1+c\chi^2)+c(8m+9\chi)(Z-\chi^2).
\]
Here \(1+c\chi^2<1.031,\ bc(8m+9\chi)<.106\). Thus it suffices that the surplus \(Z-\chi^2\) have positive coefficient in the comparison and that the remaining quadratic be positive definite. Since \(A>0\) and \(x^4\le1\), these follow from
\[
 fD+[c(1-p)-.106]r^7>0,\qquad
 4 f A(fD+c(1-p)r^7)-(1.031r^7-f C)^2p>0
\]
on \([.707,1]\), degrees 9 and 16 with minimum binomial coefficients \(>.01713,>.00480\).

For \(x\ge1.2\), \(A>0,\ B_0\le.669(3\sqrt3/16)<.218\), and \(D_0<.0341\): its positive part is bounded by the maximum of \(\sqrt2(.08425t-.64t^3)\) on \(t\ge0\). Apply S98h's tail comparison with the same constants. In particular
\[
 6.2/36-.30m^2-1.243(.065)m-4(.218(.065)m+.0341m^2)>.08 .
\]
This is slack in (h.2) divided by \(x^2R^2\); for \(K(y)\ge1/4\) it more than covers the required \(1.2\cdot10^{-5} b^2\) in the scalar bound before division by K, even without the reserve.

For \(1\le x\le1.2\), keep S98h §4 through the completion of squares including \(C_0=4-.30(1-30v)_+^2,\ v=x-1\); indeed if N is negative then \(v>1/30\). With \(L=1+2v+5v^2+4v^3-3v^4,\ H=L+14v^6\) we have \(L\le r\le H\). Apply (h.3) with
\[
   A_*=(.49825L-.2505)r^4,\quad C_*=(.988-.669H)p r^2/4,\quad D=(.32-.08425 r^2)p^2/4 .
\]
That is, prove
\[
 C_0(A_* b^2+C_* x^4 b\chi+DZ)+2 L r^8 B v^2-H r^6 x^2 J>0.
\]
Use exactly the two triangles and both endpoints of Z as in S98h. In the \(\chi^2\) case divide the first and third terms only by \(w^2\), as there. The only change in the polynomial boxes is that for triangle 2, \(Z=\chi^2\), \(v\in[0,1/30]\), split the triangle parameter \(z\) at \(1/2\). The degrees and zero counts for the S98h table are unchanged (neither piece of the split has any zeros); all nonzero coefficients exceed .002 and all zeros have w-index strictly below degree. The variables \(w,z\) are those of S98h §4, independent of the gamma notation. The signs prove (h.2), including \(w>0\) and either endpoint in z.

This completes the pointwise step. Substitute into S98h §§1–2 for the obstruction and into S98i §2 for the good-region estimate; the margin is stronger than required.

## 4. Separate repair of R148's small-z column

The old table lower-bounded the polynomial **before division by \(y^2\)**. This by itself is insufficient. To verify the stated .53 (and .55 on \([.4,.55]\)) saving, split the small-z interval at .47. In each of the two parts \([z_0,Z']\) use the original R148 formulas (without the extra gain of §2 here), substituting \(Z'\) for \(Z_0\), and subtract the required saving times \(y^2\) in the degree-14 test. Restrict the degree-14 Bernstein coefficients \(b_i\) to \(t\in[t_0,1]\), \(t_0=z_0(1+1.98Z')/[Z'(1+1.98z_0)]\), by replacing the coefficient of index i by
\[
 \sum_{j=0}^{14-i}\binom{14-i}{j}t_0^j(1-t_0)^{14-i-j} b_{i+j}.
\]
In the six rows of R148 in order, the minimum coefficients of the two parts exceed respectively
\[
 (.00798,.00094),\ (.05137,.00069),\ (.05481,.00698),\
 (.06005,.01826),\ (.08330,.04295),\ (.08998,.05189).
\]
This proves the requested savings, not the larger rounded values formerly inferred from the small-z column. The large-z part is unchanged. No .53 or .55 result was needed for the one-tenth obstruction above.

An optional rational replay accompanies this note. It performs fixed polynomial expansions and lower Taylor arithmetic, not an enumeration of geometric candidates.

**Internal review.** Stability independently cold-read Sections 1–3 and matched the exact arithmetic replay. Variations independently cold-read the transfer to V86 and reran the author replay. The main B053 proof does not use this repair.
