# R210. A portable outer radial bound at pressure through .20

This is only a sufficient **scalar** statement for \(s\ge4\), without a directional, mean or gradient implication. It is independent of any earlier tail replay. In particular it does not assert continuation to a larger pressure.

Use the support notation of R206: \(.15\le b\le.20,\ b/2\le a\le b,\ da^2\le1.33,\ B=ab,\ v=bx,\ \delta=s^2+vs-1,\ z=a\sum\alpha_i,\ x=\sum\alpha_i^3,\ s=|A|,\ \sum\alpha_i^2=1\). Use \(G=s^4V,\ {\cal D}=(1+s)(s-S)^2,\ S^2+v S=1\), and
\(Y_\alpha=\int(C+\gamma\,\operatorname{sgn}t/2)e^{-bt-t^2/2}P_\alpha(st)\,dt\)
with \(0\le\gamma\le.22,\ 0\le C\le.58\).

Set
\[
 \beta=\operatorname{clip}((z-.20)/.76,0,1),\quad
 r=\beta^2[1+(.18+.40\beta+.30\beta^4)(1-\beta)] .
\]
In particular \(0\le r\le1\) since \(.18+.40+.30<1\). Let \(f,h,sP\) be the r-blends of low and high triples (r on the low one), subtracting **at least** \(.12r(1-r)s\) from the blend of \(sP\). The following componentwise bounds suffice. Write \(j=(l^2+.0065)/1.82,\ I=1.06(.623)^2/1.58\) for any \(.63\le l\le .66\).
\[
\begin{array}{c|ccc}
  &f\ \text{lower}&|h|\ \text{upper}&sP\ \text{upper}\\ \hline
 L&.49+l(s-1)-.021&.89s^{-.70}& j s^2+(.2079+I-j)s^{.18}\\
 H&.345+.735s&.68&.735^2s^2+.192s
\end{array}
\]
These cover an upper slope l with total delay loss at most .021. For example \(l=.65\) with increases .35 at 1.015 and .08 at 1.18 loses .01965. The matched low primitive with \(n=.82\), \(1.06 (.70\cdot .89)^2\) and nonpositive D correction satisfies the stated upper bound by dropping negative terms.

For any \(0\le m\le.55,\ 0\le f_*\le.49,\ s^5W\le2,\ \nu J\le.228(1-x)\), take \(L=2.10\). Then
\[
\begin{split}
 4(1-Y_\alpha)
 &-h^2[s^2-1+bxs^3/(1-bL)]-\delta sP+(s^2-1)(f^2-f_*^2)
   +2Bf_*(f-f_*)+2(f-m(sz+B))_+^2\\
 &-2.4 b s^3(.96-z)_+(zx-a)-bs^3\nu J\\
 &> WG+.19+.003{\cal D}+.11s+.20s(s-L).
\end{split}                                                       \tag{210.1}
\]
In particular \(\nu\le .95,\ g(t)\le.36 t^2\) gives the hinge bound as in R206. Unlike (206.1), (210.1) uses the **full** worst pressure denominator \(1-bL\), hence already pays \(bh^2s^2\sum\alpha_i^2\,s\alpha_i/(1-b\min(L,s\alpha_i))\). No separate angular pressure loss from replacing that average by its value at x is necessary here.

## Reduction

On the outward side \(P_\alpha(y)\le(1+y)e^{-y}\) for \(y\ge0\) by the log derivative \(-y\sum\alpha_i^2/(1+y\alpha_i)\le-y/(1+y)\). Inward \(P_\alpha(-y)\le e^{-y^2/2}\) even past cutoff. Consequently
\[
 sY_\alpha\le 2(.69)+.58\int_0^\infty e^{-y^2/2+.05y}dy<2.14
\]
by completing the square. Also \(V\le x^{4/3}-x^2\le4/27\). Thus \(4(1-Y_\alpha)-WG-.19>1.55\). Drop the nonnegative B term, take \(f_*^2=.49^2\) in the negative term, and use \(S\ge.90\). If \(z\ge.96\), drop both the centered square and the zero displacement term. Otherwise evaluate the centered square at \(m=.55,\ B=.04\), which leaves its argument positive even at the low lower bound. Below \(z=.20\) increase z to .20 throughout, since the displacement product \((.96-z)(xz-a)\) is increasing there. This clipped-up case only uses \(x\le1\).

In the upper bound on \(sP_L\) replace \(s^{.18}\) by \(.65\sqrt s\), and take \(h_L\le.68/\sqrt s\); these hold by \(s\ge4\). Denote the resulting upper blended \(sP\), with the indicated subtraction, by \(s\widehat P\). In particular \(\widehat P/s\ge.22\), since \(j>.22\) and the .12 blend subtraction divided by s is absorbed by \(.735^2-j\) on the high side.

All the remaining pressure terms can be priced at \(b=.20,\ a=A:=\max(.10,a)\). Indeed before any clipping \(zx-a\ge0\) by Cauchy, and remains so after increasing z. Raising a to A costs at most \(2.4b(.76)(.20-b)/2\) in the coefficient of \(s^3\). Raising b saves at least \((.20-b)[x\widehat P/s+.228(1-x)]\), which dominates this cost. This argument also applies if the displacement term is omitted.

When z is not clipped up, improve the angle cap as follows, using \(w=\min(z,.60)\):
\[
 x\le X=1-C_0(w-A)^2,\qquad C_0=.90,\ .82,\ .73
\]
on \(z\le.40,\ .40<z\le.50,\ z>.50\), respectively. Indeed \(\tau=\max\alpha_i\) satisfies \(z\le a\tau+\sqrt{1.33(1-\tau^2)}\) by Cauchy. Put \(e=(w-A)^2/1.33\le.25/1.33\); then \(1-\tau^2\ge e\). For \(\tau\le1/\sqrt2\), \(x\le\tau<X\). Otherwise \(x\le\tau^3+(1-\tau^2)^{3/2}\le (1-e)^{3/2}+e^{3/2}\). Finally \((1-e)^{3/2}\le1-1.5e+.5e^2\) by the tangent bound on the square root. On the three intervals \(e\le .09/1.33,.16/1.33,.25/1.33\), so \((1.5-.5e-\sqrt e)/1.33\) exceeds the corresponding \(C_0\).

## Polynomial sign

The lower comparison is affine in x. Use endpoints 0 and X, also 1 at \(z=.20\) for the clipped-up sector. Multiply by \(t^8,\ t=1/\sqrt s\). Use the ordinary tensor Bernstein coefficients at the collected degrees in \((z,t,A,l)\) on the above three z ranges cut additionally at \(.60,.96\); in the pure low case no z dependence remains. Split t once at .25, and leave \([.10,.20]\) and \([.63,.66]\) unsplit. The degrees are at most \((16,10,2,2)\). All coefficients are nonnegative; among those of t-index at least two the following strict lower bounds hold, sufficient since \(t>0\):
\[
\begin{array}{c|cc}
 &0\le t\le.25&.25\le t\le.50\\\hline
 .20\ \text{to}\ .40\ \text{including clipped}&.0000105&.000314\\
 .40\ \text{to}\ .50&.0107&.00121\\
 .50\ \text{to}\ .60&.0262&.00143\\
 .60\ \text{to}\ .96&.0482&.00698\\
 \text{pure low}&.154&.0556
\end{array}
\]
The companion replay spells out the single substitution and coefficient transformation. There is no division by \(1-r\), nor a cutoff assumption on the largest curvature.
