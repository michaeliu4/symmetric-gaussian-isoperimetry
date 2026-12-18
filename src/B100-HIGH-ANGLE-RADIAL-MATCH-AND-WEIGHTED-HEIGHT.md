# B100. High real-angle radial matching and weighted nodal height

At a positive T133 maximum-gap contact of pressure \(.10<b\le.15\), use the R179 tilt and the B095/B098 notation. The R160 matched radial bound holds for every real \(0\le a\le.55\) and all \(s\ge0\) with
\[
                 k=4.10a^2+4.60ab+3.15b^2 .
\]
That is, \(4(1-Y_a(s))\ge4(1-Z_a)+d_a w(C_0-kw)\) with the exact same pressure node and derivative. In addition
\[
 4(1-Z_a)\ge
 \begin{cases}
   .2229\,\operatorname{dist}(a,I_*)^2&0\le a\le.50,\\
   .2160\,\operatorname{dist}(a,I_*)^2&0\le a\le.55 .
 \end{cases}
\]
In both lines the height assertion is for the exterior of the two active real nodes and at those nodes, not between them. The smaller-angle expressions B095 and B098 remain available separately, with stronger local slack/derivative bounds. No derivative across a switch between the radial expressions, discrete chord at large angle, or integrated medium-pressure sign is asserted here.

### Matched comparator

Put \(u=1/\sigma\), \(u-1/u=ab\). Thus \(1\le u\le1.043,\ \tau\le u/(u+1)<.511\), and \(\xi=a\sigma\le.55,\ b\xi\le.0825,\ d_{\rm real}\ge .9175/.3025\). The estimates of B098 with the same \(Z_0\) show \(.9703<Z_a<1.014\): use
\[
 1-.0867(.15)^2-1.0095\frac{.3025}{12\cdot.9175}>.9703,\qquad
 1+1.0095(e^{.000169}-1)+1.001917\frac{.15\cdot.55}{6}<1.014 .
\]
Here \(L(\xi)-L(0)\le.15^3\cdot.55/(12\cdot.9175)<.000169\).
R161 gives \(D_0\ge1-(.043/2.043)^2\), and \(0\le D_1\le .55(a+b)\). Indeed \(T_1=-u(u+3)/(4(1+u)^3)\) has magnitude between .12 and .126, \(0<T_2<.016\) follows by substitution (or the same Bernstein replay as B098 through 1.043), and \(u^2/[(u+1)^2(1+u^2)]\le1/8\). The error is less than
\[
 4(1.043)\big[(5/4)(1.014)(.55)^6+8(.150288)(.55)^5(.511)\big]<.27538.
\]
Since \(|bZ_a-\gamma|/b<.031617\), we have \(d_a>.692\) and \(|e|=|4(bZ_a-\gamma)/(bd_a)|<.19\).

Use \(1.9175\le B^2\le2,\ 1.384<B<1.415,\ C_0\le4.00680625\). Keep the R160 coefficients \(T=C_0-k-e,\ U=B(C_0-2k),\ Z=kB^2\) synchronized in k. At \(k=0,1.690625\) apply the box vertex checks of the first companion: \(15.7-A\) and \(17.6 L-N\) have coefficient lower bounds \(1.3687\) and \(1.0093\), where \(L\) is the inscribed polygon under the semicircle. For D, \(U>0,Z\ge0\), so its value at 1 dominates; the same algebra as B098 gives \(D<11.944\). The three budgets \(2\cdot1.9175(4.10,3.15,4.60)\) strictly dominate \((15.7,11.944,17.6)\). Thus the unchanged R159/R160 double-zero comparison gives the radial result.

### Integrate curvature, not a worst second derivative

For two active angles \(u_*<v_*\), both heights are one and \(v_*\le1/\sqrt{44}<.151\). This follows from \(b>1/\sqrt{k_{\rm active}}\) and \(b\le.15\) (R179). Only the genuine adjacent-node pair of T133/R179 is needed here. In the geometric variable \(\xi(a)\), set \(\kappa=-[(C-\gamma/2)Y_{\rm tot}+\gamma D]''\). When \(a>v_*\), the secant has zero slope, and the right slope is nonpositive, so
\[
 4(1-Z_a)\ge4\int_{\xi(v_*)}^{\xi(a)}(\xi(a)-t)\kappa(t)\,dt
 \ge4(.9175)^2 \int_{v_*}^a(a-h)\kappa(\xi(h))\,dh .
\]
The second inequality uses \(\xi'\ge1-ba\) and the nonnegative curvature lower bounds below. The left of \(u_*\) obeys the reflected estimate; there the first curvature row applies throughout.

With \(\kappa\) evaluated at \(\xi(h)\), the B095 total/Mills formulas give these decreasing rational lower bounds for \(2(.9175)^2\kappa\):
\[
\begin{array}{c|rrrrrrrr}
 \text{right endpoint of }h&.20&.25&.30&.35&.40&.45&.50&.55\\
 \text{lower bound}&.243&.237&.228&.215&.195&.167&.129&.077 .
\end{array}
\]
The second companion checks every bound using \(e^{-t}\ge1-t\) for Stirling's factor and its degree-three Taylor lower bound for the Mills factor. On division by \((a-v_*)^2\) the lower estimate is the mean of this decreasing staircase at \(v_*+(a-v_*)r\) under the triangular probability density \(2(1-r)\) on \([0,1]\). It decreases separately in \(v_*\) and \(a\), by monotonicity at each r. It therefore suffices to set \(v_*=.151\) and \(a=.50,.55\); direct rational interval lengths give .2229057479 and .2160058228. This keeps the much larger curvature close to the active nodes instead of charging the smallest far-end value to the whole interval.
