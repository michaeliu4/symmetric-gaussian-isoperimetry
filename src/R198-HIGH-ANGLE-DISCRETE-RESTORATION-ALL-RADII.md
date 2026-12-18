# R198. High-angle discrete restoration through pressure .15 on the entire radial ray

Assume R179's T133 paired hypotheses with \(.10\le b\le .15\), and use R193 notation. **Use precisely the four barrier pairs of R177 §2 with \(\beta=b/.065\)**, no rescaling in that definition. Write \(\bar P\) for linear interpolation at \(x\in[.50,1]\) between those neighboring angle nodes \(1/\sqrt{j+1},1/\sqrt j\). Then, on all \(s\ge0\),
\[
 \boxed{\quad4(1-Y_\alpha(s))\ \ge\ 
     \bar P(s)+\frac{2b^2}{9(1+s^2)}
      +\frac1{10}{\bf1}_{\{x\le 1/\sqrt2\}}{\cal B}_{.30}(s)G.\quad} \tag{198.1}
\]
This uses no real-angle reference or derivative on the outer interval. On \(.50\le x\le .55\) the alternative B100 real-angle bound plus the corresponding **real** angular margin remains available. Take either whole bound or their maximum; do not add the gains from the other comparison. They are pointwise lower estimates on the same unmodified tube functional, not vector fields or coefficients to be differentiated through a switch.

## Proof

The useful repair relative to R183 is a **positive** radial perturbation, despite some negative residuals if the old test alone is extrapolated. Write \(a=1/\sqrt j,\ p=1+s^2,\ R=b/p+2as/p^2\), with \({\cal L}\) as in R177. Then
\[
 p^4{\cal L}(p^{-1})=-p^3+6a^2s^2(1-s^2)-2bas p(s^2-1)+b R p^3 .
\]
That is, the decaying perturbation tends to help precisely where a constant correction to a subsolution would hurt. For each of the four nodes use \(P_j^+=P_j+2b^2/(9p)\). The endpoint \(P_j^+(0)=-1.659+2b^2/9\) lies below \(4(1-Y_j(0))\): by R179 and R177,
\[
 Y_j(0)
 \le1.414214(1+b^2/6+.055 b^4)(1+.503 b^2)-.99808 b^2
 \le 1.414214-.0465 b^2 .
\]
The last inequality uses \(b^2\le.0225\). The value at infinity and both interface conditions are unchanged.

Since \(|\gamma/b-1|\le.00192\), it remains only to check
\[
              D=4(1-.00192b R)-{\cal L}P_j^+>0.
\]
For completeness the following are lower bounds for the coefficients of \(p^4D\) on L and \(v(v^2+y^2)^4D\) on R, \(v=1+z,\ y=1-z\) as in R177:
\[
\begin{array}{c|rr|rr}
 j&\#L&\min&\#R&\min\\\hline
 1&16&.00497&2&.17962\\
 2&4&.01070&2&.10488\\
 3&4&.00995&2&.00849\\
 4&2&.00974&2&.01721
\end{array}
\]
Use R177's Bernstein transform with degrees \((6,1,n+12)\), \(n=\deg_z P_j\) in the current piece; \(\beta\in[20/13,30/13]\), \(a\) in the original width \(10^{-10}\) bracket and \(a^2=1/j\) where it occurs as diffusion coefficient. The z intervals are equal divisions of \([0,1]\). For explicit reproduction, multiply the **first** cleared R177 expression at .00192 instead of .004 by \(p^2\) on L or \((v^2+y^2)^2\) on R; subtract the above cleared perturbation times \(2b^2/9\). On R its cleared numerator before that factor, putting \(p_v=v^2+y^2\), is
\[
 v[-p_v^3 y^2+6a^2v^2(y^2-v^2)y^4-2bavp_v(v^2-y^2)y^3+
          b(b p_v+2av y)p_v y^4].
\]
This checks the four fixed univariate coefficient lists, not geometric cases. R177's maximum principle gives the nodal statement. T137 then gives interpolation on \([.50,1]\), and R196 adds the displayed gain **only** through \(1/\sqrt2\). No upper enclosure on the new ray is claimed.