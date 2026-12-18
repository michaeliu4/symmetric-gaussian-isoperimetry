# R213. Four outer radial nodes up to pressure .20

Assume R179's paired pressure hypotheses with \(.15\le b\le .20\). On the full ray and throughout \(.50\le x\le1\), the R177/T137 neighboring-node interpolation obeys
\[
 4(1-Y_\alpha(s))\ \ge\ \bar P(s)+\frac{b^2(4-s^2)}{18(1+s^2)} .
\]
Use precisely the R177 §2 polynomials with \(\beta=b/.065\), multiplied by their original normalizations, and interpolate linearly in x. No angular gain or additional rebate is included.

At each node replace the R198 lower barrier by \(P_j-b^2/18+5b^2/(18p)\), \(p=1+s^2\). It keeps both junction conditions and has limiting value at infinity below 4. By R179, \(|\gamma/b-1|\le.00341\). The boundary value at zero follows from
\[
 Y_j(0)\le1.414214(1+b^2/6+.055b^4)(1+b^2/2+.127b^4)
           -.99659 b^2(1+b^2/3)\le1.414214-.051 b^2 ,
\]
where one uses \(e^{b^2/2}\le1+b^2/2+.127b^4\) and retains both the linear and cubic terms of \(\sinh(bt)\) under the half-line Gaussian integral. In particular \(4(1-Y_j(0))\ge-1.659+2b^2/9\).

For the differential comparison put \(R=b/p+2as/p^2,\ a=1/\sqrt j\). As \({\cal L}1=1+bR\), it remains to check
\[
 4(1-.00341 bR)-{\cal L}(P_j-b^2/18+5b^2/(18p))>0.
\]
Use the identical clearing weights, collected polynomial degrees and ordinary Bernstein transform as R198, now on \(\beta\in[30/13,40/13]\). For j from one to four, on the left pieces with respectively 16,4,4,2 equal intervals all coefficients exceed \(.00960,.03101,.02958,.02857\); on the two equal right intervals they exceed \(.2521,.1505,.0170,.0288\). The single substitution is in the accompanying replay. R177's maximum principle at each node followed by T137 proves the claimed lower bound. This comparison is independent of the unresolved support and gradient costs.