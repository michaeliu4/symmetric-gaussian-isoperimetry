# R229. Outer radial comparison at .20 to .22

Under R179's paired pressure hypotheses, \(.20\le b\le.22\), the following refinement of R177 is available at every \(s\ge0\) when \(x\ge1/2\):
\[
 4(1-Y_\alpha(s))\ge\bar P(s)+b^2\left[\frac{4-s^2}{18(1+s^2)}-.10\right]. \tag{229.1}
\]
Here \(\bar P\) is T137's neighboring-node linear interpolation in x of exactly the R177 polynomials \(P_j\), with the same normalizations and \(\beta=b/.065\). No angular gain is included. This is a scalar comparison, not a pressure extension.

As in R213 put \(p=1+s^2,\ R=b/p+2as/p^2,\ a=1/\sqrt j\) at each node \(j=1,2,3,4\). The lower barrier is \(P_j-b^2/18+5b^2/(18p)-.10b^2\). It preserves the matching and limiting conditions. Indeed by R179, \(|\gamma/b-1|\le.00413\), and
\[
 Y_j(0)\le1.414214(1+b^2/6+.055b^4)(1+b^2/2+.127b^4)-.99587b^2
 \le1.414214-.034b^2
\]
by the upper endpoint in the positive coefficients after cancellation of the constant. In particular this suffices at zero since \(P_j(0)=-1.659\).

For R177's differential comparison, use \(\mathcal L 1=1+bR\) in the R213 replay. That is, test
\[
 4(1-.00413bR)-\mathcal L(P_j-b^2/18+5b^2/(18p)-.10b^2)>0.
\]
Use R198's collected degrees, clearing factors and ordinary Bernstein transform on \(40/13\le\beta\le44/13\). In order of j the lower bounds on all coefficients are
\[
\begin{array}{c|rrrr}
\text{left, 16/4/4/2 equal intervals}&.01295&.05972&.05754&.05568\\
\text{right, 2 equal intervals}&.31545&.16500&.04907&.04268 .
\end{array}
\]
The R177 maximum principle followed by T137 gives (229.1). The precise polynomial operations are in the rational companion; as in R213 it suffices to enclose the affine coefficient a at the two indicated rational endpoints of width \(10^{-10}\).