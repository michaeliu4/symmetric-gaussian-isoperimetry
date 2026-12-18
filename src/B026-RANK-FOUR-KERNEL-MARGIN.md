# B026. An independent rank-four kernel margin

This optional strengthening of Rank R53 uses the **same** proven support range \(1.6\le u\le r\le 3.5\), ordinary rank-four convexity and \(.884\le\mu\le2/\sqrt5\). In the notation there, \(K_0<.102\) throughout this domain. This is a kernel inequality, not an independent circumference or inradius bound.

Write \(x=|r-R|\), \(L=r+3/R\) and \(M=(r^2-3)D-2r(2r-\mu)\). If \(a_0<0\), then \(b_0\ge0\) and \(K_0\le0\). Otherwise set \(u=r\) to upper bound \(K_0\); that upper bound is \([L^2+jM]/(2r^2 L^2)\).

For \(r<R\) one has \(M<0\): at \(r^2\ge3\) it is immediate, and at \(r^2\le3\) the positive first term is at most \(.44(3+.895\cdot1.6-1.6^2)<.84\), smaller than \(2r(2r-\mu)\). Use
\[
  j\ \ge\ j_-=(1+3/R^2)(1/2-\mu x/6)
\]
by the positive integral formula, \(\rho_4(r+zx)/\rho_4(r)\ge1-\mu zx\), and \(1+3/[R(r+zx)]\ge1+3/R^2\). Above \(R\) the case \(M\le0\) gives a bound of \(1/(2R^2)<.102\). When \(M>0\), use the increasing-in-\(r\) bound \(j\le2.30\) from R53. It remains to check
\[
 ((.204r^2-1)L^2-jM)(R/2)^4>0
\]
with \(j=j_-\) below, \(j=2.30\) above. Substitute \(R=2.233+.004v\), \(|v|\le1\), and use the normalized coefficient formula of R58 on the intervals below. A strict rational lower bound for each coefficient in ascending order is obtained by subtracting the absolute values of its nonconstant \(v\) coefficients from its constant:
\[
\begin{array}{c|l}
 [0,.637],\ r=R-x&19.9822,\ 15.5164,\ 11.0571,\ 6.8977,\ 3.2046,\ .05614\\
 [0,1.271],\ r=R+x&56.8142,\ 72.7398,\ 79.1707,\ 63.3514,\ 3.69036
\end{array}
\]
The intervals cover the required ranges because \(2.229<R<2.237\). Thus the ordinary rank-four chord/kernel loss with R53's moment bounds is less than \(.491\cdot.0764\cdot.102<.00383\), versus the rank-two pressure gap \(>.00449\). The analytic calculation is polynomial and does not sample shapes. The accompanying exact-rational verifier is optional audit evidence.
