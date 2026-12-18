# B092. Closing the small real-angle blend, .10 < x <= .15

Use V109/V110's amended trial and T146. R191 provides the low scalar with the required radial and adjacent-node height costs, plus angular reserve \(\gamma(x-.10)^2\), where \(\gamma=.04,.022\) on the strips cut at .12. R192 adds \(\kappa\mathcal D\), with \(\kappa=.024,.009,.002\) on successive right intervals cut at \(1.008,1.030,1.060,1.110\), zero elsewhere. T148 pays the full T146 angular cost and separately pays the hinge: V114's ratio gives \(bJ_F<.00021 V\) at \(x\le.15\), enough on both of T148's radial sectors (multiply by \(s^3\nu_*\)). We show that the blend costs no more than the two extra R191–192 reserves.

Use B091 displacement notation \(j=1-r,\ u=bx,\ H=h_L,\ F=f_L,\ J_h=h_H-H,\ N_f=f_H-F,\ U_0=F-.516(.93s+.01),\ U_B=U_0+.516(.01-B),\ V=N_f+.21414s,\ \delta=q-1+us\). For \(z\ge.93\) there is no change. Otherwise the support square is at least \(2(U_B+jV)^2\). The pressure debit per \(js^3\) is at most \(.92628u-.996B\) as in B091, and this is at most .008915 since \(B\ge b^2/2\ge b^2 x^2/(2\cdot .15^2)\). The linear-in-j term \(2Bf_*N_f\) is favorable and can be dropped.

**Left and outer right.** The exact signs in B092-outside-shoulder.py show no reserve is spent if \(s\le1\) or \(1.21\le s\le1.70\). On the left use the B091 polynomial minorant with .015s for the pressure factor, 1.016 for the denominator inverse, \(D(.10)\in[-.013,-.00584]\), and .008915 for the cubic debit. The positive q bracket uses .53474q in the negative \(q-1\) term and .5419q in the \(us\) term. The near-left discriminant is strictly positive. On the outer right take \(\delta=q-1+.015s\) as an upper bound in the adverse terms and denominators at most 1.02 through s=1.30 and 1.027 beyond. Apply the B091 square test with \(R=3.05,3.00,3.02+3(s-1.4)\), cuts 1.30 and 1.40. The reciprocal price remains valid on the slightly overlapping exact polynomial checking intervals.

**Right shoulder.** Put
\[
\begin{split}
 A&=2(q-1)FN_f+4U_BV-\delta[2.04 HJ_h+.5289q+.013-p_0]-s^3(.92628u-.996B),\\
 L&=2V^2+(q-1)N_f^2-1.02\,\delta J_h^2,\\
 C&=2U_0^2+\gamma(x-.10)^2+
     \kappa(1+s)[(s-1)^2+.996(s-1)u+.498^2(.20b-.01)x^2].
\end{split}
\]
The last term is at most \(\kappa\mathcal D\), since \(1-S\ge.498u\) and \(b^2\ge.20b-.01\). All replacements are unfavorable since \(J_h\ge0\) and the primitive bracket is positive. Thus \(C+jA+j^2L\ge0\) suffices. The exact coefficient of B in A is \(.996s^3-2.064V<0\) on \(1\le s\le1.110\) (V is affine on each delay piece, so the convex cubic minus affine reaches its maximum at an endpoint); take \(B=.01\) there. Above 1.110 take both endpoints of \([0,.01]\) by affinity. With B fixed the resulting quadratic in j is affine in b, so use \(b=.065,.10\). The B092-shoulder.py certificate uses \(t=s^{1/20}\), clearing by \(t^{30}\) (and \(t^{60}\) in the discriminant), and checks \(C,L>0\) and either \(A\ge0\) or \(4LC-A^2\ge0\) in the boxes. It exited successfully, smallest reported bound \(3.6730293\cdot10^{-6}\) in the subdivided replay and \(6.0941753\cdot10^{-6}\) in the direct/coarse replay. This closes the scalar chamber with exactly the same amended global trial, not by changing trial functions on different portions of the surface.
