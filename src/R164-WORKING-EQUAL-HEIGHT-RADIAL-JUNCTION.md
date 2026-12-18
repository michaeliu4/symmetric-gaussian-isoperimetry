## R164. An equal-height diffuse junction with the exact first radial contact

Use the R163 hypotheses, require \(.94b\le\gamma\le1.06b\), and suppose **both** adjacent nodes have height \(Z_i=Y_i(\sigma_i)=1\) in R161. Only assume this where it has actually been shown. Write \(a=j^{-1/2},\ \ell=(j+1)^{-1/2}\), \(\delta_z=s^2+bsz-1\), \(H_z=d_z/g_z(s)\) with R160's g at z, and \(\overline H=\operatorname{lin}_x H_z\). Then
\[
 \boxed{\quad 4(1-Y_\alpha)\ \ge\ \delta_x\overline H+.710 V .\quad}      \tag{164.1}
\]
In particular this keeps both the discrete values of the sharp first derivative and a nonvanishing variance price. It does not pay the spatial terms involving derivatives of the calibration itself.

Here are details for the divided difference. For \(0\le z\le a\) let u, \(D_0,D_1\) denote the R161 functions at z, and put
\[
 D_*(z)=D_0(z)+(b-\gamma)D_1(z)+
        4u[-(21/2048)z^6+\gamma z^5 T_3(u)] .
\]
The recurrence at \(k=4\) for the mean and \(k=3\) for the Stein kernel gives, **at the two nodes only**,
\[
 |d_z-D_*(z)|\le4u[(5/2)z^8+16\gamma z^7\tau(u)].
\]
Indeed \(T_3'(1)=-21/2048,\ \|T_3''\|_\infty\le16,\ \|T_4'\|_\infty\le5/2\) by binomial comparison; in increasing powers the numerator coefficients of \(T_4'\) with denominator \(2048(1+u)^{10}\) are
\(1659,-48946,104672,40498,6010,-750,-768,-210,-21\).
Since \(a-\ell\ge .495a^3\), the sum of these two errors divided by the spacing is bounded by
\(41a^5+131\gamma a^4\le .0041a+.014b\).
For \(0\le z\le a\),
\[
 |D_0'(z)-z/4|\le .014z,\qquad |D_1'(z)|\le .53,\qquad
 |(D_*-D_0-(b-\gamma)D_1)'(z)|\le .002 z .
\]
To check these, use \(1\le u\le1.0033,\ 0\le u'\le .502b,\ u-1\le .502bz\), and on this interval \(|T_1|\le .125,\ |T_1'|\le.033,\ |T_2|\le.016,\ |T_2'|\le .05,\ |T_3|\le .05,\ |T_3'|\le1.25\). For example the successive contributions to the first error divided by z are at most \(.00054,.00125,.0063,.0013\); in the last error the \(z^6\) term contributes at most \(.000026 z\). Consequently
\[
 .22a-.05b\ \le\ (d_a-d_\ell)/(a-\ell)\ \le\ .28a+.05b.             \tag{164.2}
\]
Also \(.999<d_i<1.002\) by R161, so \(|4(b-\gamma)/d_i|\le b/4\) and R160 applies at both nodes. No values of the pressure-node heights at intermediate z were needed.

For \(G_z=1/g_z(s)\), write
\[
 \partial_z\log G_z=
 \frac{2zb^2-k'w-kw'}{4+z^2b^2-kw}-\frac{B'}{h+B}
          -\frac{b(s+\sigma-z\sigma')}{(s+\sigma)(s+\sigma+zb)} .
\]
On the stated central interval, \(h\in[1.397,1.429],\
 B\in[1.411,1.415],\ |w|\le.013,\ 0\le w'\le.254 b,\
 .351b\le -B'\le .354b\). These give
\[
 .97\le G_z\le1.03,\qquad
 -.022z-.41b\le\partial_z\log G_z\le .024z+.13b .
\]
Thus (164.2) gives
\[
 \frac{H_a-H_\ell}{a-\ell}\ge .18a-.49b .
\]
Finally the interpolation identity is
\[
 \operatorname{lin}_x(\delta_z H_z)
   =\delta_x\overline H+bs(a-x)(x-\ell)\frac{H_a-H_\ell}{a-\ell}.
\]
The negative cost is at most \(.49b^2s\cdot1.04x^2 V<.000023V\) by R136, absorbed by R163's unrounded gain \(.716-.54\cdot1.04\cdot.01\). This proves (164.1), with no sign assumption on \(s-S\).

**Status.** Explicit local junction estimate only. The coordinator checked the interpolation identity and signed price; the detailed nodal-derivative inequalities are retained for cold review. B061 separately establishes the actual small-pressure T131 tilt hypotheses, but not the global integrated inequality.
