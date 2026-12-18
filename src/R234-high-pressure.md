# R234. Angle .50 through .68 by projected contact, under pressure .20–.22

Take the T133 hypotheses, R173/R179, B136, G186c, R233 and the **same trial** and conventions as Rank R174 §§1–2. Let \(.50\le x\le.68,\ 0<s\le2.50\). Assume the D bounds (174.2), any low bump \(\Omega\ge-.0023\) supported on \([0,.90]\), and \(0\le\nu\le\min(s,.95)\) with the same hinge. Thus in particular the r blend has origin .22 and threshold .96. Write \(q=s^2,\ H=(1+s)(s-1)^2,\ \mathcal T=\min(.02(s-1)_+^4,.11s),\ d_x=x-\chi\). Take
\[
 W=\begin{cases}
 .10(2/(1+q))^{5/2} &s\le1,\\
 .10s^{-5}e^{.30(1-1/q)}&s\ge1 .
 \end{cases}
\]
Then with the **unclipped** pressure in the left side \(\mathscr L\) of Rank R174 (same positive-part mean lower bound), one has
\[
\begin{split}
 \mathscr L+2(.49^2-f_*^2)(p-1)^2+.03475G
 >{}&.003\mathcal D+.087s(s-2.38)_+\\
 &+\begin{cases}
 WG+.19d_x^2+\mathcal T,&z\le.74\ \text{or}\ s\le1,\\
 \displaystyle\max\left\{(.0165-.016(s-1))_+
      +\frac{qd_x^2}{28-.05/[.00288(1+s)]},
   \frac{G}{2q+7H+22G}-.012G\right\},&z\ge.74,\ s\ge1 .
 \end{cases}
\end{split}                                                         \tag{234.1}
\]
At shared endpoints both alternatives hold. This is conditional local scalar algebra only. In particular the .03475 credit requires an integrated derivative account as in Rank R174; it is **not** the .012 term of the price. Clipping at 2.10 is covered, since \(\max\alpha_i\le x^{1/3}<.88,\ \sum\kappa_i(\kappa_i-2.10)_+\le s(s-2.38)_+\), and the unclipped pressure debit is larger; require Rank R172's operator bound .087 for that use.

**Proof.** Use both G186c real-angle barriers, taking the minimum. For \(z\le.74\), bound \(J\le.36(4/27), V\le4/27\), the pressure denominator below by \(1-.88bs\), and drop the .03475 and \(p-1\) credits. Do not charge these twice. Clip z up to .22 on that sector as in R232. For \(.65\le z\le.74\), retain R232's lower bound \(a\ge.175+x-.579-1.24(.80-z)\). We may safely use \(x\le.58+1.26(.80-z)\) on \(z\le.74\) too: it is automatic up to .65, and follows from R232 above.

For \(z\ge.74\), take Rank R174's support cap and corresponding a bound. Put \(c=a/z,\ \mu=\min(.43,z(zx-a)/(M-z^2))\), using its M tiers and B136 mean tiers. Then \(.10\le c<.30\), and the R233 credit \(K\mu(x-c)/s\) applies above \(10/13\); use zero below, with short/long change at \(20/21\). Take T and R as in Rank R174 §2, using \( .70<T<.88,\ R<.20\) by the endpoint comparisons. Thus \(3R\le2x\), and one can use the R217 simultaneous bounds on V, J and the pressure:
\[
 V_-=\mu(x-c)\le V\le(T-x)(x-R)=V^+,\qquad
 J\le .36T^3(T-x),\quad
 \sum_i\frac{\alpha_i^3}{1-bs\alpha_i}
 \le \frac{x+bsV^+/[(1-bsT)(1-bsR)]}{1-bsx}.
\]
Use \(V^+\) for the increasing fraction and \(V_-\) on the subtracted .012 and the positive .03475. The adverse clipping cost uses R172 as stated above. All mean, pressure D and support replacements are otherwise those of Rank R174 §3. In particular the hump cost is at most .0009 through .90, as \(s^2+bsx-1\le0\) there, and \(\chi\ge b\) on this x band. On high support use \(2(.49^2-f_*^2)\ge.2156 B\); on low support the extra .00006 debit covers \(f>.98-.0054\) below 1.

The remaining axis-chord argument is R217's, with the same exact directed scale and Rank R174's arbitrary-precision fallback. For G186c use ordinary degree-5 and degree-4 second differences in normalized x and b and degree-20 differences in t as in R174. On the right \(t=(s-1)/(s+1)\), so the s second derivative is \((1-t)^3[(1-t)P_{tt}-2P_t]/4\). Upper second derivative bounds in x,b,s are \(22.29,1.577,40.94\) on the left and \(.438,.565,0\) on the right. The minimum of the two tilt barriers respects such bounds, as do all downward slope jumps: the adverse endpoint of D, worse choice of charge, and the upper cap on \(\mu\), since \(\partial_\mu(\mu K)\ge0\) by R233. The s=1 seam is tested from both sides.

The rational companion takes G186c-data as its first argument. It retains the R174 support-tier breaks, adds the indicated z=.65 low cap and the s=2.38 clip break, and uses initial x cuts .50,.545,.61,.68. The minimum clearances on low and high support are respectively 2093 and 2151 units, with 341 and 2964 terminal chord bounds. This proves (234.1).