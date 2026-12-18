<!-- Higher-pressure/structural continuation, separate from V105. Verify the scope and standalone audit before using in a profile conclusion. -->

# T145. Angular prices through b=.10

For the real-angle comparison of T140 use \(0\le b\le.10,\ C\ge1/\sqrt\pi,\ 0\le\gamma\le1.001b\), in particular the T133/R179 weights on this pressure window. Then
\[
 4(Y_x-Y_\alpha)\ge w{\cal B}_\theta(s)G,\qquad
 \begin{array}{c|rr}
 x\le &w&\theta\\\hline
 .106&.728&1.14\\
 .15&.710&1.08\\
 .20&.660&.79\\
 .20&.652&.80\\
 .25&.460&0\\
 .30&.420&0\\
 .40&.340&0\\
 .50&.260&0
 \end{array}
\]
at **every** \(s>0\), with the two .20 rows as independent alternatives. These are real-angle rates before any discrete interpolation expense.

Indeed in T140 §1, \(\xi\le.4 b^2,\ 0\le\eta<.95\), since \(h/b\le1.001\sqrt\pi/2\) and \(h\le.089\); the moment multiplier \(C\Gamma(5/2)\ge.75\). For the first three ranges T140 §2 applies with \(.46\) replaced by .4. At \(X=.106^2\) both Q entries are positive by linear extrapolation from .15,.20 using the unrounded values there (even allowing error .001 in each). For \(0\le u=1/s\le1\), \(m=[\mathcal H],\ c=[z^2\mathcal H]/2\) satisfy
\[
 \begin{array}{c|rrrr}
 x\le&m\ge&c\ge&m\ge\ (u\ge.5)&c\ge\ (u\ge.5)\\\hline
 .106&.9576&1.145&.9724&1.1676\\
 .15&.9300&1.0308&.9509&1.0623\\
 .20&.8704&.7048&.8983&.7468
 \end{array}
\]
by the T140 bracket rows, keeping the \(2.79u,\ 8.40u\) gains in \(L_1\). For example, on \(x\le.20\) the m bound is
\[
 .9935\cdot.996-.020(1.712-2.79u)_+-.938(.20)^2-25.12(.20)^4-.061(.20)^{4/3}.
\]
For \(u\ge1\), T140's scaled first row gives at least the \(u\ge.5\) lower m entries directly, since the scaled \(L_1\) is nonnegative.

Put \(v=1-u^2\) for \(u\le1\). Given lower bounds \(m_0,c_0\) from the table, Jensen gives
\[
 m e^{cv/m}\ge
 \begin{cases}
 m_0 e^{c_0v/m_0}& c_0v\le m_0,\\
 e c_0 v& c_0v>m_0.
 \end{cases}
\]
For \(v\le.75\) use the two right columns of the table: only the first branch occurs and \(c_0/m_0\ge\theta\), \(.75m_0\ge w\). For \(v\in[.75,1]\) use the two left columns. Again \(c_0/m_0\ge\theta\), and the first branch after division by \(e^{\theta v}\) and multiplication by .75 exceeds respectively \(.748,.712,.662,.657\) at .75, hence everywhere. The second branch occurs only for the first two rows; its log ratio is concave and the endpoint at 1 gives \(.75 c_0 e^{1-\theta}>.746,.713\), respectively. Each comparison follows just by the Taylor lower bound \(e^y\ge1+y+y^2/2+y^3/6\). Finally for the last four rows multiply the T141 §1 integrand table by \(.996/.998\) to cover the larger \(\xi\); this is more than offset by replacing .744 by .75, proving the claimed rates.

These rates say nothing by themselves about Y's stationary height, the radial costs, or the existence of a maximizing pair.