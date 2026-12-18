# R183. The four integer-angle ODE barriers unchanged to b=.10

At T133 positive-pressure knots with \(0<b\le.10\), keep **exactly** R177 §2, including the original \(\beta=b/.065\), now on \([0,20/13]\). Then
\[
          P_j(s)\le F_j(s)\le P_j(s)+.017,\qquad
                     s\ge0,\quad j=1,2,3,4.
\]
The lower interpolation for \(x\in[.5,1]\) via T137 therefore carries over unchanged. This is a scalar ODE comparison only.

By R179,
\[
 |\gamma/b-1|\le .000852,\qquad
 1+b^2/6-.020b^4\le C\sqrt\pi\le1+b^2/6+.055 b^4 .
\]
At \(s=0\), R177 §1 gives
\[
 (\sqrt2 (1+b^2/6-.020b^4)-1.000852b^2)e^{b^2/2}
 \le Y_j(0)
 \le \sqrt2 (1+b^2/6+.055b^4)e^{b^2/2}-.999148 b^2.
\]
Since \(1+b^2/2\le e^{b^2/2}\le1+.502 b^2\), this gives
\(-1.657<F_j(0)<-1.654\). Infinity and interface conditions hold identically as in R177.

For \(R=b/(1+s^2)+2xs/(1+s^2)^2,\ x=1/\sqrt j\), put
\[
 D=4(1-.000852 bR)-\mathcal L P_j,\qquad
 D_2=.017-.006816 bR-D.
\]
Both are strictly positive by the following coefficient lower bounds, with the **same** substitutions, multipliers, subdivision counts, angle brackets and Bernstein degrees as R177 §3, changing only the beta interval to \([0,20/13]\):
\[
\begin{array}{c|rrr|rrr}
 &\#L& D& D_2&\#R&D&D_2\\\hline
 1&16&.000839&.002224&2&.00825&.02485\\
 2&4&.000121&.002238&2&.02073&.03698\\
 3&4&.000202&.002373&2&.00637&.05815\\
 4&2&.000508&.003750&2&.00620&.05837
\end{array}
\]
Thus the same maximum principle proves the result. The optional rational replay uses R177's exact rows, not a new fit or integral sample.
