# R210a. Portable outer pressure cap with larger tail loss, support delay

All assumptions and scope of R210 retained except where explicitly varied. For \(s\ge4\) the same strict result holds replacing simultaneously \(L=2.10\) by \(1.90\) and the tail debit \(.20s(s-L)_+\) by \(.27s(s-L)_+\). Exactly the same proof applies; in its last ordinary Bernstein table the rows become
\[
\begin{array}{c|cc}
 &0\le t\le.25&.25\le t\le.50\\\hline
 .20\ \text{to}\ .40\ \text{including clipped}&.0000246&.000623\\
 .40\ \text{to}\ .50&.01104&.000680\\
 .50\ \text{to}\ .60&.02637&.000375\\
 .60\ \text{to}\ .96&.04832&.00559\\
 \text{pure low}&.15406&.05331
\end{array}
\]
Additionally when \(x\le.38\), permit the threshold \(.96\) in the support term and the denominator \(.76\) in the blend to be replaced by \(\theta\in[.93,.96]\) and \(\theta-.20\) respectively. For \(z>.96\) this is still the pure-low sector. For \(z\le.96\) retain a free coefficient \(r\in[0,1]\), use \(z=.96\) in the strictly positive centered square and charge \(.48\cdot.38\cdot.48^2 s^3\) for the support term by \(z(.96-z)\le.48^2\). No more coupling to a is needed. Take the two x endpoints \(0,.38\); on the entire unsplit box \((r,t,l)\in[0,1]\times[0,.5]\times[.63,.66]\), ordinary Bernstein coefficients are nonnegative and those with t-index at least two are respectively \(>.00124,.00080\). This is the final two-line check of the companion replay. These are scalar results, not a proof of an integrated coefficient .27 or of the missing middle regime.