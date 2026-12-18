# V191. Exceptional and low support on the n=18 continuation

Use the S98zzzb §§1–2 two-column Schur form without field changes, with the following amended inputs only:
\[
 .055\le\epsilon\le .0602,\quad \epsilon S\le .082,\quad 1\le B\le1.081,\quad
 p\ge.26,\quad E|\nabla H_0|^2\ge1.538 E|H_0|^2,
\]
the V190 bounds \(\|K\|,\|K^{-1}\|,\|\Pi K^\top\nu\|,\|\Pi K^{-1}\nu\|\le 2.49,2.26,1.21,1.17\) respectively, and a centering bill \(.018 L^2\) instead of \(.019 L^2\). The fixed parameters are \(\alpha=.85,\beta=.17,\sigma=.88,\rho=.17\) and \(\eta=\min(L_+^4,L_+)\). This patch proves the pointwise sign for the union
\[
 \{.50\le L\le1\}\quad\cup\quad \{L\le.50,\ p\le.82\}
 \quad\cup\quad \{.38\le L\le.50,\ .82\le p\le.91\}.
\]
Use the left derivative at 1, covering the right convention too. This does not independently supply the geometric or spectral inputs.

Take \(j=.25\). Since \(D=1+\epsilon S+L-p^2\ge0\), we have \(-1.015<L\le1,\ p<1.445\). In the notation \(r=1+BL/4,\ w=r^{-3}\), the two denominators satisfy
\[
 R\ge .17-\frac{1}{27}\left(\frac{1.082+L}{r^2}\right)^3>.082,\qquad
 \tau\ge .83(1.538)-1+.055/1.445-.0602(1.081)^2>.2442 .
\]
Indeed the bound for R maximizes \(p^4D\); use \(r\ge1+L/4\) for positive L, \(r\ge1+1.081L/4\) otherwise. Each resulting rational fraction is increasing on its respective interval. Increase \(d_0\) to \(d=.0721\) throughout by \(.0602(1.081)^2/(4\cdot.2442)<.0721\). On rectangles \([a,b]\times[p,t]\) in displacement and support, increase c to
\[
 \frac{(1.081)^2(1-U)^2}{4\max\{.082,\ .17-t^4(1.082+b-p^2)/(4r_{\min}^6)\}} .
\]
Both increases are valid on the original squares before expansion. The \(.018\) term is paid separately, unchanged.

For \(.50\le L\le1,\ p\ge.82\), use the V188 formulas replacing its rounded \((32,.041,2.18,2.20,1.03,1.225,.019)\) by \((33.22,.082,2.49,2.26,1.21,1.17,.018)\), where the factor \(.082 B/p\) inside the taper term of V188 thus becomes \(.164 B/p\). As before, \(1.081\) is used only as the upper bound on B; in particular \(4cvp^2/B\) still has the actual B in its denominator. The V188 rational splitting at width ratio 2 gives:
\[
\begin{array}{c|cc|rrr}
 p &U&V &\text{leaves}&\min A\text{ exceeds}&\text{Schur margin exceeds}\\\hline
[.82,.99]&.53&0&558&.897&.000745\\
[.99,1.11]&.25&0&1209&.198&.000253\\
[1.11,1.19]&.50&0&56&.152&.000772\\
[1.19,1.26]&.53&.245&50&.277&.00209\\
[1.26,1.445]&.70&.53&57&.577&.00724
\end{array}
\]

On the remaining parts use the V189 formula with the same replacements, \(U=1,\ V=0\), and the corrected divisor \(\widehat C/p\). For \(p\le.82\) and negative L one has \(r-p\ge1+1.081(p^2-1.082)/4-p>0\); for nonnegative L the sign is immediate. Thus \(I=1-(p/r)^3,\ J=1-(p/r)^2\) are nonnegative throughout. Enclose \(L-L_+^4\) by the minimum of its endpoint values and the upper bound \(\min(.473,b-a_+^4)\) (valid through 1). At negative L, the term in \(\eta\) vanishes. The V189 splitting at ratio 3 gives:
\[
\begin{array}{cc|rrr}
 L&p&\text{leaves}&\min A\text{ exceeds}&p^2\text{-scaled Schur margin exceeds}\\\hline
[-1.015,0]&[.26,.82]&174&.999&.00132\\
[0,.5]&[.26,.82]&34&1.063&.0168\\
[.5,1]&[.26,.82]&89&1.063&.0313\\
[.38,.5]&[.82,.91]&33&.988&.0145
\end{array}
\]
The exact-rational replay and output are V191.py, V191.out. Empty leaves are counted and contribute the dummy values \((1,1)\).
