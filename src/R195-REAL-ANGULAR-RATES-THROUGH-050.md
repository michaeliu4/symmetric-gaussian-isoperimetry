# R195. Strengthened real angular prices through x=.50 at pressure b≤.15

R193 notation and hypotheses only. Real-angle estimates, **not** discrete except when x is an integer node:
\[
4(Y_x-Y_\alpha)\ \ge w\,{\cal B}_\theta G,\qquad
\begin{array}{c|rr}
 x\le&w&\theta\\\hline
 .18&.700&.92\\
 .35&.455&.87\\
 .40&.409&.80\\
 .45&.366&.74\\
 .50&.323&.68
\end{array}
\]
This leaves the derivative and integrated inequalities separate.

## 1. Entropy with a variance improvement (first row)

Repeat R193 §1 with a single slope \(k=1.56\) for both moments. Use
\(X=.18,\ r\le .565,\ V\le .0693,\ 0\le z\le2.90,\ \omega=1-.36\,{\bf1}_{z\le1.75}\);
indeed the log lower estimate on the last interval uses
\(.0693(1.75)^4/[4(.748)^2(1-.8\cdot.565\cdot1.75)]<1.4\).
The slope quantities obey \(l<.815,\ A<.659,\ xz\le.522\), so T140's entropy inequalities apply. In R193 replace .20,.237 in \(L_4\) by .214,.254 using \(1/6+.522^2/[8(1-.522^2)]<.214,\ 1/5+.522^2/[7(1-.522^2)]<.254\). Replace .534 by .565 and 2.34 by 2.21 in \(C_k,Q\), using \(2.4\cdot.565\cdot2.90<4,\ 1/(.8\cdot.565)>2.21\).

The same six columns of R193 give lower bounds
\[
\begin{array}{c|rrrrrr}
0&.98599&-.04100&.06973&-.02342&-.02335&.00182\\
2&2.43094&-.10614&.20813&-.20234&-.09966&-.35387 .
\end{array}
\]
The linear columns bound the sum from below by \(xb/(.15X)\) times (column 2 + u column 3), with u the inverse s. For \(u\ge1\) after the usual rescaling this linear contribution is nonnegative: upon division by \(\sqrt\tau\) the two endpoint coefficients exceed \(1.71,1.06\). The quadratic polynomial in the bracket \( [L_2(\sqrt\tau z)]/\tau\) has coefficients \(4.7068,-6.3898,.9601\) within .0001; \([L_2(\sqrt\tau z)]\) is concave. The \(L_4\) polynomial on powers 2–4 has coefficients \(-12.9248,-21.3055,15.1857\) within .0001 and higher negative coefficients, so decreases (quadratic derivative factor after dividing by \(\tau\) is negative at both endpoints). Scale Q as in R193. Thus the first row after rescaling gives at least \(.98599-.02342-.02335>.939\), as needed.

For \(0\le u\le1\), writing \(m,c_1\) as in R193, we have \(m\ge.898,\ c_1\ge.834\); for \(u\ge.60\) these improve to \(m\ge.939,\ c_1\ge.887\). Replace the Jensen step by the strong tangent
\[
\int {\cal H}\exp[v(z^2/2-.92)]d\mu
\ge m+v(c_1-.92m)+.35v^2\int(z^2/2-.92)^2{\cal H}\,d\mu ,
\]
since the divided remainder \((e^w-1-w)/w^2=\int_0^1(1-t)e^{tw}dt\) increases and exceeds .35 at \(w=-.92\). The integrals stop at 2.90. The last integral exceeds .26: use T145a's AM lower estimate \(.9908e^{-D_X}/\sqrt R\), with \(L=.0693/4,\ Y=.565\), decreasing in z. At right endpoints \(1.35,2,2.45,2.90\) it exceeds \(.898,.613,.361,.168\) respectively; the successive interval integrals of \((z^2/2-.92)^2d\mu\) exceed \(.0685,.1296,.2712,.1902\). These signs follow from R193's same moments, bounding the D log after order 29 by a geometric tail and using Taylor order 9 below for \(\exp(-D)\). When \(u\ge.60\) already \(m+v(c_1-.92m)\ge.939\) after substituting the bounds. Otherwise \(v\ge.64\), giving at least \(.898+.35\cdot.26\cdot.64^2>.935\). Multiply by \(C\Gamma(5/2)\ge.75\).

## 2. AM refinements (other rows)

For \(.30<x\le X\), use R194's last argument, taking \(Y=.705,.737,.767,.794\) respectively, \(Z=\min(3,.96/X)\), \(L=(XY-X^2)/4,\ J=.65L\) to 1.25 and L thereafter. Indeed \(V\le x^{4/3}-x^2\le X^{4/3}-X^2\le4L\le.147\), \(r\le Y\); the slope threshold uses \(.147\cdot1.25^4/[4\cdot(.5)^2(1-.794)]<1.8\). The product \(B_+ B_-\le(1-(.8xz)^2)^2\le1-.085z^2\) for \(z\le Z\), by \(x\ge.30\) and \(.0576(2-9\cdot.0576)>.085\). Thus use
\[
 R=1-.085(z^2-1.1)_+
 +Jz^4[2+.64(2X^2+4XY)z^2+(.8Yz-1)_+]+J^2z^8
\]
in T145a. It increases since \(8J\cdot1.1>.17\). Take the same moment Jensen argument through Z with extra breakpoint 1.25, subtracting \(.085(M_2-1.1)_+\) in the conditional estimate. The resulting lower bounds for \(.75m,.75c_1\) are respectively \((.4552,.3967),(.4093,.3291),(.3663,.2725),(.3238,.2201)\). Each gives the displayed row by T145a's Jensen argument. Smaller angles are covered by R194 through .30 with exponent .90.

The accompanying script is an optional check of the short rational sums only.