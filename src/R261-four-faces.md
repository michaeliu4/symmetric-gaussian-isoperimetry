# R261-four-faces. Hand bounds for the last scalar in G305

Conditional only on the reduction in G305, with the **same** constants. This replaces the final list of 336 degree-twenty Bernstein coefficients by a monotonicity and four ordinary quartic bounds. It does not check any input to G305. The label 0 means the shear \((\mu,d,q,\tau)=(0,.28,.265,.135)\); the label 1 means \((.55,.55,.24,.095)\). Use the notation of the scalar formula in G305-replay: \(b=.18,\ B=.0324,\ j=.31,\ z=\sqrt D,\ x=z/.45\), and write \(v\) for the nonnegative surplus called dr there, \(l=\lambda\). The comparison in question is
\[
               L-T>40c_b^2/(-c_a).
\]
Here \(-c_a>0\) by inserting \(D=0,.45^2\) since it is affine. Hold each endpoint in r fixed, with \(r_0=.424D+.60D^2\). In the order used below the pairs (label, r) are
\[
                 (0,r_0+.03),\quad(0,.129),\quad(1,r_0),\quad(1,r_0+.03).
\]
Throughout \(0\le z\le .45,\ 0\le v\le .129,\ 0\le l\le .29\), including the slight artificial extension of the last face past \(r=.129\).

## 1. Remove the surplus and the support loss together

In fact \(T\) decreases with v, and \(40c_b^2/(-c_a)\) increases more slowly than T decreases. And \(T(l)\le T(.29)+.012\), with no cost on \(c_a,c_b\). Here are the details, included because the cancellation in the l slope is close at zero.

Use \(\alpha=a_1/2,\ A_s=\alpha+j/4,\ A_w=2\alpha(1-d)+j/2\). For either differentiation, primes denote ordinary derivatives and \(t=2d+q\). Directly collecting terms gives
\[
\begin{split}
 T'/320={}&A_s[.2475e'+N'+u'-l'B(.610-.5D)+.011zl']+A_w w'\\
 &+\alpha[q(N'-B\gamma'/2)+t^2BV^2(\gamma'-l')/2]+c_c'/2\\
 &+(2+j)^2Bl'/64-j(\gamma'+Bl')/8,\\
 w'={}&\mu\{.256v'+B(.056+.28D)(\gamma'-l')+
 .09[.087Z'-1.48(.44u'-.0484e')/.348]-u'\}\\
 &+(1-\mu)B(.505+.28D)(\gamma'-l').
\end{split}
\]
For v, substitute \(l'=e'=0,\ \gamma'=1,\ u'=-.5,\ N'=.0369,\ Z'=-2\). Omitting \(c_c'/2\), the result increases in D and \(V^2\) and at .203 and \(.23^2\) respectively is below \(-.324,-.0249\) in label order. For clarity \(V<.23,\ N_1<.18,\ \mathrm{inf}<.35\) by the formulas. Therefore
\[
 c_c'/2\le 2.89(.21)bt(.23)[2bt(.23)(.18)(.568)+.69(.069)(.35)]/2<.00048 .
\]
Also \(c_b<.13,\ 0\le c_b'<.035,\ -c_a>.293\), by direct substitution in the defining expression (only \(N_1\) varies). Thus \(80c_bc_b'/(-c_a)<1.25\), proving \(v=0\) is sufficient.

For l the costs \(c_a,c_b,c_c\) are constant. Write \(E=.0324(1.63+1.183z)\); insert \(v'=0,\ e'=E,\ \gamma'=-1.505 E,\ u'=.505 E,\ N'=E(V^2+1.05BD-.545B)\) and
\[
 Z'=3.28+2.6(z-.42z^3)-2(1.63+1.183z)+3.01E\ge Z'(0)=.17896412 .
\]
For fixed z in these expressions, the coefficients of \(D,V^2,Z'\) are nonnegative. Indeed
\[
 A_s B/2-.28 A_w B(1+1.505E)>.0007,\qquad
 (A_s+\alpha q)E-\alpha t^2 B(1+1.505 E)/2>.023.
\]
Use \(D=0,\ V=.092,\ Z'=Z'(0)\) there, leaving an affine function of z. At \(z=0,.45\) its lower bounds are \((-.000117,.01228)\) and \((.000516,.00923)\) respectively for the two labels. Thus \(T(l)-T(.29)\le320(.29)(.000117)<.012\).

## 2. Four direct bounds, no polynomial sign loop

Put \(v=0,l=.29\). The following are convenient one-sided bounds. In the four rows write
\(L-T=\sum_{i=0}^4 p_i x^i+R\). Entries in the first five columns are rounded **down**; the last column bounds \(|R|/x^5\) (interpreted by continuity at zero):
\[
\begin{array}{r|rrrrr|r}
 &p_0&p_1&p_2&p_3&p_4&\\\hline
1&.920&-2.742&3.364&.086&.510&.224\\
2&5.105&-2.768&-.768&.091&-.148&.016\\
3&.923&-2.442&3.351&-.078&.112&.383\\
4&.976&-2.487&3.507&-.084&.057&.385
\end{array}
\]
For a direct verification discard the \((.29-l)\) terms, substitute \(D=.2025 x^2,\ d_0=.45x-.42(.45x)^3,\ r_0=.424D+.60D^2\), and expand by ordinary multiplication, bounding the tail by the sum of absolute coefficients from degree five on. These sums are below \(.22288,.01460,.38188,.38431\) respectively. No interpolation, sampling, or positive-basis conversion of a high-degree expression is necessary.

In rows 1 and 2, \(c_b<.0553\) by the endpoint \(x=1\) (all its coefficients nonnegative), \(-c_a>.419\), so the price is below .292. Row 1 is at least \(.920-2.742x+3.364x^2>.361\); row 2 exceeds \(5.105-2.768-.768-.148-.016>1.40\).

In rows 3 and 4, \(c_b\le.042+.060 x^2\) by convexity in \(x^2\) and endpoints, and \(-c_a\ge.683-.390x^2\). Hence
\[
 40c_b^2/(-c_a)\le .105+.36x^2+.96x^4
\]
by clearing the denominator; the difference in the numerator is
\(.001155+.00333x^2+.37128x^4-.3744x^6>0\).
Consequently both margins exceed
\[
                  .817-2.442x+2.91x^2-1.231x^4.
\]
Indeed in row 3 absorb \(x^3\) into \(x^2\), \(x^5\) into \(x^4\). Row 4 after the same absorptions has an extra \(.054-.045x+.153x^2-.057x^4>0\). For \(x\le .65\) the last displayed polynomial is \(>.19\) by completing a square after \(x^4\le .65^2x^2\). For \(x\ge .65\) it is concave and at 1 equals .054. This more than pays the .012 in §1 on every face. Even multiplying back by \(-c_a\), the corrected margins in rows 1–2 exceed \(.419(.361-.292-.012)>.023\).
