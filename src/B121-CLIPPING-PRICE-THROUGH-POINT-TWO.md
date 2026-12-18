# B121. Tail clipping costs below .1681 for the pressure-.20 fields

Use V130's necessary bounds (with the corrected \((s-1)\) moment \(h<.637\)), V94 and R210. The assertion is **only** the regression clipping budget, not the angular charge, derivative sign, center bound, or a pressure exclusion. Let
\[
 h_\mathrm{low}(s)=
 \begin{cases}1.28-.155s-.235s^2,&s\le1,\\ .89s^{-.70},&s\ge1,\end{cases}
 \quad h_\mathrm{high}(s)=1.28-.32(v-.10v^2),\quad v=\min(s,2.5).
\]
Blend \(h=r h_\mathrm{low}+(1-r)h_\mathrm{high}\), with
\(r=\beta^2[1+(.18+.40\beta+.30\beta^4)(1-\beta)]\), 
\(\beta=\operatorname{clip}((z-.20)/(z_0-.20),0,1)\), for any measurable \(.93\le z_0\le.96\). As in V94 the regression for this very field is \(R_h=(E qh\,\nu\nu^\top)(M-bZ)^{-1}\). Then
\[
                        b^2\|R_h\|_F^2<.1681 \qquad (.15\le b\le.20).
\]
Consequently R210's .20 radial clipping allowance is more than sufficient for its algebraic tail threshold \(L_{\mathrm{clip}}=2.10\), without switching the metric in the tail. If the local threshold is chosen differently on an inner band the same coefficient bounds its actual local clipping tail; the gradient weights must still be bounded by the metric used in the derivative test.

## 1. Pointwise and moment bounds for the actual blended field

For both fields
\[
 s|h-.89|\le .8(s+1)^{1/2}|s-1|/\sqrt2+.102s(1-r).
\]
Indeed the low left branch has \(h_\mathrm{low}-.89=(1-s)(.39+.235s)\); the low right branch is bounded by the corresponding \(.89s^{-.75}\) absolute difference, and for \(s\le1.5\) the quotient \(s(1-s^{-.75})/(s-1)=1-1/(1+s^{1/4}+s^{1/2}+s^{3/4})\). Above 1.5, \(.89\le .8\sqrt{(s+1)/2}\). On the high branch use \(h_\mathrm{high}(1)=.992\) and slope magnitude at most .32 through 2.5. Beyond 2.5 the high field is constant .68, so \(.312<.8(1-1/s)\sqrt{(s+1)/2}\) pays its difference from .992. The displayed bound follows by convex blending.

Moreover \(1-r\le1.70(1-z)_+\). For \(z<.20\) it is immediate and for \(z\ge z_0\) the left vanishes. Else \(1-z\ge .8-.76\beta\). Subtract \(1-r\) from \(1.70(.8-.76\beta)\); the degree-seven polynomial is
\(.36-1.292\beta+1.18\beta^2+.22\beta^3-.40\beta^4+.30\beta^6-.30\beta^7\).
Its Bernstein minima on the four equal subintervals exceed .11267, .01384, .00797, .03434. All are exact rational signs by the ordinary binomial transform.

Now \(s(1-z)=s-p+B\) and \(E(p-1)^2\le\Lambda/2\) by ordinary dilation stability. Thus with \(H_0=b^2h\), \(H_0<.04\cdot.637,\ \Lambda\le.04\cdot1.174\cdot.38,\ B\le.04\),
\[
 \|s(1-z)_+\|_2\le\sqrt{H_0/2}+\sqrt{\Lambda/2}+B,\qquad
 \|s(h-.89)\|_2\le .8\sqrt{H_0/2}+.102\cdot1.70(\sqrt{H_0/2}+\sqrt{\Lambda/2}+B)<.13319.
\]
The second inequality for \(h\) uses the pointwise right side and \(\|(s-1)\sqrt{(s+1)/2}\|_2=\sqrt{H_0/2}\); the first uses only the positive side of \(s-1\).

## 2. The integrated clipping price

V94 (94.3), with \(\zeta<1.174b,\ M\succeq .485bI,\ Z\preceq .73M,\ h_*=.89\), now gives
\[
 b^2\|R_h\|_F^2
 \le \frac{.20}{.485(1-.20\cdot.73)^2}
       [\, .89\sqrt{.20\cdot1.174}+\sqrt{.73}\cdot.13319\,]^2
 <.1681.
\]
This uses no commutativity of the matrices; the constant and variable parts use the same trace norm. The actual tail loss can equivalently be bounded via
\(b^2\operatorname{tr}(R_h^\top R_h A(A-L_{\mathrm{clip}})_+)\le
 b^2\|R_h\|_F^2 s(s-L_{\mathrm{clip}})_+\) pointwise. The coefficient is independent of the local threshold.