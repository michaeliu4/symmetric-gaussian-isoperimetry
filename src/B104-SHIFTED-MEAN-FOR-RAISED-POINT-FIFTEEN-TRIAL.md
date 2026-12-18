# B104. A centered-mean estimate for the raised .15 pressure trial

Use V119's actual T133 contact with \(.10\le b\le.15,\ B=ab,\ p=u/U,\ z=(p-B)/s\). For
\[
 f_L=.49+.22(s-1)+.35(s-1.025)_+ +.05(1-s/.7)_+,\quad
 f_H=.32+.67s,\quad f=r f_L+(1-r)f_H,
 \qquad r\ge\min(1,((z-.15)_+/.78)^2)
\]
(and \(0\le r\le1\)), one has \(Ef<.52110\). This replaces a crude unshifted second-moment budget for the raised trial and does not assert the remaining scalar or gradient inequalities.

Use the shifted normal variable \(w=p-1+.0225-B\), not the centered variable \(p-1\) in the pointwise bound. Put \(Y=.9775-.15s,\ T=(.78s)^2\), and \(\phi=f_L,F=f_H\). Since \(F\ge\phi\),
\[
 f\le F-(F-\phi)\min(1,(w+Y)_+^2/T).
\]
For \(H(s)=(s-1)^2(s+1)\), an upper majorant is
\[
 f\le d+jw+gw^2,\quad d=.5057+.320(s^2-1)+1.7625H(s),
 \quad j=-.354-1.50(s^2-1),\quad g=3.10 .
\]
On \(s\le4\) the V110 square completion uses \(g(d-\phi)-j^2/4>0\),
\(T[g(d-F)-j^2/4]+(gY^2-jY+d-F)(F-\phi)\ge0\), \(2gY-j>0\). The second numerator has the structural factor s at zero. The exact Bernstein bounds on the three spline intervals (subdividing only to certify coefficient positivity) are \(>.541,.000383,.04254\) for the first, \(>.699,.02390,.001496\) for the second, and \(>4.589-10^{-8}\) for the third. Above 4, \(p=sz+B,\ z\le\sqrt{1.38}<1.175\) by V118, hence \(w\le1.175s-.9775\). The parabola decreases below this endpoint and its endpoint value minus F is a positive quadratic in \(s-4\). The raw replay records all these coefficient bounds.

To integrate, let \(\delta=.0225-B,\ \xi=b^2,\ L=\Lambda/\xi,\ y=a/b,\ X=1-Eq=\xi(y+L),\ h=E H(s)/\xi\). Exact centering gives \(Ew=\delta,\ E[(q-1)w]=\Lambda-\delta X,\ Ew^2\le\Lambda/2+\delta^2\). V119 gives \(0\le L<.451,\ h\le\min(.60,.196+1.65L)\): apply \(\sqrt{L(T_{\mathrm{V119}}-k)/.9775}\le .65 L+(.413/.9775)/2.60\) in V119 §1. Thus the expected majorant is at most
\[
 .5057+1.7625\xi\min(.60,.196+1.65L)-.320 X
        -.354\delta-1.5(\xi L-\delta X)+3.10(\xi L/2+\delta^2).
\]
At fixed \(\xi,y\) test the three L knots \(0, (.60-.196)/1.65,.451\) by affinity. The coefficient of \(y^2\) is \(1.60\xi^2\); the coefficient of \(\xi^2\) is \(y(1.60y-1.50L)>0\) throughout the given rectangle. Therefore the maximum is at an endpoint in each of \(y\in[.5,1]\), \(\xi\in[.01,.0225]\). The twelve rational values have maximum .521098948864 rounded upward, below .52110. No correlation or external estimate on the trial outside this pressure interval is used.


### Pressure-rank tiers for the same trial

If \(y\ge Y\), V118 gives \(T_{\mathrm{V119}}\le1.82(1.013-Y)=T_*\). Thus \(L\le1.091T_*\) and \(h\le h_*:=\min(.60,.033+2.148T_*)\), in addition to \(h\le.196+1.65L\). The scalar mean formula above is unchanged. For this tier take the same two \(\xi\) endpoints, \(y=Y,1\), and the L endpoints \(0,1.091T_*\) with the intervening clipped crossing of \(h_*\) and \(.196+1.65L\). The same separately convex proof applies. The resulting strict upper mean bounds for the same pointwise trial are
\[
\begin{array}{c|rrrrrr}
Y&.85&.88&.90&.91&.92&.94\\
Ef\text{ upper}&.520852&.519145&.516322&.514911&.513501&.510682 .
\end{array}
\]
All entries are rational endpoint evaluations checked by the companion. They can be used at an endpoint with high \(a/b\) without assuming a stronger uniform mean estimate for every contact.
