# T145a. Paired arithmetic–geometric sharpening of the medium-angle gains

Use all hypotheses and notation of T145. Its last four rows can be improved at every s as follows:
\[
\begin{array}{c|rr|rr}
 X&w&\theta&m_0&c_0\\\hline
 .25&.535&.980&.536&.529\\
 .30&.490&.920&.491&.456\\
 .40&.400&.800&.401&.321\\
 .50&.315&.670&.316&.214
\end{array}
\]
Each row holds with \(4(Y_x-Y_\alpha)\ge w{\cal B}_\theta(s)G\) on \(0\le x\le X\). On the last row \((w,\theta)=(.30,.68)\) also works. No interpolation in x is part of this estimate.

Use the arithmetic–geometric argument in T141 §1, improved by Jensen on the elementary factors. Take \(Y=.629961,.669433,.736807,.793701\), respectively, upper bounds on \(X^{1/3}\); \(L=(XY-X^2)/4\). For \(z=s|t|\) up to \(Z=\min(3,.96/X)\), put
\[
 D_X(z)=\frac{-\log(1-X^2z^2)-X^2z^2}{2X^2},\quad
 R(z)=1+Lz^4[2+.64(2X^2+4XY)z^2+(.8Yz-1)_+]+L^2z^8 .
\]
In the T140 integral, \({\cal H}\ge .996\exp(-D_X)/\sqrt R\): the change in T141's sum when \(1-y\) is replaced by its positive part is \((y-1)_+(1-p)^2\le(.8Yz-1)_+\). Take \(\omega=1\) in the loss estimate, so only the \(V\le X^{4/3}-X^2,\ r\le X^{1/3}\) bounds are needed, not the small-angle Taylor inequalities.

The last two table columns bound below
\[
 .75\cdot.996 \int_0^Z (z^2/2)^i e^{-D_X(z)}R(z)^{-1/2}\,d\mu(z),\qquad i=0,1 .
\]
Here is a short reproduction rule. Split at the internal multiples of .4. On an interval of right endpoint l write \(M_j\) for the conditional mean of \(z^j\) with respect to \((z^2/2)^i d\mu\). Put \(h=X^2l^2\). The integral over this interval, divided by its measure and omitting the outside constants, is at least
\[
 \frac{\exp(-d)}{\sqrt{1+L[(2+(.8Yl-1)_+)M_4+.64(2X^2+4XY)M_6]+L^2 M_8}},\qquad
 d=\frac{X^2 M_4}4+\frac{X^4 M_6}6+
 \frac{M_8}{2X^2l^8}\left[\sum_{j=4}^{39}\frac{h^j}{j}+\frac{h^{40}}{40(1-h)}\right].
\]
Indeed \(\exp(-D)/\sqrt R\) is jointly convex and decreasing in its two arguments; for the D tail factor out \(z^8\) and evaluate the remaining series at l. T140's moment series through adjacent orders 64 and 65 suffices for the bounds. Alternatively, bisection to absolute \(10^{-9}\) in the final denominator square root and the Taylor lower bound for \(\exp(-d)\) through odd order 31 suffice along with the same moment bounds. Before rounding down the resulting rows exceed (.53636,.52996), (.49104,.45621), (.40140,.32143), (.31667,.21433).

For \(s\le1\) use the same rescaling as in T140 and the monotone lower integrand with \(i=0\). For \(s\ge1\) Jensen as in T145 gives \(m\exp(c(1-s^{-2})/m)\) with \(m\ge w,\ c\ge w\theta,\ \theta\le1\). The latter is at least \(w\exp(\theta(1-s^{-2}))\), by substituting \(c=w\theta\) before minimizing m. The factor \(s^{-5}\) is as in T140. This proves all rates.