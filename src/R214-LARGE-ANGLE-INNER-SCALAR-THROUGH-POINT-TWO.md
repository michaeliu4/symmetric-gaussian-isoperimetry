# R214. Large angular skew: \(x\ge .620\) through pressure .20

Take the assumptions of R213, the support notation of R212, and the T157b consequence \(da^2\le \min(1.323,2.0292-4.4a)\) (use \(a/b\ge5a\)). With \(0\le m\le.514,\ f_* = .49+.22(\sqrt{1-B}-1),\ .15\le u\le .222,\ 0\le\nu\le.95,\ 0\le g(w)\le.36w^2,\ s^4 W\le.135\), assume \(.620\le x\le1,\ 0<s\le2.5\). No order assumption is made on the individual curvatures besides the nonnegative spectrum in R211. The fixed threshold .96 and r blend are R210. Use exactly
\[
\begin{array}{rl}
 f_L=&.27+.22s+.075(1-s/.7)_++ .35(s-1.015)_++ .08(s-1.18)_+,\\
 h_L=&1.28-.155s-.235s^2\ (s\le1),\quad .89s^{-.70}\ (s\ge1),\\
 P_L=&P_0+D\min(s,1/s),\qquad -.0565\le D\le-.0319,\\
 P_0=&s[.128+.010s+.0699s^2+.034s(s-1)]\quad(s\le1),\\
 P_0'+.82P_0/s=&(f_L')^2+1.06(h_L')^2+.0065\quad(s>1),\\
 f_H=&.345+.735s,\quad h_H=1.28-.32(s-.10s^2),\\
 P_H=&.735^2s+.32^2(s-.10s^2).
\end{array}
\]
Here \(P_0\) is joined continuously; all blended fields use coefficient r on the low field. In P subtract additionally \(.20r(1-r)(1-.4r^5)\min(s,1)\). These assumptions track T158, V131, and V133 §3.

**Conclusion.** The left side of R210 (210.1), with \(L=s\lambda\), \(\lambda=.90\) on \(x\le 1/\sqrt2,\ \lambda=1\) above, exceeds
\[
 WG+.19(x-u)^2+.003{\cal D}+\min(.02(s-1)_+^4,.11s).
\]
This charges the full angular pressure at each slot since \(\max\alpha_i\le x^{1/3}\le\lambda\). Pay no extra clipping price on this region: \(L\le2.5\) and no eigenvalue is actually clipped. In particular a common derivative cap of 4 suffices in the gradient application. The scalar assertion does not prove any gradient, small-angle or profile conclusion. Together with R212 it covers the large-angle scalar at every s, with the separate tail cost only for \(s\ge2.50\).

## Support cap

Let \(Z=\max(z,.20),\ U(Z)=.56+1.24(.8-Z)\). Then
\[
 x\le U(Z),\qquad a\ge.16+x-U(Z)\quad\text{if }Z\ge.65.
\]
For \(z\ge .20\) use R212's one-spike X inequality, with \(z\) truncated above at .96 if necessary. This truncation is safe by monotonicity. For \(a\le.16\) use \(M=1.323\) and \(U_* = U + (a-.16){\bf1}_{Z\ge.65}\); elsewhere use \(M=2.0292-4.4a,\ U_*=U\). With \(T=M^2 U_*-a Z(3M-2Z^2)\), the ordinary Bernstein coefficients for \(T\) and \(T^2(M-a^2)-(M-2a^2)^2(M-Z^2)^3\) exceed respectively .169 and .00527 on both a intervals and Z cuts \(.20,.50,.65,.76,.96\). This proves the cap, and in particular \(z<.752\) (also \(z<.682\) if \(x\ge.707\)). Below .20 one has \(U>1\) and we may replace z by .20 throughout exactly as in R212.

## Reduction

Take the two sectors \([.620,1/\sqrt2]\), \([1/\sqrt2,1]\) respectively. In R213 take the lesser of the two endpoint polynomials \((P_2,P_3)\) or \((P_1,P_2)\), minus .001 to absorb the radial correction. Thus it suffices to use each polynomial separately. Charge \(WG\le .020\) and \(J\le .36\cdot4/27\) as in R212. Charge displacement with \(a=.075\) below \(Z=.65\), and \(a=.16+x-U(Z)\) above. Center the positive square at \(m=.514,\ B=.04\), strictly positive in its argument because
\(f_H\ge f_L>.514(.752s+.04)\).
For the other f terms, below 1 take \(f_*^2=.485^2\) and charge .0057 against \(2Bf_*(f-f_*)\), using \(f\ge .345\). Above 1 take \(f_*^2=.49^2\) and drop the nonnegative B term. Use the upper bound \(.19(x-.15)^2\) for height and bound \(|s-S|\) by \(1-s\) up to .95, \(s-.90\) thereafter.

The blend multiplier \(.20(1-.4r^5)\) is between .19 and .20, since \(Z\le.752\) gives \(r<.61\) by substitution (monotonicity follows directly by differentiation). Below .90 use .20 and \(D=-.0565\) as \(\delta\le0\); elsewhere use .19 and \(D=-.0319\). For \(.90\le s\le1\) additionally subtract \((1-s^2)rs^2[.0246+.010(1-r)]\) to allow either sign of \(\delta\).

On the right of 1, use a secant upper bound for \(h_L\) on each radius interval below. Exactly there
\[
 sP_0=J_0s^2+C_0s^{.18}-I s^{-1.4},\quad
 I=1.06(.623)^2/1.58,\quad J_0=((f_L')^2+.0065)/1.82,
\quad C_0=.2079+I-J_0-\sum_{d\le s}\Delta_d(d^{1.82}-1)/1.82 ,
\]
where \(\Delta_d\) is the jump of \((f_L')^2\) at \(d=1.015,1.18\). The last two-power sum is concave: take its midpoint tangent upper bound. Round individual fractional powers outward to the adjacent multiple of \(10^{-10}\) in obtaining the secant, the upper \(C_0\), and the tangent's intercept and slope. The companion computes these by integer power comparisons.

## Final algebra

The remaining difference is separately concave in b and x (R177 polynomials are affine in b). Use both b endpoints. In the first sector use \(Z\) cuts \(.20,.65,.682,.752\), and the endpoints .62 and .7072 for x up to \(Z=.682\), .62 and \(U(Z)\) thereafter. In the second use cuts \(.20,.45,.65,.682\), and .707 and 1 up to \(Z=.45\), .707 and \(U(Z)\) thereafter. For the tiny overlap where \(U\) falls below the stated lower endpoint, the polynomial evaluations still extend. Multiply by \(1-b\lambda s\), additionally \((1+s)^8\) above 1. Ordinary Bernstein coefficients at collected degrees in \(Z,s\) on these rectangles are positive, with the following strict lower bounds across both sectors and both endpoint polynomials, in order of consecutive s cuts
\[
 0,\ .70,\ .90,\ .95,\ 1,\ 1.015,\ 1.18,\ 1.40,\ 1.60,\ 1.80,\ 2.10,\ 2.50 :
\quad
 .0612,\ .0718,\ .0607,\ .0494,\ 13.55,\ 13.49,\ 11.57,\ 3.02,\ 5.91,\ 71.8,\ 1009 .
\]
This finishes the scalar inequality.