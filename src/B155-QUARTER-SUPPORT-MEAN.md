# B155. Quarter-pressure support mean for the T175 trial

For actual positive T133 maximizing contacts with \(.22<b\le .25\), in the notation of T175, the particular trial \(f\) has \(Ef<.5123\). More precise bounds, with \(y=a/b\), are
\[
\begin{array}{c|rrrrrrrrr}
 y_-&.50&.665&.74&.78&.805&.84&.87&.90&.935\\\hline
 Ef<&.512&.5123&.5123&.5119&.5117&.5098&.5098&.5066&.5066 .
\end{array}
\]
Each bound applies up to the next cut, with last endpoint \(1-.217b^2\). This bounds one averaged quantity; no gradient or spatial inequality for the full trial is asserted. The proof adapts B136's joint covariance envelope rather than bounding the radial mean and variance separately.

## Quadratic envelope

Put \(w=sz-.975\), \(M=1.03\) and \(d'=s-M(1+w)\). With the exact rational coefficients below, set \(P=C+A(s^2-1)+Jw+Fw^2+I d'+D(d')^2\).
\[
\begin{array}{c|rrrrrr}
y\text{ range}&C&A&J&F&I&D\\\hline
[.50,.84]&.5204&.308752&-.269145&.281272&.353827&3.545588\\
[.84,.90]&.51620&.291784&-.225534&.421234&.385150&4.210018\\
[.90,1]&.51354&.270509&-.184901&.512230&.464577&5.360911
\end{array}
\]
Each choice separately majorizes \(f\) at all \(s,z\ge0\). Indeed \(f_H\ge f_L\), since both start at .39 and the largest low radial slope is .65 versus high minimum .67. The blending polynomial \(r\) is increasing: writing it as a sum of \(\beta^2\) and three positive multiples of \(\beta^j(1-\beta)\), its derivative is at least \((2-.18-.40-.30)\beta\) on the unit interval. Thus the largest shoulder .96 majorizes every T175 shoulder at origin .25. For \(z\in[.25,.96]\) combine the four affine extensions of \(f_L\) and the two of \(f_H\); their maxima equal the actual respective broken lines, with nonnegative weights. The residual is a quadratic in \(s\) with positive leading coefficient \(A+Fz^2+D(1-Mz)^2\). The exact companion checks its discriminant with sign reversed by Bernstein coefficients in \(z\). For \(z\ge.96\), the unrestricted minimum in z is positive for each low affine piece (\(s>0\)); cancel \(s^2\) in the discriminant. For \(z<.25\) use \(P_z(s,.25)\le0\) and convexity in \(z\) to compare pure \(f_H\) to the envelope at .25. At \(s=0\) use continuity.

## Averaging

Set \(B=ab,\ Q=1-B-b^2L,\ m=Es,\ \delta=1-B/2,\ c=1.025-B,\ u=\operatorname{Var}(au_{\rm supp})/b^2\). Apply B136 §2's covariance algebra with the V146 quarter-pressure constants \(P_{\max}=.25,\ \omega=P_{\max}/4.48,\ q_0=2(1.12)P_{\max}^2/(2-1.25P_{\max})\). Write \(\gamma=2\omega+b\mu,\ \mathcal C=.16V_A+[q_0+\omega+(\omega+b\mu)^2/4]L\). The joint quadratic bound is
\[
 Ef\le C_*+\alpha m-K_*/(4m+\gamma)
 \le C_*-\alpha\gamma/4-\sqrt{-\alpha K_*},
\]
with B136's formulas
\[
\begin{aligned}
 C_*={}& C+A(Q-1)+J(.025-B)+F[(.025-B)^2+b^2L/2]\\
 &-IMc+D[Q+M^2(c^2+b^2u)-M\delta(1+b^2u)\gamma/4],\\
 \alpha={}&I+DM[\delta(1+b^2u)-2(c+b^2u)],\\
 K_*={}&DM[4\delta Q-2b^2\mathcal C-\delta(1+b^2u)\gamma^2/4].
\end{aligned}
\]
The bracket in \(\alpha\) is at most \(-1.05+1.5(.246)^2\), so \(\alpha<0\) for all three envelopes. For target \(c_{\rm target}\), the strict sign \(-\alpha K_*-(C_*-\alpha\gamma/4-c_{\rm target})^2>0\) both proves positivity of \(K_*\) and suffices for the claim.

For fixed \(m,b,y,L,u\), divide the numerator of the \(h\)-bound by \(4m+\gamma>0\), where \(\gamma=2\omega+b\mu\), after clearing \(\delta\). The result has the form \(a_1\gamma+a_0+a_{-1}/(4m+\gamma)\) with \(a_1=mL/2\ge0\). If \(a_{-1}\ge0\) the expression is convex; if \(a_{-1}<0\) it is increasing. Thus in either case its maximum on an interval is attained at an endpoint. The coefficient of \(h\) in the mean estimate is positive, and at fixed \(\mu\) the bound is affine in \(u\) before AM–GM. Use \(\mu\) endpoints \(.923^3 b y/Q,\ .396\) by R179 and \(H_{\rm mean}x\ge s\): Hölder yields \(E(s^3/H_{\rm mean})\ge m^3/EH_{\rm mean}\ge a m^3\). The \(u\) endpoints are \(0,L/2\). The shift of the second multiplier in T175 does not change \(f\).

Use \(b\in[.22,.246]\) and \(y\le1-.217b^2\) from the five tie enclosures in R180. In the first three y rows, \(L<.38868\) by \(T<.410\) (R179 after R246) and \(L/T<.948\) (R247 via S98zzk). For later rows use \(L\le1.855(1-y-.217b^2)\) from B153. In the first row the corrected signed S80 trace gives \(V_A\le(2y-1)(1-B)-b^2(1-y)L\). In the others use \(V_A\le d_*-1+B-b^2L\), where \(d_*\) is R180's successive tier, or R179's \(1.105-2.95(y-.95)\) in the final row. Substitute these bounds (increasing \(\mathcal C\) only increases the upper mean), parameterize y over its row and L over its interval, and clear \(Q^2\) at the lower \(\mu\) endpoint. The 36 remaining polynomial signs follow by exact tensor Bernstein checks. These are checks on the one averaged bound, not on families of shapes.

Trace audit: the corrected first-row ceiling was replayed in `B155-mean.py`; the displayed means are unchanged.
