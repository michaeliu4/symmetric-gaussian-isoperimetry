# R157. The completed ambient mean and a cubic spectrum test

At a T133 positive maximizing contact with \(b\ge.10\), the essential rank is at most **298**. This is a necessary bound at those contacts, not an exclusion. Keep R155–156 notation, in particular \(n=d+1\), \(k=EK/b^2\) the normalized derivative defect (not the knot index), \(\chi=\operatorname{tr}(A/s)^3\), \(q=s^2\), \(Q=Eq\), \(a=1/Eu,\ y=a/b\). The two main ingredients are a derivative comparison using the same angular price \(F(1)\) as in R156, and the shifted positive cubic on the mean of the completed tensor.

Suppose \(n\ge299\). R27 forces \(b<.15\), and R155 forces \(b<.1111\) (indeed \(b^2<3.70/300\)). In all cases below \(a\le.07\), so R156 §§1–2 apply as written since the bound \(G(0,s)\ge1.156/s\) for \(s\ge3\) still holds on \(b\le.108\). For \(b>.108\) use instead \(G(0,s)\ge1.155/s\), valid since \(\sqrt{\pi/2}\cdot3/\sqrt{10}-.1111\cdot.3>1.155\). This gives the very same .018 tail allowance.

## 1. Localizing pressure

We first dispose of \(.108<b<.1111\). The S80 trace from R155 and \(L<.451\) give \(y\le(2+b^2 L)/(300 b^2)<.575\), hence \(a<.064\). By S98s as in R155, the knot index is at least 82, \(x/b>.987\). R155's Jensen bound, discarding even the R156 extra exponent, gives \([D(x)-D(a)]/b>.057\) by inserting \(b=.1111,\ x/b=.987,\ y=.575\). But \(T<.16,\ h<.356,\ N<.201\), where \(N=Eq(\chi-a)^2/b^2\). Indeed \(h\le2.148T+.012\), and
\[
 T\le\sqrt{.62\cdot.15T}
 +.1111\sqrt{1.091T[1.29T+.175(2.148T+.012)+.130]}
 +.1111^2\cdot.575\cdot1.091T .
\]
The ratio of the right side to T decreases, and is below 1 at .16. By the R156 §3 estimate with \(Q>.986\),
\[
 N\le[(4/3)\cdot .16+.15\cdot .356]/1.8125+
 (.16+.1111\sqrt{.356\cdot1.89/2})^2/.986<.201 .
\]
Thus (156.4) has right side below .045, impossible.

For \(b\le.108\) use R156's conclusion. We are reduced to
\[
 \begin{gathered}
 .10\le b<\sqrt{3.20/300}<.1033,\qquad
 .5\le y\le(2+.451 b^2)/3<.669,\qquad Q>.988,\\
 a\le.07,\qquad L\le1.061 T,\qquad
 h\le (1.061+1.043r)T+.0062,\quad r=\sqrt{1-k/T}
 \end{gathered}                                                    \tag{157.1}
\]
with \(r=0\) if \(T=0\). These are R156 §3's estimates with the indicated new endpoints: \(1/[(1-.55b)(1-b^4)]<1.061\), \(y(1-m)\le y b^2(y+.451+.600)/2<.0062\).

By V119 §3 use \(N_\chi=Eq(\chi-\mu)^2/b^2\le(1.12k+.15h)/1.8125\) where \(\mu=Eq\chi/Q\). R156 gives \(\mu/b<1.175\) by \((.669+.413+.1033\sqrt{.6\cdot1.89/2})/.988\). Thus in V117 (117.2)
\[
 j\le 1.08 k+bh+1.25b[b(1.175)^3+(1+2b\cdot1.175)N_\chi]
 \le1.18 k+.118 h+.022 .
\]
Consequently
\[
 T\le T_0:=.84\max(.28,2y-1),\quad
  y\le .64\ \Longrightarrow\ T\le .2352-.20r^2.                    \tag{157.2}
\]
For the first bound divide V117 (117.3) by T and suppose \(T\ge T_0\). With \(J(t)=1.18 t+.118(2.104t+.0062)+.022\), we would have
\[
 1\le\sqrt{.62/.84}+.1033\sqrt{1.061 J(.2352)/.2352}+
 .1033^2\cdot .669\cdot1.061<1.
\]
For the second, put \(c=\sqrt{.62\cdot .28},\ f=.1033\sqrt{1.061J(.2352)},\ e=.1033^2\cdot .669\cdot1.061\); then \(\sqrt T\le[c\sqrt{1-r^2}+f]/(1-e)\). The constant after squaring is below .23430, while \(c(c+f)/(1-e)^2>.2032\).

## 2. A common derivative in the exterior comparison

Assume \(y\le.64\). In R156's notation put \(f_1=F(1)=G_\kappa(a,1)\in[0,.147]\). The sharper form of (156.4) retains \(f_1 T\) in place of \(.147 T\). Here \(h<.502\), and
\[
 N\le(1.12\cdot .2352+.15\cdot .502)/1.8125
    +(.2352+.1033\sqrt{.502\cdot1.89/2})^2/.988<.283.
\]
The reference index is at least 94, so \(x/b>.990\) by R155. For \(a\le z\le x\), writing \(I_z=\int_0^t r/(1+zr)\,dr\), we have
\[
 D'(z)\ge (1-b^2)[f_1-.26(z-a)]+.176b .
\]
Indeed \(D(z)=G(z,\sqrt{1-bz})\). By monotonicity in s of \(G_\kappa(z,s)/s^2\), the \(\kappa\)-derivative contributes at least \((1-b^2)G_\kappa(z,1)\). The R156 domination at \(w=\sqrt{2I_z}\) gives \(B_t\le w^4/4\) and
\[
 2\int B_t e^{-bt-t^2/2-I_z}dt\le 3\sqrt\pi/16 .
\]
On the other hand Jensen under the density proportional to \(r^2dr\) on \([0,t]\) gives
\[
 A_t\ge t^3/[3(1+.75zt)^2],\qquad
 -I_z\ge-t^2/2+zt^3/[3(1+.75zt)] .
\]
Thus \( \int A_t^2 e^{-bt-t^2/2-I_z}dt \ge (15\sqrt\pi/144)e^{-1.806b}/(1+.75\cdot1.806b)^4>.090\) by Jensen under the density proportional to \(t^6e^{-t^2}\), whose mean is below 1.806. Hence \(G_{\kappa\kappa}(z,1)>-.26\). The other derivative contributes at least \(b\int (t^2/2)e^{-bt-t^2}/(1+bt)\,dt>.176b\) by Jensen with reference density proportional to \(t^2 e^{-t^2}\), mean \(2/\sqrt\pi\).

**Endpoint correction.** The comparison needs a lower bound for \(f_1\), not the upper endpoint .147 used in the first draft. Apply the last two Jensen estimates for \(A_t,-I_z\) at \(z=a\) under the density proportional to \(t^3e^{-t^2}\), whose first, third and fourth moments are \(<1.33,\ >3.323,\ 6\), respectively. Apply Jensen to the log of the integrand factor (and Cauchy to the positive fraction with numerator \(t^3\)). This gives
\[
 f_1\ge\frac{\exp[-1.33b+3.323a/(3(1+.75a\cdot 6/3.323))]}{6(1+.75a\cdot1.33)^2}>.136,
\]
by monotonicity of this lower expression in \(b,a\), using \(a\le.64\cdot.1033\).

Put \(\delta=x/b-y\in[.35,.5]\). Integrating the derivative lower bound gives
\[
 [D(x)-D(a)]/b\ge
 \delta[(1-b^2) f_1+b(.176-.13\delta)]
 \ge .35[.989 f_1+.10(.176-.13\cdot.35)] .
\]
Comparing to the upper bound from (156.4), it is enough to check \(f_1=.136\) since the lower coefficient exceeds .346 and the upper is at most .2352. At this endpoint the lower is \(>.05164\), while the upper using \(h\le1.061T+.0062+1.043\cdot .2352r\) and (157.2) is below
\[
                  .050611+.00887r-.03973r^2<.05111 .
\]
Thus \(y>.64\).

## 3. A spectral test on the completed tensor

Set \(\theta=s\chi,\ W=A/s+\chi\nu\nu^\top\), and \(C=E(sW)\). We use the mean **after** filling the normal direction. Write
\[
 P_1=b\operatorname{tr}C,\qquad P_2=\operatorname{tr}C^2,\qquad
 P_3=b^{-1}\operatorname{tr}C^3 .
\]
The basic bounds are
\[
 \begin{aligned}
 C&\succeq .497 b I,\qquad P_1\le 1/y+.00165,\\
 P_2&\ge1-.1033^2 (y+8.061T_0-.36),\\
 P_3&\le y+T_0+.109,\qquad T_0=.84(2y-1)\le.28392 .                \tag{157.3}
 \end{aligned}
\]
For the floor put \(M=EA,\ Z=EA^2,\ N_\nu=E\nu\nu^\top\). As in V117 §4 one has \(N_\nu\preceq Z/(1-.55 b)\preceq .55 M/(1-.55b)\) by V119 and T125. The S80 inequality \((2+X) M\succeq b(I-X N_\nu)\), \(X=1-Q=b^2(y+L)\), yields
\[
 C\succeq M\succeq \frac{b}{2+X/(1-.55 b)}I\succ.497 b I
\]
by \(X\le.1033^2(.669+1.061\cdot .28392)\).

For \(P_1\) and \(P_3\), update
\[
 \mu/b\le(.669+.28392+.1033\sqrt{.600\cdot1.89/2})/.988<1.044,\qquad
 N_\chi<.226.
\]
Thus \(E\theta/b\le Q\mu/b+b\sqrt{1.89h}<1.1541\), by Cauchy on \(E s\chi(1-s)\), and \(P_1=1/y-b^2+b E\theta\) gives the claim. Convexity of the trace cube on positive matrices (or scalar Jensen in C's eigenbasis) and (117.2)'s cubic estimate give
\[
 P_3\le \zeta/b+E\theta^3/b\le y+T_0-.004+
 .1033[.600+1.25\cdot .1033(1.044)^3+1.25(1+2\cdot .1033\cdot1.044)\cdot.226].
\]
Here \(\zeta=Es^3\chi,\ \zeta/b=T+y-b^2y(y+2L)\), and \(b^2 y^2>.004\). This proves the \(P_3\) bound.

For the second moment use V118's full tensor bound
\(E q|W-C/m|^2\le b^2(3.574k+.4665h)/1.8125,\ |C/m|^2\le1.11\).
The improved scalar variance in V119 §1 gives
\[
 \begin{split}
 b^{-2} E|sW-C|^2
 &\le2[(3.574 k+.4665h)/1.8125+1.11\{1.535(T-k)+.75L\}]\\
 &\le 7T_0 .
 \end{split}
\]
Indeed after collecting terms the k coefficient is positive, so bound \(k\le T\le T_0\), use \(h\le2.104T_0+.0062,\ L\le1.061T_0,\ T_0\ge.2352\). Since \(m>.978\), by the direct estimate \(E\theta\ge E(q/u)\ge a m^2\) from \(H\chi\ge s\), we have \(E\theta^2\ge .36 b^2\). Finally \(E|sW|^2=Q+E\theta^2\) proves (157.3).

Take \(g=.497,\ w=2.4\). The elementary positive trace
\[
                  \operatorname{tr}(C-gb I)(C-wb I)^2\ge0
\]
implies
\[
 n b^2\le
       [P_3-(2w+g)P_2+(w^2+2gw)P_1]/(gw^2).
\]
Substitute (157.3). The upper bound is decreasing on \([.64,.669]\) by differentiation (affine plus a positive reciprocal), and its value at .64 is below 2.988. But \(n\ge299,\ b\ge.10\) require \(n b^2\ge2.99\), a contradiction. This proves the asserted bound.
