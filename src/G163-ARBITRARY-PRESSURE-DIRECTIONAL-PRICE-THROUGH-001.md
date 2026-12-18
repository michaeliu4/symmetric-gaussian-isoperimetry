# G163. Exterior and angular bootstrap at arbitrary pressure through .010

Retain G145 and G158's assumptions (in particular ordinary stability, actual larger-side profile minimizer, compact smooth convex essential core), with \(0<b\le .010\). There is **no maximizing-knot or shock assumption**. We claim
\[
\begin{gathered}
 a/b\in[.5,3.07],\quad T<1.54,\quad \zeta<3.21b,\quad H_0<3.15b^2,\quad EK<1.55b^2,\quad Eq x^2<12b^2,\\
 Z\prec.015 I,\quad Z\prec .14M,\quad M-bZ\succ.498bI,\\
 \boxed{.628^2\Lambda\le.994 E[(W+w)G+.007K+.0005\mathcal D].} \tag{163.1}
\end{gathered}
\]
Here \(w=.003+.104\min(q,1)-.022\min(q,1)^2\). Write \(W=\omega_0\mathcal B_\theta\) as in G158 through \(s=2\), zero thereafter, with rates through successive x-endpoints
\[
\begin{array}{c|rrrrr}
 x&.10&.15&.20&.30&.50\\\hline
 \omega_0&.745&.710&.660&.420&.260\\
 \theta&1.14&1.08&.79&0&0
\end{array}
\]
and above .50 take \(W=.20{\bf1}_{s\le1}\). Claim (163.1) is an integrated budget only; the separate scalar calculation must still realize these gains.

### 1. Combining the trace with the projected third moment

Use V117 notation \(y=a/b,\ L=\Lambda/b^2,\ k=EK/b^2,\ h=H_0/b^2,\ Q=Eq,\ \mathcal Y=Eqx^2/b^2,\ T=b^{-1}E\operatorname{tr}[A(A-aI)^2]\). G145 §1 now gives \(y\le3.07\), since on inserting \(3.07b\) the right side divided by b is decreasing to \(>.0186\) at .010. Hence in T134 we take \(\xi\in[a,3.07b]\) instead of its selected upper radius, retaining \(.586<\omega\) and damping \(1.11\), since \(\frac34\sqrt{4/(2-\frac56 p(\sqrt6))}<1.11\) for \(a\le.0307\). In particular
\[
 W_{\rm damped}(1.11)/b\le (1+b/.586)(3.07-y).
\]
Initially use G145 §2 exactly with \(k\le7.5,\ T\le7.5,\ h\le17.67,\ X\le9.31b^2,\ Q>.999\), replacing \(b_0=.005\) by .010. Then the Y, N and z inequalities at the proposed endpoints and the V95 secant estimate \(\mu=.499,\epsilon=.06\) give the first row below. The second uses the bounds derived next.
\[
\begin{array}{c|rrr|rrrr}
  & \zeta/b&k&h&\mathcal Y&N/b^2&z&Z\prec c M\\\hline
1&7.5&7.5&17.67&69&13.85&.038&.30\\
2&3.21&1.55&3.15&12&2.851&.015&.14
\end{array}
\]
For instance the two proposed z values exceed \(.01[\sqrt{.62k}+\sqrt{\mathcal Y z}]\), respectively below .03776 and .01405. The ratios in the last column are below .293 and .139. The first row needs only \(M\succeq bQ I/(3-Q)\succ.499 bI\) and G145's T129 input, not its later .005 bootstrap. Now V107 (107.2), i.e. Schur at damping zero, gives \(L\le1.004T\).

Write \(\bar k=T+.006,\quad \bar h=2.03T+.02\). In V117's two-vector inequality (117.5) **multiply the old error allowance by y** before bounding; indeed \(y\operatorname{Var}s\le3.07H_0<.006,\ y(1-Es)\le 3.07(X+H_0)/2<.006\). Thus \(k\le\bar k,\ h\le L+.006+\sqrt{L(T+.006-k)}\le\bar h\).
G145's V96 estimate with row one now implies
\[
 T+y\le B(T):=3.07+.01[1.5\bar k+1.01\bar h+1.112(T+.25)^2+2.57/.586].
\]
Indeed \(Eq(x-a)\le b(T+.25)\) since \(.01\sqrt{69\cdot17.67/2}<.25\), and \(Eq(x-a)>-.014 b\) by \(Es>.9986\) and V96's lower bound. The K coefficient is at most \(1.11[.62(1+1.11\cdot.0307)^2+(4/3)/1.9875]<1.481\).

Apply V117 (117.3), which still holds since \(E|A-a\Pi|^2\le2y-1\) by S80, independent of how large y is. With \(\bar j=1.08\bar k+.01(\bar h+1.25\cdot69)\), this gives
\[
 T\le .31(2B(T)-2T-1)+\bar k/2+.005(1.004T+\bar j)+.000307\cdot1.004T.
\]
The right side minus T is convex, strictly negative at 1.54 and 7.5 (right sides \(<1.517,\ <1.390\)); hence \(T<1.54\), and \(\zeta/b\le T+y\le B(1.54)<3.21\). This justifies row two. In particular \(D=M-bZ\succ .498bI,\ Es>.999\).

### 2. Pricing the inverse inequality

As in G158, for any \(L_0:D=0,\ |L_0|_F=1,\ t=\operatorname{tr}(L_0D L_0^\top)/(.498b)\ge1\), write \(Y=L_0:\alpha\). We have
\[
             E qY^2\le 3.5 b^2+.031b(t-1).
\]
Indeed \(S_\nu=E\nu\nu^\top\preceq Z/(1-.14b)\). In G158's corrected projection the unnormalized q-standard deviation is at most
\[
 b\sqrt{2.851}+\frac{\sqrt{.015}}{.999}
  \left[b\left(.499+\sqrt{.015\cdot12/.997}\right)
                  +\sqrt{\sqrt{.015}\cdot.499b(t-1)}\right]
 \le1.803 b+.0304\sqrt{b(t-1)}
\]
since \(.498/(1-.14b)\le.499\). Its square is bounded by \(3.42 b^2+.0308b(t-1)\) by weighted Cauchy. Uncentering adds at most \([.030b^2+2H_0 E qY^2]/Q\). With \(m=Esx/Es\le3.5b,\ \tau=m S(m)\), exactly as in G158
\[
 \|sx-\tau\|_2\le(1+.00035)
 \sqrt{[(4/3)EK+.01 E\mathcal D]/1.9875}
     +.035(1+.005\cdot2.02)\sqrt{E\mathcal D}
 \le.83\sqrt{EK}+.048\sqrt{E\mathcal D}.
\]
The last step is Cauchy, keeping the unused portion after assigning .83 to the first square root.

For the reciprocal take \(J=(\arcsin(\min(x,.50)^{1/3})-.34)_+\). Its underlying truncated angle has q-mean \(<.34\) since \(Eqx/Q\le .01\sqrt{12/.999}\), and is bounded by .92; the G158 argument gives
\[
 E qJ^2\le(EK+.85 bH_0)/(2-1.25b),\qquad
 (w+W)^{-1}\le 1.207+1.23(q-1)+.18(q-1)_++8(1+s)(s-1)^2+33qJ^2.
\]
For the latter inequality insert \(J\ge0,.14,.21,.28,.39,.57\) on successive x bins, G158's rational lower bounds for \(\mathcal B_\theta\), and clear positive denominators. On the cuts \(0,.4,.65,.85,.96,1,1.1,1.3,2,\infty\), ordinary collected-degree Bernstein coefficients (powers at 2 on the last ray) have respective minima by x-bin \(>.00106,.473,.67,.67,.67,.0139\), see geometry-G163-replay. Thus \(E[1/(w+W)]<1.217\) by \(E(q-1)_+\le\sqrt{2H_0}\).

Finish as in G158: after division by t the largest Cauchy coefficient occurs at \(t=1\), with upper bound
\[
 \frac{.628^2}{.498(1-.00035)^2}
 [1.217+3.5\cdot.010^2(.83^2/.007+.048^2/.0005)]<.994 .
\]
This proves (163.1).

**S80 interface for y>1.** Before applying (117.3), note explicitly that S80's trace estimate gives \(E|A-a\Pi|^2\le 2y-1+b^2[y-2y^2+(y-1)L]\). For \(y>1\) we need \(L\le 2y+1+1/(y-1)\), whose right side is at least \(3+2\sqrt2\). The already established \(T+y\le B(7.5)<4.1\) gives \(L\le1.004T<3.7\), as required. For \(1/2\le y\le1\) the bracket is already nonpositive.