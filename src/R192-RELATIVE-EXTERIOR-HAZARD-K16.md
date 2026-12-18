# R192. A relative exterior-hazard estimate at the actual support sphere

**Geometric dichotomy.** At a T133 positive paired contact on the 16/17 chord, use \(1/c=R\) for the reference radius, \(r=1+R(R-b)\in(16,17)\) for the exterior real rank, \(n=d+1\) for the essential dimension and \(a=1/Eu\). Set \(B=ab,\ D_*=da^2-1+B,\ S=D_*/a^2=E|Y-\nu/a|^2\), where \(Y\) is position. With \(bT=E\operatorname{tr}A(A-a\Pi)^2\), we obtain
\[
             S>.214(n-r),\qquad T>.115(n-r)a^2.                         \tag{192.1}
\]
Thus **either \(n=17\)** (use the separate V183 mode identity), **or \(D_*>.01177,\ T>.006325\)**. If \(n\ge19\) the lower bounds are respectively .02223 and .01194. These are necessary conditions, not an exclusion. The proof uses no shape search or smallness assumption. The key is to transport one signed tangent at \(q_0=1-B\), rather than at 1: even an additive error of order \(B^2\) would destroy relative control near a sphere.

Use B158, T133 and R240 for \(.25083<b<.254,\ b/2\le a<c<.25,\ c>.242\) (at the lower endpoint \(16c^2+bc=1\)). Use \(d\le47\) from R188–189 (only the high-pressure exclusions), S98zzp–t including the R184a trace correction, R266 \(L\le.90 T\), and R271. The pressure knot alone does not give these moment or dimension hypotheses.

## 1. Centered prices

Write \(q=s^2=\operatorname{tr}A^2,\ \theta=\operatorname{tr}A^3/q,\ \mu=E(q\theta/s)/Eq,\ p=au\), and use the V117 form \(J\). Set
\[
 L=(q_0-Eq)/b^2,\quad z=E|A^2-\theta A|^2/b^2,\quad k=EK/b^2,
 \quad w=J(s,s)/b^2,\quad j=J(\theta,\theta)/b^2,\quad
 H=E(s-\sqrt{q_0})^2(s+\sqrt{q_0})/b^2,\quad V_A=D_*-b^2 L .
\]
R176 §§1–2, S98zzr §1 and the R271 pair \((3.2,1.915)\) give
\[
\begin{split}
 k&\le T-(1-B/2)w+B\sqrt{Lw}-BL/2\le T-.935w,\\
 H&\le L+\sqrt{Lw}<1.883T,\\
 \sqrt j&\le \sqrt{(2/1.6825)(1.915 k-3.2z+.222H)}+.38\sqrt w,\\
 T&\le \sqrt{V_A z}+BL+b\sqrt{L j}.                                  \tag{192.2}
\end{split}
\]
Here \(T>0\) since the chamber is nonround. The angular bound is the triangle inequality with \(\theta-\mu s,\mu s\); \(\mu<.38\) follows from \(\mathcal Y<1.98,\ Eq>.922\) by S98zzt, and the coefficient on H in the two-center bracket is at most \(.254(.815+1.1\cdot.051)<.222\). The centers are at least \(.78a\) as in S98zzr, hence the .815. In particular
\[
 \sqrt{j/T}\le\sqrt{(1.915+.222\cdot1.883)
     (2/1.6825+.38^2/(.935\cdot1.915))}<1.722.
\]

We record a short two-sided defect estimate:
\[
                    T<.88 D_*,\qquad D_*<3.62 T .                       \tag{192.3}
\]
For the first use R176's two Young inequalities with \(A_0=.35,\ C=1.915/(12.8 A_0),\ h=.222/(12.8 A_0)\). More explicitly pay \(\sqrt{V_A z}\) by \(A_0V_A+z/(4A_0)\); the first part of \(b\sqrt{Lj}\) costs \((1.915k-3.2z+.222H)/(12.8A_0)+6.4 A_0 b^2 L/1.6825\). The z terms cancel. Insert (192.2) and complete the square in \(\sqrt w\), giving
\[
 (1-C)T\le A_0D_*+
 \left[.065(1+A_0(6.4/1.6825-1))-.0156C+h+
       \frac{(.065C+h+.097)^2}{4(.967)C}\right]L .
\]
The bracket is less than .191, which proves the first claim.

For the second, S98zzt gives \(M=EA\succeq.477 bI,\ M\preceq.445I,\ N=E\nu\nu^\top\preceq.356I\). With \(P=I-N,\ \rho=.477 b\), the G196 §1 completion gives \({\rm sym}(MP^{-1})\succeq\rho I\), since \(NP^{-1}\preceq I,\ \|M-\rho I\|\le4\rho\). Thus with \(U=EA^2-MP^{-1}M\), (196.1) gives
\[
 .477 V_A\le T+1.523\operatorname{tr}U,\qquad
 \operatorname{tr}U\le b^2(1.244 V_A+2.90 L).
\]
For the latter use S98zzr §1: allowing arbitrary constant tangent regressions costs no more than the symmetric fit. This gives \(V_A<3.557T\), proving (192.3).

One signed estimate is important. For every \(0\le\eta\le1/q_0\),
\[
 \frac{E[(\theta-a)(1+\eta(q-q_0))]}b
              \le \frac{\min(.88D_*,1.42T)}{q_0}.                       \tag{192.4}
\]
At the right endpoint the numerator divided by b is exactly \((T-BL)/q_0\). At the left endpoint use S98zzx §1 with zero mixing parameter, giving the upper bound
\[
 \frac1{q_0}\left[\sqrt{V_A z}+\frac b2\sqrt{Lj}-BL\right].
\]
By Cauchy in the two terms with z and \(-3.2z\), the positive part of this bracket is at most
\[
 \sqrt{(V_A/3.2+b^2L/(2\cdot1.6825))(1.915 k+.222H)}
            +.19b\sqrt{Lw}
 \le\sqrt{(D_*/3.2)2.334 T}+.0485 T<.845D_*.
\]
Alternatively \(q_0 E(\theta-a)=b(T-BL)+J(\theta,1)\), so this same endpoint before division by \(q_0\) is bounded by \(T+b\sqrt{Lj}<1.42T\). These two **alternative** estimates prove (192.4) by affinity.

## 2. A relative exterior tangent

Use \(g_a(q), F_a(q)=\partial_a g_a(q)\) of R270, so \(D(a)=g_a(q_0)\). We claim
\[
 D(c)-D(a)\le F_a(q_0)E[(\theta-a)(1+\eta(q-q_0))]
                        +.178 b^2 L+.196 b^2 H ,                     \tag{192.5}
\]
where \(F_a(q_0)<.130,\ 0\le\eta=F'_a(q_0)/F_a(q_0)\le1/q_0\); primes here mean q derivatives.

First \(F_a\) lies below its \(q_0\)-tangent on the entire nonnegative axis. Indeed S98zy §1 with its decreasing weight gives concavity up to 2. For \(q\ge2\), the stated bound there for \(E_1\gamma\) is at most
\[
 .254[\sqrt{1/3}+.254(2/3)+\sqrt2(2/3)+.254(2/3)]<.473<1-1/q ,
\]
so \(F_a\) decreases there. For \(q=q_0\) the logarithmic slope is \(1/q_0-E_1 u\), between zero and \(1/q_0\) by \(E_1u\le2/(1+q_0)\). In particular \(-g_a'(q_0)\le -g_0'(q_0)\) by integrating \(F'_\xi(q_0)\ge0\) for \(0\le\xi\le a\). R156 concavity in the reciprocal curvature also gives \(F_a(q_0)\le F_0(q_0)\). Upper bounds on these last two flat quantities follow by integrating \(t^2/2,t^3/3\) respectively against \(e^{-1.935 t^2/2}(1-.25t+.25^2t^2/2)\): the results are below .1774 and .1294.

By the exterior normal integral and Jensen on the \(A^2/q\)-weighted curvatures, \(D(c)\le E g_\theta(q)\). For \(s\le3\), R156 gives \(g_\theta\le g_a+(\theta-a)F_a\). Group as \((g_a-aF_a)+\theta F_a\) and use the upper tangent for the second term. For the first term the nonnegative transported measure in R238 §1 is dominated simply by \(e^{-w^2/2}dw\), using here w as its integration variable. Indeed after this factor the density is bounded by
\[
         e^{-bw-X}[1+(1+2aw)X],\qquad X\ge0,
\]
by the all-r version \(K\le1+2r,\ Y\le1\) of R238. Maximizing in X gives log bound \(-bw+\log(1+2aw)-1+1/(1+2aw)\le0\), since the last three terms have derivative in \(aw\) at most \(1/2\).

Thus the q-tangent remainder of \(g_a-aF_a\) is bounded by the remainder of \(\sqrt{\pi/2}/\sqrt{1+q}\). Relative to \((s-\sqrt{q_0})^2(s+\sqrt{q_0})\), the latter is
\[
 \sqrt{\pi/2}\,\frac{(s+\sqrt{q_0})(2A+B')}{2A^3 B'(A+B')^2},
 \qquad A=\sqrt{1+q_0},\ B'=\sqrt{1+s^2}.
\]
It is less than .196: use \(A\ge1.39,\ B'\ge.4472(s+2)\), numerator factor \(s+\sqrt{q_0}\le s+1\), and \(\sqrt{\pi/2}/2<.627\). Clearing gives a lower polynomial \(>.152-.394s+.294s^2>0\).

For \(s>3\) the Gaussian remainder divided by the same weight is already at most \(.233/(s-\sqrt{q_0})<.117\) by the negative tangent slope alone. R156's tail replacement costs at most \(.812/s+2a/(3s^2)\), less than .019 times the weight: \(g_s(q)\le2/s-b/s^2,\ g_0(q)\ge1.188/s-b/s^2,\ F_a(q)\le2/(3s^2)\). This covers the loss of concavity in \(\theta\). Averaging the two tangents gives (192.5), since the radial first-order term is \(g_a'(q_0)E(q-q_0)=-g_a'(q_0)b^2L\).

## 3. Pay for the rank discrepancy

On \(a\le\xi\le c\), \(D'(\xi)>.134\). Indeed the radial term is \(>.16861 b\) by R270. The other term \(F_\xi(1-b\xi)\), by the R157 Jensen estimate with the retained \(b\xi t^2/2\) term, is bounded below by
\[
 \frac{.935}{6(1+.998\xi)^2}
 \exp\left[-1.33(.254)+.25\xi+
             \frac{.935(3.323)\xi}{3+4.063\xi}\right]>.09195 .
\]
For clarity, under \(t^3e^{-t^2}dt\) the means of \(t,t^2,t^3,t^4\) are \(<1.33,2,>3.323,6\). In the integral \(I_\xi\), Jensen against \(r^2dr\) gives \(t^2/2-I_\xi\ge \xi t^3/(3(1+.75\xi t))\) and \(-\partial_\xi I_\xi\ge t^3/(3(1+.75\xi t)^2)\). Jensen for the exponential and \(-\log(1+.75\xi t)\), then for the reciprocal under the \(t^3\)-tilt, gives the displayed formula. Its logarithmic derivative is negative up to \(\xi=.25\); the third-degree Taylor lower bound there suffices.

Combining (192.3–5), therefore,
\[
 c-a<\min(.457D_*,.630T),
\]
since the upper comparison is at most
\[
 .254\left[\frac{.130}{.935}\min(.88D_*,1.42T)
             +.254(.178\cdot.90+.196\cdot1.883)T\right].
\]
Finally \(a^2(n-r)=D_*+(c-a)(a/c)(1+a/c-bc)\,/c\). The coefficient of \(c-a\) is at most \(2/.242-.25<8.015\). Substituting proves (192.1), since \(.214(1+8.015\cdot.457)<1\) and \(.115(3.62+8.015\cdot.630)<1\). For the absolute corollaries use \(a^2>(.935)/(n-1),\ r<17\), so \((n-r)a^2>.935(n-17)/(n-1)\).