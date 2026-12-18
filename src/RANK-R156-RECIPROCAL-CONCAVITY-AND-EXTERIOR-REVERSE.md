# R156. Concavity in the reciprocal radius and a reverse exterior gain

**Statement.** In the R155 hypotheses, throughout \(.10\le b\le.108\),
\[
                         (d+2)b^2<3.20.                            \tag{156.1}
\]
Combining R155 on \([.108,.15]\) and R27 above .15 gives \(d+2<320\), hence essential rank at most 318, at any remaining T133 contact with \(b>.10\). This is a rank bound, not a profile exclusion.

The proof uses a scalar concavity independent of the pressure upper bound. Retain R155 notation, in particular \(n=d+1,\ Q=Es^2,\ a=1/U=by,\ k=E(|\nabla A|^2-|\nabla s|^2)/b^2\). Write \(\chi=\operatorname{tr}(A/s)^3\) (V117's x), to distinguish it from the reference reciprocal radius \(x\) in R155.

## 1. Scalar lemma

For \(b,s,\kappa\ge0\) set
\[
 p=t/(1+\kappa t),\quad I=\int_0^t p,\quad A_t=\int_0^t p^2,\quad B_t=\int_0^t p^3,\quad
 V=bt+t^2/2+s^2 I,\qquad G(\kappa,s)=\int_0^\infty e^{-V}dt .
\]
Thus \(G(z,\sqrt{1-bz})=D(z)\) in R155. **The map \(\kappa\mapsto G(\kappa,s)\) is increasing and concave for \(s\le3\)** (nondecreasing at zero s). Indeed
\[
 G_{\kappa\kappa}=s^2\int_0^\infty(s^2 A_t^2-2B_t)e^{-V}dt.
\]
Since \(V'\ge(1+s^2)p\), integration by parts gives
\[
 (1+s^2)\int A_t^2 e^{-V}\le\int(A_t^2/p)' e^{-V}
 \le (20/9)\int B_t e^{-V}.
\]
There is no endpoint contribution and differentiation under the integral is dominated by polynomial multiples of the Gaussian. For the last inequality, write \(z=\kappa p(t)<1,\ L_i(z)=\int_0^1 u^i/(1-zu)^2du\). Then \(A_t=p^3 L_2,\ B_t=p^4 L_3\) and
\[
 \frac{(20/9)B_t-(A_t^2/p)'}{p^4}=(20/9)L_3-2L_2+(1-z)^2 L_2^2.
\]
The coefficient at \(z^j\) is \(2(j+1)(j-6)/[9(j+3)(j+4)] +\sum_{i=0}^j c_i c_{j-i}\) with \(c_i=2/[(i+2)(i+3)]\). It vanishes at 0,1, is strictly positive by substitution at 2 through 5, and is manifestly positive thereafter. This proves concavity since \(20s^2\le18(1+s^2)\).

We also need a domination valid for every s when \(0\le a\le b\). In the integrals with \(\kappa=a\) change variables to \(w=\sqrt{2I}\). Since \(p\le w\le t\), we have \(dt/dw=w/p\le1+at\), and
\[
 e^{-bt-t^2/2}dt\le e^{-w^2/2}dw,\qquad A_t=\int_0^w p\,w\,dw\le w^3/3 .
\]
Write \(F(s)=\int A_t e^{-V} dt=G_\kappa(a,s)/s^2\) by continuity at 0. Domination gives
\[
 0\le F(s)\le\frac{2}{3(1+s^2)^2},\qquad
 0\le-F'(s)\le\frac{8s}{3(1+s^2)^3}.
\]
In particular
\[
 s|F(s)-F(1)|\le\tfrac14|s-1|\sqrt{1+s}.                         \tag{156.2}
\]
Indeed the quotient is bounded by \(s\sqrt{1+s}(3+s^2)/(6(1+s^2)^2)\); use \(\sqrt{1+s}\le(3+s)/(2\sqrt2)\) and \(4.24(1+s^2)^2>s(3+s)(3+s^2)\). The difference polynomial at \(s=.82+v\) is \(3.24v^4+7.6272v^3+11.171456v^2+1.08132928v+.3555225024\), positive by pairing the cubic with the quartic and \(5v^2\). Moreover at \(b\ge.10\), concavity in \(\kappa\) gives
\[
 F(1)\le G_\kappa(0,1)\le\int_0^\infty (t^3/3)e^{-t^2}(1-.1t+.005t^2)dt<.147 .
\]

## 2. Integrated comparison

For the rest of the note \(b\in[.10,.108]\), \(a\le .07\) (as verified below under contradiction). The function \(\log((1+t\kappa)e^{-t\kappa})/\kappa^2=-I\) is concave in \(\kappa\). Jensen with weights \(\kappa_i^2/s^2\) and R155's exact exterior formula give \(D(x)\le E G(s\chi,s)\). Thus
\[
 D(x)\le E G(a,s) + E q(s\chi-a) F(s)+.018 b^2 h .                 \tag{156.3}
\]
For \(s\le3\) use the tangent proved in §1. For \(s>3\), \(G(s\chi,s)\le G(s,s)\le2/s\) (integrate \((1+st)e^{-st}\)); and \(G(a,s)\ge G(0,s)\ge\sqrt{\pi/2}/\sqrt{1+s^2}-b/(1+s^2)\ge1.156/s\). The worst tangent term costs \(qa F(s)\le.07\cdot2/(3s^2)\), giving total error below \(.018(1+s)(s-1)^2\).

To estimate \(E G(a,s)\), let \(g(q)=G(a,\sqrt q)\), \(g_0(q)=\sqrt{\pi/2}/\sqrt{1+q}\). Domination gives \(0\le g''\le g_0''\), \(-g'(1)\le-g_0'(1)<.222\). Hence
\[
 E G(a,s)-D(a)=E g(q)-g(1-ab)\le .222\Lambda+.207 b^2h.
\]
Indeed the convex tangent at 1 lower-bounds \(g(1-ab)\), and the Taylor remainder above that tangent at q is bounded by the corresponding \(g_0\) remainder, whose ratio to \((1+s)(s-1)^2\) is
\[
 \frac{\sqrt{\pi/2}\,(1+s)(v+2\sqrt2)}{4\sqrt2\,v(v+\sqrt2)^2}
 \le\frac{\sqrt{\pi/2}(1+2\sqrt2)}{4(1+\sqrt2)^2}<.207,\qquad v=\sqrt{1+s^2}.
\]

Finally \(E q(s\chi-a)=bT-a\Lambda\) exactly, and \((s-1)\chi(F(s)-F(1))\le0\). Thus for \(N=E q(\chi-a)^2/b^2\), (156.2) and Cauchy give
\[
 \begin{split}
 E q(s\chi-a) F(s)&\le .147 bT+E q(\chi-a)(F(s)-F(1))
 \le .147 bT+\tfrac14 b^2\sqrt{hN},\\
 \frac{D(x)-D(a)}b&\le .147 T + b[.222 L+.225h+(N+h)/8].          \tag{156.4}
 \end{split}
\]
No bound on the curvature operator is assumed.

## 3. Constants at the proposed cap

Suppose \((d+2)b^2\ge3.20\). R155 §1 and V119 give \(y\le(2+.108^2\cdot .451)/3.20<.627\), \(a\le.07\), \(Q>.987\). In V117 (117.4) take \(c=.55\) to get \(L\le1.064T\). Put \(r=\sqrt{1-k/T}\) if \(T>0\), else \(r=0\). By V119 §1,
\[
 h\le(1.064+1.044r)T+.0065
\]
since \(y(1-m)\le .627\cdot .108^2(.627+.451+.600)/2<.0065\).
Write \(\mu=Eq\chi/Q\). V117 gives \(\mathcal Y=Eq\chi^2/b^2<1.89\) via V119; also
\[
 \mu/b-y\le[T+.108\sqrt{h\cdot1.89/2}]/Q,\qquad \mu/b<1.14
\]
by \(E q(s\chi-a)=bT-a\Lambda\), \(0\le a\Lambda\le bT\), and Cauchy on \(s<1\), where \(q/(1+s)\le1/2\), to upper-bound \(Eq\chi-E s^3\chi\). In the other direction \(Eq\chi\ge E(s^3/u)\ge (Es^{3/2})^2/U\ge a m^3\) by the spectral Cauchy inequality \(H\chi\ge s\); hence \(y-\mu/b\le3y(1-m)<.0195\).

Expanding \(\chi^3\) at \(\mu\) gives \(Eq\chi^3\le Q\mu^3+(1+2\mu)Eq(\chi-\mu)^2\). By V117 (117.2),(117.6),
\[
 j\le1.08k+bh+1.25 b\left[b(1.14)^3+
 (1+2\cdot1.14b)\frac{(4/3)k+.15h}{1.8125}\right]
 \le1.205k+.123h+.022 .
\]
Consequently (117.3) implies
\[
 T<.217,\qquad T\le .217-.185r^2,\qquad N<.283.                    \tag{156.5}
\]
In fact if \(T\ge.217\), divide by T with \(j\le J(T)=1.205T+.123(2.108T+.0065)+.022\); the resulting upper bound is decreasing and strictly less than 1 at .217. Then
\[
 \sqrt T\le\frac{\sqrt{.62\cdot.254}\sqrt{1-r^2}+.108\sqrt{1.064 J(.217)}}
                    {1-.108^2\cdot .627\cdot1.064}.
\]
Squaring with \(\sqrt{1-r^2}\le1-r^2/2\) gives coefficients \(<.21667\) and \(<-.18616\). Now \(h<.464\); (117.6) gives
\[
 N\le\frac{(4/3)\cdot .217+.15\cdot .464}{1.8125}
   +\frac{(.217+.108\sqrt{.464\cdot1.89/2})^2}{.987}<.283 .
\]
Substitution in (156.4), using \(h\le1.064T+.0065+1.044\cdot .217 r\), yields
\[
 [D(x)-D(a)]/b<.05023+.00857r-.03669r^2<.05074.
\]

On the other hand the reference integer \(K\ge86\) since \(b>1/\sqrt K\). R155 §2 gives \(x/b>.989\) replacing .15 by .108 and 45 by 86 there. Use its Jensen bound retaining the additional exponent
\[
 Y_z+t^2/2\ \ge (1-bz)z\,t^3/[3(1+zt)].
\]
Indeed the independent uniform \(z\in[a,x]\) has \(E z>.074\), and under the R155 probability density proportional to \(e^{-t^2}r(b+r)\) on \(0<r<t\) the moments are \(E t^3\ge3,\ E t^4\le6\) by elementary Gaussian integration. Thus the extra exponent has mean at least \(.988\cdot.074(3-.108\cdot6)/3>.05\). Applying Jensen to the exponential, using concavity of the logarithm for its denominator as in R155, gives
\[
 [D(x)-D(a)]/b>
 (.989-.627)\frac{(1/6+.108\sqrt\pi/8)e^{-.108\cdot1.33+.05}}
 {[1+.108(1+.627)\cdot .375\cdot1.33]^2}>.05310 .
\]
This contradiction proves (156.1). All scalar endpoint comparisons use only squaring, \(3.14159<\pi<3.14160\), and (for the last exponential lower bound) the degree-five Taylor polynomial.
