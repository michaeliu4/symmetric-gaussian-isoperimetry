# R250-pressure. Direct damped-moment and signed-shell estimates through .12

Take T250 §1 with \(0<b\le.12\) and \(k\ge70\), i.e. an actual positive T133 contact. Use T134, the ordinary parity forms, V93's integrated .62 (e.g. V180), the identities of T248 and G298, and the proof method of T252. In T254 notation the following bounds hold **without V95–96's numerical aperture**:
\[
 \begin{gathered}
 D<1.01,\quad t=T/D<1.016,\qquad \lambda=\Lambda/(b^2 D)\le1.39 t,\\
 m=E s>.964,\quad r=E\theta/m<.33,\qquad \theta=\operatorname{tr}A^3/q,\ s=\sqrt q,\\
 t\le\sqrt{2\lambda(1-\lambda/\gamma)}+C\sqrt{\lambda t}
 \le\sqrt{\gamma/2}\,(1+C\sqrt t+C^2t/8),\quad
 C=.125\ \text{or}\ .107\text{ when }D\le.50 .
 \end{gathered}                                                     \tag{250.1}
\]
In the latter range also \(m>.978,\ r<.221\).

## 1. Entry from the exterior

The upper constant 1.2 of T134 becomes 1.12, since in its §2 \(p(\sqrt6)<.228\). Thus, with \(y=a/b\in[1/2,1)\), \(1-Q<.12^2+1.12(.12)/2=.0816\) and R27 gives \(M\succ.44bI\). Here use only the exterior and **lower** Schur estimate as in T250 §1. Hence \(Z\prec 2.3M\); otherwise
\[
 W(1.12)/b\ge .44(2.3-.12y)^2/(1+1.12\cdot2.3)
   >(1+.12/.586)(1-y),
\]
since the middle expression is \(>.617\) at \(y=.5\) and decreases more slowly than the right. Now \(M-bZ\succ0\), so T250's inverse applies. Use both T134.2 bounds at zero (this is the derivation of V107 (107.2)), giving
\(\lambda\le t/[(1-b^4)(1-2.3b)]<1.39t\).

Put \(\epsilon=b^2D,\ x=\theta/s,\ k_0=EK/\epsilon,\ h=\operatorname{Cov}(q,s)/\epsilon,\ w=s(x-r)\). As in T248 §1
\[
 k_0+\mathcal Q(s-mp)/\epsilon\le t,\qquad
 h\le\lambda+\sqrt{\lambda t/.985}<2.578t,\qquad
 \operatorname{Var}s/\epsilon\le\lambda+t/.985 .
\]
Use \(q|\nabla x|^2\le 4K/3,\ s^3\le1.25m q+(s-m)^2(s+m)\) in T248, dropping the negative angular term:
\[
 2Ew^2/\epsilon\le\mathcal J(w)/\epsilon\le
 (4k_0/3+.30936t)/.925,\qquad E w^2/\epsilon\le .721(k_0+.233t).
\]
Consequently by Cauchy
\[
 \frac{\mathcal J(\theta)}\epsilon\le j_* t,\qquad
 j_*=(4/3+.30936)\big[1/.925+r^2/((4/3)\cdot.985)\big].
\]
Here \(\mathcal J(s)/\epsilon\le(t-k_0)/.985\). T248 §2 now gives
\(t\le\sqrt{.62 t}+.12\sqrt{1.39 j_*}\, t+.0144(1.39)t\).
Initially \(r\le1,\ j_*<3.028\), so \(t<1.153\). The R27 trace inequality implies
\[
 D\le 2y-1+b^2 y(1-2y+\lambda D)\le 1+b^2(1.39tD-1),
\]
using monotonicity in y. Hence \(D<1.01\).

Just as in T251 §1,
\[
 m^2\ge1-.0144[1+(2\cdot1.39+1/.985)tD],\qquad
 r\le\frac{.12(1+tD)+.0144 tD\sqrt{2.578(2.5\cdot.889+2.578)}}{m^3}.
\]
Indeed \(rE s^3=E q\theta-E(q-m^2)w,\ Eq\theta\le b(1+T)\) and \(E(s+m)w^2/\epsilon\le 2.5(.889t)+h\). Thus \(m>.960,\ r<.37\). Repeating the last estimates gives \(j_*<1.948,\ t<1.016,\ m>.964,\ r<.33\) and the stated improvements at \(D\le.50\) (use the unrounded lower bound for m in testing r).

## 2. Pair opposite signs before Cauchy

Set \(z=s-m,\ l=s+m,\ H=m^2 r+l(\theta-a),\ \mu=1-1.70 b\ge.796,\ P=p-1\). We claim
\[
 b\{PzH+\mu(lz-2P)(z-mP)\}\ge-\eta P^2,\qquad
 \eta=.069\ \text{or}\ .040\ \text{if }D\le.50.                      \tag{250.2}
\]
Indeed \(H/a\ge (s^2+ms+m^2)/\sqrt{1+D}-(s+1)\), by \(r,x\ge1/\sqrt d\). Use \(.705s^2-.321s-.346\) or \(.816s^2-.202s-.220\) respectively as lower bounds. Thus \(H>-.046,-.029\) respectively, and H is positive above 1.

For \(Pz\le0\), if \(s\le m\), the cross coefficient \(H-\mu(2+ml)\le .33-2\mu+2(1-\mu)<0\). When \(s>m\), the G298 reduction using \(0\le-P\le1-as\) requires only
\[
 l\{as^2-(1-\mu+a^2+a\mu m)s+a\}+(1-as)(2\mu-.33)\ge0 .
\]
The braces are at least \(b(s^2/2-2.2s+1/2)\) since \(a^2+a\mu m\le a\). When the latter is negative, \(s<4.4\); it suffices that
\[
 .12(s+1)(s^2/2-2.2s+1/2)+1.262(1-.12s)>0 .
\]
At \(w_*=s-3\) this is \(.03968+.04056w_*+.336w_*^2+.06w_*^3\), at least the positive quadratic with .156 in place of .336 and the cubic dropped.

For \(Pz>0,\ ml\le2\) complete the square as in T252 §2: if \(H\ge-\xi\), the cost per \(P^2\) after multiplication by b is at most
\(.12[(2+\xi/.796-m^2)^2/(4m)+\xi]\), below .046, .040 respectively. For \(ml>2\), only \(0<z<mP\) needs attention. Use \(lz-2P\le(s-1)z\) and \((s-1)(mP-z)/P\le d_0s+B\) with \(d_0=.295,.184\), respectively (G298 §1). The cost is at most \(b\sup_{s\ge1}[\mu(d_0s+B)-H]_+\). Using \(a\ge b/2\) on the whole positive lower polynomial for H on \(s\ge1\), and \(\mu d_0+.321 b\le d_0\) on the first range (\(\mu d_0+.202 b\le d_0\) on the second), this is bounded by
\[
 \frac{.295^2}{1.410}+.346(.12)^2+.12^3<.069,\qquad
 \frac{.184^2}{1.632}+.220(.12)^2+.12^3<.040 .
\]
This proves (250.2).

Use the two braces exactly as in G298 §2, with \(v_0=EP^2/\epsilon\):
\[
 -\frac{EPq(\theta-a)}{bD}\le
 b\sqrt{1.233t\{\mu^2\lambda-(2\mu^2-.721)v_0\}}+\eta v_0
 \le C\sqrt{\lambda t}.
\]
In fact the tangent decrement is at least
\(b\sqrt{1.233/1.39}(2\mu^2-.721)v_0/(2\mu)>.322 b v_0\) for \(v_0>0\).
Using \(2v_0\le\lambda\) leaves
\(b(1-1.70b)\sqrt{1.233}+(\eta-.322 b)_+\sqrt{1.39}/2\),
increasing to below .125 or .107 respectively. T223.2 and the one-variable completion in T252 §3 give (250.1). This argument uses the same support and ordinary even-stability assumptions as T254, with the pressure bound changed, not its .10 exclusion.