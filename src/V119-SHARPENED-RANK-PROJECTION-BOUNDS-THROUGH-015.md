# V119. Closing the rank–projection loop at pressure through .15

Assume precisely V117 (T133 positive maximizing paired-hazard contact, \(.10\le b\le.15\)); write \(Q=Eq,\ m=Es,\ X=1-Q,\ B=ab,\ y=a/b\). Use V117–118. Then
\[
 \boxed{\ k\le T<.413,\qquad h<.600,\qquad \zeta<1.167 b,\qquad
   \mathcal Y<1.89,\qquad L\le1.091T.\ }
\]
In addition \(Q>.9708,\ m>.978\), and
\[
 Z\prec .159 I,\quad Z\prec .55 M,\qquad M\succ .4902 b I,\quad
 D=M-bZ\succ .460 b I .
\]
No profile sign is claimed. All endpoint arithmetic below is at rational arguments or expressible by squaring positive quantities.

### 1. Centering without loss

Put \(r=J(s,s)/b^2,\ v=\operatorname{Var}(s)/b^2\). By V117,
\[
 r=T-k+B(v-L),\qquad
 \sqrt v\le \sqrt{r/2}+m\sqrt{L/2}
\]
where the latter uses the positive form J on s and 1. Thus \(v\le r+m^2 L\), giving
\[
 0\le r\le (T-k)/(1-B),\quad k\le T,\quad v\le1.535(T-k)+.75L
\]
by also using \((u+w)^2\le3u^2+1.5w^2\). Now (117.4) with \(c=.735\) gives \(L\le1.125T\). From \(J(s,1)=m(1-B)-Es^3\) as in (117.5),
\[
 h\le L+y(1-m)+\sqrt{Lr}\le L+.033+\sqrt{L(T-k)/.9775}.
\]

### 2. Feedback from the rank cap

Take \(y\le Y\) with \(Y=1\) or .828 below. Use (117.3) retaining the exact squared norm \(V_A=d a^2-1+B-\Lambda<.38+b^2(y-L)\) by V118. Apply
\[
 \sqrt{.62V_A k}\le .40 V_A+.155 k/.40,\qquad
 b\sqrt{Lj}\le.15(.62L+j/2.48)
\]
and \(j\le1.29 k+.175 h+.13\) from V117. Set
\[
 C=.155/.40+.15\cdot1.29/2.48,\quad D_1=.15\cdot.175/2.48,\quad
 F=.15\cdot.62+.0225(Y-.40),\quad
 A_1=.40(.38+.0225Y)+.15\cdot.13/2.48+.033 D_1.
\]
Indeed \(Y>L\) by V117. For \(T>0\) let \(u=\sqrt{(T-k)/T},\ \rho=\sqrt{1.125/.9775},\ g=1-C-1.125(D_1+F)\). Thus
\[
 (g+Cu^2-D_1\rho u)T\le A_1.
\]
If \(T\ge.413\), V117 gives \(T+y<1.241\) so \(Y=.828\) is valid. But then \(A_1/(g-D_1^2\rho^2/(4C))<.41192\), a contradiction. For \(Y=1\) we have
\[
 .567g-1.125A_1-\rho^2(.567D_1+A_1)^2/(4\cdot.567C)>.00453,
\]
so \(h\le.033+(1.125+\rho u)T<.600\). The same conclusions are immediate at \(T=0\).

Now \(X/b^2=y+L<1.241+.125\cdot.413<1.293,\ Q>.9708,\ m\ge(1+Q-b^2 h)/2>.978\). Suppose \(\zeta\ge1.167 b\). Thus \(y\ge1.167-.413>.73\). Using \(\mu\ge a m^3\), (117.6) gives
\[
 R\le C_2k+F_2h+G_2 T^2,\quad (C_2,F_2,G_2)=(1.569,1.102,.961).
\]
Indeed the squared ratio there is at most \((1.15/(1+.15\cdot.978^3))^2\); use \(1+a\ge1.073\) in the last denominator. Replace .033 by .022 in §1 and complete the square:
\[
 R\le C_2 T+.022F_2+G_2 T^2+
 (F_2+F_2^2/(4\cdot.9775 C_2))L.
\]
The L coefficient is \(<1.300<1/.76\). Hence V116, as in V117 §3 with \(\omega\in[.679,.76]\), yields
\[
 \zeta/b < 1+\frac{b\omega}{b+\omega}
 (C_2\cdot.413+.022 F_2+G_2\cdot.413^2+.413/\omega)-.73^2 b^2 .
\]
This increases in b by differentiation and is linear-fractional in \(\omega\); at \(b=.15\) the two endpoints are below 1.1655 and 1.1609, impossible.

### 3. Improving the projected angular variance

Write \(N_x=Eq(x-\mu)^2/b^2,\ \mu=Eqx/Q\). Since \(s-s^2=1-s-(s-1)^2\), positivity of x gives
\[
 Q\mu-\zeta=E s x(s-s^2)
 \le\mu(m-Q)+E s(x-\mu)(1-ms/Q)
 \le \mu(m-Q)+b^2\sqrt{N_xv/Q}.
\]
In particular
\[
 \mathcal Y=N_x+Q(\mu/b)^2
 \le N_x+\left[\frac{1.167+.15\sqrt{N_xv/.9708}}{2\sqrt{.9708}-1}\right]^2.
\]
Initially \(N_x\le((4/3)k+.15 h)/1.8125<.354\) by V117, and \(v\le h<.600\), so \(\mathcal Y<1.979,\ Esx/m<.216\).

Use V107's angular preconditioning with \(g(x)=1+.91(.64-x)_+^2,\ Y(x)=(x-\beta)g(x)\), choosing \(E s Y=0\). Then \(0\le\beta\le Esx/m<.22\) by opposite monotonicity; \(|Y|\le1\) directly. We use
\[
 9(x^{4/3}-x^2)[g+(x-\beta)g']^2-(x-\beta)^2g^2\le1.12.
\]
Indeed above .64 the left side decreases and is maximal at \(\beta=.22\). Below .64 substitute \(x=z^3\); 1.12 minus the expression using polynomial g has tensor Bernstein coefficients \(>.0038\) at degree (18,2) on successive z cells cut by \(0,.50,.65,.70,.75,.80,.85,.862\), with \(\beta\in[0,.22]\) unsplit. This single polynomial check is reproducible by affine substitution onto the unit square and replacing each monomial \(z^i t^j\) in coefficient \((l,m)\) by \(\binom li\binom mj/[\binom{18}i\binom 2j]\), with out-of-range binomials zero.

Thus the ground identity (117.2) for \(sY\) gives
\[
 1.8125\,N_x\le1.8125 E qY^2/b^2\le1.12k+.15 h
\]
using \(J(sY,sY)\ge2E qY^2,\ s^3xY^2\le1.25qY^2+(s-1)^2(s+1)\). Consequently \(N_x<.305\), and
\[
 N_xv\le(.050+.618 k)(.75\cdot1.125\cdot.413+1.535(.413-k))<.355^2
\]
by maximizing the quadratic. Substitution above gives \(\mathcal Y<1.8877\).

### 4. Operators

Append to the table of V117 §4 the row
\[
 (k_+,h_+,Q_-,\overline{\mathcal Y},z,n,\mu_0,\epsilon,c)
 =(.413,.600,.9708,1.90,.159,.865,.4902,.14,.55).
\]
For clarity, \(.15(\sqrt{.62 k_+}+\sqrt{1.90 z})<.15835\); with \(c_{\rm old}=.735\), \((1-.0292z/(1-.15 c_{\rm old}))/(2+.0292)>.49023\). The n bound required is \(<.86404\); the endpoint projection RHS at \(0,z/c^2\) is below .6888 and .9982. Thus \(Z\prec.55 M\), yielding \(L\le1.091T\) by (117.4). In the last quadratic of V117 §4 replace the auxiliary Young parameter .5 by .28, so
\[
 Z\preceq\frac{n b^2 I+1.28 Q_- M^2/(Q_--z)}
 {1-(1+1/.28)H_0/(Q_--z)}.
\]
The comparison quadratic for \(D=M-bZ\) increases on \([\mu_0 b,\sqrt z]\), and the value at \(\mu_0 b\), divided by b, exceeds .46017 using \(b=.15,\ H_0=.0225\cdot.600\) in the subtracted term. This proves all the bounds.