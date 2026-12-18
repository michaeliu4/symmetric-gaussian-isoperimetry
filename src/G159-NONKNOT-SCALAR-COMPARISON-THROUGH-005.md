# G159. Absolute real-angle to nodal comparison through pressure .005

Use G158, G149's nodal condition and \(0<b\le.005,\ c=1/\sqrt\pi\le C\le c+.3b^2,\ \gamma=b,\ 0<B\le3.04b^2\). There is **no equal-height or paired contact hypothesis**. In the notation of G147–149 the test of G158 satisfies
\[
 4(1-Y)-\delta[h^2/d_4(sx)+sP]+F_B
                 \ge WG+.00095\,\mathcal D.                        \tag{159.1}
\]
Here \(d_4(v)=1-b\min(v,4)\). We specify the shift below. The G158 interpolation uses that same shift on the whole surface.

## 1. Broad chambers

Write \(q=s^2,\ A=4/[\sqrt{1+q}(\sqrt{1+q}+\sqrt2)],\ F=\sqrt{2/(1+q)},\ e=.615\). Use the G158 trial, i.e. \(h(1)=.93,\ f(1)=e,\ Q(1)=.1351,\ Q'=(1+.00511s)h'^2+f'^2\). On the left keep G147's \(h'=-g,\ f'=.43g\), and on \(1<s<1.005\) take \(h'=-.61,\ f'=.215\); beyond that \(f'=e\), with h slopes in the table below. Define
\[
 T=A+f^2-e^2-h^2-sQ,\qquad
 m=.01115\ (s\le1),\quad .012\ (1<s<2.20),\quad .0139\ (s\ge2.20).
\]
On \(x\ge x_0=.060\) use G148 §1 with \(Y^*\) the single real power **through x=.30**; use the true product above. Thus \(4(Y^*-Y)\ge WG\) by V97, T140 and T145. As in G148 the same real-angle angular polynomial works since \(.30^2\le1/2\), while V91 handles the true product. Take \(\eta=0\) up to 2.29, .00285 thereafter. The odd pressure cancellation now costs
\(6.1b_0^2+.046 b_0 x s^3\) for \(b_0=.005\), by \(\exp(b_0|t|)\le\exp(b_0(1+t^2)/2)\) in the even remainder.

On the following intervals \(T/(s-1)\ge m\), with the interpretation by one-sided slopes; the column a gives a valid lower coefficient of \(x^2\) in G148's angular bound.
\[
\begin{array}{c|rr}
 s&-h'&a\\\hline
 0-.375&g&0\\
 .375-.5&g&.028\\
 .5-.8&g&.060\\
 .8-.9&g&.155\\
 .9-1&g&.174\\
 1-1.005&.61&.178\\
 1.005-1.11&.3473&.173\\
 1.11-1.16&.3473&.170\\
 1.16-1.4&.3288&.127\\
 1.4-1.7&.2927&.078\\
 1.7-1.95&.2445&.040\\
 1.95-2.2&.2445&.0095\\
 2.2-2.29&.2445&0\\
 2.29-2.35&.2445&0\\
 2.35-2.8&.18&0\\
 2.8-3.35&.15&0\\
 3.35-4&.10&0\\
 4-\infty&0&0
\end{array}
\]
For any shift with \(|\pi|\le .00042\), put \(\epsilon=.00095\) and define
\[
\begin{aligned}
 N&=(m-\eta-\epsilon)(1+s)(s-1)^2-6.1b_0^2
 -\epsilon(1+s)[b_0^2/4+b_0(s-1)_+]-|q-1|(.00042s+.00006),\\
 J&=.046 b_0s^3+.00511|q-1|s h^2+b_0 s[1.021 h^2+s(Q+.00042)] .
\end{aligned}
\]
As in G153, (159.1) has excess at least \(N-Jx+a x^2\): \(|P-Q|\le .00042,\ 1/d_4(sx)\le\min(1.021,1+.00511sx)\), and \(|e^2-f_*^2|\le.000011,\ 2Bf_*(f-f_*)\ge-.000021|q-1|\) using the left slope bound .215. For the stated T sign clear
\[
 (1+q)U^2-32,\qquad U=(1-q)(h^2-f^2+e^2+sQ)+4-m(1+s)(s-1)^2,
\]
dividing by \((s-1)^2\) exactly on rows touching 1. The other signs are \(N-J\) when \(a=0\); \(N-Jx_0+a x_0^2,\ 2a x_0-J\) on the rows from .8 through 1.4; \(4Na-J^2\) elsewhere. At the collected degrees, ordinary Bernstein coefficients (powers of \(s-4\) on the final ray) are all \(>.000063\), see G159-replay and G159-output. Continuity gives \(U>0\) on each interval (check at 1 or by the sign on the adjoining side when m is increased).

## 2. Small-angle operator

For \(0<x\le x_0\) take R182's \(\widetilde H=\overline{d_zG_z}+.001b^2s\theta(s)\) with the two adjacent angles \(z\le .0601\). We record the estimates needed at this scale:
\[
\begin{split}
 4(1-Y)&\ge \delta\widetilde H+WG,\\
 -.000009+.033x^2&\le\widetilde H(S,x)-1\le.000282,\qquad
 -.00165\le\partial_x\widetilde H(S,x)\le.00902,\\
 \left|\frac{(\widetilde H-A)(s)-(\widetilde H-A)(S)}{s-S}\right|
       &\le.0039 .                                                   \tag{159.2}
\end{split}
\]
The partial holds s fixed. For clarity, R182's proof scales as follows. Integrate (180.3) from \(Z_0\in1+[-.251,.784]b^2\), retaining its quadratic coefficient, giving \(|Z_z-1|\le.000317\). The R161 expansion used in R182 reads
\[
 d_z=Z_z(1+[.120,.130]z^2)\pm .000317 b\cdot.52(z+b).
\]
Thus
\(1-.0000065+.0338 z^2\le d_z\le1+.000277\).
For the upper bound the terms beyond 1 can be bounded by
\(.784 b^2+.17 b z+.0565z^2+.0000003\).
The node heights are \(\le1\) by hypothesis, and the divided differences and angular price of R166 apply verbatim as in G149: \(Z'_z\ge-.172z,\ Z_z\in[.99,1.02]\), with R160's double contact (\(|4(bZ_z-\gamma)/(bd_z)|<.0013\)). In particular the slope estimate (180.5) applies since (180.4) uses only these height/derivative estimates, \(\gamma=b\), and the endpoint upper bounds. With \(|z-x|\le.00011,\ |S-S(z)|\le.00000028,\ G_z(S(z))=1\) this gives the first two lines using \(|G'_z|\le 2\) and \(\overline{z^2}\ge x^2\).

For the secant keep the ratio at the base point **separate** from its derivative. With \(h_0=\sqrt{1+s^2},\ B_z=\sqrt{1+S(z)^2},\ w_0=1-B_z/h_0\), R182 gives
\[
 G_z/A=(1+[(zb)^2-k_z w_0]/4)
 \frac{h_0+\sqrt2}{h_0+B_z}\,(1+bz/(s+S(z)))^{-1}.
\]
Here \(k_z=3.15z^2+2.6zb+2.55b^2<.01223,\ \sqrt2-B_z<.000107,\ |w_0'|\le .545\).
The three derivative terms have absolute values below \(.001670,.000019,.000303\) respectively; the whole ratio differs from 1 by less than .0035. Thus \(|G_z'|<2\) by \(A\le1.658,\ |A'|\le1.244\). For the interpolated ratio \(D=\overline{d_zG_z}/A\) we have \(|D'|\le.002,\ |D(S)-1|\le.000401\) by the second line of (159.2) and \(1\le A(S)\le1.000114\), since \(S\ge.99985\). Bound the secant of \(A(D-1)\) by \(1.658\cdot.002+1.244\cdot.000401\); the adjustment derivative adds less than \(10^{-7}\). This gives (159.2).

## 3. Shift and matching

Use G149's notation \(f_c,L_c,\epsilon_F\) with \(e=.615\), delay \(\lambda=.005\), and set
\[
 J_0=\widetilde H-h^2/d_4(sx)-sQ+f^2-e^2+\epsilon_F,\qquad
 \pi=J_0(S,x)/S ,
\]
freezing \(\pi\) above .060. We verify \(|\pi|\le .00042,\ |\pi'|\le.012\) as required by G158. Write \(v=bx\). At S, the last three terms of \(J_0\) sum to \(F'_B(S)/(2S+v)\) as in G149. On \(.99985\le S\le1\) direct bounds are
\[
 \begin{array}{rcl}
 .8649\le h(S)^2/(1-vS)&\le& .8649+1.334v,\\
 .1351-.220 v\le SQ(S)&\le&.1351-.210 v,\\
 -.267v\le F'_B(S)/(2S+v)&\le&.267 B .
 \end{array}
\]
Use \(1-S=v S/(1+S)\), \(.499\le g(S)\le.5,\ Q'(S)\in[.296,.299]\), and
\(F'_B=2S(f^2-f_*^2)+2f'[(S^2-1)f+B f_*]\), with \(f_*=f(\sqrt{1-B})\), \(B\le.000076\). For the upper shift one can use the sharper first lower bound \(.8649+.864v\) from the denominator alone. These with (159.2) imply the claimed shift bounds for values; on the lower side \(\pi S\ge-.000009+.033x^2-1.391 b x\).

Use
\(J_0=T+(\widetilde H-A)-h^2(1/d_4(sx)-1)+\epsilon_F\).
Near the node, \(|T'(S)|\le.013,\ |(\widetilde H-A)'(S)|\le.0039\). The prime here is radial. The angular total derivative of \(h(S)^2[(1-vS)^{-1}-1]\) lies in \([0,.0044]\). The total derivative of \(\epsilon_F(S,x)\) has magnitude at most .0021 by its representation \(F'_B(S)/(2S+v)-(f(S)^2-e^2)\), using \(|F''_B(S)|\le1.08\) by the previous display. These and \(|S'|\le.0025\), (159.2) give \(|\pi'|\le.012\). The shift is Lipschitz as in G149.

Finally, the reference T has left derivative .0118475 at 1 by direct substitution, and \(|T''|<1\) on \([.9994,1]\) on this side by differentiating the polynomial formulas (\(.49<A''<.51, .339<g'<.341, .296<Q'<.299, .402<Q''<.409\) there). Hence \(T'\ge.0106\) there, and \(|T(S)|\le.013(1-S)\). On \(s\le.9994\) combine the latter estimate with \(T(s)\le-.01115(1-s)\): since
\(.00065\cdot.0006>.0025\cdot .00015\), the secant at S is at least .0105. The remaining radii have the same secant bound by §1 and gluing at 1.

The secant of \(J_0-s\pi-T\) at S is at least
\[
 -.0039-.00048-.00052-.00042=-.00532.
\]
Indeed the first term uses (159.2). The second bounds the upper radial derivative of \(h^2(1/d_4-1)\) by \(v h^2/.98^2\) since h is decreasing; the derivative of the clipped denominator vanishes above its cut. The third term is the G149 calculation with \(.0003,\ .000152,\ .615\) in place of \(.000012,\ .00000608,\ .607\). The last term is the verified magnitude of the shift. Replacing \(\pi\) by the ramp in G158 costs at most \(.00084s/(S-s)<.00127\) on \(s\le.60\), nothing elsewhere. On the disjoint region \(y=s-1>\lambda\) the delay costs after division by \(\mathcal D\) at most
\[
             .492\cdot .00030(\tfrac12+y)(y-\lambda)/y^2
                    \le .492\cdot .00030(1+1/(8\lambda))<.00384
\]
as in G149. Thus \(.0105-.00532-.00384>.00095\), proving (159.1) for all radii; at the node use continuity.

## 4. Consequence

Combining (159.1) with G158 and the V94 identity (as in G154), the coefficient on the centered defect is \(f_*^2\le.615^2\), so \(4(1-EY)\ge0\) with strictness unless \(G=K=\mathcal D=0\) a.e. This forces the round core by G150. Thus the absolute non-knot result of G154 holds to **\(b=.005\)** under the stated realized compact convex minimizing hypotheses. Any conversion to an actual enlarged mass interval still needs an independent pressure bound throughout that interval; the present argument does not cross an unclassified jump.