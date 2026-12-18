# B088. Wider small-pressure support and geometric pricing, b <= .00270

**Partial.** This extends the G146 and G147 geometric accounts; it does **not** verify the new scalar sign or prove a larger actual profile window than G152. Use G145 for an actual compact convex minimizing core at arbitrary pressure \(0<b\le .00270\), with V88, V94 (including V105's exact clipping correction) and V95. Write \(s,q,x,\Lambda,\mathcal D,H_0,M,Z\) as there. Put
\[
 w=.006+.066\min(q,1),\qquad
 W=.72\,\mathcal B_*(s)\mathbf 1_{x\le.1},
\]
where \(\mathcal B_*(s)=[2/(1+s^2)]^{5/2}\) up to 1, \(s^{-5}e^{1.14(1-s^{-2})}\) on \(1<s\le2\), and zero thereafter. Keep the exponential on the right. Then
\[
 .607^2 \Lambda \ \le\ .997\,E[(w+W)G+.008K+.0001\mathcal D].             \tag{88.1}
\]

## Centered support price

Use \(D=M-bZ,\ |L|_F=1,\ L:D=0,\ y=L:(A/s)\), as in G146. The q-weighted variance is \(<36b^2\) by G145's \(Eq\|W_0-C_0\|^2\le5.1b^2\) and \(Eqx^2<14b^2\). The mean satisfies \(|Eqy|\le b\sqrt{.009}+\sqrt{H_0 E qy^2}\). Since \(Q\ge1-3.47b^2\), evaluating at \(Eqy^2=37b^2\) and using decreasing ratios proves \(Eqy^2\le37b^2\) as in G146. Write \(m=Esx/Es\le3.75b,\ \tau=mS(m)\), \(S=S(x)>0,\ S^2+bxS=1\). The same estimate as in G146 now gives
\[
 \|sx-\tau\|_2\le .82\sqrt{EK}+.048\sqrt{E\mathcal D}.
\]
Indeed \(Eq(x-m)^2\le[(4/3)EK+bE\mathcal D]/(2-1.25b)\); \(|S'|\le .00135,\ S>.99865\); and
\(\|x-m\|_2\le2\sqrt{Eq(x-m)^2}+2.01\sqrt{E\mathcal D}\) by splitting at \(s=.5\).
Apply these to \(sx-\tau=s(x-m)+m(s-S(m))\).

For the high-angle probability, use the *q-centered* variance with \(H_0\) in place of \(\mathcal D\) from V95/V96: \(\mu=Eqx/Q\le.010103\) and \(Eq(x-\mu)^2/b^2\le [(4/3)2.78+.0027\cdot5.9]/(2-1.25\cdot.0027)<1.86445\). Since \(H_0\le5.9b^2\),
\[
 \sqrt{\Pr(x>.1)} \le \frac{\sqrt{Eq(x-\mu)^2}}{.1-\mu}+\sqrt{H_0}<.047571 .
\]
Pointwise on this high-angle event, with \(y_0=(1-s)_+\),
\[
 w^{-1}\le (1+2y_0+12y_0^2)/.072.
\]
Multiplication by \(w/.072=1-(11/12)(2y_0-y_0^2)\) shows this because the resulting excess is \(y_0[1/6+y_0(37/4-121y_0/6+11y_0^2)]\), and the quadratic has negative discriminant.

On the low-angle event use the nonnegative upper reciprocal polynomial
\[
 (w+W)^{-1}\le
 \big[1+\alpha(s-1)+(2.72-\alpha)(s-1)_++83(s-1)^2\big]/.792,\qquad
 \alpha=2\cdot .834/.792 .
\]
Below 1 the denominator is at least \(.792+.834(1-s^2)\); use \(1/(1+t)\le1-t+t^2\), \(t\ge0\). Above 1 through 2, the denominator is at least \(.792\,\mathcal B_*(s)\) and the function \(f=s^5 e^{-1.14(1-s^{-2})}\) has \(f'(1)=2.72\), \(f''\le165.2\) on this interval, by \(f\le s^5\) and \(f''/f=20/s^2-15.96/s^4+5.1984/s^6\). Beyond 2 the polynomial already dominates \(1/.072\). Integrate the *full* low-angle bound using \(E(s-1)\le0\), then add the high-angle bound only on its event. With \(p=.047571,\ H=5.9(.0027)^2\) this gives
\[
 R=E[(w+W)^{-1}]
 \le[1+(2.72-\alpha)\sqrt{H/2}+83H]/.792
       +(p^2+2p\sqrt H+12H)/.072 <1.3181.
\]
Finally V88 gives \(\Lambda\le\sup_L (L:Z)^2/.498\), with the same centered matrices. Apply weighted Cauchy to the exact G146 identity \((1-b\tau)L:Z=E[(A^2-sxA):L+s(sx-\tau)y]\). Its price is at most
\[
 \frac{.607^2}{.498[1-3.75(.0027)^2]^2}
 [1.3181+37(.0027)^2(.82^2/.008+.048^2/.0001)] < .997.
\]
All constants can be checked by squaring the indicated positive square-root bounds; no profile assertion was used.

## Preserve the Kato budget with a radial ramp

Allow G147's delay \(\lambda\) through .002. Use
\[
 P=P_1-.0004+(\pi(x)+.0004)\xi(s), \qquad
 \xi=\operatorname{clip}((s-.28)/.25,[0,1]),
\]
and suppose \(|\pi|\le.0004,\ |\pi'|\le .013\), with \(\pi\) constant above some \(x_0\le.03\). Then \(P_s\ge P_1'\) and \(P=P_1+\pi\) near the pressure node \(S\). G147's left primitive loses at most .000216 in \(P_1-P_0\), and the angular gradient cost is at most \(.003\xi(s)K/s\), by \(3\sqrt{(x^{4/3}-x^2)/k_x}\le .224\) through .03. The exact polynomial replay verifies on \([0,1]\)
\[
 \bar P-.000616-.003\xi-s(.008+.62\cdot.00602+1.781\cdot.066s^2)>0 .
\]
The minimum coefficient across the seven rows is .0000895911. For \(s\ge1\), \(P(1)-.003\ge.1317\) and after \(\lambda\) the derivative \(P_1'\) is at least .368449, so the corresponding bound with \(1.781\cdot.066s^2\) replaced by \(.62\cdot.066\) is immediate. Use V93 on the constant and \(\min(q,1)\) weights as in G147 to earn \(E[(w+.00002)G+.008K]\).

With \(d_4=1-b\min(\,\cdot\,,4)\), the three clipping terms of V94 satisfy \(D_L\le .00002G+.00078\mathcal D\). For the first, \(b^2 h^2/d_4(4)^3\le .0027^2\cdot1.235^2/.9892^3<.00002\). For the other two, use \(s>4,\ h\le.498,\ (q-1)(sx-4)_+\le\mathcal D,\ s(s-4)_+\le .1\mathcal D\) and \(b^2|R_h|_F^2\le .32b\) as in G147, using \(Z_h\preceq1.235Z\preceq .129D\). Then \(b h^2/d_4(4)+.032b<.00078\). The corrected differentiated term is paid by \(P_1'\) since \(h'=0\) for \(s\ge3.4\).

What remains for this pressure extension is the **pointwise scalar margin** in G147 (with the new P and full W), at least \(WG+.00088\mathcal D\) on every angle and radius, including the diffuse slope-match. If supplied, the center and clipping arguments above would leave a strict integrated reserve. This note does not assert that margin.
