# B124. A directional price in the small Jacobi-defect aperture

Let .15≤b≤.20 and retain the T133/V130/G171/G174 contact setting and the angular weights W of amended B122 (in particular .30 times the .70 radial weight on .35<x≤.38). Define the reference interval \(I_*=[1/\sqrt{k},1/\sqrt{k-1}]\) using the knot index k, \(\chi=\operatorname{clip}(x,I_*)\), \(d=x-\chi\), \(S^2+bxS=1\), and use \(\mathscr P_0,\mathcal D\) as in B122. For \(T\le.008\),
\[
                  .49^2\Lambda\le E[\mathscr P_0+.006 K+.003\mathcal D].
\]
Here T is the integrated V130 third-moment defect and not the radial tail price. This gives one conditional integrated price beyond G175; it does not supply the remaining spatial, derivative, or profile signs.

## 1. Pointwise price with a lower base near the radius

Use \(J=(\arcsin(\min(x,.71)^{1/3})-.635)_+\), \(q=s^2,\ H(s)=(s-1)^2(s+1)\), and
\[
 D_0=100qJ^2+
 \begin{cases}\frac5{48}(1+q)^2(3+q)+.20H(s),&s\le1,\\
 5/3+3.05(q-1)+8H(s),&s\ge1.
 \end{cases}
\]
Set \(w_0=D_0+22G\), \(D_1=(1+s)(D_0+22q)-(.205^2/.00288)q>0\). For \(y=L:\alpha,\ |L|=1\), the T146 orthogonal price holds:
\[
 |\Gamma:L+(qd+s\chi(s-S))y|^2
 \le (w_0+22q y^2)(\mathscr P_0+.00288\mathcal D).
\]
Indeed it is sufficient to have
\(G/(D_0+22G)+q^2(1+s)d^2/D_1\le\mathscr P_0\) by orthogonality of \(\Gamma\) to \(\alpha\) and Cauchy splitting the radial term. To test it, as in B122 put \(A=(W+.012)D_0\), \(B'=22[C_xd^2+\mathcal T-q^2(1+s)d^2/D_1]\); check \(B'\ge0\) and either \(A+B'-1\ge0\) or \(4AB'-(A+B'-1)^2\ge0\). Use the two endpoints of \(d^2\) in each angular band, the B122 rational lower weights and both tail alternatives. Lower bounds for J in the successive rows are
\[
 0,\ .03558,\ .09844,\ .14704,\ .17504,\ .19333,\ .23807,\ .28186,\ .46422 .
\]
All are exact from sine comparisons at the lower angular endpoints. The first band has zero lower endpoint for \(d^2\), making \(B'\ge0\) immediate in that case. The attached directed replay certifies the polynomial signs on \([0,1],[1,2],[2,4],[4,6]\) (one dyadic subdivision at most) and the positive powers beyond 6. Increasing J only helps both prices.

## 2. Global angular, reset and directional moments

Use G174 to take \(d_*=.473\), \(t=\operatorname{tr}(LDL^\top)/(.473b)\ge1\) in T149's maximizing direction. From V130 with \(T\le.008,\ L_0\le1.174T\),
\[
 H_*<.01824,\quad v<.01772,\quad h<.039,\quad Q>.95962,\quad m>.9792,
 \quad N_\chi<.00818,\quad \mathcal Y<1.071,\quad \mu=Eqx/Q<.21030 .
\]
The non-strict bounds on \(H_*,v\) first follow by enlarging \(R\) to T in the joint inequalities, then \(h\le H_*+y_0(1-m)+y_0\Lambda/(1+\sqrt{1-B})\) is **not** used: use instead the exact cubic \(h=-J_{\rm Jac}(s,1)/b^2+L_0+y_0(1-m)\le 2.28 T+y_0(1-m)\) as in G175. For \(\mathcal Y,\mu\) use \(\zeta/b\le 1+T-.0225\) and the two V119 mean bounds as in V130. The raw directional bound for Z in V130 now gives \(\|Z\|<.069\). With \(W_0,C_0,N\) as in G171 the G172 variance bound before maximizing over R gives \(N\le .04(2.611+.627\cdot2.28)T/1.75\).

The unshifted truncated angular function \(J_{\rm raw}\) has \(q|\nabla J_{\rm raw}|^2\le K\), and oscillation \(<.668\). Its tangent at .21030 as a function of x is an upper bound up to .71: it is concave through \((2/3)^{3/2}\), then convex, with the value at .71 below that tangent. The two endpoint bounds \(J_{\rm raw}(.21030)<.637\), \(J_{\rm raw}(.71)<1.102\) follow by sine tests; the tangent at .71 exceeds 1.22 directly. The bound extends after truncation. Therefore \(EqJ_{\rm raw}/Q<.637\). The V95 ground test centered by the s-weighted mean, followed by the best q-center, yields
\[
 EqJ^2\le [\,b^2 T+.20(.668)^2 b^2 H_*\,]/1.75+(.002)^2 .
\]
The positive-part square is bounded by the full centered square and the square of the positive part of the q-mean difference, including when that difference is negative. For the radial base of \(D_0\), its left branch is bounded by \(5/3+(25/12)(q-1)+8H(s)\) by expansion at q=1. Its right branch only adds \((3.05-25/12)(q-1)_+\). Since \(E(q-1)_+\le b\sqrt{2H_*}\) by exact sphere-centering, and \(B\ge.01125\),
\[
 E w_0<1.720.
\]

For the reset put \(g=\chi S,\ \tau=Esg/m\) as in T146. We have \(u_*-l_*<.003884,\ S\ge.90,\ \operatorname{osc}g<.024\). In T146 §2 use \(Es^3V\le2EG+.12E\mathcal D\) (for \(s<.5\), \(s^3V\le.125(4/27)\) and \(\mathcal D\ge.16\)). Also \(|g'|\le1\) on the active interval, and \(\le .020\) outside. The same normalized Simons identity then bounds its angular Dirichlet cost by
\[
 E q|\nabla g|^2\le [3(.003884)(1+.20\cdot1.24)+.020^2(4/3)]EK
                     +3(.003884)(.20)(.12)E\mathcal D .
\]
The ground test, using \(s^3\le1.25q+\mathcal D\), adds at most \(.20(.024)^2E\mathcal D\) to the numerator and divides by 1.75. Applying Cauchy to the reset remainder gives
\[
 |E s(g-\tau)y|^2\le1.89 E y^2\,E[.006K+.00012\mathcal D].
\]
Here take the larger of the two coefficient ratios, not their sum.

Finally apply G171(171.2), second alternative in (171.4), and the exact q-mean correction preceding (171.3). With \(t\ge1\), put \(G_t=.0273+.0287\sqrt{1+4.57(t-1)}+.00938\sqrt t\). Then
\[
 \sqrt{{\rm Var}_q(y)}\le G_t,\qquad
 Eq y^2\le G_t^2+(\,.03226\sqrt t+.02663 G_t\,)^2/.9792^2 .
\]
Here \({\rm Var}_q\) is unnormalized, as in G171. To verify the constants, use \(Z\preceq.73M,\ D\succeq .854M,\ b c\le .03226\sqrt t,\ d_+\le.253,\ r_*<.075,\ b\sigma\le.04/.92\), and \(\sqrt{\operatorname{Var}s}<.02663\). The squared expression is concave in t, by the geometric-mean concavity of the products of square roots of affine positive functions. Its tangent at 1 gives \(Eqy^2\le.00549+.01055(t-1)\).

## 3. Conclusion

Take T149 with \(\eta=0\), the pointwise price and separate reset bound just proved. Since \(E y^2\le1.6Eqy^2+(8/3)b^2h\) from T150, its denominator is at most
\[
 1.720+(1.89)(8/3)(.04)(.039)+(22+1.89\cdot1.6)(.00549+.01055(t-1))
 <1.866+.265(t-1)\le1.866 t .
\]
The numerator coefficient satisfies
\((1-b\tau)^2(.473)/\Delta\ge .473(.96)^2/(1-.9745\cdot.04) >1.889(.49)^2\). Use \(\tau\le.20\), \(Q>.949\), \(y_0\ge.5\), and monotonicity of \((1-.20b)^2/(1-.9745b^2)\) on [.15,.20]. The T149 inequality proves the claim. The pointwise and endpoint scripts are independent fixed-rational replays. No proof of the mixed-field scalar price for all geometry is claimed here.