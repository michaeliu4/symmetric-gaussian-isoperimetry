# S-OPTION-09. Exact cancellation of the third moment in the tangent-row shell

This is a supplementary identity in V256 §2, **not** a sign or exclusion. Use T221 and V231 notation, and write \(X=\Pi Y,\ P=p-1,\ p=au\ge0,\ B=ab,\ D=da^2-1+B,\ H=a^2(|Y|^2-E|Y|^2),\ v=EP^2,\ h=EHP,\ t=EH^2\).
Write \(T=H-BP/2\) here for the mixed shell (not the global angular cost), \(c=4a^2-B^2/4\). Assume \(0<b<4\), so \(c>0\). Put \(m=h-Bv/2=EPT,\ V=t-Bh+B^2v/4=ET^2\).
Then
\[
\boxed{\quad
 E(p-B)T^2 \ \le\
 (1-B+D/2)V+2a^2(t-2h)-\tfrac12m^2+
 c^2v/8+cB(v-v^2)/4.
 \quad}                                                         \tag{1}
\]
The difference of right and left sides in (1) is exactly
\[
 \frac12 E(PT-m+cP/2)^2+\frac{a^2}2 E|X|^2 T^2
 +\frac{cB}4 E p(P-v)^2 .                                      \tag{2}
\]
In particular no fourth moment, support maximum, or independent odd-gap claim is needed to upper-bound the cost of testing the tangential residual against \(r_0T\Pi A^{1/2}\). In (1), if one wants a cap affine in the second moments, the two negative quadratic terms in \(m,v\) can be bounded by their tangent affine functions.

Indeed the radius identity is \(2P=D+H-P^2-a^2|X|^2\). The equation \(\mathscr L H=2(H-BP)\), paired against \(H^2\), gives
\[
 E H^3-B E P H^2
 =E H|\nabla H|^2=4a^2(t-2h-EHP^2).
\]
Consequently \(E H T^2=4a^2(t-2h)-cE H P^2\); the troublesome mixed term \(E P H^2\) has canceled because the half-shift in V256 has exactly the same coefficient. Multiply the radius identity by \(T^2\), take expectations, and use
\(E H P^2=E P(PT-m)+(B/2)E P^3\),
\(E P^3=E p(P-v)^2-v+v^2\).
Completion of the remaining square gives (1)–(2).

In the terminology of V256, \(J=NF^{-1}\) and \(Z_*=q-J:A\), whence
\[
 E|\Pi(A-J)A^{1/2}|^2\ge 2r_0 E T Z_*-
 (r_0^2/a)\,\mathrm{RHS}(1)
\]
for any real \(r_0\), by projection against the tangent test column since \(\operatorname{tr}A=(p-B)/a\). This uses none of the left normal-column energy from T231. It still requires a separate lower price on the mixed linear term with the signed choice of \(r_0\).