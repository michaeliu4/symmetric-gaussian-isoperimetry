# G164. Arbitrary pressure .010: Jacobi fields, matched intercept and broad sign

Use G163 and G147–149 notation and assumptions, \(0<b\le b_0=.010\), \(c=\pi^{-1/2},\ c\le C\le c+.3b^2,\ \gamma=b\). Use G149's nodal condition \(Z_z=Y_z(S(z))\le1\) at integer angles \(z=j^{-1/2}\) only, **not** a selected knot. The geometry and all scalar signs for \(x\ge.040\) below use the exact rational tests in geometry-G164-replay and geometry-G164-output. The junction itself is G165.

### 1. Trial fields

Write \(q=s^2,\ p=1+q,\ F=\sqrt{2/p},\ A_0=4/[\sqrt p(\sqrt p+\sqrt2)],\ e=.628\). Set
\[
 h(1)=.9272,\quad f(1)=e,\quad Q(1)=1-h(1)^2,\quad Q'=f'^2+(1+.01042s)h'^2.
\]
For continuous piecewise affine h and f take
\[
\begin{array}{c|rrrrrrrrrr}
\text{left endpoint}&0&.2&.35&.5&.65&.8&.9&.95&1&1.0055\\
-1000h'&119&210&318&367&423&440&454&474&480&339\\
1000f'&47&87&133&158&198&224&250&250&250&628\\
\hline
\text{left endpoint}&1.08&1.16&1.3&1.65&1.95&2.3&2.6&3&3.5&4\\
-1000h'&333&320&305&296&234&209&151&100&80&0\\
1000f'&628&628&628&628&628&628&628&628&628&628
\end{array}
\]
Let \(\xi=\operatorname{clip}((s-.43)/.30,[0,1])\),
\[
       P=Q-.0005+(\pi(x)+.0005)\xi,\qquad
      |\pi|\le.0005,\quad |\pi'|\le.018,\quad\pi\text{ constant for }x\ge.040 .
\]
The slight loss near zero support is harmless. In fact \(P_s\ge Q'\) pays V94's full gradient cost since \(h'=0\) above 4, and \(3\sqrt{V/k_x}<.276\) through \(x=.040\) using \(V\le x^{4/3}-x^2\). Thus the mixed derivative costs at most \(.005\xi K/s\). On the left the polynomial
\[
 Q-.0005-.005\xi-s\big[.007+.62\tilde w+.581s\tilde w'\big],
 \qquad \tilde w=w+.0002
\]
is positive: its collected-degree Bernstein coefficients on the indicated intervals, split additionally at .43,.73, are \(>.00132\). On the right this is immediate by \(Q(1)=.14030016,\ Q'\ge.25^2,\ \tilde w=.0852\). Since \(0\le s\tilde w'/\tilde w\le2\), V93 yields the credit \(E[\tilde wG+.007K]\).

The clipping price is at most \(.0002G+.0013\mathcal D\). Indeed \(b^2h^2/.96^3<.0002\) by \(h\le1.24\). Use (94.3) with \(h_*=h(1),\ c_*=.14\): \(Eq(h-h_*)^2\le.9^2 H_0\) by the derivative bound .48 through 4 and constancy above. Thus
\[
 b^2|R_h|_F^2\le.01\frac{(.9272\sqrt{.0321}+.9\sqrt{.14\cdot.000315})^2}
                          {.499\cdot.9986^2}<.00061.
\]
On \(s>4,\ h<.338\), giving \(.01(.338)^2/.96+.1\cdot.00061<.0013\) by G147. Hence by G163 as in G147 it suffices to prove
\[
 4(1-Y)-\delta[h^2/d_4(sx)+sP]+F_B
       \ge W G+\epsilon\mathcal D,\qquad \epsilon=.0021 .             \tag{164.1}
\]
The coefficient on the sole unpaid \(\Lambda\) term is \(f_*^2=f(\sqrt{1-B})^2\le e^2\); no differentiability of the optimizer as a function of pressure is needed.

### 2. Real-angle height at arbitrary pressure

Let \(Y^0_x\) denote the real-power kernel with \(C=c,\ \gamma=b\) (not zero pressure), and \(Y_x\) that with the actual C. By V87 §1, taking the sign jump coefficient **one**,
\[
 |Y^0_x-F-x^2g_0-bxg_1-b^2g_2|
 \le E_4=.4 x^4+.8x^3 b+1.2x^2b^2+.8xb^3+.4b^4
 \quad (0\le x\le.15),
\]
where
\[
 g_0=F(-3s^4/(4p^2)+5s^6/(6p^3)),\quad
 g_1=s^3(2/3-F)/p^2,\quad g_2=(F/2-1)/p .
\]
For details, \(L_0g_i+L_{i+1}(F-1)=0\), using V87's operators. Bound the three-term residual at \(x^{4-i}b^i\) on each side by the respective coefficient in \(E_4\). Substitute \(s=2z/(1-z^2)\), \(\partial_s=(1-z^2)^2\partial_z/(2+2z^2)\), multiply the differences by \((1+z^2)^{14}\); on quarters of \([0,1]\), at both \(1.4142,1.4143\) substituted for \(\sqrt2\), the collected-degree Bernstein coefficients exceed .107. At zero radius the expansion error is within \(.4b^4\), directly by the V87 formula at zero: the positive exponential remainder is at most \(.178b^4\), the negative one at most \(.334b^4\). At infinity the true kernel and all terms except the added constants vanish. Thus the minimum principle in both directions gives the claim.

This implies the stronger **unselected** bound \(C\le c+.10 b^2\). Use \(z=1/\sqrt{\lceil b^{-2}\rceil}\in[.999b,b]\), \(s=S(z)\in[.99994,1]\). Then \(F\ge1+bzs/4,\ g_0,g_1\ge-.084,\ g_2\ge-.251\), and \(Y^0_z\ge1-.171b^2\). The coefficient of \(C-c\) in the true node height is at least \(Y^0_z/(c+b/2)\); since the height there is at most one, the bound follows. Consequently
\[
         4(Y_x-Y_x^0)\le .4\sqrt{2\pi}e^{.00005}b^2<1.004b^2 .
\]
These are pressure comparisons, without imposing any dimension-dependent weight.

### 3. Broad sign

First consider \(x\ge.04\). Through \(x=.50\) replace Y by the real power \(Y_x\), paying \(WG\) by T145 and V97. Specifically V97's frozen m for \(x\le .10,\ b\le.010\) is at least
\(.99988-.46\cdot.01^2-.27\cdot.001-.435\cdot.01-18.2\cdot.0001>.99339\);
keep its second moment 2.27, so the rate .745 works because \(C\Gamma(5/2)\ge.75\). For \(x>.50\) keep the actual product.

Define \(T=A_0+f^2-e^2-h^2-sQ\). On all intervals above,
\[
 T/(s-1)\ge m=\begin{cases}.013&s<1.65,\\ .018&1.65\le s<1.95,\\
 .0228&s\ge1.95.\end{cases}
\]
Indeed \(U=4+(1-q)(h^2-f^2+e^2+sQ)-m(1+s)(s-1)^2\) is positive at each left endpoint and the coefficients of \(pU^2-32\) are \(>.00000421\) after dividing by \((s-1)^2\) at intervals meeting 1. As throughout, powers at the finite endpoint are used for the unbounded interval.

Except in the special rectangle below use G148's odd cancellation, at cost \(6.2 b_0^2+.046 b_0 x s^3\); this follows by \(\exp(b|t|)\le\exp(.005(1+t^2))\) in the even integral. V91 applies to the real power through .50 or to the full product. Use \(\eta=0\) to 2.29, \(\eta=.00285\) above, and
\[
 \begin{split}
 N&=(m-\eta-\epsilon)(1+s)(s-1)^2-6.2 b_0^2
      -\epsilon(1+s)[b_0^2/4+b_0(s-1)_+]-|q-1|(.0005s+.00017),\\
 J&=.046 b_0 s^3+.01042|q-1|s h^2+b_0 s[1.042h^2+s(Q+.0005)] .
 \end{split}
\]
Here \(.00017 |q-1|\) pays the shift in \(F_B\): \(0\le e^2-f_*^2<.000049\), and the negative part of \(2Bf_*(f-f_*)\) is at most \(.000097|q-1|\) by \(B\le.000307\) and the left slope \(\le.25\). Let \(F_l=1.35\) through .27, \(1.5-s/2\) through 2, then .56 through 2.1, so \(F_l\le F\). It suffices by G148 to show
\[
                  N-Jx+A x^2\ge0,\qquad
 A=4F_l q^2(.84p-q)(.53)/p^3
\]
through 2.1, taking \(A=0\) above 2.1. For \(s\le1,\ x>.50\), decrease A by \(.12q^2\), since \(.20 G\le.12 q^2 x^2\) there by \(V\le4/27\).

**Special rectangle.** On \(.75\le s\le1.30,\ .04\le x\le.15\) use §2 instead of the odd cancellation. Replace A,J,N respectively by
\[
 \begin{split}
 A'&=F_l(3s^4p-10s^6/3)/p^3-.042,\\
 J'&=J-.046 b_0 s^3+4b_0s^3(2/3-F_l)/p^2,\\
 N'&=N+6.2 b_0^2-b_0^2\begin{cases}.054&s<.9,\\1.004-1.72/p&s\ge.9.\end{cases}
 \end{split}
\]
Indeed \(4E_4\le.042 x^2\) by the endpoints, \(F<1.14\) on the rectangle, and the combined linear price is nonnegative after adding the geometric terms (the sign of \(J'\) is checked too). Thus taking \(b=b_0\) there is valid, factoring the second term of J as \(b_0(1.042|q-1|s h^2)\).

**Scalar sign instructions.** Add cuts at .27,.37,.42,.75,1.22,1.25,1.4,1.55,1.82,2,2.1,2.25,2.29. Clear A,J,N together by \(p^3\). In the special rectangle check \(A',J'\), value and x derivative at .04. On the ordinary range check value and x derivative at .15 when \(.75\le s\le1.30\), otherwise \(4AN-J^2\), except \(N-J-.03q^2\) through .20 or \(N-J\) above 2.1, without the \(p^3\) scaling on these last two. For the decreased A on \(s\le1\) use value and derivative at .50 from .27 to 1 and the same rule as before below .27. Positivity of the discriminant test implies A and N positive by the strictly positive A on those intervals (for the decreased A, \(4F_l(.84p-q).53/p^3\ge.1802\) on \([0,1]\)). Minimum Bernstein coefficients of the ordinary and special checks respectively exceed .0000752 and .000805. This proves (164.1) for \(x\ge.04\).