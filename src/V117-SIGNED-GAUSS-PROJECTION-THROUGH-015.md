# V117. A signed Gauss projection couples rank to the damped third moment

Under T133's hypothetical positive maximizing paired-hazard contact and its convex, stationary, even-stable core hypotheses, suppose \(.10\le b\le.15\). The main inequality here is (117.3). In contrast to just comparing exterior damping and a scalar variance, it tests the **same third moment** against the angular part of the second fundamental form and the positive Jacobi form. This gives, in V107 notation,
\[
 \boxed{T<.515,\quad EK<.549 b^2,\quad H_0<1.23 b^2,\quad
 E qx^2<2.70 b^2,\quad \zeta<1.241 b,\quad
 Z\prec.735 M,\quad M-bZ\succ.445 b I.}                       \tag{117.1}
\]
These are necessary estimates only, not a profile sign. No cap on normalized curvature is assumed.

### 1. The projection

Take \(A=d\nu,\ H=\operatorname{tr}A=u-b,\ a=1/Eu,\ y=a/b\in[.5,1]\), support \(u\), \(B=ab,\ p=au,\ s=|A|,\ q=s^2,\ x=\operatorname{tr}A^3/s^3\). With E the Gaussian boundary probability, set
\[
 Q=Eq,\quad X=1-Q,\quad m=Es,\quad \Lambda=X-B,\quad
 k=EK/b^2,\quad L=\Lambda/b^2,\quad h=E(s-1)^2(s+1)/b^2,\quad
 \mathcal Y=Eqx^2/b^2,\quad \zeta=E s^3x,
\]
where \(K=|\nabla A|^2-|\nabla s|^2\) is intrinsic. For \(M=EA,\ Z=EA^2,\ S=E\nu\nu^\top\) retain T125,T129,T134. The tangent projection is \(\Pi\), rank d. Sum over tangent curvatures, and put
\[
 bT=E\sum\kappa_i(\kappa_i-a)^2,\quad
 b^2R=E\sum\frac{\kappa_i^2(\kappa_i-a)^2}{1+\kappa_i},\quad
 \Gamma=A^2-sxA,\quad G=|\Gamma|^2.
\]
In particular \(\zeta/b=T+y-yb^2(y+2L)\), and \(W(1)/b=T-bR\). S80 gives
\[
 E|A-a\Pi|^2=d a^2-1+B-\Lambda\le 2y-1.
\]
The ordinary even Jacobi form \(\mathcal Q\) satisfies, by centering at p and using \((\mathscr D+1+q)p=2p-B\),
\[
 J(f,g)=\mathcal Q(f,g)+2Efg-B Ef Eg,\qquad
 J(f,f)=\mathcal Q(f-pEf,f-pEf)+2E(f-pEf)^2 .
\]
In particular \(J(1,1)=\Lambda\), and for \(f\ge0\)
\[
 E f(q-p+B)=-\mathcal Q(f-pEf,1-p)-E[(f-pEf)(1-p)]-\operatorname{Var}(p)Ef
 \le \sqrt{\Lambda J(f,f)} .
\]
Apply this to \(f=sx\), and write \(j=J(sx,sx)/b^2\). By the V95 ground identity
\[
 j=b^{-2}E[q|\nabla x|^2-x^2 K+ b s^3 x^3]-B(Esx)^2/b^2
 \le 1.08 k + b h+1.25 b Eqx^3/b^2 .                          \tag{117.2}
\]
Indeed \(q|\nabla x|^2\le9(x^{4/3}-x^2)K,\ 9x^{4/3}-10x^2\le1.08\), and \(s^3\le1.25q+(s-1)^2(s+1)\). Now
\[
 bT=E\Gamma:(A-a\Pi)+ E(sx-a)(q-p+B).
\]
The first summand is exactly \(-a E\operatorname{tr}\Gamma\), so \(\Pi\) here could also be replaced in the pairing by the ambient identity, or A by any scalar multiple of A. By V93's \(EG\le.62 EK\) we conclude
\[
 \boxed{\quad T\le\sqrt{.62(2y-1)k}+b\sqrt{L j}+abL.\quad}            \tag{117.3}
\]

### 2. Scalar inputs

The following details give reproducible coarse constants and do not use V107's .10-only conclusions. If \(Z\preceq c M,\ bc<1\), T134 and V116 imply
\[
 L\le \frac{(1-y)(1+c)}{1-b^4},\qquad
 L\le\frac{T}{(1-b^4)(1-bc)}.                                      \tag{117.4}
\]
This is T135 (135.3) with damping 1 rather than 1.11, and the Schur comparison (107.2). We initially have \(X\le b^2+.76 b(1-y)\le.0795\) by T134 §1 and V116, so \(M\succeq bQ I/(2+X)\succ.442 b I\). Then \(c=2.3\) works: otherwise (134.2) gives
\(W(1)/b\ge .442(2.3-.15)^2/3.3>.619\), contradicting V116's upper .611. Thus \(L<1.66,\ X\le 2.16 b^2,\ Q>.951\).

Use \(P\ge\max(H_0,(H_0+X)/2)\), where \(H_0=b^2h\). The T124 two-vector calculation, retaining \(-EK\), gives
\[
 k\le T+P,\qquad h\le L+P+\sqrt{L(T+P-k)}.                            \tag{117.5}
\]
Indeed \(J(s,s)=b^2[T+y(\operatorname{Var}s-\Lambda)-k]\), \(J(s,1)=m(1-B)-Es^3\). Initially \(T\le 2.25W(1)/b+bh<1.375+.15h\): pointwise \(\sum\kappa_i(\kappa_i-a)^2\le s^3+.30s\) by \(H\le2s/b\), and
\((1-2.25/(1+s))(s^3+.3s)\le(s-1)^2(s+1)\)
above 1.25 since \(1.25s^3-2.3s^2+.375s+1>0\) there (expand at 1.25). If \(h\ge4\), use \(P=.0225h\) in (117.5) to get \(h\le1.66+.0225h+\sqrt{1.66(1.375+.1725h)}\), impossible. Thus \(h<4,\ T<2\).

Put \(\mu=Eqx/Q,\ N_x=Eq(x-\mu)^2/b^2\). From (95.1–2) and (107.4),
\[
 \begin{aligned}
 N_x&\le[(4/3)k+.15h]/1.8125,\qquad
 \mathcal Y\le N_x+(\zeta/b+.15\sqrt{h\mathcal Y/2})^2/Q,\\
 R&\le.62(1+a)^2k+\left(\frac{1+a}{1+\mu}\right)^2(N_x+h)
 +\frac{(T-y\Lambda)^2}{Q(1+a)+b(T-y\Lambda)} .                    \tag{117.6}
 \end{aligned}
\]
Here \(T\ge y\Lambda\) by (117.4), and \(\mu\ge a m^3\) by V96, with \(m\ge(1+Q-H_0)/2\). These inputs require no restriction beyond the hypotheses above.

### 3. Simultaneous bounds

The following table is used in order. Bars denote upper bounds, \(Q_-\) a lower bound; \(l\) satisfies \(L\le lT\). The first two rows follow directly from successive scalar estimates. The third row uses the intervening operator estimate in §4.
\[
\begin{array}{c|rrrrrrrr}
 &\bar T&\bar L&l&\bar h&Q_-&P&\bar\zeta/b&\overline{\mathcal Y}\\\hline
1&2&1.66&1.54&4&.951&.090&3&19\\
2&.84&1.30&1.37&2.65&.951&.060&1.45&5\\
3&.59&.81&1.15&1.67&.959&.041&1.29&3.4
\end{array}
\]
For row 2 first take \(L\le1.54T\), so \(L<1.30\); by (117.5) with the old \(P=.09\) we have \(h<2.65\). Thus \(Z\prec1.75 M\) from (135.6), since \(.15\cdot2.65<.462\cdot .75^2(1+1/1.75)\) and \(.951/2.049>.462\); (117.4) gives the new l. Row 3 uses \(L\le1.37T\) before §4, hence \(L<.81,\ Q>.959\); (117.5) with prior \(P=.060\) gives \(h<1.67\). In each row the \(\mathcal Y\) column follows by plugging its endpoint into (117.6) with \(k\le\bar T+P\), giving RHS below \(18.07,4.71,3.09\).

Use \(R\le Ck+Fh+GT^2,\ j\le1.08k+.15h+.1875\overline{\mathcal Y}\) in the first two rows, temporarily using G for a scalar table coefficient. The R bounds are immediate in (117.6) by the m bounds with \(1+a\ge1.05\). For the third row improve j to \(1.29 k+.175 h+.130\). Indeed \(Q\mu\le b(\zeta/b+.15\sqrt{h\mathcal Y/2})\) gives \(\mu/b<1.61\); expansion at \(\mu\) gives \(Eqx^3\le(1+2\mu)b^2N_x+Q\mu^3\). Substitute in (117.2).
\[
\begin{array}{c|rrr|rrr|rrr}
 &C&F&G&J_1&J_2&J_3&T_{\rm new}&\text{test}< &T+y<\\\hline
1&1.60&1.15&1.01&1.08&.15&3.57&.84&-.0316&1.436\\
2&1.60&1.14&1.005&1.08&.15&.938&.59&-.0074&1.286\\
3&1.59&1.13&1&1.29&.175&.130&.515&-.0095&1.241
\end{array}
\]
Here \(j\le J_1k+J_2h+J_3\). The complete endpoint tests for this table are as follows. Use \(\sqrt{.62(2y-1)k}\le .45(2y-1)+(.155/.45)k\), \(\sqrt{Lj}\le .65L+j/2.60\), \(ab\le b^2\) in (117.3) and substitute the resulting upper bound on \(1-y\) into V116. The right side there after moving T to the right is
\[
 \frac{1+b/\omega}2+e(bJ_3/2.60-T)+bGT^2-T
     +c_1 k+c_2 h+c_3L ,
\]
\[
 e=(1+b/\omega)/.90,\quad
 c_1=e(.155/.45+bJ_1/2.60)+bC,\quad
 c_2=ebJ_2/2.60+bF,\quad c_3=e(.65b+b^2)-b/\omega .
\]
Before maximizing over k,h use \(L=\phi T\). Check \(T=T_{\rm new},\bar T,\ b=.10,.15,\ \omega=.679,.76,\ \phi=0,l\). Indeed prior to eliminating k,h the expression is convex in b for fixed T and affine in \(1/\omega\). Thus **first** take the b and \(\omega\) endpoints, then complete the square using (117.5):
\[
 c_1k+c_2h\le c_1(T+P)+c_2P+(c_2+c_2^2/(4c_1))L .
\]
This leaves an affine function of \(\phi\) and a convex quadratic in T, giving the stated negative test maxima, hence \(T<T_{\rm new}\). For the last column solve V116 for \(T+y\):
\[
 T+y <1+\frac{b\omega}{b+\omega}
 [C(T+P)+FP+GT^2+(F+F^2/(4C)-1/\omega)\phi T+T/\omega].
\]
Use \(T=T_{\rm new}\) (or zero), \(b=.15\), and both \(\omega,\phi\) endpoints by linear-fractional interpolation.

### 4. Directional estimates

Use the following two rows, the first immediately before row 3 in §3 and the second after it:
\[
\begin{array}{c|rrrr|rrrrr}
 &k_+&h_+&Q_-&\overline{\mathcal Y}&z&n&\mu_0&\epsilon&c\\\hline
1&.631&1.67&.959&3.4&.226&1.39&.480&.24&.84\\
2&.549&1.23&.964&2.70&.200&1.19&.487&.205&.735
\end{array}
\]
For the second, \(L<1.15\cdot.515<.593,\ X\le(1+.593)b^2\) and (117.5) even with \(P=.041\) gives \(h<1.23\); thus \(P=.033\) works, and (117.6) at 2.70 has RHS \(<2.64\). In both rows \(\|Z\|<z\) follows from \(z>.15(\sqrt{.62k_+}+\sqrt{\overline{\mathcal Y}z})\), as in (95.2). S80 then gives \(M\succ\mu_0 bI\) by \(S\preceq Z/(1-bc_{\rm old})\) where \(c_{\rm old}=1.75,.84\).

For V107's projection (95.3) one only needs the **directional** variance bound
\[
 E q|(W_0-C_0)v|^2\le n b^2,\qquad
 W_0=A/s+x\nu\nu^\top,\quad C_0=E(s W_0)/m,\quad |v|=1.
\]
Indeed \(0\preceq W_0,C_0\preceq I\), so \(|(W_0-C_0)v|\le1\), and V95's ground argument gives \(n=(3.574k_++ .15h_+)/1.8125\) or any larger value. Thus (95.3) holds with \(N=n b^2\). Apply the exact V107 §3 centered projection with the new inputs: if \(Z v=c_* M v,\ c_*\ge c,\ |v|=1\), then \(r=|Mv|^2/(v^\top Z v)\le z/c^2<1-\epsilon\) and
\[
 1\le \frac{.15n}{\mu_0\sqrt z}\left[\frac{\sqrt z+.15\mu_0}{c}-r\right]
 + \frac{(Q_--.0225 h_+)r/(1-\epsilon)+.0225h_+(1-r)/\epsilon}{Q_--z}.
\]
The endpoint values at \(r=0,z/c^2\) are below \((.810,.978)\) and \((.757,.960)\) respectively. Hence \(Z\prec c M\); the first row enables \(l=1.15\) in §3.

Finally on the second row drop centering only after using \(|E s A v|\le m|Mv|+\sqrt{H_0\,v^\top Z v}\). For \(\epsilon=.5\),
\[
 Z\preceq \frac{n b^2 I+1.5 Q_- M^2/(Q_- - z)}
                   {1-3H_0/(Q_- -z)}.
\]
Compare \(M-b Z\) by the resulting quadratic on \([.487 b,\sqrt z]\); it increases there, since its derivative is \(> .70\). Dividing its value at \(.487 b\) by b gives \(>.44562\), completing (117.1).