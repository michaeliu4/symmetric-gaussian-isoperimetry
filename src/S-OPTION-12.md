# S-OPTION-12. Couple both terms of the exterior estimate before fitting, through .15

**Scope.** This is entry only, an alternate argument at a positive T133/T240 maximizing hazard contact, under T250 §1 with \(0<b\le B_*=.15\) and thus \(k\ge45\) by R139. No earlier pressure exclusion, calibrated V96 constants, rank bound on the core, or spare line is used. Use T254 notation, R250-pressure's derivations (not its .12 estimates), V93/V180's integrated Gauss bound, and ordinary parity as in T250. Write
\[
 L=\Lambda/b^2=\lambda D,\quad T=tD,\quad\epsilon=b^2D,\quad s=|A|,\quad m=Es,\quad x={\rm tr}(A/s)^3,\quad \theta=sx,\quad r=E\theta/m,\quad w_0=\theta-rs.
\]
We get
\[
 D+.56 L\le1,\quad L<.823,\quad T<.785,\quad t<1.18,\quad\lambda\le1.29t,\quad
 m>.966,\quad r<.348.
\]
If \(D\le.50\) then \(m>.969,\ r<.303\). Also \(M\succ .480bI,\ Z\preceq 1.443 M,\ N\preceq 1.443 F,\ \|N\|<.452,\ \|\Sigma^{-1}\|<1.83\).

## 1. Spend the same displacement on the sum

By T134 §2, \(E_{\mu_1}t\le1.5/\sqrt{2-5p(\sqrt6)/6}<1.13\), since \(a\le b\le.15\). Hence
\[
 \Lambda+\omega W(1.13)<(b+\omega)(x_*-a)<(b+\omega)b(1-y),\qquad .586<\omega<1.13.
\]
In particular \(Q>1-.0225-1.13(.15)/2\) by \(Q=1-B-\Lambda\), \(B=ab\), \(1/2\le y=a/b<1\). As \(F\succeq b(I+2N)/(3-Q)\) and \(M=F-bN\), we get \(M\succ.42 b I\). Thus \(Z\preceq2.5 M\) by the lower bound of T134.2 alone: otherwise
\[
 W(1.13)/b\ \ge\ .42(2.5-.15 y)^2/(1+1.13\cdot2.5)>(1+.15/.586)(1-y),
\]
with left at least .645 at \(y=.5\) and decreasing more slowly. This justifies the inverse \(M-bZ\succ0\) for T134.2 under T250 §1.

For any current \(w\le2.5\) with \(Z\preceq wM\), put \(l\ge1/[(1-B_*^4)(1-B_*w)]\). Both estimates T134.2 give
\[
 \lambda\le l t,\qquad L\le K(1-y),\quad K=\frac{1+1.13w}{(1-B_*^4)(1-B_*w)} .
\]
For the second, explicitly, \(W(1.13)\ge\Lambda/(bK)\) so \(L(b+\omega/K)\le(b+\omega)(1-y)\). By R27 as in R250-pressure,
\[
 D\le 2y-1+b^2 y(1-2y+L)\le 1-2(1-y)+ B_*^2 L,\qquad
 D+\alpha L\le1,\quad \alpha\le2/K-B_*^2.
 \tag{1}
\]

## 2. Bound T additively as well as relatively

Let \(k_0=EK_{\rm ang}/\epsilon\) in T248, \(h=\operatorname{Cov}(q,s)/\epsilon\). The identities T248 §1, as in R250-pressure, give
\[
 k_0\le t,\quad
 h\le\lambda+\sqrt{\lambda(t-k_0)/.977}\le H t,\quad
 \operatorname{Var}s/\epsilon\le\lambda+(t-k_0)/.977,\quad
 H\ge l+\sqrt{l/.977}.
\]
By the ground estimate in R250-pressure with \(4/3\), for any \(r_*\ge r\),
\[
 Ew_0^2/\epsilon\le \frac{4k_0/3+B_*Ht}{2-1.25B_*}\le J_0 t,\quad
 \mathcal J(\theta)/\epsilon\le Jt,
 \quad J_0\ge\frac{4/3+B_* H}{2-1.25B_*},\quad
 J\ge(4/3+B_*H)\left[\frac1{1-.625B_*}+\frac{r_*^2}{(4/3)\cdot.977}\right].
\]
Use T248 §2 before replacing \(k_0\) by t:
\[
 t\le \sqrt{.62 k_0}+B_*\sqrt{J\lambda t}+B_*^2\lambda .
\]
First use \(\lambda\le l t\), with \(1-B_*\sqrt{Jl}-B_*^2l>0\) below. Then multiply the original inequality by D, replace \(k_0\) by t, and use (1). We obtain
\[
 \frac{t^2}{k_0}\le\tau=\frac{.62}{(1-B_*\sqrt{Jl}-B_*^2l)^2},\qquad
 T\le(\sqrt{.62D}+B_*\sqrt{JL})^2+2B_*^2L
 \le .62+B_*^2(J+2)/\alpha .
 \tag{2}
\]
For the middle step, \(u^2\le A u+B\) with nonnegative quantities implies \(u^2\le A^2+2B\); this is applied to \(u=\sqrt T\). Thus also \(t\le\tau,\ L\le l\tau/(1+\alpha l\tau)\).

## 3. Three simultaneous mean estimates

From T251 §1, \(r E s^3=E q\theta-E(q-m^2)w_0,\ E q\theta\le b(1+T)\), so the estimates above yield
\[
 m^2\ge1-B_*^2(1+2L+T/.977),\qquad
 r\le\frac{B_*(1+T)+B_*^2 T\sqrt{H(2.5J_0+H)}}{m^3}.
\]
Put \(z=B_*^2(1+L)\). Then \(M\succeq b(1-z)I/(2+z)\) by R27. The maximal generalized eigenvalue in T134.2 at zero now gives \(Z\preceq w_+ M\) where \(w_+\ge B_*+\sqrt{T(2+z)/(1-z)}\).

Here are the scalar substitutions on the same body. The first two columns in each line enter the first table; the other columns there are conservative choices for (1)–(2). In the second table use the displayed *upper* bounds on T and L and *lower* bound on m as they become available. The outputs give the first two columns of the next row.
\[
\begin{array}{cc|ccccc}
w&r_*&l&\alpha&H&J_0&J\\\hline
2.5&1&1.61&.300&2.895&.976&3.310\\
1.65&.474&1.33&.502&2.498&.944&2.180\\
1.47&.382&1.29&.560&2.440&.938&2.066
\end{array}\qquad
\begin{array}{ccc|ccc}
\tau<&T<&L<&m>&r<&w_+\\\hline
1.63&1.019&1.47&.942&.474&1.65\\
1.22&.808&.90&.958&.382&1.47\\
1.18&.785&.823&.960&.371&1.443
\end{array}
\]
For example the actual T bounds are below \(1.01826,.80736,.78337\), and the resulting generalized ceilings below \(1.63926,1.46311,1.44257\). In the last row also \(Ew_0^2/\epsilon\le.736(k_0+.275t)\).

Keep the first inequality in (2): \(t-k_0\le t-t^2/1.18\le.295\). Thus with \(H_D=L+\sqrt{L(.295)D/.977}\) we have \(Dh\le H_D\) and
\[
 m^2\ge1-B_*^2(1+2L+.295D/.977),\qquad
 r\le\frac{B_*(1+T)+B_*^2\sqrt{H_D(2.5\cdot.938T+H_D)}}{m^3}.
\]
At \(D\le1,\ T\le.785,\ L\le.823\) these give \(m>.96626,\ r<.34777\) (use the unrounded lower bound for m), and at \(D\le.50,\ T\le.590,\ L\le1.29\cdot.590\) give \(m>.96946,\ r<.30258\).

Finally \(N\preceq1.443 F\) from \(Z\succeq NF^{-1}M\) as in S-OPTION-10. If \(z_1=\sqrt{\|Z\|}>a\), test the lower square of T134.2 at zero on a top unit vector for Z, writing m' for its M expectation. By \(m'\le z_1\),
\[
 .15(.785)\ge bT\ge (z_1^2-am')^2/m'\ge z_1(z_1-a)^2 ,
\]
so \(z_1<.595\). Thus \(\|N\|\le\|Z\|/(1-.15\cdot1.443)<.452\) and \(\|\Sigma^{-1}\|<1.83\). Since \(1-Q\le.0225(1+.823)<.0411\), \(M\succeq b(1-.0411\cdot.452)I/(2+.0411)\succ.480bI\). This is a preliminary fit, not a claim of exclusion.
