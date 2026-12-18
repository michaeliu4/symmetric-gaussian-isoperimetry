# S-OPTION-15. One displacement, three simultaneous moment bounds through pressure .18

**Alternate entry, not an exclusion.** At an actual positive maximizing contact of T133/T240 for \(0<b\le b_*:=.18\), use T250 §1 and T254 notation with \(k\ge31\) by R139, scalar S98s (s.1) only. Use T134's identities, S-OPTION-12 and T248's ordinary-stability derivations with constants changed. We obtain
\[
\begin{gathered}
 D+.726L\le1,\quad T<.734,\quad t<1.48,\quad
 L<.816,\quad\lambda\le1.35t,\quad m>.959,\quad r<.338,\\
 \mathcal J(\theta)\le2.180 t\epsilon,\quad
 t-k_0\le.370,\quad Z\preceq1.412M,\quad N\preceq1.412F,\\
 F\succ.488 bI,\quad M\succ.484 bI,\quad\|N\|<.543,\quad
 \|\Sigma\|\le1.009,\quad\|\Sigma^{-1}\|<2.19.
\end{gathered}
\]
Here \(L=\Lambda/b^2=\lambda D,\ T=tD,\ \epsilon=b^2D,\ m=Es,\ r=E\theta/m,\ k_0=EK_{\rm ang}/\epsilon\).
The gain over S-OPTION-12 comes from three steps: retaining the displacement in the angular mean, taking the Gauss and mean-shape losses in **one** Cauchy comparison, and feeding the directional bound back into the mean matrix *before* replacing N by I. The resulting bounds on absolute T and normal ceiling at .18 improve the earlier ones at .15. No upper estimate for the largest principal curvature or odd spectral gap above positions is needed.

## 1. Exterior and mean

Set \(P_*=1.14,\ z=b_*^2=.0324,\ h_*=.967\).
By T134 §2 the upper mean \(1.5/\sqrt{2-5p(\sqrt6)/6}<1.136\); use \(P_*\) in both positions of (134.1).
Then \(1-Q<B_*:=z+b_*P_*/2=.135\) as in S-OPTION-12. R27 gives \(M\succeq (1-B_*)bI/(2+B_*)\succ.405 bI\).
The lower Schur bound at \(P_*\) thus implies \(Z\prec 2.7 M\), since
\[
 .405(2.7-b_* y)^2/(1+P_*2.7)>(1+b_*/.586)(1-y)
\]
at \(y=1/2\) (\(.67653\) versus \(.65359\)) and thereafter by derivatives. This gives \(M-bZ\succ0\) and allows T134's other Schur estimate by the ordinary parity argument of T250 §1.

For any current \(Z\preceq wM,\ w\le2.7\), take
\[
 l\ge1/[(1-z^2)(1-b_* w)],\qquad K\ge(1+P_*w)/(1-z^2),
 \qquad\alpha=2/K-z .
\]
Then \(\lambda\le l t,\quad L\le K(1-y),\quad D+\alpha L\le1\).
In the second inequality it is important to retain **both** terms:
T134.2 compares \(L\le\nu W(P_*)/b\) with \(\nu=(1+P_* w)/[(1-b^4)(1-bw)]\).
Hence \(L\le(1-y)\nu(b+\omega)/(b\nu+\omega)\); the factor increases in \(\omega\), and is at most K at \(P_*\), as in T135. The third inequality follows from R27 by S-OPTION-12 (1).

Also \(N\preceq wF\) by \(Z\succeq NF^{-1}M\), conjugating by \(F^{-1/2}\). Hence \(N\preceq w M/(1-bw)\). Re-substitute this bound in R27:
\[
 M\succeq\frac{b}{2+1-Q}[I-(1-Q)N]
 \succeq\frac{b}{2+1-Q}[I-(1-Q)w M/(1-bw)],
 \qquad
 M\succeq\frac{bI}{2+(1-Q)/(1-bw)}.                       \tag{1}
\]
We will use \(1-Q\le z[1+(1-1/K)L]\).

## 2. The angular and pressure estimates use the same displacement

Let \(H=l+\sqrt{l/h_*}\) and let \(r_*\) bound r. S-OPTION-12 §2, i.e. the T248 projection using V93/V180's integrated Gauss constant .62, gives
\[
 \mathcal J(\theta)\le Jt\epsilon,\qquad
 J\ge(4/3+b_*H)
       [(1-.625 b_*)^{-1}+r_*^2/((4/3)h_*)],\qquad
 t\le \sqrt{.62 k_0}+b_*\sqrt{J\lambda t}+z\lambda .
\]
Thus
\[
 t^2\le\tau k_0,\qquad
 \tau\ge .62/(1-b_*\sqrt{Jl}-zl)^2,\qquad
 t\le\tau,\quad t-k_0\le\tau/4,\quad L\le l\tau/(1+\alpha l\tau),
\]
using the positive denominators before squaring.

Here is a sharper absolute estimate. For any A such that
\[
 c_*=\alpha-2z/A>0,\qquad .62+zJ/c_*<A,
\]
we have \(T<A\). Otherwise divide the same projection by \(\sqrt T\) after multiplying by D:
\[
 \sqrt T\le\sqrt{.62D}+b_*\sqrt{JL}+zL/\sqrt T
  \le \sqrt{(.62+zJ/c_*)(1-2zL/A)}+zL/\sqrt A<\sqrt A
\]
by \(D+c_* L\le1-2zL/A\) and the square-root tangent. This is the common Cauchy step.

In S-OPTION-13 (5), retain a rather than replacing it by b. Since
\((1-ab)(E\theta-a)=bT-2a\Lambda-\mathcal J(p-1,\theta)\),
\[
 \frac{E\theta}{b}\le
 1-L/K+\frac{A+b_*\sqrt{LJA}}{h_*}
 \le1+\frac{A}{h_*}\left(1+\frac{zJK}{4h_*}\right).
\]
Likewise \({\rm Var}(s)\le\epsilon[\lambda+(t-k_0)/h_*]\) gives
\[
 m^2\ge1-z[1+(2-1/K)L+(1-\alpha L)\tau/(4h_*)].
\]
The brackets increase in L on the substitutions below.

## 3. Three substitutions, no pressure cases

Use the following rows sequentially on the same core; each starts with the first two columns and chooses the next constants in the order displayed.
\[
\begin{array}{cc|cc|cc|ccc}
 w&r_*&l&K&J&\tau&A&L<&m>\\\hline
2.70&1&1.95&4.083&3.692&3.02&.940&1.600&.932\\
1.61&.41&1.41&2.839&2.270&1.56&.750&.888&.956\\
1.43&.343&1.35&2.634&2.180&1.48&.734&.816&.959
\end{array}
\]
A check of the inputs for the next row is as follows. Take \(M_-\le M/b\) in scalar order from (1) with the displayed L ceilings. Then \(w_+=b_*+\sqrt{A/M_-}\) bounds the maximum generalized eigenvalue by T134.2 at zero.
\[
\begin{array}{c|cccccc}
 &.62+zJ/c_*<&m\ {\rm floor}>&r<&M_-&w_+<&1-Q<\\\hline
1&.92791&.93264&.40459&.4674&1.599&.07155\\
2&.74558&.95651&.34221&.4826&1.427&.05104\\
3&.73061&.95901&.33702&.4840&1.412&.04881
\end{array}
\]
Finally \(\|Z\|^{1/2}<.636\) since \(.636(.636-.18)^2>.18(.734)\), testing T134.2 on its top direction as in S-OPTION-12 §3. Then \(N\preceq Z/(1-1.412 b_*)\), hence \(\|N\|\le .636^2/(1-1.412 b_*)<.543\). R27 and \(\Sigma=I-N+bF\preceq I/(1-b^2/4)\) give the other assertions. All substitutions are rational up to positive square roots; nothing here makes a terminal sign claim.