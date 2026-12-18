# S-OPTION-22. A normal-direction moment and recentered angular mean through .22

**Entry only.** Work at a positive T133/T240 contact with the same smooth compact convex core as T250 §1, now \(0<b\le b_*:=.22\). By R139 and the scalar S98s (s.1) only, \(k\ge21\), \(1/2\le y=a/b<1,\ a<x_*<b\); no spectral estimate is used in this note. Keep S-OPTION-15 notation, in particular \(L=\Lambda/b^2,\ D=da^2-1+ab,\ T=E\mathrm{tr} A(A-aI)^2/b,\ t=T/D,\lambda=L/D,\ m=Es,\ r=E\theta/m\). Then
\[
\begin{gathered}
 D+.654L\le1,\quad L<1.12,\quad T<.863,\quad t<2.69,\quad\lambda\le1.547t,\\
 m>.931,\qquad r<.465,\qquad {\cal J}(\theta)/\epsilon\le2.637t,\\
 Z\preceq1.58M,\quad N\preceq1.58F,\quad F\succ.479bI,\quad M\succ.469 bI,\quad
 \|N\|<.56,\qquad\|\Sigma\|<1.013 .
\end{gathered}
\]
Moreover \(d\le123\) whenever \(b\ge.18\). The new estimates put the normal direction into the Gauss-moment Cauchy inequality and absorb the troublesome angular covariance by its sign before estimating it. In particular the first bound on N does not require a spectral lift.

## 1. Exterior displacement and angular mean

Use \(p_*=1.15,\ z=b_*^2=.0484,\ h_*=.951\). T134 §2 gives \(1.5/\sqrt{2-5p(\sqrt6)/6}<1.148\). As in S15, \(1-Q<z+b_*p_*/2=.1749\) and \(M\succ.379 b I\). Thus \(Z\prec3M\), since
\[
 .379(3-.22y)^2/(1+3p_*)>(1+.22/.586)(1-y)
\]
at \(y=1/2\) (.71133 versus .68772) and thereafter by differentiation. In particular \(M-bZ\succ0\). Use the entire S15 §§1–2 argument with these new constants, keeping \(T\) itself, not \(\tau D\), in the first variance bound. For clarity the scalar recipe is
\[
\begin{aligned}
 l&\ge[(1-z^2)(1-b_*w)]^{-1},\quad
 K\ge(1+p_*w)/(1-z^2),\quad \alpha=2/K-z,\quad D+\alpha L\le1,\\
 J&\ge(4/3+b_*(l+\sqrt{l/h_*}))
 [(1-.625 b_*)^{-1}+r_*^2/((4/3)h_*)],\\
 \tau&\ge .62/(1-b_*\sqrt{Jl}-zl)^2,\qquad
 A>.62+zJ/(\alpha-2z/A),\\
 L&\le\min(K/2,l\tau/(1+\alpha l\tau)),\qquad T<A,\\
 m^2&\ge1-z[1+(2-1/K)L+\min(A,(1-\alpha L)\tau/4)/h_*],\\
 r&\le(b_*/m)[1+(A/h_*)(1+zJK/(4h_*))],\\
 Q_1&=z[1+(1-1/K)L],\quad
 M_-=1/[2+Q_1/(1-b_* w)],\quad w_+=b_*+\sqrt{A/M_-}.
\end{aligned}
\]
Use the \(A\) branch for m and only \(K/2\) for L in the first row, with no \(\tau\) then needed. Every denominator before squaring is positive. In the other rows the m bracket increases with L on its indicated affine branch. The following four successive substitutions are on one and the same body.
\[
\begin{array}{cc|ccccc|ccc}
 w&r_*&l&K&J&\tau&A& L<&m>&r<\\\hline
3&1&2.95&4.461&4.62&-&1.32&2.231&.832&.73\\
2&.73&1.79&3.308&3.21&4.18&.97&1.45&.906&.53\\
1.68&.53&1.591&2.939&2.72&2.87&.884&1.18&.920&.49\\
1.60&.49&1.547&2.847&2.637&2.69&.863&1.12&.923&.476
\end{array}
\]
For direct checks the four right sides in the A comparison are below \(1.30467,.96042,.87191,.85552\); \(w_+\) is below \(1.99572,1.67212,1.59431,1.57547\) and the last \(Q_1<.08357,\ M_->.4697\). These imply the claimed F and M floors by R27. Also \(d\le(2/b^2+L-2y)/y\) from the same trace condition, proving the dimension assertion.

## 2. Preserve one normal direction

Let v be a unit top eigenvector of N, \(n=v^\top N v,\ \zeta=v^\top Z v,\ \mu=v^\top M v\).
By \({\cal R}\succeq0\) and \(N\preceq1.58 F\), \(\zeta\ge(1-1.58b)n\). But the first and second Cauchy inequalities in this fixed direction give
\[
             \mu^2\le(1-n)\zeta,\qquad bT\ge(\zeta-a\mu)^2/\mu .
\]
The first uses \(A\nu=0\), since \(v^\top A v=(\Pi v)^\top A v\); the second is the ordinary \(\Theta\) estimate after pairing \(A^{1/2}(A-aI)v\) with \(A^{1/2}v\).
If \(n\ge.56\), then \(s_0=\sqrt{\zeta/(1-n)}>.22\), so
\[
 .22(.863)> bT\ge \zeta(s_0-.22)^2/s_0.
\]
At \(n=.56,\ \zeta=.56(1-1.58(.22))\) the right side divided by .22 exceeds .87074, and increasing n or \(\zeta\) only increases it. This is impossible.

## 3. Sharper centering without another substitution

Writing \(k_0=E K_{\rm ang}/\epsilon\), \(f=s-mp,\ P=p-1\), we have
\[
 {\rm Var}(s)\le 1.5m^2EP^2+3Ef^2
 \le b^2[.75L+1.50(T-Dk_0)/h_*].
\]
The last row yields
\[
 T-Dk_0\le T-T^2/(2.69 D)\le .64^2(2.69)(1-\alpha L)-.28 L/1.547
\]
by the tangent at \(T=.64(2.69)D\), using \(L\le1.547T\). Hence \(m^2=Q-{\rm Var}(s)>.931^2\) by inserting \(Q\ge1-z[1+(1-1/K)L]\) and comparing the two endpoints \(L=0,1.12\); the two square roots exceed .93138 and .93207.

Finally let \(h=\mathrm{Cov}(q,s)/b^2\ge0,\ w_0=\theta-rs\) and \(J_0= (4/3)/.8625\). T248 §1 gives
\({\cal J}(w_0)/b^2\le J_0 T+bh/.8625\).
Since \(\mathcal J(P,s)=b^2 h-m\Lambda\), the unrounded angular-mean identity of S15 becomes
\[
 Q E\theta=a(Q-\Lambda)+bT-b^2 r h-{\cal J}(P,w_0).
\]
If \(r\ge.465\), the upper bound \(\sqrt{L(J_0 T+bh/.8625)}-rh\) on the last two terms after division by \(b^2\) is decreasing in h, by \(L\le1.547T\). Thus h can be dropped, rather than priced. Since \(Q>.916\),
\[
 Q^{-1}\le1/h_*+.75 b^2 L
\]
by \(Q\ge1-b^2[1+(1-1/K)L]\), \(K=2.847\). Combining \(y\le1-L/K,\ y\Lambda/Q\ge b^2 L/2\), and \(.75A-.5<.148\),
\[
 r\le\frac{.22}{.931}
 \left[1+\frac{.863}{.951}+
 \frac{(.22/.916)^2 J_0(.863)}{4(1/K-.148z)}\right]<.464 .
\]
This contradiction proves the stated bound on r. All estimates are analytic inequalities without a dimension split.