# S98zzzb. Moving-frame scalar reduction at n=17, 16/17 paired contact

**Author sign closure, conditional on previously recorded geometric inputs and V188–189; independent checking required.** Use S98zzza, S98zr (zr.3), S98zo exactly. The same pressure and support coefficients are used on the *whole* surface. This excludes the **bottom effective rank \(n=17\)** on the positive 16/17 T133 contact only. It does not address higher ranks.

## 1. Universal fields

Take
\[
 \epsilon=a^2,\quad \alpha=.85,\quad\beta=.17,\quad\sigma=.88,\quad\rho=.17,
 \quad t=1+\epsilon S+L,\quad D=t-p^2=|X_*|^2,\quad X_*=aX,
\]
\[
 r_0=1+BL/4,\ w=r_0^{-3},\ h=p^{-2}-pw,\quad
 \theta=2(\sigma-r_0^{-2})/B,\quad z=(p/r_0^2-1/p)/2,\quad
 \mathcal W=a\nabla Z/p^2,
 \qquad \eta=\min(L_+^4,L_+).
\]
The bounds are \(1<B<1.05,\ .0585<\epsilon<.0625,\ 0<S<.656,\ p>.32,\ D\ge0\). Thus \(r_0>.75\). Put \(g=B/(2p^2)\). The additional matrix norm needed is
\(\|\Pi K^{-1}\nu\|\le1.225\). Indeed \(N\preceq(1.94/.93125)\epsilon M\). By §3 of S98zzza,
\(\|M^{-1}\Delta\|\le .07\sqrt{1.94/(.93125\cdot.497)}<.144\).
Since \(\Sigma-I=B\epsilon M-N\), also
\(\|(\Sigma-I)M^{-1}\|\le(1.10/16)\sqrt{1.82/.497}<.132\).
Consequently \(\|K^{-1}-M^{-1}\|\le .132+1.017(.144/.856)/.497<.477\), and \(\|M^{-1}-1.28 I\|<.734\).

Form (zr.3) with the parameters above, including the additive shift in \(\theta\), and use the **unshifted** \(\phi=z/(\epsilon p)\) from S98zzza in the ordinary test. As in (zr.2) the total right side is \(<.019\, E L^2\). Tapering changes none of this cost: in the radial term
\(\beta[p^2(2/\epsilon-B/p)L^2-4p^2D]\)
integrate precisely \((1-\eta')4p^2D\) by the divergence of \(p^2(L-\eta)X\), using \(\mathscr D\ell/2=-\ell+B(p-1)\). The resulting lower bound, dropping only \(2\beta B\epsilon S E pL\ge0\), is
\[
 \beta[4p^3(L-\eta) X_*\cdot\mathcal W+Bp(L-\eta)(L-2(p-1))
  +p^2\{\eta((2/\epsilon-B/p)L-2B\epsilon S/p)-4\eta'D\}].
\]
This is Lipschitz integration by parts. Either derivative convention at \(L=1\) is valid since \(\nabla L=0\) a.e. on a level set; testing \(\eta'=4\) there is conservative.

## 2. Pay the two normal columns in variable proportions

Recall \(H_0=Kx-\nu/(ap)\). The H block before splitting is bounded below in expectation by
\[
 \rho|\nabla H_0|^2+
 [(1-\rho)1.494-1+\epsilon B/p]|H_0|^2
       -a B p^2 w H_0\cdot(\nabla H_0)X_* ,
\]
by S98zzza (first use the *constant* spectral split). For an arbitrary positive Young coefficient j the last term costs
\(j p^4w^2 D|\nabla H_0|^2+\epsilon B^2|H_0|^2/(4j)\).
Denote the two surviving coefficients by
\(R=\rho-jp^4w^2 D,\ \tau=(1-\rho)1.494-1+\epsilon B/p-\epsilon B^2/(4j)\).
Require \(R,\tau>0\).

For any local numbers \(U,V\in[0,1]\), expand the normal column
\[
 (\nabla H_0)^\top\nu=\Pi K^\top\nu+\mathcal W+g X_*
\]
in fraction U of its pairing, leaving the other fraction for Young against R. Keep the column \(\Pi K^{-1}\nu\) unchanged in fraction V of its pairing, using
\(\Pi K^{-1}\nu=p X_*-ap\Pi K^{-1}H_0\)
in the other fraction. Thus the two completions cost
\[
 c|h X_*-\theta p^2\mathcal W|^2+d_0 |(1-V)\sigma p^3 K^{-\top}\mathcal W-p h KX_*|^2,
\quad c=(1-U)^2 B^2/(4R),\quad d_0=\epsilon B^2/(4\tau).
\]
Use the **exact** cross term \(K^{-1}K=I\) in the second square. The residual matrix columns cost at most
\(1.03 B U |h|\sqrt D + P|\mathcal W|\), with
\(P=B p^2(1.03 U|\theta|+1.225 V\sigma)\).

After subtracting \(.019 L^2\), a sufficient pointwise sign is
\[
 A>0,\qquad 4A E_0\ge (P+|C|\sqrt D)^2,
\]
where
\[
\begin{aligned}
 A={}&2-\alpha+(1-U)B\theta p^2-c\theta^2p^4-d_0(1-V)^2\sigma^2p^6(2.20)^2,\\
 C={}&B(p^{-2}-(1-V)\sigma p^3+B\theta/2)+4\beta p^3(L-\eta)
 -\alpha B h+2c h\theta p^2+2d_0(1-V)\sigma p^4 h+ UB(h-\theta p^2 g),\\
 E_0={}&\alpha(2/\epsilon-B/p)z^2
  -D h^2(c+d_0 p^2(2.18)^2+\alpha B^2/4) + U B g hD\\
 &+\beta Bp(L-\eta)(L-2(p-1))
 +\beta p^2[\eta((2/\epsilon-B/p)L-2B\epsilon S/p)-4\eta'D]\\
 &-.019 L^2 -1.03 B U|h|\sqrt D .
\end{aligned}
\]
Indeed the lower bound is \(A|\mathcal W|^2+C X_*\cdot\mathcal W-P|\mathcal W|+E_0\). No derivatives of j, U or V occur: only the pointwise completion depends on them.

## 3. The near-sphere quadratic, \(L\le1/2,\ p\ge .82\)

Use \(U=V=0\), so \(P=0\). In this paragraph denote \(r=r_0,\ \lambda=L_+,\ \Omega=1-\lambda^3\). Define
\[
 z_1=(1+r/p)/(2r^2),\qquad t_1=2/p+2p/(r(p+r)).
\]
The important step is to factor *before* estimating: use
\[
 z=z_1(p-r),\quad h=-t_1 z,\quad
 D=D_r-2pr^2z,\qquad D_r=\epsilon S+(1-B/2)L-(BL/4)^2.
\]
Use the last identity **only** in the taper derivative \(-4\beta p^2\eta'D\). Then \(C=C_0L+C_1z,\ E_0=G L^2+H Lz+Y z^2\) with
\[
\begin{aligned}
 C_0&=.68\Omega r^3-.22B^2(1+r+r^2),\\
 C_1&=-2B/p-(.88B-.68L\Omega)(p^2+pr+r^2)/z_1
 +t_1(.85B-2c\theta p^2-2d_0\sigma p^4),\\
 G&=.17Bp\Omega(1-B/2)-.019+
 .17p^2[(2/\epsilon-B/p)\lambda^3-2B\epsilon S\lambda^2/p-16\lambda D_r],\\
 H&=-.34Bp\Omega/z_1+5.44p^3r^2\lambda^2,\\
 Y&=.85(2/\epsilon-B/p)-D t_1^2(c+d_0 p^2(2.18)^2+.85B^2/4).
\end{aligned}
\]
In particular no derivative quotient or nonzero-amplitude assumption is required. Put \(X_0=D/(4A)\), and check
\[
 g_1=G-X_0 C_0^2>0,\quad y_1=Y-X_0 C_1^2>0,\quad
 4g_1 y_1-(|H|+2X_0|C_0 C_1|)^2>0.
\]
Here are exact elementary sign details, implemented by the first half of the accompanying rational replay. Bound \(L\in[-.37,0]\) or \([0,.5]\), \(p\in[.82,1.242]\) with \(p^2\le1.041+L\), by \(D\ge0\). On any rectangle discard if \(p_{\min}^2>1.041+L_{\max}\); use \(j=.25\) if \(p_{\min}\ge1.12\), \(j=.17\) otherwise. Bound by interval endpoints, allowing \(|\theta|\le|B\theta|\), \(\epsilon B^2/4<.01723\) and \(B(1-B/2)\ge .49875\). In G use
\[
 (2/\epsilon-B/p)\lambda^3-2B\epsilon S\lambda^2/p-16\lambda D_r
 \ \ge\ (33-1.05/p_{\min})\lambda^3-(8+.0861/p_{\min})\lambda^2-.656\lambda,
\]
and bound the cubic below by its four Bernstein coefficients on the induced \(\lambda\) interval. If not yet verified, bisect the longer side in \((L,2p)\). In 12 and 68 nonempty rectangles respectively this gives \(R>0,\tau>0\) and lower endpoints for \(A,g_1,y_1\), and the final determinant as follows:
\[
\begin{array}{c|rrrr}
L\le0&.030&.043&9.23&1.34\\
0\le L\le.50&.005&.012&1.05&.0099
\end{array}
\]
These are only two scalar variables after the analytic quadratic reduction.

## 4. The far side, \(L\ge1,\ \eta'=1\)

Take \(U=V=1,\ j=.42\); now \(A=1.15,\ R>0\) since
\(p^4 w^2D\le4(t/r^2)^3/27,\ t/r^2\le4/(4-1.041)<1.352\).
Also \(\tau>.199+.0585/p\). Write \(I=1-(p/r)^3,\ J=1-(p/r)^2\); then \(|I|\le1\) and
\(C=B(1+.15I)/p^2>0,\ P=p^2m_0\), where
\[
 0\le m_0=2.06(\sigma-r^{-2})+1.225B\sigma
 \le m=2.946-2.06/(1+.2625L)^2 .
\]
The singular column losses cancel by
\[
 I/2-.85 I^2/4-(1+.15I)^2/4.6=-(1-I)^2/4.6 .
\]
Hence \(p^2(E_0-(P+C\sqrt D)^2/4.6)\) is bounded below by
\[
\begin{aligned}
 &6.10 J^2+p^4(4.83L^2-.68D)-.019p^2L^2
 -1.082\sqrt D-.082D/(.199+.0585/p)\\
 &\hspace{12mm} -[1.103p^4 D/(1+L/4)^6+2.415 m p^2\sqrt D+p^6 m^2]/4.6 .
\end{aligned}
\]
Indeed \(I=hp^2,\ z=-J/(2p),\ d_0(2.18)^2\le.082/(.199+.0585/p)\).

For \(p\ge1\) divide by \(p^4L^2\), drop \(6.10J^2\), and use \(D\le1.041L,\ m/L<1.66,\ (L+1.041)m^2/L^2<5.7\) (the latter two decrease from \(L=1\), by \(2Lm'\le 8.24\cdot4/27 < m(1)\)). All losses sum to at most
\[
 .68\cdot1.041+.019+1.082\sqrt{1.041}+.413\cdot1.041+
 (.303+2.415\cdot1.66\sqrt{1.041}+5.7)/4.6 <4.46<4.83.
\]
For \(.32\le p\le1\), replace \(J\) by \(1-p^2/(1+L/4)^2\), \(D\) by \(d=L+1.041-p^2\), and \(\sqrt D\) by \((d+4)/4\). With \(s=1/L\), multiply by
\(s^2(.199p+.0585)(s+.25)^6(s+.2625)^4\).
This is a single polynomial on \([0,1]\times[.32,1]\); the degree-\((14,9)\) Bernstein coefficients have minimum
\(70630431219621/10240000000000000000000>6.89\cdot10^{-9}\)
by exact expansion in the replay.

## 5. Fill and close

Use V189 on \(L\le.50,\ p\le .82\), and V188 on \(.50\le L\le1\), with exactly the §1–2 taper, normal split and global centering cost, not a new choice of fields. The calculations cover all physically allowed \(p,L\). The above integrated upper bound is **strictly** smaller than \(.019 E L^2\): \(E L^2>0\) for a nonround smooth compact core (a fixed radial length gives a centered sphere, not a positive contact). The completed lower bound after charging \(.019 L^2\) is nonnegative, a contradiction.

Thus there is **no positive T133 contact of effective dimension 17 on the 16/17 chord**. No other effective dimensions or chords are claimed.

