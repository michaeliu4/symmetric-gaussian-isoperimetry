# S98zu. Angular half-density in place of Reilly

**Spectral result only.** Under S98zt (a positive maximizing T133 contact of bottom rank \(n=k+1\), \(.17\le b\le.20\), including free-line stability), let \(\lambda_{n+1}\) be the (n+1)-st odd eigenvalue of \(L=-\mathscr D\), where \(\mathscr D=\Delta_\Sigma-X\cdot\nabla_\Sigma,\ X=x-u\nu\). Counting multiplicity, one has
\[
\begin{array}{c|ccc}
 b\ \text{at most}&.18&.19&.20\\\hline
 \lambda_{n+1}\ \text{strictly exceeds}&1.49&1.44&1.40 .
\end{array}
\]
This is not itself a contact exclusion. Compared to S98zj–zq, the conjugation here starts **on the sphere** and loses only the ordinary radial tilt \(G/t=|X|^2/|x|^2\), with an exact signed potential. There is no curvature cap.

## 1. Input moments

Write \(t=|x|^2,\ T=\epsilon t=1+\epsilon(S+\ell),\ G=|X|^2,\ h=|\nabla\log p|^2\), otherwise S98zt notation. In particular \(d=n-1,\ B=b/a,\ \epsilon=a^2,\ p=au=1+\epsilon F,\ \mathcal R=|x-\nu/a|^2=S+\ell-2F\). Then
\[
 G=\mathcal R-\epsilon F^2,\qquad
 G/t=\epsilon\mathcal R-\epsilon^2(\mathcal R+F)^2/T,\qquad
 \mathscr D\log p=1-q-b/u-h.
\]
Thus \(Eh\le\Lambda\le.38\epsilon^2\) by Jensen, and \(h=|AX|^2/u^2\le G\le\mathcal R\) by convexity. By S98zt, \(B\in(1,1.04),\ b/u<.13,\ \epsilon<1/d<.04,\ S<.617,\ EF^2<.19,\ E\ell^2\le2.02 S,\ E\ell F>.32S\). Consequently
\[
 \|\ell\|_2<1.117,\quad \|F\|_2,\ \|F-\ell/4\|_2<.436,\quad
 \operatorname{Var}\mathcal R\le .74 S+.76<1.11^2,\quad \|\mathcal R\|_2<1.27 .
\]
Pair \(-\mathscr D\ell=2\ell-2B\epsilon F\) with \(\ell^3\). Using \(2F\le S+\ell\) on \(\ell>0\), \(\epsilon F_-\le1\) otherwise, we obtain
\[
 (1-.0208)E\ell^4\le(6\cdot1.27+1.04\cdot1.117)\|\ell\|_4^2,
 \qquad \|\ell\|_4<3.1.
\]

Apply the same Brendle entropy input as S98zt:
\(\operatorname{Ent}_E(g^2)\le 2E|\nabla g|^2+.367Eg^2\). For a normalized element f in the spectral span of L through \(\lambda\), this implies
\[
 \|f\|_r^2\le M(r,\lambda):=e^{.367(1-2/r)}(r-1)^\lambda,\qquad r\ge2.
\]
Indeed evolve \(e^{s L}f\) forward by the heat operator for time s, differentiating the log norm at exponent \(r(t)=1+e^{2t}\): the bound on its derivative is \(.367r'/r^2\), and the initial norm is at most \(e^{s\lambda}\). The same entropy bound for any nonnegative subsolution \(-\mathscr Dg\le 2g+H\) gives
\[
 \frac{d}{dr}\|g\|_r\le [(r-1)^{-1}+.367/r^2]\|g\|_r
                  +\|H\|_r/[2(r-1)]
\]
by testing against \(g^{r-1}\) and applying entropy to \(g^{r/2}\). This includes positive parts via the weak drift inequality.

Writing \(W_0=|A/a-\Pi|^2\), we have
\[
 \mathscr D\mathcal R/2=-\mathcal R+pW_0+2\epsilon F^2-\epsilon SF.
\]
Use the subsolution estimate first on \(g=\mathcal R+\epsilon S^2/8\) with \(H=0\), then on \(g=\ell_+\) with \(H=B\epsilon\mathcal R\), since \(2F_-\le\mathcal R\) on \(\ell\ge0\). Thus \(\|\mathcal R\|_r\le 1.272(r-1)e^{.367(1/2-1/r)}\), and
\[
 \|\mathcal R\|_8<10.3,\qquad
 \|\ell_+\|_8\le7 e^{.367\cdot.375}(1.117+.0208\cdot1.272\log7)<9.5.
\]
All odd eigenvalues exceed .80: for a normalized odd mode of eigenvalue at most 1, use \(Q_1(f)\ge0\) and \(q=1+\epsilon(W_0+2F-B-S)\), so
\(E|\nabla f|^2\ge 1-.04(1.04+.617+2\cdot.436\cdot3.61)>.80\), as \(M(4,1)<3.61\).

## 2. Pulling back the degree-three gap

Suppose the claimed gap fails for a column, and write \(\lambda\) for the corresponding threshold. Take a normalized odd f from the first n+1 odd modes so that on the unit sphere of dimension d,
\[
 g(\theta)=f(x)e^{\psi(x)},\qquad
 \theta=x/\sqrt t,\qquad e^{2\psi}=t^{d/2}e^{-t/2}u/\sqrt t
\]
has zero linear harmonic component. These are only n linear conditions; the radial projection is a diffeomorphism by convexity and \(u>0\). Then the spherical energy is at least \(3(d+2)\) times the squared norm by parity. The spherical measure times \(e^{2\psi}\) pulls back to a constant times \(u^2/t\) times the boundary Gaussian measure, and
\[
 |\nabla_{S^d}g|^2=t(|\nabla_\Sigma g|^2+(X\cdot\nabla_\Sigma g)^2/u^2)
             \le (t^2/u^2)|\nabla_\Sigma g|^2.
\]
With \([w]=Ewf^2,\ K=3(d+2)\epsilon=3[1+(2+S-B)\epsilon]\), this implies
\[
 K[1-G/t]\le E T|\nabla f+f\nabla\psi|^2.                              \tag{zu.1}
\]
Put \(c=d-1-t=-1-B-\ell,\ D_t=\operatorname{div}_\gamma X=c+1+Bp\) and \(P_f=ET f Lf\), where divergence is on the boundary. Since \(\nabla\psi=c X/(2t)+\nabla\log p/2\), the right side is exactly
\[
 P_f+\epsilon[D_t]-\tfrac12[T]+\tfrac12[qT]
 +\epsilon[ G-cD_t/2+c^2G/(4t)+ (c/2-1)X\cdot\nabla\log p
                         +.75\,t h+B T/(2p)] .
\]
Here \(ET|\nabla f|^2=P_f+\epsilon[D_t]\) and the mixed derivative is integrated by parts with the weighted divergence. The odd free-line test on \(\sqrt T f\) yields
\([qT]\le P_f+\epsilon[G/t]\). Finally,
\[
 P_f\le \lambda[T]+\operatorname{Err},\qquad
 \operatorname{Err}=\tfrac14(\lambda-.8)\epsilon^2\cdot3.1^2 M(4,\lambda).
\]
Indeed \(j=(\lambda-L)f\) satisfies \(\|j\|_2^2\le(\lambda-.8)Efj\), so the difference on the left is at most \(-\|j\|_2^2/(\lambda-.8)+\epsilon\|\ell\|_4\|f\|_4\|j\|_2\).

## 3. Signed potential and final comparisons

Set \(C=1.5\lambda-.5,\ N_0=K+1.065,\ Y=C+N_0/2\). In (zu.1) move \(K[G/t]\) to the right. Use \(BT/(2p)\le Bp/2+.065G\) and \(G/t\le\epsilon\mathcal R\). Then
\[
 C[T]+\epsilon K[\mathcal R]+1.065\epsilon[G]\le
 C+\epsilon[(C+N_0)S+Y\ell-2N_0(F-\ell/4)] .
\]
The remaining c-comparison is pointwise:
\[
 \begin{split}
 Y\ell+(1-c/2)D_t+c^2G/(4t)+(c/2-1)X\cdot\nabla\log p
 \le -2Y+1+Bp+t h/4+
       \frac{(Y+.02)^2(1+\epsilon\mathcal R)}{2(1-1.04\epsilon)} .
 \end{split}
\]
In fact \(\ell=-1-B-c\le-2-c\). For \(c\le0\), \(p\le\sqrt T\le1+\epsilon|c|/2\) so \((1-Bp)c/2\le .02|c|+.26\epsilon c^2\), while the mixed term is nonpositive by convexity. Complete the square against \(-c^2(2-G/t)/4\), using \(1/(2-G/t)\le(1+\epsilon\mathcal R)/2\). For \(c>0\), the linear term \(((1-Bp)/2-Y)c\) is nonpositive; the mixed term is at most \(c^2/4+t h/4\), the first part absorbed immediately.

Thus with \(M_4=M(4,\lambda),\ R_*=.617+1.11M_4,\ P_*=1+.436\epsilon M_4\), we obtain
\[
\begin{split}
 3\le C+1.5\operatorname{Err}+[T h]
 +\epsilon\Big[
 -2Y+(C+N_0)\cdot.617
 +\frac{(Y+.02)^2(1+\epsilon R_*)}{2(1-1.04\epsilon)}
 +1+1.56 P_*+2N_0\cdot.436 M_4+\epsilon R_*/2-2.88
 \Big] .
\end{split}                                                          \tag{zu.2}
\]
We used \(K\ge3+2.88\epsilon\) and \([\mathcal R]\le R_*,\ [p]\le P_*\). Bound
\[
 [T h]\le M(18,\lambda)[(1+.617\epsilon) H(8/63)+9.5\epsilon H(17/63)],
 \qquad H(t)=10.3^t(.38\epsilon^2)^{1-t},
\]
by Hölder and interpolation of \(\|h\|_{9/8},\|h\|_{72/55}\) between 1 and 8.

The bracket in (zu.2) is positive and increasing in \(N_0,\epsilon\) on these ranges (the linear \(-2Y\) is dominated even by \(2N_0\cdot.436 M_4\)). Use \(N_0\le3(1+1.617\epsilon)+1.065\), and the endpoint upper bounds on \(\epsilon<1/d\) from \(b\sqrt d>1\). Direct upper bounds are
\[
\begin{array}{c|c|cc|ccc|c}
 \epsilon&\lambda&M_4&M(18,\lambda)&1.5\operatorname{Err}&[T h]&
    \epsilon\text{ bracket}&\text{RHS}\\\hline
 1/31&1.49&6.18&95&.016&.319&.912&2.982\\
 1/28&1.44&5.85&82&.018&.343&.967&2.988\\
 1/26&1.40&5.60&74&.018&.363&1.005&2.986
\end{array}
\]
For exact checking, bound \(e^x,\ 0\le x\le.367\), by the sum through degree 8 plus \(2x^9/9!\); powers of positive rationals can be checked by raising both sides to the denominator. This contradicts (zu.2) throughout.
