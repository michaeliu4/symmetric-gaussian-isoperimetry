# G139. Two homogeneous angular moments control Codazzi through cubic aperture .20

Work at a positive T133 maximizing knot, \(0<b\le .06454\), with the compact convex essential chamber, ordinary even volume stability, and the T131 two-node tilt of B061, T139. Assume
\[
 x=\operatorname{tr}\alpha^3\le .20\quad\text{everywhere},\qquad
 s=|A|,\quad \alpha=A/s,\quad q=s^2,\quad
 V=\operatorname{tr}\alpha^4-x^2,\quad K=|\nabla A|^2-|\nabla s|^2 .
\]
The eigenvalues \(a_i\) of \(\alpha\) are nonnegative and have sum of squares one; thus \(p=\max a_i\le x^{1/3}<.585\), \(V\le x^{4/3}-x^2<.077\). Recall \(H=u-b\), \(\delta=q-1+bsx,\ \sigma_z^2+bz\sigma_z=1,\ \sigma_z>0\). Keep \(r=7/8\) but **change** \(l\) in G136 to \(.365\). With \(D_z=d_z/Z_z\) of G136, interpolate \(M_z=\sigma_z^r(D_z-l\sigma_z^2)\) linearly at nodes \(z=j^{-1/2}\le .1\); freeze \(M(x)=M_{.1}\) for \(x\ge .1\). Put \(f=s-\sigma_x,\ P=s^{-1-r}M(x)+ls\). Here P denotes a test, not perimeter.

The spatial assertion is
\[
 \boxed{E\left[\delta sP-(.98+q)f^2
    +.065(4.24s^{1/8}+1.113s^3)V\right]\ \ge\ .001 E(K/s).}       \tag{139.1}
\]
The companion G140 supplies the scalar sign. The only stronger-than-ordinary input beyond the secant constants is the scalar bound \(0<X=1-Eq\le1.155 b\zeta,\ \zeta=E\operatorname{tr}A^3\) of T126.2, available by T129 §4 at these genuine minimizers. No spare free line or pointwise restriction on s is assumed.

## 1. Centering and the gradient terms

G136 §1's \(.998\le D_z\le1.003,\ |\Delta D/\Delta z|\le.032\) and \(\sigma_z^2\ge.9935\) give
\[
 .63\le M\le.642,\qquad |M'|\le.039.
\]
Indeed the extra derivative term has modulus at most \(.0325|rD-(2+r)l\sigma_z^2|<.006\). G136's exact centering identity
\[
 E(1+q)f=E K/s-E f^2/\sigma_x
\]
follows by integrating \(\mathscr D s=-s\delta+K/s\). Do **not** use \(K\ge|\nabla s|^2\) here. Instead write \(J=Es^3,\ m=Es\). T124.2 gives \(J\le1/(1-b/2)<1.034,\ J-m\le\sqrt{X b\zeta}\), so \(b\zeta\le.2 bJ<.01335,\ X<.0155\). Consequently
\[
 EK/s=J-m+bEqx<.0274,\qquad E(1+s)(s-1)^2=J-m+X<.030 .
\]
Since \(\sigma_x\ge .9935\), \(E(f^2/\sigma_x)\le(\sqrt{.030}+.0065)^2/.9935<.033\). By ordinary centered stability as in G136, squaring the difference of these positive terms yields
\[
 E|\nabla f|^2\ge E(1+q)f^2-\frac{[E(1+q)f]^2}{1+Eq}
 \ge E(.98+q)f^2-.014 E K/s .                                   \tag{139.2}
\]

For \(m=2,8\) now used as indices put \(\Phi_m=\operatorname{tr}\alpha^{m+2}/(m+2)\) and
\[
 N_2=2.67s^{-r}+.8541s^2,\qquad N_8=60s^{-r}+12.41s^2 .
\]
As in R167 integration of Simons against \(N_m\nabla_A\Phi_m\) gives
\[
 E\left[N_m\nabla_A^2\Phi_m(\nabla A,\nabla A)+N_m'\nabla s\cdot\nabla\Phi_m\right]
 = b E sN_m\left[\operatorname{tr}\alpha^{m+3}-x\operatorname{tr}\alpha^{m+2}\right].
\]
Under weights \(a_i^2\), the bracket is the covariance of \(a_i^m\) and \(a_i\), bounded above by \(V(.585^m-.2^m)/.385\) by the secant at \(x\). Thus the sum of the right sides is at most the V price in (139.1). The two homogeneous powers serve different purposes: the fourth moment is efficient at diffuse spectra, and the tenth supplies high-end diagonal Hessian without a large covariance price.

Integrate \(\mathscr D s\) against P. The expression for \(E[\delta sP-|\nabla f|^2]\) has integrand
\[
 W K+(P_s-1)|\nabla s|^2+(P_x+2\sigma_x')\nabla x\cdot\nabla s
       -(\sigma_x')^2|\nabla x|^2,\qquad W=W_1+W_2,\quad W_1=M s^{-2-r},\ W_2=l .
\]
Add the two Simons Hessian integrands. Put \(\epsilon=.019\). The next pointwise estimate suffices for either row of the table and both endpoints \(d=\pm e\), hence throughout \(|d|\le e\):
\[
 (1-\epsilon)K-k|\nabla s|^2+\tfrac{2d}{3}s\nabla x\cdot\nabla s+
 \sum_{m=2,8}c_m\left[s^2\nabla_A^2\Phi_m(\nabla A,\nabla A)
                    +\eta s\nabla s\cdot\nabla\Phi_m\right]\ge0 .       \tag{139.3}
\]
\[
\begin{array}{c|ccccc}
 &k&\eta&e&c_2&c_8\\\hline
 1&15/8&-7/8&.22&2.67/M&60/M\\
 2&127/73&2&.12&2.34&34
\end{array}
\]
Indeed take weights \(W_i\) with \(d_1=1.5 M'/M+3\sigma'_x/(sW),\ d_2=3\sigma'_x/(sW)\). The bounds follow from \(sW>.84,\ s^2W>.98\) by minimizing \(.63s^{j-2-r}+.365s^j\), \(j=1,2\). Also \(s|\nabla x|\le3\sqrt{V K}\), so \((\sigma_x')^2|\nabla x|^2\le .00074 K/s^2\). Since \(.015/.84+.00074/.98<.019\), we retain \(.015 E K/s\) before (139.2). This gives (139.1). As in G136 the finitely many nodal levels of the piecewise-smooth M cause no gradient terms on a set of positive measure.

## 2. A dual shift in the Codazzi block

It suffices to take the two endpoints \(M=.630,.642\) in row 1 by affinity in \(1/M\). Define
\[
 C(t)=c_2 t^2+c_8 t^8,\qquad q_t=C(t)+tC'(t),\qquad
 B(t,y)=\frac{t C(t)-y C(y)}{t-y},\qquad
 a=1-\epsilon-\sum_j a_j^2 C(a_j).
\]
Use the polynomial continuation in B. We have \(a\ge 1-\epsilon-.2 C(.585)/.585\), hence \(a\ge.035\) in row 1 and \(a\ge.54\) in row 2. Thus the terms of the symmetric Codazzi tensor with three distinct indices have positive coefficients: for each matrix pair the corresponding coefficient is \(a+B(t,y)>0\).

Fix the singleton index i in the remaining entries \(\nabla_i A_{jj}=v_j\), including \(j=i\). Write \(t=a_i,\ z=t^2,\ p_0=1-z,\ g=\nabla_i s,\ D_j=v_j-g a_j\); then \(\sum a_jD_j=0\). As in R167 §3, differentiating the normalized trace terms, the block of (139.3) equals
\[
 \sum_j (a+q_{a_j})D_j^2+2\sum_{j\ne i}(a+B(t,a_j))v_j^2
 -kg^2+2g\sum_j a_j D_j[d a_j+(\eta/2-1)C(a_j)] .
\]
In particular \(g=0\) is immediate; otherwise rescale to \(g=1\).

Use the exact value of a in the constant term and \(\sum_{j\ne i}a_jD_j=-tD_i\) in the linear term, extracting the common coefficient \(2(a+C(t))\) from the latter cross coefficients. This rewrites the block as
\[
 L+D D_i^2+2t A_0D_i+\sum_{j\ne i}
      [E_yD_j^2+2yR_yD_j+2y^2H_y],\qquad y=a_j ,
\]
where
\[
\begin{split}
 L&=2(1-\epsilon+p_0 C(t))p_0-k,\qquad D=a+q_t,\qquad E_y=3a+q_y+2B(t,y),\\
 A_0&=dt-2a-(3-\eta/2)C(t),\\
 R_y&=2[B(t,y)-C(t)]+(\eta/2-1)C(y)+dy,\\
 H_y&=B(t,y)-C(t)-p_0 C(y).
\end{split}
\]
Now this displayed block depends **affinely** on the remaining a, so it suffices to check \(a=.035\) or \(.54\) respectively, and \(a=1-\epsilon-z C(t)\), an upper bound valid in either row.

Define \(E_0=3a+2 C(t),\ Q=z E_0+p_0D,\ U=z A_0\). Subtract
\(2\lambda\sum a_j D_j=0\), choosing \(\lambda=U E_0/Q\), the exact optimizer when all the other entries are infinitesimal. Complete the individual squares. The resulting lower bound is
\[
 \frac{J_0}{Q}+\sum_{j\ne i}y^2
 \left[2H_y+\lambda^2/E_0-(R_y-\lambda)^2/E_y\right],\qquad
 J_0=LQ-zp_0 A_0^2 .
\]
The expression in brackets vanishes at \(y=0\). As \(0\le\sum_{j\ne i}y^3\le .2-t^3\), taking its minimum after division by y leaves just two polynomial signs:
\[
 J_0>0,\qquad
 \mathcal P=J_0 Q E_y+(.2-t^3)
 \left[2H_y Q^2 E_y+ U^2 E_0 E_y-(R_y Q-U E_0)^2\right]/y>0 .
\]
The division is exact as a polynomial. Both signs hold on the **whole square** \(0\le t,y\le.585\), without a split. Here are downward-rounded lower bounds on their Bernstein coefficients in degrees 22 and \((44,15)\), taking both d endpoints and both \(1/M\) endpoints whenever relevant:
\[
 \begin{array}{c|r|rr}
 \text{row}&a&J_0&\mathcal P\\\hline
 1&.035&.00304&.0000107\\
 1&1-\epsilon-z C(t)&.0853&.246\\
 2&.54&.120&.0207\\
 2&1-\epsilon-z C(t)&.124&.351
 \end{array}
\]
For direct reproduction multiply the displayed polynomials, replacing \(t^i y^j\) at entry \((k,l)\) in degree \((m,n)\) by \((117/200)^{i+j}\binom ki\binom lj/[\binom mi\binom nj]\) (and similarly for the univariate sign). All D, \(E_y\) and Q are positive even at the upper a endpoint throughout this square since \(.585^2C(.585)<1-\epsilon\). This proves (139.3) and hence (139.1).