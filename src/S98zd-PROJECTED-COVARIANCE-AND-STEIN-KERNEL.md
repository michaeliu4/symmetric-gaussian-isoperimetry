# S98zd. Projected covariance and a curvature-only Stein kernel

Use any smooth compact Gaussian stationary hypersurface with \(H=u-b,\ A=\nabla\nu,\ \Pi=I-\nu\nu^\top,\ u=x\cdot\nu\). No smallness, convexity, sign for b or stability needed for §§1–2. All expectations are normalized Gaussian surface measure; extend A by zero on \(\nu\), put \(p_j=\operatorname{tr}A^j,\ q=p_2,\ Q=Eq,\ X=1-Q,\ S=Exx^\top,\ N=E\nu\nu^\top,\ Z=EA^2=E q\nu\nu^\top,\ T=Ex\nu^\top=EA+bN\). For a constant symmetric matrix L write
\[
 r_L=\operatorname{tr}L,\quad t_L=x^\top Lx,\quad u_L=\nu^\top Lx,\quad
 v_L=\nu^\top L\nu,\qquad A_{j,L}=\operatorname{tr}(A^j L).
\]
For a constant moment matrix M write \(M_L=\operatorname{tr}(ML)\), for example \(N_L=Ev_L\).

## 1. Covariance

The exact identity
\[
 \boxed{\ \operatorname{Cov}(q,t_L)
 = 2E p_3u_L-3 Z_L+(Q-b^2)N_L+b X T_L .\ }                   \tag{zd.1}
\]
generalizes (zb.7). Indeed \(\mathscr D t_L/2=r_L-t_L-v_L+b u_L\) and
\(\operatorname{div}_\gamma A^2=\nabla q/2\), so
\(E q(t_L-r_L)=2E(p_3u_L-A_{2,L})+bE q u_L-E qv_L\).
Now \(E q u_L=T_L-b N_L\) by integrating \(\mathscr D\nu=-q\nu\) against Lx and \(E q v_L=Z_L\) similarly. Use \(S=I-N+bT\).

In particular
\[
 E[(q-1)(t_L-r_L)]=
 L:\big[2E(p_3\,\operatorname{sym}(x\nu^\top))-3Z+(1-b^2)N\big].
\]
For \(L=I\), use \(E(q^2-q+b p_3)=E|\nabla A|^2\) by the intrinsic Simons equation; the result is
\[
 \operatorname{Cov}(q,|x|^2)=2E[H p_3-q^2+|\nabla A|^2]+b(Eu)(1-Q-b/(Eu)).
\]
Here read the last factorized term as \(b(Eu)X-b^2\) if \(Eu=0\). The claimed nonnegative dispersion lower bound from this identity requires the curvature and pressure signs and the ordinary dilation bound as in S98zb; positivity is **not** inferred for individual projections.

## 2. A local, weighted version

Define the scalar and tangential operators
\[
 \begin{split}
 J_L &=p_3(A_{1,L}+b v_L)+3(p_4 v_L-A_{4,L})
               -\tfrac32 q(qv_L-A_{2,L}),\\
 B &=p_3\Pi-3A^3+\tfrac32 q A,\quad
 C=(q-1)\Pi-2A^2+bA,\quad D=2B-A-b\Pi .
 \end{split}
\]
Then for any smooth test f,
\[
 \begin{split}
 E f p_3 u_L &= E f J_L+E \nabla f\cdot B L\nu,\\
 E f(q-1)(t_L-r_L)
 &= E f\,\big[2J_L-3A_{2,L}+(1-b^2)v_L\big]
    + E\nabla f\cdot(C Lx+D L\nu).                           \tag{zd.2}
 \end{split}
\]
In particular the averaged radial cubic \(E p_3 u_L\) in (zd.1) can be replaced exactly by \(E J_L\), involving neither x nor derivatives. The expression is signed; simply dropping its negative quartic or \(q^2\) terms would give an upper bound, not a lower bound.

To verify, use \(\operatorname{div}_\gamma A=0\) and the Codazzi identities
\[
 \operatorname{div}_\gamma A^2=\nabla q/2,\qquad
 \operatorname{div}_\gamma A^3=A\nabla q/2+\nabla p_3/3.
\]
For \(j\ge1\), the weighted divergence of \(A^j L\nu\) is
\((\operatorname{div}_\gamma A^j)\cdot L\nu+A_{j+1,L}-p_{j+1} v_L\);
that of \(A^j Lx\) has the final terms \(A_{j,L}-p_{j+1}u_L\).
For \(j=0\) interpret the field as \(\Pi L\nu\) or \(\Pi Lx\); these have weighted divergences \(A_{1,L}+b v_L-u_L\) and \(r_L-t_L-v_L+b u_L\).
Integrate \(f p_3\Pi L\nu\) by parts; use the \(j=3\) identity on \(f A^3 L\nu\), and the \(j=1\) identity on \(q f A L\nu\) to remove \(A\nabla q\). This gives the first line of (zd.2). Integrate \(f(q-1)\Pi Lx\), use the \(j=2\) identity on \(f A^2 Lx\), then the \(j=1\) identities on \(f A Lx\) and \(f A L\nu\) to remove \(q u_L,\ q v_L\), and the \(j=0\) identity on \(f\Pi L\nu\) to remove \(u_L\). This gives the second line. No spectra are divided by; repeated or zero principal curvatures present no qualification.

## 3. Exact tests at a T133 contact

For a symmetric body, apply ordinary even volume stability to \(F=Px(Px)^\top-S_P,\ S_P=PSP\), where P is an orthogonal projection. Then
\[
 0\ge-\mathcal Q(F)
   = E[(q-1)|F|^2]-2Eu_P^2+2 S_P:N+2bE(t_Pu_P)-2b S_P:T.       \tag{zd.3}
\]
For an exact reduction of the first term let \(\mathcal J(L)=2J_L-3A_{2,L}+(1-b^2)v_L\). Write \(r=\operatorname{tr}P\). Since \(|F|^2=t_P^2-2t_{S_P}+|S_P|^2\), (zd.2) yields
\[
 \begin{split}
 E[(q-1)|F|^2] ={}&-X\big[r^2-2\operatorname{tr}S_P+|S_P|^2\big]\\
    &+E[(t_P+r)\mathcal J(P)-2\mathcal J(S_P)]
       +2E(Px)\cdot(C Px+D P\nu).
 \end{split}
\]
Indeed use \(t_P^2-r^2=(t_P+r)(t_P-r)\). In particular no \(q t_P^2\) moment remains.

With a free Gaussian coordinate (as for actual dimension-free winners in T133, but not assumed for arbitrary prescribed cores) the odd form \(\mathcal Q_1(f)=E(|\nabla f|^2-qf^2)\) is nonnegative. Its matrix block on x and \(u x\) is
\[
 \begin{pmatrix}
 XI-bT-2E(p_3\operatorname{sym}(x\nu^\top))+3Z-(1-b^2)N &
 E[(b-2u)xx^\top+b u x\nu^\top+2u\Pi]\\
 *& E[u^2\Pi-uHxx^\top]
 \end{pmatrix}\succeq0.                                         \tag{zd.4}
\]
Indeed the first block uses \((\mathscr D+q)x=(q-1)x+b\nu\) with (zd.1); the other two follow by integrating
\((\mathscr D+q)(u x)=(2A-bI)(x-u\nu)\) and \(\nabla u=A(x-u\nu)\) against \(x_i\) and \(u x_i\), respectively. This block can equivalently use \(EJ_L\) for the paired cubic as in §2.

These identities are exact, including the signs of b under reversal. No finite-rank contact is asserted to be excluded by the identities alone.
