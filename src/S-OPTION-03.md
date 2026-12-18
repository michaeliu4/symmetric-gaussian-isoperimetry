# S-OPTION-03. Keep both components of the shifted normal column

**Optional substitute only for T239 and T239a in S99z.** This is a local sign at the positive T133 dimension-free maximizing contact for \(k=9,10,\ 10\le d\le k+2\), with the same smooth convex core, spare-line stability, and global field as S99z. We use its stronger R335–337 bounds, including the full shifted norm from R336. No other strip is changed. A finite polynomial check remains; the simplification is to three fixed laws, not a claim that all coefficient calculations have been removed.

## 1. One normal column, two components

Take the region \(.25\le L\le1.60,\ p\ge1.18\). Use V246 §§1–3 notation and exactly the S99z choices
\[
 \alpha=.85,\quad \beta=.16,\quad \sigma=.90,\quad R=.17,\quad
 \eta=L^4/1.60^3,\quad \lambda=.85,\quad c_0=.021 .
\]
At 1.60 use the adverse left derivative of the taper and omit the nonnegative contribution from the right derivative of the drift multiplier. As in S99z, the debit \(c_0\) is the **same one** used across the partition. We have
\[
\begin{gathered}
 1.022\le B\le1.191,\quad
 I=(B/.34098)^2\le1/\epsilon,\quad
 D_*\le.228,\quad D=1+D_*+L-p^2,\\
 \operatorname{sym}K\succeq I_{\rm mat}/i,\quad i=2.223,\qquad
 \|K-\kappa I_{\rm mat}\|\le m,\quad \kappa=1.375,\quad m=1.050 .
\end{gathered}
\]
For k=10 shift R336's center by .025. Use V246's \(A,C,E\) with \(I\) replacing \(1/\epsilon\) and \(\tau=.39108 I+B/p\), legitimate since the coefficients of \(1/\epsilon\) in E are nonnegative and \(.83(1.676)-1=.39108\). Write \(D_*=D+p^2-1-L\) also on extended pressure endpoints.

With V246's \(X=a\Pi y,\ P=aH_0,\ N=(\nabla H_0)^\top\nu,\ T=KX,\ U=W+gX\), decompose the **same** shifted column into its two orthogonal components:
\[
 (K^\top-\kappa I_{\rm mat})\nu=(N-U)+z_\nu\nu,\qquad
 pz_\nu=P\cdot\nu-X\cdot(N-U)+1/p-\kappa p.
\]
The second identity follows from \(P+\nu/p=T+pK\nu\). For \(f\ge0,\ \chi\in\mathbb R,\ \xi=f\chi/p\), the following can be added to the lower bound:
\[
 f(|N-U|^2-m^2)+
 2\xi[P\cdot\nu-X\cdot(N-U)+1/p-\kappa p]-f\chi^2\le0 .
\]
Indeed the expression is \(f(\|(K^\top-\kappa I_{\rm mat})\nu\|^2-m^2-(z_\nu-\chi)^2)\). Thus a scalar support plane on the parallel component costs no second use of the shifted norm. Also add \(-\delta(W\cdot X+gD)\le0\) for \(\delta\ge0\) by convexity, as in T239 §1.

## 2. The endpoint forms

Use V246 §3 witnesses \(r_1,s_1=s,d_{\rm aux}=d'>0,t=c=0\), with the preceding replacements for V246a's projected pressure penalty. Define
\[
 M=\begin{pmatrix}\tau&r_1\\r_1&d'\end{pmatrix},\quad
 J=\det M,\quad \mathcal A=\operatorname{adj} M,\quad u=(c_p,-s)^\top,\quad c_p=B/(2p),
\]
\[
 Q_j=jJ-Du^\top\mathcal A u,\qquad
 P_j=j\mathcal A-Du^\perp (u^\perp)^\top,\qquad u^\perp=(s,c_p)^\top .
\]
Then \((M-Duu^\top/j)^{-1}=P_j/Q_j\). Let \(H=R+f,\ w_f=w+f,\ Z_0=\psi-fg-\xi\). Set \(Y_0=1-p^3/r^3\) and
\[
\begin{array}{ll}
 T_w=(-BY_0/2,\ ps-id'/2),&T_x=(-BY_0g/2,\ s c_p),\\
 n=(c_pY_0,-s),& k_0=(\xi,\ r_1/p-.45Bp^2),\qquad
 k=k_0+D(c_pY_0g,-sg).
\end{array}
\]
Use the base quantities
\[
\begin{aligned}
 A_b&=A+f,\\
 C_b&=C+2fg+2\xi-2(s+r_1)-\delta,\\
 E_b&=E+f(g^2D-m^2)+2\xi(gD+1/p-\kappa p)-f\chi^2-\delta gD .
\end{aligned}
\]
In bilinear expressions below, \(vMu\) means \(v^\top Mu\). The tangent and normal debits are
\[
 (A_t,C_t,E_t)=(T_w P_R T_w,\,2T_w P_R T_x,\,D T_xP_R T_x)/Q_R,
\]
\[
\begin{aligned}
 Q_H A_n &=D nP_H n-2D w_f n\mathcal A u+w_f^2J,\\
 Q_H C_n &=2(nP_H k-w_f k\mathcal A u+D Z_0 n\mathcal A u-w_f Z_0J),\\
 Q_H E_n &=kP_H k+2D Z_0 k\mathcal A u+D Z_0^2J .
\end{aligned}
\]
To see this directly in V246a, the new plane changes the linear coefficient of N by \(-2\xi X\), and of P by \(2\xi\nu\). Thus \(N_w=n-w_f u/H,\ N_x=k+D Z_0u/H\), the prior square contributes \((w_f^2,-2w_f Z_0,D Z_0^2)/H\) to the debits, and \(P_H u=H\mathcal A u\) gives the displayed cancellation.

At \(D=D_+=1.228+L-p^2\), write \((A',C',E')=(A_b,C_b,E_b)-(A_t,C_t,E_t)-(A_n,C_n,E_n)\). Test
\[
 Q_R>0,\quad A'>0,\quad 4A'E'-D(C')^2>0.
\]
On the physical domain \(D_+\ge0\). To see that \(Q_R>0\) implies \(M-D_+uu^\top/R\succ0\), its second diagonal entry \(d'-D_+s^2/R\) is positive: row 0 below has \(d'\ge.448,\ |s|<.04,\ D_+<.59\), row 1 has \(d'\ge.3025,\ |s|\le.065,\ D_+<1.436\), and row 2 has \(d'=.55,\ |s|=.18,\ D_+\le1.138\). Positivity therefore holds at the upper endpoint and persists at every smaller D and for \(H\ge R\). At zero test \(E_b(0)J-k_0\mathcal A k_0>0\). This controls the remaining normal variables at \(D=0\) under V246a's scaling and suffices at a physical zero as well. The chord principle of V246a applies unchanged: the new normal linear term is constant in D under its scaling and all other new terms are affine. No interpolation of already minimized Schur entries is needed.

## 3. Three laws

Put \(h_0=p-1.18,\ v=L-.70,\ z_0=B-1.065\).
Use the following closed regions, in order:
\[
\begin{array}{c|cc}
 &p&L\\\hline
0&[1.18,1.30]&[.25,.75]\\
1&[1.18,1.30]&[.75,1.60]\\
2&[1.30,1.682]&[p^2-1.228,1.60].
\end{array}
\]
Here \(p^2\le2.828<1.682^2\). In each row use **one** list \((r_1,s,d',f,\chi,\delta)\) at both pressure endpoints:
\[
\begin{array}{c|l}
0 & (.765+.113h_0+.074v+.473z_0,\quad
 -.006+.008h_0+.071v,\quad .453+.063h_0-.093v,\quad0,0,0)\\
1 & (.824-.193h_0+.545z_0,\quad
 .027+.183h_0-.102v,\quad .415-.125v,\quad
 .916(L-.65)^2+.288h_0,\quad -.219,\quad 1.013(L-.75))\\
2 & (1.43-.72L,\quad .18,\quad .55,\quad 1.75(L-.50)^2,\quad -.42,\quad 0).
\end{array}
\]
In particular all nonnegative witnesses have the required signs. None of these local estimates is differentiated.

## 4. Exact test

Let \(q=p^2 r^3\), \(V=p q^2(p^3 Q_R)\) in row 0, and \(V=p q^2(p^3 Q_R)(p^3 Q_H)\) in rows 1–2. The four tested polynomials are
\[
 p^3 Q_R,\quad p^3q^2(E_b(0)J-k_0\mathcal A k_0),\quad
 V A',\quad V^2(4A'E'-D(C')^2).
\]
In the code the auxiliary adjugate, determinant and vector are \(p\mathcal A,pJ,pu\); the matrix and determinant factors are \(p^2P_j,p^3Q_j\); and the four column vectors are \(q T_w,q T_x,q n,pq k\). For exact multiplication the exponent tuple \((i,j,k)\) is encoded as \(i+256j+65536k\); before multiplication the component degrees are below 120, so even the quadratic product times D has no carry.

Test both \(x=0\) and \(x=r-p\) in V246's drift. Apply the ordinary Bernstein substitution of S-OPTION-01 §3 across the full B interval. In row 0 split p at 1.215; on the upper part write \(L=(1-u)(p^2-1.228)+.75u\), \(u\in[0,1]\). This may add a narrow extra region where \(L<.25\), used only for polynomial testing. In row 1 use the full box except for the last sign, split at \(L=.95,1.20\). In row 2 write \(L=(1-u)(p^2-1.228)+1.60u\), splitting only the last sign with \(x=0\) at \(u=.5\). A reversed or unphysical portion of any segment requires no geometric assertion.

S-OPTION-03.py (Python 3 + SymPy, no arguments, assertions enabled) and its output give 37 fixed tensor signs, 646,648 coefficients, normalized minima at least .119805945, .417686963, .062039543, .004348209 in column order. This removes both T239/a adaptive searches in an alternative calculation, not their dependence on the near-core structural estimates or the need to verify exact numerical signs.