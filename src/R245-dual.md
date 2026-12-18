# R245-dual. Removing the upper-support drift by signed convexity

Optional variant for T239 and T239a only, **not** an additional gain and not needed if using S-OPTION-03. Use exactly the S99z,V247 hypotheses and field at T133 positive contacts \(k=9,10,\ 10\le d\le k+2\), with R333–337. This is an alternative fixed rational sign proof. Its purpose is to avoid splitting along the positive-part drift or adding a separate plane on the parallel normal component. It does not remove the exact computational part of the comparison.

## 1. Drop just one square

Use V246 notation. Here \(.25\le L\le1.60,\ p\ge1.18,\ 1.022\le B\le1.191\), 
\[
\begin{gathered}
 \alpha=.85,\ \beta=.16,\ \sigma=.90,\ R=.17,\ c_0=.021,\quad
 \eta=L^4/1.60^3,\ I=(B/.34098)^2,\ \tau=.39108I+B/p,\quad
 \lambda=.85,\ i=2.223,\ m=1.050 .
\end{gathered}
\]
Take the adverse one-sided taper slope and omit any favorable drift derivative at 1.60. As usual the \(1/\epsilon\) terms have nonnegative coefficients, and we lower by \(I\). For \(r=1+BL/4,\ x=(r-p)_+\), the drift (246.1) vanishes identically on \(L\le.60\) since \(r\le1.17865\). Else it is bounded below by
\[
 -\lambda BxD+\lambda x^2(LI-B(p-1))
 \ \ge\ -{\lambda (.34098)^2\over4-(.34098)^2}\,{D^2\over L}.
\]
Indeed \(W\cdot X\ge-BD/(2p^2)\) by convexity, and for \(x>0\) use \(p-1\le BL/4\). This replaces the drift by \(-eD\) with e as in the next table since \(D\le L-.1624\) and the fraction is \(<.02545\). All other appearances of \(\lambda\) below are therefore suppressed. This is a pointwise lower comparison, not a modification of the global test.

For the two chords at either side of \(B=1.068\) use
\[
 \Delta=.230+\min\{.9(B-1.068),-1.8(B-1.068)\},
 \qquad 0\le D\le D_+=1+\Delta+L-p^2 .
\]
Below 1.0658 the increasing V247 §2/V248 bound \(17.5(.3159-.322843/B)\) applies (since .018133>.017·1.0658), with endpoint \(<.22731\) and derivative \(>4\). From 1.0658 to 1.069 use R337 and \(D_*<.228\) (k=10 has the stronger .217 bound). Above 1.069 the convex upper \((11+B)(.34098/B)^2-1\) lies below this line at both ends. Substitute \(D_*=D+p^2-1-L\) at both endpoints.

## 2. Two-column comparison without a support-plane coefficient

In each interval \([l,h]\) write \(\ell=L-l\). In V246a use \(t=c=0\) and local witnesses \(r_1,s=s_1,d'=d_{\rm aux},f\) below; \(v\) is used only for the chart, and e is the debit of §1.
\[
\begin{array}{c|ccccc|c}
 [l,h]&r_1&s&d'&f&v&e\\\hline
 [.25,.60]&.76+.04\ell&.02&.48&0&1.24&0\\
 [.60,.80]&.78-.05\ell&.03&.44&0&1.40&.0205\\
 [.80,1.15]&.84-.35\ell&.047&.405&1.05\ell&1.45&.022\\
 [1.15,1.60]&.67-1.30\ell&.048&.33&.43+2.10\ell&1.60&.023
\end{array}
\]

Put \(y=1-p^3/r^3,\ g=B/(2p^2),\ c_p=pg,\ H=R+f,\ w=(.90-r^{-2})p^2,\ U=W+gX,\ n=(w-R)W-(R+y)gX,\ b_t=(y-1)U,\ \omega=r_1-.45Bp^3\). Use the matrices and vectors
\[
 M=\begin{pmatrix}\tau&r_1\\r_1&d'\end{pmatrix},\quad
 u=(c_p,-s),\quad u^\perp=(s,c_p),\quad a=p^2\det M,\quad
 J_j=j a-Dp^2u^\top \mathrm{adj}(M)u,\quad
 P_j=p^2\big[j\,\mathrm{adj}(M)-D u^\perp (u^\perp)^\top\big].
\]
Thus \((M-Duu^\top/j)^{-1}=P_j/J_j\). At \(D_+\) the second diagonal entry for \(j=R,H\) is positive since \(d'\ge.33,\ s\le.048,\ D_+\le1.438\). A test \(J_R>0\) there therefore suffices for both matrices on the chord.

Set \(E_b=E|_{\lambda=0}+.85g^2y^2D-fm^2\) with E from V246 §2. Define
\[
 A_0=1.32,\qquad C_0=(1+R)B/p^2+.30gy+.64p^3(L-\eta)-2(r_1+s),\qquad
 E_t=E_b+D[g^2(R+2y-.85y^2)-e].
\]
Use the form
\[
 A'|W|^2+C'W\cdot X+E'
 =A_0|W|^2+C_0 W\cdot X+E_t
                +\mathcal T/J_R+\mathcal N/J_H ,
\]
where for \(\mathbf v=(-ByU/2,\ psU-id'W/2)\) we have \(\mathcal T=-\mathbf v^\top P_R\mathbf v\) with ambient dot products, and
\[
\begin{aligned}
 \mathcal N={}&-a|n|^2+2Dp^2c_p(c_p d'+s r_1)n\cdot b_t-Dp^2 c_p^2(Hd'-Ds^2)|b_t|^2\\
 &+2p\omega\left[c_p(Hr_1+D s c_p)b_t-(r_1 c_p+s\tau)n\right]\cdot X
             -(H\tau-Dc_p^2)\omega^2 .
\end{aligned}
\]
To verify the normal term, the V248 normal inverse debit including the prior completion is
\[
 -|n|^2/H-\frac1{J_H}\left(V-u(n\cdot X)/H\right)^\top P_H
                          \left(V-u(n\cdot X)/H\right),\qquad
 V=(c_p b_t\cdot X,\omega/p).
\]
As in R244-high, use Cauchy on the **whole squared homogeneous part** of this last vector (positive form \(P_H\)), not on either cross term. That is, replace the Gram matrix of \(n\cdot X,b_t\cdot X\) by D times the Gram matrix of \(n,b_t\) only in that part. Expand, retaining the signed \(\omega\) term. This yields the indicated lower bound.

By V246a's scaled chord principle the upper endpoint needs \(A'>0,\ 4A'E'-D C'^2>0\). At zero use \(E_b(0)a-\omega^2\tau>0\), since \(\omega/p\) is the only remaining normal linear half-coefficient, and the scaled tangent variables vanish. The witnesses are identical at the two endpoints. The test applies at a physical \(D=0\) as well.

## 3. Exact replay

Use R244-high §3's four polynomial signs verbatim with \(J_R,J_H,A',C',E'\) as just defined and \(q=p^2r^3\):
\[
 J_R,\qquad q^2(E_b(0)a-\omega^2\tau)/(p r^2),\qquad
 q^2J_RJ_H A',\qquad q^4J_RJ_H(4A'E'-D C'^2).
\]
The determinant is expanded by polarization: diag divides the two homogeneous pole contributions exactly, and linm is the bilinear cross. Coefficients correspond to \(|W|^2,W\cdot X,1\) in the indicated order, with each form multiplied by \(q^2\). On each of the four rows and each B arm put
\[
 p=1.18+z\left(\frac{v^2+1+\Delta+L}{2v}-1.18\right),\quad z\in[0,1].
\]
This is the elementary tangent upper to \(\sqrt{1+\Delta+L}\), as in R244-high. R245-dual.py uses exactly that substitution on the entire product, with no conclusions from unphysical parts. Its eight output rows are normalized least tensor Bernstein coefficients in \(10^{-8}\) units rounded down. Python + SymPy, no arguments, assertions on. The least of all four columns is \(683622\).