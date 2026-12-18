# G171. A coupled directional Jacobi ellipse

This is a general contact inequality, not a new pressure classification. Use the smooth convex, Gaussian stationary, centrally symmetric, even-stable setting of V117/T149, with the same V89 regressions when invoking the last part. Write
\[
 A=d\nu,\quad s=|A|>0,\quad q=s^2,\quad u=\mathbf x\cdot\nu,\quad
 H=\operatorname{tr}A=u-b,\quad a=1/Eu,\quad p=au,\quad B=ab,\quad
 \Pi=I-\nu\nu^\top,\quad \alpha=A/s,\quad x=\operatorname{tr}\alpha^3 ,
\]
with \(b>0\), ambient extension by zero on the normal, and Gaussian area probability E. As before
\[
 M=EA,\quad Z=EA^2=Eq\nu\nu^\top,\quad D=M-bZ,\quad Q=Eq,\quad
 \Lambda=1-B-Q=b^2 L_0,\quad \Delta=1-B(1+Q),
\]
\[
 \Gamma=A^2-sx A,\quad G=|\Gamma|^2,\quad
 V_A=E|A-a\Pi|^2=da^2-1+B-\Lambda,\quad
 bT=E\operatorname{tr}A(A-a\Pi)^2 .
\]
The V117 Jacobi form is \(J(f,h)=Q_c(f,h)+2E[(f-pEf)(h-pEh)]\), where \(Q_c\) denotes the Gaussian second variation after the same centering at p. Both forms are nonnegative, \(J(1,1)=\Lambda\).

## 1. The ellipse

Let L be a **constant** real matrix of Hilbert–Schmidt norm 1, \(L:D=0\), and denote
\[
 c=L:Z,\quad l=\nu^\top L\nu,\quad g=L:A,\quad R=\operatorname{Var} g,\quad
 f=sx,\quad \mu=Ef,\quad b^2j=J(f,f).
\]
In particular \(Eg=bc\). For any \(\eta>0\) we have
\[
\boxed{\begin{split}
 (1-b\mu)c+\eta b(T-B L_0)
 &\le \sqrt{EG}\sqrt{1+2\eta[bc-a\operatorname{tr}L+a El]+\eta^2 V_A}\\
 &\quad +b\sqrt j\sqrt{\eta^2\Lambda+2R/3}+\mu R/(4\eta).
\end{split}}                                                        \tag{171.1}
\]
One may replace 1 under the first radical involving L by \(1-E|L\nu|^2-E|L^\top\nu|^2+El^2\), or by the sharper \(E|\Pi(\operatorname{sym}L)\Pi|^2\). The point of (171.1) is that the fluctuation R and the scalar Jacobi price use the **same** Hilbert norm; neither has to be paid independently of the other.

Indeed
\[
 c=E\Gamma:L+Efg,\qquad bT=E\Gamma:(A-a\Pi)+Ef(q-p+B)+a\Lambda
\]
by V117 §1. In the last formula \(Ef(q-p+B)\) denotes the expectation of the product. Thus their combination uses the Gauss functional against \(L+\eta(A-a\Pi)\), giving the first term of (171.1) by Cauchy, with either claimed tangential projection. To bound the remaining Jacobi part, put \(v=\operatorname{Var}p,\ r=\operatorname{Cov}(g,p),\ F=f-\mu p\). The V117 expansion yields exactly
\[
 E[f(g+\eta(q-p+B))]
 = -\eta Q_c(f,1)+E[F(g+\eta p)]+\mu(bc+r-\eta v).
\]
Since \(EF=0\), Cauchy in the direct sum of \(Q_c\) and twice the squared norm bounds the first two terms by
\[
 b\sqrt j\sqrt{\eta^2(\Lambda-2v)+\tfrac12(R+2\eta r+\eta^2v)}.
\]
Finally \(\eta r-\tfrac32\eta^2v\le R/6\), \(r-\eta v\le R/(4\eta)\) by \(r^2\le vR\). This proves (171.1). The preceding expression retaining r and v can also be used without either loss.

In particular with \(\mathcal E=.62 k-EG/b^2\ge0,\ k=EK/b^2\), use V129's G170 improvement \(j\le .465k+2.50\mathcal E+.25 H_*+.270\) when those hypotheses are met. In the upper bound for (171.1) divided by b, replace the first two square-root products by Young's \(P(.62 k-\mathcal E)+[\ldots]/(4P)\) and \(P'j+[\ldots]/(4P')\) with \(P\ge2.50 P'\). The negative Gauss residual then pays its entire reappearance inside j.

## 2. Paying only the projected normal slot

There is an independent way to bound R. Set
\[
 m=Es,\quad W=\alpha+x\nu\nu^\top,\quad C=EsW/m,\quad U=W-C,\quad
 N=Eq|U|^2,\quad N_\nu=Eq|U\nu|^2,
\]
\[
 T_s=Es\nu\nu^\top,\qquad S=E\nu\nu^\top .
\]
Assume \(S\preceq \delta^2 Z,\ \delta\ge1,\ z=\|Z\|_{\rm op},\ r_*=\delta z<m\) (T125 allows \(\delta^2=(1-bc_Z)^{-1}\) if \(Z\preceq c_Z M,\ bc_Z<1\)). Then, writing \(y=L:\alpha\), \(V_q=Eq(y-Eqy/Q)^2\), the following two alternatives hold:
\[
\begin{split}
 \sqrt{V_q}
 &\le \sqrt{N}\sqrt{1+\|L\|_{\rm op}^2 r_*^2/(m-r_*)^2}
      +\frac{|LM Z^{1/2}|}{m-r_*}, \\
 \sqrt{V_q}
 &\le \sqrt{N}+\sqrt z\,|LC| .
\end{split}                                                        \tag{171.2}
\]
Here and below \(|\cdot|\) on matrices denotes the Hilbert–Schmidt norm. Indeed, since \(\Pi U=\alpha-\Pi C\),
\[
 y=(\Pi U):L+C:L-\nu^\top LC\nu .
\]
Center optimally, or at \(C:L\), to conclude
\(\sqrt{V_q}\le\sqrt{N-N_\nu}+|LCZ^{1/2}|\).
This proves the second estimate. The first uses \(C(mI-T_s)=M+EsU\nu\nu^\top\). By Cauchy \(0\preceq T_s\preceq\delta Z\), so \(\|Z^{-1/2}T_s Z^{1/2}\|_{\rm op}\le \delta z\) (use the factorization \(T_s=Z^{1/2}P Z^{1/2},\ 0\preceq P\preceq\delta I\), or restrict to the range). Thus
\[
 (m-r_*)|LCZ^{1/2}|\le |LMZ^{1/2}|+
   \|L\|_{\rm op}|EsU\nu\nu^\top|\sqrt z
 \le |LMZ^{1/2}|+\|L\|_{\rm op}r_*\sqrt{N_\nu}.
\]
In the last step use \(|EsU\nu\nu^\top|^2\le N_\nu\|S\|_{\rm op}\), i.e. Cauchy on each row in its own maximizing direction. Cauchy with \((\sqrt{N-N_\nu},\sqrt{N_\nu})\) gives (171.2). The projection cost here is **not** an additive error of order \(\sqrt{N_\nu}\).

To pass to R, write \(g=s(y-Eqy/Q)+(Eqy/Q)s\), and use \(E g=bc\). Since \(E s^2(y-Eqy/Q)=0\),
\[
 |Eqy|\le (Q/m)|bc|+(\sqrt{Q\operatorname{Var}s}/m)\sqrt{V_q},\qquad
 R=Eqy^2-b^2c^2
 \le\left(\frac{\sqrt Q}{m}\sqrt{V_q}+\frac{|bc|\sqrt{\operatorname{Var}s}}m\right)^2. \tag{171.3}
\]
Indeed \(|E s(y-Eqy/Q)|\le\sqrt{\operatorname{Var}s/Q}\sqrt{V_q}\) by subtracting \(m s/Q\) from 1 in this pairing.

## 3. A maximizing direction without commutation

Assume now \(D\succeq\rho I>0,\ \Lambda>0\), and take the positive maximizing L of T149, \(t=\operatorname{tr}(LDL^\top)/\rho\). In particular \(c\ge\sqrt{\rho t\,\Lambda/(b\Delta)}\) and
\[
 LD=\lambda^{-1}(Z-\sigma D),\qquad \lambda=c/(\rho t),\qquad
 \sigma=Q/\operatorname{tr}D=aQ/\Delta .
\]
This is immediate from equality in the D-weighted Cauchy bound after subtracting \(\sigma D\). In particular LD, LZ and LM are all symmetric even if L is not:
\[
 LZ=\sigma LD+\lambda L D L^\top,\qquad
 LM=((1+b\sigma)I+b\lambda L)LD .
\]
With \(Z\preceq n_* D,\ d_+=\|D\|_{\rm op}\), this yields
\[
 |LM Z^{1/2}|\le (1+b\sigma+b\lambda\|L\|_{\rm op})
  \sqrt{n_*\{\rho^3+\rho(d_+^2+\rho d_++\rho^2)(t-1)\}} . \tag{171.4}
\]
Indeed \(L D Z D L^\top\preceq n_* L D^3 L^\top\), and the chord for the cube on \([\rho,d_+]\) gives (171.4). At \(t=1\), \(L(D-\rho I)=0\); the symmetry of LD then implies that L is symmetric, supported on the bottom eigenspace of D, and commutes with Z. Consequently the prefactor in (171.4) can be replaced there by \(1+b n_*\). A second option valid at any t is
\[
 |LMZ^{1/2}|\le\sqrt z\,[(1+b\sigma)\sqrt{\rho^2+\rho(d_++\rho)(t-1)}+bc],
\]
by \(|L D L^\top|\le \operatorname{tr}(L D L^\top)\) and the chord for the square. These identities require no diagonalization of the normal and tangent averages together.