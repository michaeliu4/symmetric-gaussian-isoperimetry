# S-OPTION-02. A single tangent plane and two independent variance squares on the negative strip

**Optional substitute only for S99y §2 and S99ya.py at the B247 hypotheses.** The old proof is unchanged. This version uses the strengthened B247 pressure and matrix inputs through R337, not just the weaker standalone S99y assumptions. The geometric idea is to keep a fixed fraction of the radial column's quadratic cost, then use the same inverse-column correction and normal variance simultaneously everywhere. No varying witnesses, pointwise optimizers, or choice between two different quadratic comparisons are required. A polynomial sign calculation remains.

Use the same positive T133 dimension-free contact, spare line and nonround essential core with \(k=9,10,\ 10\le d\le k+2\), and the **same** field, signed drift, and one centering debit of S99z. Here \(B=b/a,\ \epsilon=a^2,\ L=\epsilon(|y|^2-E|y|^2),\ p=au,\ X=a\Pi y,\ D=|X|^2=1+D_*+L-p^2,\ r=1+BL/4\), and \(x=(r-p)_+\). We need only \(L\le-.16\). Then \(\eta=0,\ \lambda=.85\). Write
\[
 \alpha=.85,\quad \beta=.16,\quad \sigma=.90,\quad
 i=2.223,\quad \kappa=1.375,\quad m=1.050 .
\]
We have \(\operatorname{sym}K\succeq I/i,\ \|K-\kappa I\|\le m\) by R335–6 (at k=10 shift the center by .025), \(1.022\le B\le1.191,\ .347\le p\le1.04\). The upper p bound follows from \(D_*<.228\).

## 1. One Young coefficient and one pressure chord

Use
\[
 \Delta=.228-.65(B-1.069)_+,\qquad
 D_+=1+\Delta+L-p^2,\qquad R=.17-\frac{.402D_+}{1+3D_+},\qquad d_0=.082.
\]
Here \(D_*\le\Delta\) by S99z §1: at \(B=1.069\) the upper bound \((11+B)(.34098/B)^2-1\) is below .22794 and thereafter its derivative is below \(-1.59\). Hence \(0\le D\le D_+\). Use \(j=.245\) in S99y's Young split everywhere. The gradient coefficient \(.17-jp^4D/r^6\) is at least R: maximizing over \(p^2\) and then increasing L gives
\[
 j p^4(1+3D_+)/r^6
  \le \tfrac49 j(1.228+L+1/3)^3/(1+.29775 L)^6
  \le\tfrac49 j(1.068+1/3)^3/(1-.29775(.16))^6 <.402 .
\]
The monotonicity follows from \(1+.29775L>.5955(1.228+L+1/3)\). For the odd-field payment use
\[
 d_0>.02908/(.39108+.0874/1.04-.02908/j).
\]
As in S99y the **whole** square is first paid at this upper cost.

## 2. Retain a tangent square as well as a shifted supporting plane

Use V246 §§1–2, or S-OPTION-01 §§1–2 for the initial completions. Write
\[
 h=p^{-2}-p/r^3,\quad g=B/(2p^2),\quad w=(\sigma-r^{-2})p^2,\quad
 \psi=Bh/2,\quad z=(p/r^2-1/p)/2,\qquad e=(B/.341)^2 .
\]
As in S-OPTION-01 one may lower \(1/\epsilon\) to e in the constant term: at \(x>0\) one has \(z^2\ge x^2\), and \(L>-1.228\). In the fixed odd-field payment \(-d_0|\sigma p^3 Z-ph T|^2\), take \(T=KX,\ Z=K^{-\top}W\), hence \(Z\cdot T=W\cdot X\). Use S99y §2's inverse rebate for
\[
 \mu=-.035L p^4,\quad
 \delta=d_0p^2h^2+\mu^2/(d_0\sigma^2p^6),\qquad
 v=-2L^3,\quad t=v+\delta,\qquad s=\frac{2.5(r-p)^2}{p^2}.
\]
In detail, for \(k_d=d_0\sigma^2p^6\), \(Z\cdot W\ge |Z|^2/i\) implies
\[
 -k_d|Z|^2\ge -k_di^2|W|^2+2\mu(i W\cdot T-W\cdot X)-(\mu^2/k_d)|T|^2.
\]
Now insert the two nonpositive quantities
\[
 t(|T-\kappa X|^2-m^2D),\qquad
 s(|N-W-gX|^2-m^2),\qquad N=(\nabla H_0)^\top\nu .
\]
They are nonpositive by the same shifted ball, since \(N-W-gX=\Pi K^\top\nu\). Unlike the constrained-column route V244, we may now **drop** the favorable term \(v(\nu\cdot T)^2\), leaving two independent squares. Set \(Y=\Pi T\). The tangent completion uses
\[
 \frac R D |Y-p(W+gX)|^2+v|Y|^2-2\kappa tX\cdot Y+
 t(\kappa^2-m^2)D+2i\mu W\cdot Y-2\mu W\cdot X.
\]
This comes from \((\Pi\nabla H_0)X=Y-p(W+gX)\), \(-\delta|T|^2\), the inverse rebate and the first inserted expression. The normal completion uses \(R|N|^2+2(\psi X-wW)\cdot N+s(|N-W-gX|^2-m^2)\).

## 3. The two endpoints

Use the following scalar auxiliaries (subscripts here do not denote derivatives):
\[
\begin{aligned}
 S&=R+s,\quad U=R+Dv,\quad a_1=R-w,\quad b_1=vp+i\mu,\quad
 c_1=\psi-sg,\quad j_1=\kappa t-vpg,\\
 A_0&=2-\alpha+R-d_0\sigma^2 i^2 p^6+vp^2+2i\mu p,\\
 C_0&=B(p^{-2}-\sigma p^3+\sigma-r^{-2})+4\beta p^3L+.30\psi
       +2d_0\sigma p^4h+1.70xp^2-2p j_1+2\mu(ipg-1),\\
 E_*&=\alpha[(2e-B/p)z^2+(eL-B(p-1))x^2]-.021L^2+\beta BpL(L-2(p-1))-sm^2,\\
 E_0&=E_*+D\{sg^2-\alpha\psi^2+t[(\kappa-pg)^2-m^2]-\delta(pg)^2\}.
\end{aligned}
\]
The lower form after completing is
\[
 A_0 |W|^2+C_0 W\cdot X+E_0
   -|a_1W+c_1X|^2/S -D|b_1 W-j_1 X|^2/U .
\]
Indeed in the normal completion use \(w+s=S-a_1\); in the tangent completion translate by \(p(W+gX)\). The resulting \(.30\psi\) in \(C_0\) is \((2-2\alpha)\psi\). At fixed \(L,p,B\) write \(X=\sqrt D X_0,\ W=\sqrt D W_0\). This form is concave in D, since its only nonlinear factor is \(-D^2/(R+Dv)\), whose second derivative is \(-2R^2/(R+Dv)^3\). Every local multiplier uses \(D_+\) or quantities independent of D. At zero the lower expression is \(E_*\), also sufficient if \(D=0\) physically, since \(W=0\) there. At \(D=D_+\) test
\[
\begin{aligned}
 G&=U(SA_0-a_1^2)-DSb_1^2,\\
 H&=4GE_0-D\left\{SU C_0^2+4U(A_0 c_1^2-C_0a_1c_1)
 +4SD(A_0 j_1^2+C_0b_1j_1)-4D(a_1j_1+b_1c_1)^2\right\}.
\end{aligned}
\]
Thus \(G>0,\ H>0\) suffice: they are the leading coefficient and the fourfold determinant, respectively, multiplied by \(SU>0\).

## 4. Finite signs and scope

In S-OPTION-02.py the three polynomials are
\[
 p^3 r^4 E_*,\qquad (1+3D_+)^2p^2r^4 G,\qquad
 (1+3D_+)^2p^8r^{16}H .
\]
Divide the B interval at 1.069 and write \(L=(1-u)(p^2-1-\Delta)-.16u,\ 0\le u\le1\). This covers the physical region. Extra points where the segment reverses impose only extra polynomial checks. The only branch left is x: take \(x=r-p\) for \(p\le.815\), since \(r-p\ge 1+.29775(p^2-1.228)-p>0\); check **both** \(x=r-p\) and \(x=0\) on the remaining supports. In particular s always uses \((r-p)^2\), not the square of its positive part. Apply the S-OPTION-01 §3 binomial substitution on the three coordinates \(u,p,B\), with p endpoints \(.347,.815,.880,.921,.960,1.040\). The least normalized coefficients in order are at least \(.000143779,.000231287,.000000750\). All regions use the identical formulas, without selecting witnesses by a numerical search.

The included Python 3 + SymPy replay with assertions (no arguments) gives the exact integer floors in \(10^{-9}\) units over 18 charts, maximal tridegree \((28,68,49)\). This replaces S99ya's 20,812 adaptive leaves by a uniform geometric calculation with 54 fixed tensor signs, but they involve 1,396,459 scalar coefficients. It does **not** remove exact computation or prove a new exclusion on its own.