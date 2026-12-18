# T149. A two-direction fidelity test for the calibrated angular price

**Scope.** This is a general geometric strengthening of the T146 directional method, not an assertion of any new completed pressure range. Use its smooth compact convex centrally symmetric setting, \(H=u-b\), \(a=1/Eu,\ p=au,\ z=aH/s,\ B=ab,\ \lambda^2=d a^2,\ d=\dim\Sigma\). Use E for Gaussian perimeter mean. Let
\[
 A=d\nu,\ s=|A|>0,\ \alpha=A/s,\ x=\operatorname{tr}\alpha^3,\ q=s^2,\ Q=Eq,\quad
 \Gamma=A^2-sxA,\quad G=|\Gamma|^2,\quad
 Y=z\alpha-a\Pi,\qquad \Pi=I-\nu\nu^\top .
\]
Here Y is a tensor, not a normal integral. Put
\(M=EA,\ Z=EA^2,\ D=M-bZ\succeq d_* b I>0,\ \Lambda=1-Q-B,\ L_0=\Lambda/b^2,\ y_0=a/b,\ \Delta=1-B(1+Q)\).
Thus \(D\) and M are ambient positive definite and \(\operatorname{tr}D=\Delta/a\). Suppose \(\Lambda>0\); otherwise there is no price to pay. We use V89's bound \(\Lambda\le b\Delta\sup_{L:D=0}(L:Z)^2/\operatorname{tr}(LDL^\top)\). All ambient tests have Hilbert–Schmidt norm. Choose a maximizing L with \(|L|=1,\ c=L:Z>0\), and put \(t=\operatorname{tr}(LDL^\top)/(d_* b)\ge1,\ y=L:\alpha\). Thus
\[
                     c\ge b\sqrt{d_* t L_0/\Delta}.
\]

## 1. A trace reward invisible to the radial derivative

We have
\[
 Y:\alpha=0,\quad |Y|^2=\lambda^2-z^2,\quad
 E q|Y|^2=Q\lambda^2-(1-B)^2-\operatorname{Var}p .
\]
Since \(Y=(A-a\Pi)-(s-z)\alpha\), the unweighted \(E|Y|^2\le E|A-a\Pi|^2\le2y_0-1\) does follow by S80 and \(y_0\in[.5,1]\), as in V107.

In particular \(\Gamma:Y=\Gamma:(A-a\Pi)=q(xz-a)\ge0\) by moment Cauchy. Let
\[
 T=E\operatorname{tr}A(A-aI)^2/b,\quad
 {\cal J}(f,g)=E[\nabla f\cdot\nabla g+(1-q)fg]-B Ef Eg,\qquad j={\cal J}(sx,sx)/b^2.
\]
The idea of the unweighted T projection using \({\cal J}\) is Variations'. The trace reward satisfies
\[
 \frac1b E\Gamma:Y\ \ge\ T_*=T-b\sqrt{L_0 j}-B L_0 .
\]
Indeed \(bT=E\Gamma:Y+E(sx-a)(q-p+B)\). Since \({\cal J}=Q_c+2E(f-pEf)(g-pEg)\), where \(Q_c\) is ordinary stability on these centered functions, \({\cal J}(1,1)=\Lambda\) and
\[
 E f(q-p+B)=-Q_c(f,1)-E(f-pEf)(1-p)-\operatorname{Var}(p)\,Ef
       \le\sqrt{\Lambda {\cal J}(f,f)}
\]
for \(Ef\ge0\). Use \(f=sx\). For reference the Simons ground identity yields \(b^2 j\le1.08 EK+b Es^3 x^3\) since \(9(\operatorname{tr}\alpha^4-x^2)-x^2\le9x^{4/3}-10x^2\le1.08\).

## 2. Why this second direction costs less than an arbitrary test

The ratio below exploits both orthogonality to \(\alpha\) and vanishing trace against D. Exact polarization gives
\[
 E q\, L:Y=[b(1-B)+a] c-aQ \operatorname{tr}L+
        E[(p-1)sy].
\]
By S80/dilation \(\operatorname{Var}p\le\Lambda/2\). Moreover
\[
 -a\operatorname{tr}L=\frac{a}{d_* b} L:(D-d_* b I)
 \le\sqrt{(t-1)\,[y_0\Delta/d_*-\lambda^2-a^2]}.
\]
This is Cauchy with the positive semidefinite matrix \(D-d_* b I\); no simultaneous diagonalization is needed. In particular, with \(R_q=Eq y^2\),
\[
 E q\,L:Y\le r_q=[b(1-B)+a] c+
 Q\sqrt{(t-1)\,[y_0\Delta/d_*-\lambda^2-a^2]}+
 \sqrt{\Lambda R_q/2}.
\]
The cross price is thus small at the lowest possible t. If needed, when \(D\succeq(1-\rho)M,\ \rho<1\), one has \(c^2\le d_* b t\,E\operatorname{tr}A^3/(1-\rho)\) by Cauchy.

## 3. Inserting the second direction

Use any T146 reset \(\chi,S,\ g=\chi S,\ \tau=Esg/Es,\ h=x-\chi\).
Assume a pointwise spatial test
\[
 |\Gamma:P+[q h+s\chi(s-S)](P:\alpha)|^2\le
 [w|P|^2+v q(P:\alpha)^2]\,\mathscr S
\]
for all matrices P, \(w,\mathscr S,v\ge0\), and the separate estimate
\(|E s(g-\tau)y|^2\le R_{\rm rem}\,E\mathscr S_{\rm rem}\), with nonnegative terms. These hypotheses are exactly the pointwise and angular reset steps of T146 if \(w=d_0+FG,\ v=16,\ R_{\rm rem}=.323Ey^2\) and the matching \(\mathscr S,\mathscr S_{\rm rem}\) apply; they can also be used with different coefficients. Take
\(P=L+\eta\sqrt{L_0}\,Y\), \(\eta\ge0\). Varying P on the surface is legitimate because the first estimate is algebraic and \(P:\alpha=y\); the reset still concerns the **constant** L. Thus
\[
 b^2 L_0[(1-b\tau)\sqrt{d_*t/\Delta}+\eta(T_*)_+]^2
 \ \le E(\mathscr S+\mathscr S_{\rm rem})\,
 \big[R_0+2\eta\sqrt{L_0}\,R_1+\eta^2 L_0 R_2\big]
\]
when \(b\tau\le1\), where
\[
 R_0=E(w+v q y^2)+R_{\rm rem},\qquad R_1=E w L:Y,\qquad R_2=E w |Y|^2.
\]
This is Cauchy on the sum of the reset and the pointwise functional using
\(E[\Gamma:P+(q h+s\chi(s-S))y]+E[s(g-\tau)y]=(1-b\tau)c+\eta\sqrt{L_0}E\Gamma:Y\).

The mixed prices can use the previous section **after extraction of q**, not a bare average. For \(w=c_0 q+w_1\), \(c_0\ge0\), one can always take
\[
 R_1\le c_0 r_q+\lambda E|w_1|,\qquad
 R_2\le c_0[Q\lambda^2-(1-B)^2]+\lambda^2 E(w_1)_+ .
\]
If \(w_1=c_1(q-1)+w_2\), the linear part in \(R_1\) can instead be charged by
\[
 |c_1|\sqrt{H_0\,E[(1+s)(L:Y)^2]},\qquad H_0=E(s-1)^2(1+s).
\]
The corresponding term of \(R_2\) uses \(|Y|^4\) in place of \((L:Y)^2\). All other pointwise improvements or charges are independent of this joint step.