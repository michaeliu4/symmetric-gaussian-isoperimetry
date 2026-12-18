# R147. The favorable late-knot exclusion by direct selection at half the pressure

Use the hypotheses and ordinary prescribed maximizing-knot setting of **S98x §4**, but take \(k\ge10^{32}\) instead of \(10^{78}\). We prove the same conclusion: a convex larger chamber with smooth compact essential factor has no positive gap and, at a zero maximum, is a winning round cylinder. There is no claim here on any other orientation. S98x, S98w and S98v are due to Stability. We use the relative angular comparison of S98x, not its tiny shell threshold; the present route avoids S98v's cubic selection by directly detecting the half-pressure eigenvalues in the **near equality** of that comparison.

Throughout, E is Gaussian perimeter probability on the essential factor, \(d+1\) its ambient dimension, \(u=x\cdot\nu,\ X=x-u\nu,\ \Pi=I-\nu\nu^\top,\ A=d\nu,\ H=u-b,\ q=s^2=|A|^2,\ U=Eu,\ m=Es,\ Q=Eq\). We extend A by zero on the normal. Plain matrix norms are Frobenius; \(\|\cdot\|_p\) denotes probabilistic \(L^p\).

## 1. Inputs

As in S98x §4 the case \(d+1\le k\) follows from T132. Thus take \(d\ge k\), \(\lambda=1/\sqrt k\le10^{-16}\), \(\tau=\tau_{k,k+1}=1/2+\sigma\). The slope and tangent comparison used there gives
\[
 (1-8\sigma)\lambda\le b\le\lambda+.413\lambda^3\le1.01\cdot10^{-16},
 \quad 1-5\cdot10^{-16}\le b\sqrt d\le2 .
\]
Indeed \(P\ge1/\sqrt\pi-b\sigma\) by the ordinary supergradient and B053; the upper bound on \(b\sqrt d\) is R27. T129 §4 gives (x.1). In particular \(\zeta=E\operatorname{tr}A^3\le8b,\ 1-Q\le10 b^2,\ E(s-1)^2(s+1)\le18 b^2\). Also use
\[
 \zeta\ge b-10^9b^2 .                                                   \tag{147.1}
\]
This is S98x's (x.6) argument **before** any use of (x.2): it needs only (x.1), the estimates of S98x §1, \(P\le1/\sqrt\pi\) and \(\sqrt\pi\sigma\le b/3+2b^2\), all valid unchanged here.

Recall from S98x §1 with intrinsic gradients of A,
\[
 \begin{gathered}
 K=|\nabla A|^2-|\nabla s|^2,\quad \theta=\operatorname{tr}A^3/q,\quad
 G=|A^2-\theta A|^2,\qquad \Delta=b(\zeta-m^2/U),\\
 0\le EG\le EK\le\Delta\le8b^2,\qquad .49\sqrt d<U\le R,
 \qquad R-d/R=b,\\
 \operatorname{sd}(u)\le2.4\sqrt{d\Delta},\quad
 \operatorname{sd}(s)\le7\sqrt\Delta,\quad
 \Lambda=1-Q-b/U\in[0,61\Delta],\qquad
 E[s^3;s>2]\le600\Delta .
 \end{gathered}
\]
Here \(s>0\) by that section, or use the zero-ratio convention. Set \(T=Ex\nu^\top,\ N=E\nu\nu^\top\). By S80 (or the inverse Lyapunov argument of S98x §3),
\[
 EA=T-bN\succeq (.5-10b^2)bI,\quad
 N\prec3T\quad\text{by T129 §4}.
\]

## 2. Unclipped normal filling

Define \(A_*=A+\theta\nu\nu^\top,\ C=EA_*,\ v=E\theta,\ V=E|A_*-C|^2\). We claim
\[
                 v\le33b,\qquad \operatorname{Var}\theta\le \Delta,\qquad V\le75\Delta.       \tag{147.2}
\]
For v use \(\theta\le4\operatorname{tr}A^3\) at \(s\ge.5\), and \(\theta\le s\le 2(s-1)^2(s+1)\) below. For any even tensor field Y satisfying \(EsY=0\), stability on \(sY\) and \(\mathscr D s=(1-q)s-b\theta s+K/s\) give
\[
 2Eq|Y|^2\le E q|\nabla Y|^2+E(b\operatorname{tr}A^3-K)|Y|^2 .
\]
Use first the scalar \(Y=\theta/s-v/m\), then \(Y=A_*/s-C/m\), with **ambient** derivatives of Y. In either case \(|Y|^2\le4\) by positivity and the norm bounds. The rightmost term is at most \(2b Eq|Y|^2+2400 b\Delta\) by the tail estimate. For \(z=\theta/s=\operatorname{tr}(A/s)^3\) one has
\[
 q|\nabla z|^2\le 9(\operatorname{tr}(A/s)^4-z^2)K\le(4/3)K,
 \qquad q|\nabla(A_*/s)|^2=K+2G+q|\nabla z|^2 .
\]
The first inequality uses intrinsic projection off \(A/s\); \(\operatorname{tr}(A/s)^4\le z^{4/3}\) by convexity of the body, and \(z^{4/3}-z^2\le4/27\). The second identity follows by differentiating the normal extension and using orthogonality of the three blocks. Thus the two bounds for \(\|sY\|_2^2\) are \(.67\Delta,\ 2.17\Delta\). Subtracting the constant means costs in norm at most \(7(v/m)\sqrt\Delta,\ 7(|C|/m)\sqrt\Delta\) respectively. Here \(m^2\ge1-10b^2-49\Delta\), and \(|C|^2\le Q+v^2+\operatorname{Var}\theta\) after the scalar estimate. This proves (147.2).

Put \(H_C=\operatorname{tr}C=U-b+v,\ \rho=|C|^2,\ \mu=\rho/H_C,\ \theta_C=\operatorname{tr}C^3/\rho\), and
\[
 D_C=\operatorname{tr}C^3-\rho^2/H_C,\qquad \ell=H_C D_C/\rho^2 .
\]
Then \(D_C\ge0,\ |\rho-1|\le1800b^2\). Also
\[
 \Delta\le bD_C+7000 b\Delta,\qquad
 |C^2-vC|\le\sqrt\Delta+V+\sqrt{V\operatorname{Var}\theta}
          \le1.001\sqrt\Delta,\quad \|C\|_{\rm op}\le1.8\sqrt b .                 \tag{147.3}
\]
For the first inequality, the expectation of \(\operatorname{tr}[(A_*-C)^2(A_*+2C)]\) is at most \(5500\Delta\). Indeed on \(s\le2\) it costs at most \(5V\), and otherwise at most \(8E[s^3;s>2]\) by \(|A_*|\le\sqrt2s,\ |C|\le1.001\). Thus \(\zeta+v^3\le\operatorname{tr}C^3+5500\Delta\). With \(Q_*=1-b/U,\ H_C=UQ_*+v\),
\[
 \rho^2/H_C\le(Q_*+v^2)^2/H_C+4\Delta
        \le Q_*/U+v^3+4\Delta
\]
by weighted Cauchy, and \(Q_*-m^2\le110\Delta\), proving the desired comparison. The second inequality follows by averaging \(A_*^2-\theta A_*=A^2-\theta A\); it gives the operator bound by \(v\le33b,\ \Delta\le8b^2\).

## 3. Near equality creates a band of half-pressure eigenvalues

Take \(\eta=8\sqrt b\). Clip **only the commutator**:
\[
 L=A\min(A,\eta s),\quad L_*=L+\theta^2\nu\nu^\top,\qquad
 \alpha=\operatorname{tr}(AL)/q,\quad D_*= \operatorname{tr}(A^2-L).
\]
Then \(D_*\le4|A_*-C|^2\): when \(s\ge|C|/2\), the clipped eigenvalues exceed \(2\|C\|_{\rm op}\), so use eigenvalue distance; otherwise \(s^2\le4(|C|-\sqrt2s)^2\). Moreover \(0\le\theta(\theta-\alpha)\le D_*\) by \(\kappa_i,\theta\le s\). By S98w,
\[
 E|L-\alpha A|^2\le(.5+10880 b)\Delta.
\]
We have \(|EL_*-C^2|\le5V\), and
\(|E\alpha(A_*-C)|\le(\sqrt{\operatorname{Var}\theta}+2\sqrt V)\sqrt V\).
Comparing \(EL_*\) with \((E\alpha)C\), then projecting off C, gives
\[
 |C^2-\theta_C C|\le\sqrt{(.5+10880 b)\Delta}+850\Delta .
\]
The residual normal term costs \(\le4V\) and is included here. Squaring and using (147.3),
\[
 |C^2-\theta_C C|^2\le(.5+15000b)\Delta
                        \le(.5+19000b)b D_C .                          \tag{147.4}
\]
On the other hand, writing \(c_i\) for the eigenvalues of C,
\[
 |C^2-\theta_C C|^2=\sum_i c_i^2(c_i-\theta_C)^2,\quad
 \sum_i c_i(c_i-\theta_C)^2=(1+\ell)D_C,\quad c_i\ge(.5-10b^2)b .
\]
For \(\Delta=0\), C is positive definite and scalar by (147.3), and \(A_*=C\) identically, giving the conclusion. Otherwise \(D_C>0\), and
\[
  \ell\le40000b,\qquad bD_C\le1.001\Delta,\qquad
  \Delta\le1.001 bD_C,\qquad D_C\le3 b\ell .                            \tag{147.5}
\]
The last inequality uses \(H_C>.48\sqrt d\). Also
\[
 (d+1)\rho/H_C^2-1\le D_C/(.49 b\rho)\le7\ell
\]
by applying the spectral floor in \(D_C=\sum c_i(c_i-\mu)^2\).

These bounds imply
\[
 \begin{gathered}
 U\ge(1-5\ell-10^4 b^2)\sqrt d,\qquad
 |\mu U-1|\le3000 b^2,\qquad
 1-5\cdot10^{-16}\le b\sqrt d\le1.000001,\\
 .99999\le\mu/b,\theta_C/b\le1.00001 .
 \end{gathered}                                                        \tag{147.6}
\]
Indeed \(U=H_C+b-v\); use also \(U\le R\le(1+2b^2)\sqrt d\). For the upper pressure bound use (147.1) and
\(\zeta\le\rho^2(1+\ell)/H_C+5500\Delta\le d^{-1/2}(1+6\ell+10^4b^2)\), by (147.5).

Now (147.4) implies
\[
 \sum_{c_i>.55 b} c_i(c_i-\theta_C)^2\le.001 D_C.
\]
Indeed subtract \((.5-10b^2)b(1+\ell)D_C\) and divide by \(.05b\). The other summands are each below \(.14 b^3\) by (147.6). Therefore
\[
 \#\{i:.499b\le c_i\le .55 b\}\ge 6\Delta/b^4 .                       \tag{147.7}
\]
This direct band selection does not require the auxiliary cubic pressure equation or an entropy estimate.

## 4. A good centered square

Let \(h=u-U,\ Y=\nu-Cx\), and \(w=|A-\mu\Pi|\), with \(\mu\) from §2. Then
\[
 \begin{gathered}
 \|h\|_2<10^{-5},\qquad \|X\|_4<8\cdot10^{-6}/b,\\
 \|\nabla Y\|_2^2\le75\Delta,\quad \|Y\|_2^2\le81\Delta,\qquad
 \operatorname{Var}w\le120\Delta,\quad Ew<6\cdot10^{-6}.                 \tag{147.8}
 \end{gathered}
\]
Indeed (147.5) gives \(\Delta\le3.01 b^2\ell,\ \ell\le4.04\cdot10^{-12}\), giving the h bound by §1. For \(t=|x|^2\), \(Et=d+bU\) and \(E|X|^2\le Et-U^2\le(10\ell+21000 b^2)d\) by (147.6). The drift gives \(\operatorname{Var}t=2E|X|^2+b\operatorname{Cov}(t,u)\le 4d\). Use \(|X|^2\le Et-U^2+|t-Et|+2U|h|\) to get the stated fourth moment. Also
\(\nabla Y=(A_*-C)\Pi\), and the odd regression (144.1) gives
\[
 E|Y|^2\le V+b\|T^{-1}\|_{\rm op}\|N\|_{\rm op}E|Y|^2 ,
\]
where \(b\|T^{-1}\|_{\rm op}\le2.01,\ \|N\|_{\rm op}\le3\|T\|_{\rm op}\le3(\|C\|_{\rm op}+b)\).
For w, (147.3) gives \(|v-\theta_C|\le1.002\sqrt\Delta\) by projection onto C, and \(\theta_C-\mu=D_C/\rho\le1.01\Delta/b\). Hence \(\|\theta-\mu\|_2\le2.1\sqrt\Delta\) by (147.2). Thus
\[
 \|A-\mu\Pi-(C-\mu I)\|_2\le\sqrt V+2.1\sqrt\Delta\le 11\sqrt\Delta
\]
with squared bound \(120\Delta\). Use \(|C-\mu I|^2\le7\rho\ell\) for the mean.

In a C eigenbasis set \(z_i=x_i,\ p_i=Ez_i^2,\ f_i=z_i^2-p_i\). R144 §3 gives \(E z_i^{2j}\le1.01(2j-1)!!\) for \(1\le j\le12\). We also have
\[
 \sum_i E z_i^2 Y_i^2\le529\Delta,\qquad
 \sum_i |E(w-Ew)f_i^2|^2\le60000\Delta .
\]
For the first, sum the integration-by-parts estimate preceding (144.6) for \(z_i,Y_i\), then use Cauchy. Explicitly the square root L of the left side obeys
\(L^2\le81\Delta+(9b+2\sqrt{75})\sqrt\Delta L\).
For the second, apply even Poincaré to \(\sum_i\lambda_i f_i^2\) for any unit vector of coefficients; its mean squared gradient is bounded by \(16\sum_i\lambda_i^2 E z_i^2 f_i^2<500\) by tangential projection and the moment bounds. Use the variance bound of (147.8).

Thus summing squares and using (147.7), some index in the band satisfies, with \(c_i=c_1,\ z=z_i,\ p=p_i,\ f=f_i,\ \xi=\nu_i,\ y=Y_i\),
\[
 \|y\|_2,\quad \|zy\|_2,\quad \|(A_*-C)e_i\|_2,\quad
                  |E(w-Ew)f^2|\qquad\le110b^2 .                       \tag{147.9}
\]
Here \(e_i\) is the selected unit vector, and \(110^2>(81+529+75+60000)/6\). Rename the selected scalar \(c_1\) as c for the rest of this argument.

## 5. The sign

As in R144 §5, \(\xi=cz+y\) gives \(\|\xi\|_2\le.56b,\ \|z\xi\|_2\le b\); then \(|p-1|\le2b^2,\ |Ez^4-3p|\le6b^2\) by the directional drift. Thus \(1.999\le Ef^2\le2.001\). Also
\[
 |E z X_i-(1-Uc)|\le130 b,\qquad
 |E h z^2-c(1-Uc)|\le.0014 b.                                        \tag{147.10}
\]
For the first, \(X_i=z-u\xi\) and \(|Ez\xi-c|\le112b^2\) by (147.9). For the second,
\[
 E h z^2=E z(AX)_i+b E hz\xi-E h\xi^2 .
\]
Replace \((AX)_i\) by \(cX_i\), using \(A_* X=AX\). The error is at most \(110b^2\|X\|_4\|z\|_4\le.001232 b\). Use (147.8) and the directional estimates on the other terms.

Write \(\mathsf H_j\) for probabilists' monic Hermite polynomials. As in R144, \(\|\mathsf H_3(z)\|_2\le3,\ \|\mathsf H_3(z)\|_4\le15\). Also
\[
 \mathscr D\mathsf H_4(z)=-4\mathsf H_4(z)+L_4,\quad
 L_4=4b\xi\mathsf H_3(z)-12\xi^2\mathsf H_2(z),\qquad \|L_4\|_2\le400b .
\]
Indeed \(E z^4 y^2\le\|zy\|_2\|z^3 y\|_2\le440b^2\) using \(|y|\le1+c|z|\), so \(\|z^2\xi\|_2\le24 b\). From \(X_i=(1-Uc)z-Uy-h\xi\) we get \(|E X_i\mathsf H_3(z)|\le4\cdot10^{-5}\) by (147.8),(147.9) and the fourth moment. Therefore
\[
 \begin{split}
 |E h\mathsf H_4(z)|&\le c|E X_i\mathsf H_3(z)|
       +110 b^2\|X\|_4\|\mathsf H_3(z)\|_4+\|h\|_2\,400 b/4<.015 b,\\
 |E h f^2-4c(1-Uc)| &<.03 b.
 \end{split}
\]
Here the first inequality integrates the Hermite drift against h and uses \(\nabla h=AX\), again replacing the selected row by c. The second uses (147.10) and the fact that \(f^2-\mathsf H_4(z)-(6-2p)z^2\) is constant.

Finally put \(r=c/b\in[.499,.55]\). From
\(q-Q=2\mu h+2(Ew)(w-Ew)+(w-Ew)^2-\operatorname{Var}w\),
\[
 \begin{split}
 E[(q-1)f^2]&\ge -(1-Q+\operatorname{Var}w)Ef^2
             +2\mu E h f^2-2(Ew)|E(w-Ew)f^2|\\
 &\ge[-2+8r(1-r)-.08]b^2,\\
 2E[f(bz\xi-\xi^2)]&=2c(b-c)Ef^2+2(b-2c)Efzy-2Efy^2\\
 &\ge [4r(1-r)-.01] b^2 .
 \end{split}
\]
For the first use \(1-Q=b/U+\Lambda,\ \Lambda\le61\Delta,\ \Delta\le3.01 b^2\ell,\ \ell<5\cdot10^{-12}\), (147.6)–(147.9); for the second use \(E|f|y^2\le E z^2 y^2+pEy^2\). But the sum of the two left sides is the negative of the ordinary stability form on f, and \(12r(1-r)-2-.09>.87\) on this band. This contradiction proves roundness. A ball in the essential factor cannot give a positive gap and must be of winning rank by the ordered rank comparison.

**Scope.** Thus under the B058 maximizing-knot hypotheses a favorable ordinary convex contender is excluded at a positive maximum for every \(k\ge10^{32}\), regardless of the ratio of effective or prescribed rank to k. R146 is separate and concerns the adverse orientation. These arguments do not resolve the intermediate ranks.
