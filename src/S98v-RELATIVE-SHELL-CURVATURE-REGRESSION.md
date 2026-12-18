# S98v. Ordinary curvature regression in a dimension-independent relative shell

**Statement.** Fix a smooth compact centrally symmetric convex Gaussian stationary body with ordinary even volume stability, probability Gaussian perimeter \(P\le1\), \(H=u-b\), in ambient dimension \(d+1\). Write \(u=x\cdot\nu,\ A=d\nu,\ H=\operatorname{tr}A,\ q=|A|^2,\ X=x-u\nu,\ \Pi=I-\nu\nu^\top\), extending A by zero on the normal. All expectations are with respect to Gaussian perimeter probability. Let
\[
 R-d/R=b,\quad a=1/R,\quad |b/a-1|\le 10^{-7},\qquad
 a\le 10^{-14},\qquad a^2 W:=a^2 E|x-R\nu|^2\le 10^{-28}.
\]
Then the body is a centered ball.

This is a **relative** shell, not a bound by an absolute constant on W. The proof builds on Rank R144, using the same notation. We isolate an anisotropic size p, allow the discrepancy \(u-R\) to have a large deterministic mean, split the cubic pressure error into two matrices with distinct prices, remove a logarithmic loss by a clipped log-Sobolev estimate, and select a direction by an averaged square argument. No spare line or dimension-free minimization is assumed.

## 1. Anisotropic scale

We use R144 §1 through the inverse-square completion (before its numerical cutoff). Recall the notation
\[
 \begin{gathered}
 U=Eu,\quad h=u-U,\quad V=Eh^2,\quad \Delta=R-U,\quad
 Q=Eq,\quad\Lambda=1-Q-b/U,\\
 T=Ex\nu^\top,\quad N=E\nu\nu^\top,\quad S=Exx^\top,\quad
 M=EA=T-bN,\quad Z=EA^2=E q\nu\nu^\top,\quad S=I-N+bT,\\
 e=A-a\Pi,\quad C_0=Ee,\quad C=aI+C_0=M+aN,\quad
 \delta^2=D=E|e|^2,\quad \xi=\|e-C_0\|_2.
 \end{gathered}
\]
Matrix norms without op are Frobenius; \(\|\cdot\|_j\) denotes the probabilistic \(L^j\) norm. The form
\[
 {\cal P}(f)=E[|\nabla f|^2+(1-q)f^2]-(b/U)(Ef)^2
             \ \ge\ 2E[f-(Ef)u/U]^2
\]
on even f gives \(\Lambda={\cal P}(1)\ge 2V/U^2\). In particular \(Q\le1\). Also
\[
 W=(2R-b)\Delta,\qquad a^2W-D=\Lambda+b(1-aU)^2/U .
\]
If D vanishes, A is the umbilic tensor of radius R, as required. We first treat \(a\le\delta\le10^{-14}\), returning to smaller \(\delta\) in §6.

Define
\[
 p=a\delta+|CC_0|+\xi^2,\qquad a^2\le a\delta\le p\le4\delta^2 .
\]
The point of this scale is the exact identity
\[
 Z-aM=CC_0+E(e-C_0)^2.
\]
Thus \(|Z-aM|\le p,\ \|M\|_{\rm op}\le a+\delta,\ \|Z\|_{\rm op}\le3p\). The even centered \(x_i\nu_j\) tests and (144.1) imply
\[
 (3-Q)T\succeq b(I+2N),\qquad N-Z\preceq bNT^{-1}N.
\]
Since \(\Lambda\ge0\), the identity for W first gives \(U\ge .999R\), and directly \(Q=1-ab-2a\Delta+D\), so \(3-Q<2.00001\). Thus \(M\succeq .499a I-.001a N\) (use \(M=T-bN\)); in particular \(M-bZ\succ0\). The inverse identity of R144 gives
\(N\preceq Z+bZ(M-bZ)^{-1}Z\), so \(\|N\|_{\rm op}\le4p\), \(M-bZ\succeq .499 a I\). Therefore
\[
 \begin{split}
 &0\le a^2W-D\le b\,\operatorname{tr}[(Z-aM)(M-bZ)^{-1}(Z-aM)]
           \le 2.01 p^2,\\
 &\Lambda\le2.01p^2,\quad
 \sqrt V\le1.01p/a,\quad \Delta\le .501\delta^2/a,\quad
 \|C\|_{\rm op}\le2\sqrt p,\quad \|S\|_{\rm op}<1.001 .
 \end{split}                                                        \tag{v.1}
\]
For the C bound use \(c|c-a|\le p\) at each eigenvalue c. We also use \(|T|\le\sqrt{\|S\|_{\rm op}}\) by Cauchy against the unit normal.

## 2. Ambient pinning

Write
\[
 B=A-(H/d)\Pi,\quad w=|B|,\quad m=Ew,\quad
 v^2=\operatorname{Var}w,\quad s_1^2={\cal P}(w).
\]
Here \(m,v\le\delta,\ v\le s_1/\sqrt2+2\delta p\). Let
\[
 J=E[(w-m)_+^3+(h^2/d)(w-m)_+],\qquad
 F=\min(w,m) B/w
\]
with zero value at zero. Since \(q=w^2+(U-b+h)^2/d\), polarization of \({\cal P}(1,w)\) gives
\[
 J\le\Lambda m+\sqrt\Lambda\,s_1+2a\sqrt V v +mV/d\le5p s_1+10\delta p^2 .
\]
Indeed \(\operatorname{Cov}(q,w)=\Lambda m-{\cal P}(1,w)\), \((w^2-m^2)(w-m)\ge (w-m)_+^3\) and \((U-b)/d\le a\). We have \(\|B-F\|_2\le v\). Although \(\|e-B\|_2\) need not be \(O(p)\), its centered norm is at most \(\sqrt{V/d}+\Delta/d\le3p\), since \(\|\Pi-E\Pi\|_2\le1\). Multiplication by any matrix of norm at most \(\delta\) gives \(L^2\) cost at most \(\delta(\sqrt V+\Delta)/d\le 2\delta p\).

Consequently
\[
 \|eF\|_2\le 5\delta \xi+4\delta v+3p,\quad
 \|F^2\|_2\le 5\delta \xi+5\delta v+4p.
\]
For the first bound expand \(eF=(e-C_0)F+C_0(F-B)+C_0(B-e)+C_0(e-C_0)+C_0^2\), using \(|C_0^2|\le p+a\delta\). For the second compare \(F^2\) to \(eF\).

Let \(L=E\operatorname{tr}(A^2B)\); the integrand is nonnegative by eigenvalue ordering. We have
\[
 L\le 15p\delta+5\delta^2\xi+12\delta^2v+3J .
\]
Indeed \(\operatorname{tr}(A^2B)=2Hw^2/d+\operatorname{tr}B^3\). Use \(H/d\le a+|h|/d\), \(w^2\le2m^2+2(w-m)_+^2\), and \(2|h|(w-m)_+^2/d\le[(w-m)_+^3+(h^2/d)(w-m)_+]/\sqrt d\). The cubic term is at most \(\delta\|F^2\|_2+6\delta^2v+J\) in expectation by expanding \(w^3-\min(w,m)^3\).

The trace-free Simons identity \(\mathscr D B=(1-q)B-b(A^2)^\circ\) for the intrinsic Gaussian drift gives \(s_1^2\le b L\), as in R144. It follows that
\[
 s_1,v\le6(p+\delta\xi),\qquad bL\le 20(p+\delta\xi)^2 .
\]
For clarity, with \(r_0=p+\delta\xi\), the preceding inequalities give \(s_1^2\le16r_0^2+10^{-10}r_0s_1\), using \(a\delta\le p\) and \(a\le\delta\le10^{-14}\).

Testing the same tensor equation by F gives
\[
 E|\nabla F|^2\le b L +m\sqrt\Lambda\,s_1 +mv\|(1-q)_+\|_2
                  \le25(p+\delta\xi)^2.
\]
Here \(\nabla\) is intrinsic; one uses the projection onto a Euclidean ball, \(\nabla F:\nabla B\ge|\nabla F|^2\), and compares \(w\min(w,m)\) to \(mw\). Indeed \(\|(1-q)_+\|_2\le8p+2\delta v\) by expanding \(q-Q\), using \(1-Q\le ba+3p^2,\ v^2+V/d\le p\) (from \(v\le6(p+\delta\xi),\ \xi^2\le p,\ V/d\le1.021p^2\)). Ambient differentiation adds \(2\|AF\|_2^2\le 72(p+\delta\xi)^2\). Ordinary even stability of the centered components gives
\[
 \xi\le\|F-EF\|_2+v+3p\le20(p+\delta\xi).
\]
In particular
\[
 \xi\le21p,\qquad s_1,v\le7p,\quad J\le36p^2,\qquad bL\le21p^2 .    \tag{v.2}
\]
The projection and norm tests follow by Lipschitz approximation, or ordinary approximation in the smooth compact core.

## 3. Directional estimates and removal of the logarithmic loss

Write \(Y=\nu-Cx,\ \mathscr D=\Delta_\Sigma-\nabla_X\). Since \(\nabla Y=(e-C_0)\Pi\), (144.1) and (v.1) imply
\[
 \|\nabla Y\|_2\le21p,\qquad \|Y\|_2\le22p,\qquad
 \||L_0x|Y\|_2\le60p                                                    \tag{v.3}
\]
for every matrix \(L_0\) of norm one. For the middle estimate use \(b\|T^{-1}\|_{\rm op}\le2.01,\ |EY\nu^\top|^2\le\|N\|_{\rm op}E|Y|^2\). For the last, with \(z=x_v\) in any unit direction and a function f,
\[
 \|zf\|_2^2\le \|f\|_2^2+
       \|zf\|_2(b\|f\|_2+2\|\nabla f\|_2)
\]
by integration by parts from \(\mathscr D z=-z+b\nu_v\). Use \(f=Y\) and sum with the eigenvalue weights of \(L_0^\top L_0\). Write \(Z_0=|L_0x|\). The even moments of z (or \(Z_0\) by Jensen) are bounded by \(1.01^j(2j-1)!!\) at order \(2j\), and by \(1.01(2j-1)!!\) for \(1\le j\le12\), by the directional recursion in R144 §3. Hence \(E(1+q)e^{Z_0^2/8}<10\) by ordinary \({\cal P}\ge0\) applied to \(e^{z^2/16}\), then Jensen. Also
\[
 \operatorname{sd}(x^\top L_0\nu)\le5\sqrt p
\]
by (v.3) and the ordinary even Poincaré inequality on \(x^\top L_0 Cx\).

Put \(l^2=(w-m)^2+h^2/d\). Thus \(E l^2\le51p^2,\ l^2\le5(1+q)\). We claim
\[
                      |E l^2 x\nu^\top|\le 50000 p^2 .             \tag{v.4}
\]
For \(h/\sqrt d\) the gradient cost is \(\le500p^2\). Indeed
\[
 E|\nabla h|^2/d=[U^2\Lambda+E(q-1)h^2]/d
\]
by \(\mathscr D u=(1-q)u-b\). On \(|x|\le2R\), \(h^2/d\le5\) and
\[
 q\le1+2a|h|+2m|w-m|+l^2 ,
\]
so the bound follows by Cauchy. On \(|x|>2R\), \(q\le u^2\le |x|^2=t\); the cost is less than \(p^2\) by the radial moment recursion
\(Et^j\le(d+2j-2)Et^{j-1}+bEt^{j-1/2}\le2dEt^{j-1}\) for \(1\le j\le d/5\), using Cauchy and \(\mathscr D t=2(d-t+bu)\). In particular \(E[t^2; t>4R^2]\le (2d)^2 2^{2-\lfloor d/5\rfloor}<a^4\). For \((m-w)_+\), the gradient cost is at most \(26p^2\) by the intrinsic F test in §2. Thus the two terms contribute less than \(500p^2\) in (v.4) by the directional estimate on \(zf\).

For positive \(j=(w-m)_+\), on \(j\le2\sqrt p\), Cauchy after centering \(x^\top L_0\nu\) gives a cost at most \((50+2\cdot7\cdot5)p^2\). For the remaining term write \(A_0=\log(1/p)>60\), and take
\[
 \phi=\min\{(j-\sqrt p)_+,\sqrt{A_0}\}.
\]
The scalar norm drift
\(\mathscr D w\ge(1-q)w-b\operatorname{tr}(A^2B)/w\)
on the positive set gives
\[
 E|\nabla\phi|^2\le bL+E(q-1)w\phi
 \le bL+(m+\sqrt{A_0})(2a\sqrt V v+2m v^2+J)
 \le 200p^2\sqrt{A_0}.
\]
The bracket bound \(q-1\le 2a|h|+2mj+l^2\) is used on the support. Brendle's submanifold log-Sobolev inequality in S98l §4's normalization (Corollary 2 of arXiv:1908.10360 after dilation by \(\sqrt2\)) gives
\[
 E\phi^2 \log(1/\Pr(\phi>0))
 \le \operatorname{Ent}_E(\phi^2)
 \le2E|\nabla\phi|^2+[\log(\sqrt{2\pi}P)+b^2/2]E\phi^2 .
\]
As \(\Pr(\phi>0)\le49p\) and \(P\le1\), this implies \(E\phi^2\le600p^2/\sqrt{A_0}\). Therefore
\[
 E[j^2;j>2\sqrt p]\le4E\phi^2+E j^3/\sqrt{A_0}
 \le2450p^2/\sqrt{A_0}.
\]
On \(Z_0\le12\sqrt{A_0}\) the denominator pays the coordinate size. On its complement use \(l^2\le5(1+q)\) and the exponential bound above for cost \(<p^2\). Testing against every \(L_0\) proves (v.4). The size \(\sqrt{\log(1/p)}\) for clipping is important: it balances the cubic tail and the entropy and leaves **no** logarithm in the pressure equation.

## 4. Two separate prices for the pressure error

Write
\[
 J_0=N-aT,\qquad D_2=E hxx^\top,\quad D_1=E hx\nu^\top,\quad D_0=E h\nu\nu^\top .
\]
First
\[
 J_0=C_0T+E Y\nu^\top,\quad |J_0-C_0C|\le 50p^{3/2},
 \qquad |S-RT+C_0/a|=(b/a)|J_0|\le2p
\]
by \(T=C+(b-a)N,\ \|N\|_{\rm op}\le4p,\) and (v.3). We have \(|D_1|\le1.02p/a,\ |D_0|\le 2.1 p^{3/2}/a,\ |D_2|\le2.1p/a\) by Cauchy and, for the last, Poincaré on each even quadratic against a matrix of norm one. More precisely
\[
 |D_2+C_0 C/a|\le 200p\delta/a,\qquad
 |D_1-D_2 C|\le 62p^2/a.                                          \tag{v.5}
\]
The second follows from (v.3). For the first we have
\[
 D_2=\operatorname{sym}E x(AX)^\top+b\operatorname{sym}D_1-D_0
\]
by the \(xx^\top\) drift, with sym denoting the average with transpose. Replacing \(AX\) by \(CX\) costs at most
\(\xi\|X\|_4\|Z_0\|_4\le120p\delta/a\), since \(\|Z_0\|_4<1.4,\ \|X\|_4\le4\delta/a\). For this last assertion use
\[
 \operatorname{Var} t=2E|X|^2+b\operatorname{Cov}(t,u),\quad
 Et=R^2-b\Delta,\quad E|X|^2\le W\le1.001\delta^2/a^2,
\]
so \(\|t-R^2\|_2\le1.5\delta/a\). Also \(|X|^2\le(t-R^2)_++2R(R-u)_+\), \(\|u-R\|_2\le1.01p/a+.501\delta^2/a\), and \(p\le4\delta^2\). Now \(E xX^\top=S-RT+\Delta T-D_1\); use \(|TC|\le a|T|+|TC_0|\le 2a+2p\), rather than bounding C solely by its operator norm. Together these estimates give (v.5).

Set \(a_0=(U-b)/d=a-\Delta/d\), \(0\le a-a_0\le a\delta^2\). We will show
\[
 CC_0(2C-bI)=E_1+E_2 C,\qquad |E_1|\le10^5p^2,\quad |E_2|\le500p\delta .      \tag{v.6}
\]
Indeed expand the exact pressure relation
\[
 \begin{aligned}
 -bJ_0+(1-Q-ba)T &= E(q-Q)x\nu^\top\\
 &=2a_0D_1+2m E[(w-m)x\nu^\top]+E[(l^2-E l^2)x\nu^\top] .
 \end{aligned}
\]
The left side is \(-b C_0 C\) to error \(60p^2\) since \(0\le1-Q-ba\le3p^2\). On the right the last term costs \(<51000p^2\). Split the middle term by \(\nu=Cx+Y\): the matrix multiplying C has norm at most \(2m\cdot 2.01v\) by Poincaré; the remainder is at most \(2mv\cdot60p\) by (v.3). For the first term replace \(D_1\) by \(D_2 C\) to error \(124p^2\); then \(2a_0 D_2=-2 C_0 C\) to error \(400p\delta+2\delta^2 p\) by (v.5). This proves (v.6).

In particular
\[
                   p\le2.1 a\delta .                              \tag{v.7}
\]
In the C eigenbasis, on columns with \(c\ge\max\{a,10^7p\}\), divide by \(2c-b\ge .99c\) in (v.6); their contribution to \(|CC_0|\) is \(<.011p\). On the rest it is at most \((a+10^7p)\delta\). Since \(\xi^2\le441p^2\), the definition of p proves (v.7). Now on columns with \(c\ge .57a\), divide by \(c(2c-b)\) to see that their contribution to \(|C_0|\) is at most
\[
  (10^5p^2)/(.079a^2)+500p\delta/(.139a)< 8\cdot10^6\delta^2 .
\]
All eigenvalues are \(\ge.499a\) by (v.1) and the bound on M. Hence the number of eigenvalues in \([.499a,.57a]\) is at least \(3\delta^2/a^2\), since \(|C_0|^2=\delta^2-\xi^2\) and each such entry contributes at most \(.501^2a^2\).

## 5. Selecting a good square in the low spectral band

In this band use a C eigenbasis, with \(z_i=x_i,\ \mu_i=Ez_i^2,\ f_i=z_i^2-\mu_i\), and \(Y_i=\nu_i-c_i z_i\) for the corresponding eigenvalue \(c_i\). In addition to (v.2), (v.3), (v.5), we have the summed bounds
\[
 \begin{gathered}
 \sum_i E z_i^2Y_i^2\le (60p)^2,\qquad
 \sum_i |E(w-m)f_i^2|^2\le (200p)^2 .
 \end{gathered}
\]
Indeed the first follows by summing the individual directional drift inequalities in §3 and using Cauchy. For the second apply even Poincaré to \(\sum_i \lambda_i f_i^2\) for any unit coefficient vector. The squared gradient is bounded by \(16\sum\lambda_i^2 z_i^2 f_i^2\) since tangential projection contracts; its expectation is \(<500\) by the moment bounds. Thus the vector of correlations has norm \(\le\sqrt{500}\,v\).

For some one of these eigenvectors, denoted by \(e_i\), with \(z=z_i,\ \lambda=\nu_i,\ c=c_i,\ y=Y_i,\ \mu=\mu_i,\ f=f_i,\ \alpha=c/a\), we consequently have
\[
 \begin{split}
 \|y\|_2,\ \|zy\|_2,\ \|(e-C_0)e_i\|_2,\ |E(w-m)f^2| &\le 1100a^2,\\
 |E hz^2-a\alpha(1-\alpha)|&\le 1100a\delta .
 \end{split}                                                       \tag{v.8}
\]
Indeed sum the squares of the first four errors and of \(a/\delta\) times the last error, use the preceding bounds, and divide by at least \(3\delta^2/a^2\); the root is at most \(500 p a/\delta\le1050a^2\). This averaging is necessary for a relative shell: the full \(L^2\) error in the odd regression may not be \(O(a^2)\).

For this direction \(\|\lambda\|_2\le.58a,\ \|z\lambda\|_2\le1.1a\), whence \(|\mu-1|\le 2a^2\), \(|E z^4-3\mu|\le6a^2\) by the drift recursions. Write \(\mathsf H_j\) for the monic probabilist's Hermite polynomial. We have \(\|\mathsf H_3(z)\|_2\le3,\ \|\mathsf H_3(z)\|_4\le15,\ 1.999\le E f^2\le2.001\). Since \(\sqrt V\le 3\delta\),
\[
 |E X_i\mathsf H_3(z)|\le
 |1-Uc|\cdot|E z\mathsf H_3(z)|+U\|y\|_2\|\mathsf H_3(z)\|_2+
 \sqrt V\|\mathsf H_3(z)\|_2\le3400\delta .
\]
The use of U rather than R avoids a potentially large displacement of the mean. Further,
\[
 \mathscr D\mathsf H_4(z)=-4\mathsf H_4(z)+L_4,\qquad
 L_4=4b\lambda\mathsf H_3(z)-12\lambda^2\mathsf H_2(z),\qquad
 \|L_4\|_2\le2000a.
\]
Indeed \(E z^4 y^2\le\|zy\|_2\|z^3 y\|_2\le 4400a^2\) by \(|y|\le1+c|z|\), so \(\|z^2\lambda\|_2\le 70a\). Integrate the last drift against h and replace \(AX\) by \(CX\) in the chosen row:
\[
 \begin{split}
 |E h\mathsf H_4(z)| &\le
     c |E X_i\mathsf H_3(z)| +1100a^2\|X\|_4\|\mathsf H_3(z)\|_4+
                 \sqrt V\,2000a/4
       \le10^5 a\delta,\\
 |E h f^2 -4a\alpha(1-\alpha)| &\le 1.1\cdot10^5 a\delta .
 \end{split}
\]
The last step uses (v.8) since \(f^2-\mathsf H_4(z)-(6-2\mu)z^2\) is constant.

Thus, from \(q-Q=2a_0h+2m(w-m)+l^2-El^2\),
\[
 E[(q-1)f^2]\ge
  -(1-Q+E l^2)Ef^2+2a_0 E h f^2 -2m|E(w-m)f^2|
  \ge [-2+8\alpha(1-\alpha)-.01]a^2.
\]
Here \(1-Q+El^2\le ab+54p^2,\ p\le2.1a\delta\). Likewise
\[
 2E[f(bz\lambda-\lambda^2)]
 =2c(b-c)Ef^2+2(b-2c)Efzy-2Efy^2
 \ge [4\alpha(1-\alpha)-.01]a^2
\]
by (v.8) and \(E|f|y^2\le Ez^2y^2+\mu Ey^2\). The two left sides sum to the negative of the stability form on f, yet \(12\alpha(1-\alpha)-2-.02>.9\) on \([.499,.57]\). This is impossible.

## 6. Small absolute defect and application range

When \(0<\delta<a\), (v.1)'s first inverse-square comparison, with the elementary bound \(\|M\|_{\rm op}\le 2a,\ \|Z\|_{\rm op}\le4a^2\), gives
\[
 0\le a^2 W-D\le8.2 a^2 D
\]
because \(|Z-aM|\le \sqrt{\|Z\|_{\rm op}}\,\delta\) and \(M-bZ\succeq .499aI\) by exactly the initial comparison in §1. Thus \(W<1.01\). Apply R144 §§1–5 with \(|b/a-1|\le 10^{-7}\): this relaxation makes no change to the proof there. Indeed its hypothesis \(|b/a-1|\le10a^2\) is used in those sections only via \(.9999999\le b/a\le1.0000001\) (all \(b/a\) factors in (144.2)–(144.9), the bound \(|b-2c|\le .141a\), and the last \(2c(b-c)\) estimate), while \(a\le10^{-4}\) and \(W\le1.01\) remain true. This completes the claim.

**Application to the ordinary normalized-gap knots.** At a maximizing B058 knot \(\tau=\tau_{k,k+1},\ k\ge9\) (including a zero maximum once the prescribed value is established), suppose the larger chamber is convex with a smooth compact essential factor of dimension \(n=d+1\) satisfying
\[
 d\ge10^{30},\qquad 1\le\ell=d+1-k\le10^{-29}d .
\]
The prescribed ambient may equal or exceed this effective n. Let \(r=R_k(\tau),\ \beta=b_k(\tau),\ \beta_*=b_{k+1}(\tau)\), and g the normalized gap. Then \(P\le1/\sqrt\pi,\ \beta_*-8g\le b\le\beta-8g\) by B058, and \(b>0\) by B038. The S59 comparison used in B058 §2 gives \(U\ge r\). More precisely, with
\[
 D_*(v,b)=\int_0^\infty \exp\left[-bs-s^2/2-
                          \int_0^s z\frac{v-b}{v+z}\,dz\right]ds,
\]
the comparison at \(r,\beta\) and \(-\partial_b D_*(r,b)>.247\) give
\[
 .31g\le(.247\cdot8-1.66)g
 \le D_*(r,b)-D_*(U,b)
 \le (U-r)/k.
\]
Indeed \(D_*(U,b)\le(1-\tau)/P\), \(D_*(r,\beta)=(1-\tau)/j_k(\tau)\), and the upper estimate follows since \(r\ge\sqrt k,\ 0<b<.35\) and
\[
 -\partial_v D_*(v,b)\le v^{-2}\int_0^\infty e^{-s^2/2}(s^3/3+ b s^2/2)\,ds< v^{-2}.
\]
Also \(U\le R\) by \(Et=d+bU\) and \(u^2\le t\); \(R\le\sqrt d+1/\sqrt d\) by \(b\le\beta\le(1+.413/k)/\sqrt k\) and the relative aperture. Thus \(R-r\le \ell/\sqrt k\), and \(g\le4\ell k^{-3/2}\). Since \(\beta_*>1/\sqrt k\) by S98s, this implies \(|bR-1|\le10^{-7}\), without using the uppermost-rank initialization of S98s. Finally
\[
 W\le\ell+(R-r)^2-r(\beta-b)\le 2\cdot10^{-29}d,\qquad a\le10^{-14}.
\]
The theorem therefore forces a ball on the effective factor. Such a ball cannot occur at a positive maximum and in the zero-maximum case must have rank \(k+1\) by strict rank ordering. This is a relative band of ordinary knot exclusions, not a solution of every finite prescribed problem.
