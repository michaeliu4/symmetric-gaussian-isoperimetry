# S98zb. Ordinary stable convex rigidity at small scaled pressure with unbounded mean support

**Proposition.** No sequence of nonround smooth compact centrally symmetric convex stationary bodies in dimension \(d+1\), ordinarily Gaussian volume-stable under even tests, \(H=u-b,\ b>0,\ d\to\infty\), can satisfy
\[
              b\sqrt d\to0,\qquad U=Eu\to\infty.
\]
No perimeter, prescribed mass, pressure ratio, lower bound for \(U/\sqrt d\), or spare Gaussian factor is assumed. In particular by S98za, any remaining sequence of such nonround cores must have bounded mean support, \(b=O(1/d)\) by R27. This is not a fixed-dimensional minimizer classification without the convexity and stationarity hypotheses.

Adopt S98za and R147 notation. Use ordinary Euclidean norms on vectors and Frobenius norms on matrices; E is perimeter probability. Put \(t=|x|^2,\ q=s^2=|A|^2,\ m=Es,\ Q=Eq,\ U=Eu,\ H=u-b,\ K=|\nabla A|^2-|\nabla s|^2\), intrinsic derivatives here, and
\[
 N=E\nu\nu^\top,\quad T=Ex\nu^\top=EA+bN,\quad S=Exx^\top=I-N+bT,\quad
 \Lambda=1-Q-b/U,\quad J=Es^3,\quad
 \Delta=b(E\operatorname{tr}A^3-m^2/U).
\]
The exact even form from R144 is
\[
 \mathcal P(F)=E[|\nabla F|^2+(1-q)F^2]-b(EF)^2/U
 \ \ge 2E[F-(EF)u/U]^2.
\]
Hence \(0\le\mathcal P(1)=\Lambda,\ 0\le\mathcal P(s)=\Delta-EK,\ J=m(1-b/U)-\mathcal P(1,s)\le m+\sqrt{bJ}\); T23 gives \(E|A^2-\theta A|^2\le EK,\ \theta=\operatorname{tr}A^3/q\). We have \(s>0\) as in S98x.

## 1. A preliminary lower bound even if U stays bounded

In any sequence with \(d\to\infty\) one has \(\liminf m>0\). Indeed if \(m\to0\), R27 gives \(m\ge(U-b)/\sqrt d\ge (d-2)b/(3\sqrt d)\), hence \(b=o(m)\), \(J=O(m)\) and \(\Delta=o(m^2)\). Thus \(\|s-mu/U\|_2=o(m)\) and \(E(u/U-1)^2\le\Lambda/2\le1/2\), so
\(m^2\le Q\le(1.5+o(1))m^2\).
The S2 estimate \(EA^2\succeq N-bNT^{-1}N\) and R27 inverse Lyapunov bound \((3-Q)T\succeq b(I+2N)\) give
\[
 EA^2\succeq N(I-(1-Q)N)(I+2N)^{-1},
 \qquad Q\ge(1-\|N\|_{\rm op})/3 .
\]
For a unit top eigenvector e of N and \(z=e\cdot\nu\) one therefore has \(Ez^2\to1\). But
\(E q z^2=E|Ae|^2\le E q(1-z^2)\)
by the normal drift and tangentiality. On the other hand
\[
 E q(1-z^2)\le(\operatorname{sd}s+m\sqrt{1-Ez^2})^2
 \le Q-m^2+o(Q)\le(1/3+o(1))Q,
\]
a contradiction.

## 2. Cutting off the singleton angular sector

From now on suppose \(U\to\infty,\ b\sqrt d\to0\). Then \(bd/U\le3,\ bU\to0\) by \(U^2\le Et=d+bU\).
Since \(J=O(1),\ \Delta=O(b)\), the same T41 inequalities as S98x §1 give
\[
 \operatorname{sd}u\le\sqrt{5d\Delta}+\operatorname{sd}s,\qquad
 \operatorname{sd}s\le\sqrt{\Delta/2}+(\operatorname{sd}u)/U,
 \qquad \Lambda\le(\sqrt{10d\Delta}/U)\operatorname{sd}s+(J-m^3)/U .
\]
Combining with \(J-m^3\le\Lambda+\operatorname{Var}s+\sqrt{\Lambda\Delta}\) gives
\[
 \Lambda+\operatorname{Var}s+J-m^3=O(d\Delta/U^2)=O(1/U).
\]
In particular \(m\to1\). We improve this to a relative bound independent of d:
\[
 \Lambda+\operatorname{Var}s+J-m^3+\operatorname{Var}(u/U)=O(\Delta).
                                                               \tag{zb.1}
\]

To see this, use the two normalized tests in R147 §2 with \(A_*=A+\theta\nu\nu^\top,\ C=EA_*,\ v=E\theta\). The only high-tail error there is \(O(bE[s^3;s>2])=O(bd\Delta/U^2)=o(\Delta)\). Thus
\[
 \|A_*-(s/m)C\|_2+\|\theta-(s/m)v\|_2=O(\sqrt\Delta).
                                                               \tag{zb.2}
\]
Averaging the identity \(A_*^2-\theta A_*=A^2-\theta A\) yields \(|C^2-vC|=O(\sqrt\Delta)\): insert (zb.2), whence the left side before taking norms is \((Q/m^2)(C^2-vC)+O(\sqrt\Delta)\). Taking traces gives
\(v\operatorname{tr}C\le |C|^2+O(\sqrt{d\Delta})\), which implies \(v=O(1/U)\): indeed
\(\Delta\le b E\theta s^2\le 4bv+b E[s^3;s>2]\le4bv+O(bd\Delta/U^2)\),
so \(\Delta\le5bv\) eventually; use \(bd\le3U\) to obtain \(vU\le O(1+\sqrt{vU})\). Thus \(v=o(1)\) and \(\|C\|_{\rm op}=o(1)\).

For \(r=\kappa_{\max}/s\) take two fixed nested Lipschitz cutoffs \(\chi_1,\chi_2\) in [0,1], respectively one on \(r\le.5,.7\), zero on \(r\ge.6,.8\). Write \(g_i=s\chi_i(r)\). Then
\[
 \|s-g_i\|_2=O(\sqrt\Delta),\qquad
 |\nabla g_i|^2+|\nabla s\cdot\nabla g_i|\le C_0 K .
\]
Indeed (zb.2) controls s on \(r>.5\), and on \(r\le.8\) the Codazzi slot bound of S98x controls \(|\nabla s|^2\) by \(C_0K\); also \(s^2|\nabla r|^2\le K\) a.e. Ordinary stability on \(g_i-Eg_i\) gives
\(E(1+q)(g_i-Eg_i)^2=O(\Delta)\).
In particular \(\operatorname{Var}s=O(\Delta)\); for \(s>2,\ g_1\ne0\) one has \(g_2=s\), so \(E[s^4;s>2,\ g_1\ne0]=O(\Delta)\).

Now \(\mathcal P(g_1)\le C_0'(\Lambda+\Delta)\): expand around \(Eg_1\) and use
\(E|(q-Q)(g_1-Eg_1)|=O(\Delta)\) by weighted Cauchy, since \(E(q-Q)^2/(1+q)=O(\Delta)\). Likewise
\[
 \mathcal P(s,g_1)=m(Eg_1)\Lambda+O(\Delta).
\]
In fact \(|E[(q-Q)(sg_1-mEg_1)]|=O(\Delta)\): on \(s\le2\) use Cauchy and the two variance bounds, and above 2 use the nested fourth moment bound and \(E[s^2;s>2]=O(\Delta)\). The gradient cross term is \(O(\Delta)\). Hence
\(\Lambda\le O(\Delta)+O(\sqrt{\Delta(\Lambda+\Delta)})\) by polarization, proving (zb.1), including the last two terms by the earlier identities.

## 3. The weak subspace

Continue R147 §2 notation
\[
 H_C=\operatorname{tr}C=U-b+v,\quad \rho=|C|^2,\quad
 \mu=\rho/H_C,\quad \Theta=\operatorname{tr}C^3/\rho,\quad
 D_C=\operatorname{tr}C^3-\rho^2/H_C,\quad \ell=H_CD_C/\rho^2.
\]
By (zb.1–2), \(\operatorname{Var}_F A_*+\operatorname{Var}\theta=O(\Delta)\) and \(\rho=Q+v^2+O(\Delta)=1+o(1)\). The R147 §2 cubic residual gives
\[
 \Delta\le bD_C+O(b\Delta).
\]
Indeed \(E\operatorname{tr}A_*^3=\operatorname{tr}C^3+O(\Delta)\) by the quadratic expansion with residual \(\operatorname{tr}[(A_*-C)^2(A_*+2C)]\) and (zb.1) for \(s>2\). Also \(\rho^2/H_C\le (1-b/U)/U+v^3+O(\Delta)\) by weighted Cauchy, and \(1-b/U-m^2=O(\Delta)\).
For \(\Delta=0\), (zb.1–2) and \(A_*^2=\theta A_*\) give a constant positive-definite scalar \(A_*\) (positivity by the floor below), hence a ball; take \(\Delta>0\).

Use S98w as in R147 §3 with \(\eta=5\|C\|_{\rm op}=o(1)\). One obtains
\[
 (.5-o(1)) b(1+\ell)D_C\le
 \sum_i c_i^2(c_i-\Theta)^2
 =|C^2-\Theta C|^2\le (.5+o(1))\Delta,                     \tag{zb.3}
\]
where \(c_i\) are the eigenvalues of C. Indeed on \(s\ge |C|/2\), the clipped eigenvalues exceed twice \(\|C\|_{\rm op}\) and on the complement \(s^2=O(|A_*-C|^2)\), so all the R147 projection errors remain \(O(\Delta)\) in norm. The lower bound uses
\(C\succeq T-bN\succeq(.5-o(1))b I\)
from R27 and \(Q\to1\), and the exact identity
\(\sum_i c_i(c_i-\Theta)^2=(1+\ell)D_C\).

Thus \(\ell=o(1),\ \mu,\Theta\sim1/U\), and
\(\Delta\sim bD_C\). Moreover all but \(o(D_C)\) of the sum
\(\sum_i c_i(c_i-\Theta)^2\) lies on a nonempty weak subspace, where \(c_i/b=1/2+o(1)\) uniformly: subtract the spectral floor in (zb.3) and choose a tolerance tending sufficiently slowly to zero. Let P be the orthogonal projection onto those modes and \(r=\operatorname{tr}P\ge1\), reusing the earlier cutoff variable's letter. Since \(bU\to0\),
\[
 D_C\sim br/(2U^2),\quad \Delta\sim b^2r/(2U^2),\quad
 \ell\sim br/(2U)\to0,\quad
 \sum_{i\notin P}(c_i-\Theta)^2=o(r/U^2).
\]
In particular
\[
                      |I-P-U C|^2=o(r),\qquad bd/U=o(1).
                                                               \tag{zb.4}
\]
To verify this, first \(|I-P-C/\Theta|^2=o(r)\) by the last sum and \(bU\to0\), so \(d+1=O(r+U^2)\). Also
\(U\Theta-1=O(\ell+U^{-2}+\Delta)\)
because \(v=O(1/U)\) and \(bU\to0\). Therefore \(U^2(U\Theta-1)^2=O(b^2r^2+U^{-2})=o(r)\) using \(b^2d\to0\). The second claim follows from \(d=O(r+U^2)\).

Since \(\|EA^2\|_{\rm op}\le\|EA_*^2\|_{\rm op}=o(1)\) and \(E|q-1|=o(1)\), \(EA^2=E q\nu\nu^\top\) gives \(\|N\|_{\rm op}=o(1)\). Apply the odd regression inequality R144 (144.1) to \(Y=\nu-Cx\): its gradient is \((A_*-C)\Pi,\ \Pi=I-\nu\nu^\top\), and \(b\|T^{-1}\|_{\rm op}\le3\), so
\[
 E|Y|^2=O(\Delta),\qquad E|P\nu|^2=O(b^2r),\qquad
 E|(I-P)x-U\nu|^2=o(r).                                       \tag{zb.5}
\]
The last two use \(\|S\|_{\rm op}\le2\), (zb.4) and \(U^2\Delta=O(b^2r)\). In particular ordinary even Poincaré gives
\[
 \operatorname{Var}(|(I-P)x|^2)\le4E|\Pi(I-P)x|^2=o(r).
                                                               \tag{zb.6}
\]

## 4. A radial test detects arbitrarily many weak modes

We now rule out \(r\to\infty\). The exact radial covariance identity is
\[
 \operatorname{Cov}(q,t)=2E[H\operatorname{tr} A^3-q^2+|\nabla A|^2]+bU\Lambda .
                                                               \tag{zb.7}
\]
Indeed \(\operatorname{div}_\gamma A^2=\nabla q/2\) by Codazzi, so integrating the divergence of \(A^2 X,\ X=\Pi x\), gives \(EX\cdot\nabla q=2E(u\operatorname{tr}A^3-q)\). Integrate the q drift for \(E[(q-1)q+b\operatorname{tr}A^3]=E|\nabla A|^2\), and use \(\operatorname{div}_\gamma X=d-t+bu\) and \(\operatorname{Cov}(q,u)=U\Lambda\).

The nonnegative dispersion \(H\operatorname{tr}A^3-q^2\) has expectation at least \((1-o(1))br/(2U)\). To check this, \(\operatorname{tr}P EA\sim br/2\) because
\[
 E\theta |P\nu|^2
 \le v E|P\nu|^2+\sqrt{\operatorname{Var}\theta\, E|P\nu|^2}=o(br).
\]
Also \(E\operatorname{tr}(P A^2)\le E\operatorname{tr}(P A_*^2)=O(b^2r)\), so \(\|\operatorname{tr}(PA)\|_2=O(br)\). On sets of probability tending to one where \(H/U,q\) tend uniformly to one use
\[
 H\operatorname{tr}A^3-q^2
 =H^{-1}\operatorname{tr}[A(HA-q I)^2]
 \ \ge (q^2/H)\operatorname{tr}(PA)-2q\operatorname{tr}(P A^2).
\]
This suffices as \(bU\to0\). It follows that for \(t_P=|Px|^2\),
\[
                   \operatorname{Cov}(q,t_P)\ge(1-o(1))br/U .
                                                               \tag{zb.8}
\]
In fact (zb.7) gives it with t. For the complementary covariance write \(q=m^2+2m(s-m)+(s-m)^2\). The linear error costs \(o(\sqrt{r\Delta})\) by (zb.6); the quadratic error is \(O(d\Delta)+o(\sqrt\Delta)=o(br/U)\), by (zb.4) on \(t\le 2d\) and Cauchy on \(t>2d\) using \(s\le\sqrt t\) and \(E[t^3;t>2d]=o(1)\). For this last routine tail bound, \(\mathscr D t=2(d-t+bu)\), \(|\nabla t|^2\le4t\), \(b\sqrt d\to0\) imply
\(Et^{j+1}\le(d+2j+1)(1-1/d)^{-1} Et^j\)
by \(bu\le t/d+b^2d/4\), so take \(j\le d/8\).

Now test ordinary stability on the centered even tensor \(F=(Px)(Px)^\top-S_P,\ S_P=P S P\). Write \(u_P=(Px)\cdot\nu,\ N_P=P N P,\ T_P=P T P\). The product drift gives exactly
\[
 0\ge-\mathcal Q(F)
 =E[(q-1)|F|^2]-2Eu_P^2+2 S_P:N_P+2b E(t_Pu_P)-2b S_P:T_P .
                                                               \tag{zb.9}
\]
All terms beyond the first are \(O(b^2r^2)=o(br^2/U)\). Indeed \(Et_P\sim r,\ Et_P^2=O(r^2)\) by Poincaré; and \(Eu_P^2=O(b^2r^2)\): integrating \(\mathscr D x_i=-x_i+b\nu_i\) against \(x_i\nu_i^2\) gives
\[
 E x_i^2\nu_i^2\le E\nu_i^2+\|x_i\nu_i\|_2(b\|\nu_i\|_2+2\|Ae_i\|_2).
\]
Sum over P and apply the preceding estimates, then \(u_P^2\le r\sum_{i\in P} x_i^2\nu_i^2\).

Put \(L=t_P-Et_P\); then \(EL^2=O(r),\ EL^4=O(r^2)\) by even Poincaré on \(t_P,L^2\), since \(E|\nabla L^2|^2\le16 E L^2 t_P\). Also
\[
 |\operatorname{Cov}(q,x^\top S_P x)|=O(\sqrt{r\Delta})+o(br/U)
\]
by the proof of (zb.8) with \(\operatorname{Var}(x^\top S_P x)=O(r)\). Thus
\[
 \begin{aligned}
 E[(q-1)|F|^2]&=-(1-Q)E|F|^2+2(Et_P)\operatorname{Cov}(q,t_P)
       +\operatorname{Cov}(q,L^2)-2\operatorname{Cov}(q,x^\top S_P x)\\
 &\ge -(1+o(1))br^2/U+(2-o(1))br^2/U-O(r\sqrt\Delta)-O(br/U)>0
 \end{aligned}
\]
with a margin asymptotic from below to \(br^2/U\). Here \(E|F|^2\sim r^2,\ 1-Q=b/U+O(\Delta)\sim b/U\) by (zb.4), and
\(\operatorname{Cov}(q,L^2)\ge -2m\operatorname{sd}(s)\|L\|_4^2-(\operatorname{Var}s) E L^2\).
Since \(r\to\infty\), this contradicts (zb.9).

## 5. Finitely many weak modes

Passing to a subsequence we may now suppose \(r\ge1\) fixed. Then \(d=O(U^2)\), \(U/\sqrt d\to1\) by (zb.4), \(E|X|^2=o(d)\), and \(\|X\|_4=o(U)\) by radial moment interpolation. Moreover
\[
 \sqrt\Delta=O(b/U),\quad \operatorname{sd}u=O(b),\quad
 |C-\mu I|=o(1),\qquad
 \|\theta-\mu\|_2=O(b/U).
\]
For the last bound \(|v-\Theta|=O(\sqrt\Delta)\) follows by projection of \(C^2-vC\) onto C, and \(\Theta-\mu=D_C/\rho=O(b/U^2)\). Therefore for \(w=|A-\mu\Pi|\) one has \(Ew=o(1),\ \operatorname{sd}w=O(b/U)\) by \(\|A-\mu\Pi-(C-\mu I)\|_2=O(b/U)\).

For clarity we include the R147 §§4–5 argument at this scale. Choose a weak eigenvector e of C with eigenvalue \(c\sim b/2\); write \(z=x\cdot e,\ \xi=\nu\cdot e,\ y=\xi-c z,\ p=Ez^2,\ f=z^2-p,\ h=u-U\). The drift of \(z^{2j}\) bounds all fixed moments uniformly (or use the recursion in R144), and
\(\|y\|_2+\|\nabla y\|_2=O(b/U)\) by (zb.5). Integrate the z drift against \(z y^2\) as above to get \(\|zy\|_2=O(b/U)\). Thus \(\|\xi\|_2+\|z\xi\|_2=O(b)\), \(p\to1,\ Ez^4\to3\); also \(\|z^2\xi\|_2=o(1)\) by the moment bounds.
The identity
\[
 E h z^2=E z(AX)\cdot e+b E h z\xi-E h\xi^2
\]
gives \(E h z^2=c+o(b)\): indeed replace \(AX=A_*X\) by \(CX\) in this row at cost \(O(b/U)\|z\|_4\|X\|_4=o(b)\), and \(E z X\cdot e=1+o(1)\) because \(\|u\|_2=O(U)\).
Similarly for probabilists' monic Hermite polynomials,
\(\mathscr D\mathsf H_4(z)=-4\mathsf H_4(z)+4b\xi\mathsf H_3(z)-12\xi^2\mathsf H_2(z)\)
with error \(o(1)\) in \(L^2\). Testing this with h, the same row replacement gives \(E h\mathsf H_4(z)=o(b)\) since \(E\mathsf H_3(z) X\cdot e=o(1)\) by \(E z^4-3p\to0,\ U\|\xi\|_2=o(1)\) and \(\|h\|_2=o(1)\). Hence \(E h f^2=4c+o(b)\).

Now \(q-Q=2\mu h+2(Ew)(w-Ew)+(w-Ew)^2-\operatorname{Var}w\). Thus
\[
 E[(q-1)f^2]\ge - (1-Q+\operatorname{Var}w) E f^2
                +2\mu E h f^2-o(b/U)
 \ge (2-o(1))b/U .
\]
But \(-\mathcal Q(f)=E[(q-1)f^2]+2E[f(bz\xi-\xi^2)]\), with last term \(O(b^2)=o(b/U)\); this contradicts ordinary stability and finishes the proof.
