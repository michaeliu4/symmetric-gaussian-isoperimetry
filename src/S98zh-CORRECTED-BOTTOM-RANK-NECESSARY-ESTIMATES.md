# S98zh. Bottom-rank pressure and shell constraints through pressure .17

**Corrected scope.** At a positive maximizing exterior-hazard contact of T133, consider an actual dimension-free winner with essential rank \(n=k+1\), pressure \(0<b\le.17\). Then \(S<.62(n-r),\ .14<l\le3.3\), the normalized curvature moment satisfies (zh.6) and (zh.9), and there is an explicit square bound on positive spectral excess (zh.10). These are necessary conditions, **not an exclusion**. The old §6 exclusion is withdrawn: \(\mathcal Q_1(x+u\nu)=\mathcal Q_1(x)-E|\nabla h|^2\), with coefficient one, not two, on the right. We require spare-line odd stability as well as ordinary even stability; this is not a prescribed-ambient assertion. The proof uses the exact shell identities of S98zg, with constants rederived here at the larger aperture. It uses neither S98zg's small-pressure conclusion nor an assumed radial/curvature cap.

## 1. Shape and pressure budgets

Retain T133, T134 and S98zg notation, and specialize to \(d=n-1=k\). The smooth compact even convex core has \(A=d\nu,\ \Pi=I-\nu\nu^\top,\ q=|A|^2,\ H=\operatorname{tr}A=u-b,\ u=x\cdot\nu,\ U=Eu,\ a=1/U,\ B=bU\); E denotes Gaussian boundary probability. Put
\[
 \ell=|x|^2-E|x|^2,\quad X=x-u\nu,\quad G=|X|^2,\quad
 h=u-U,\quad F=h/a,\quad p=au,\quad S=E|x-U\nu|^2=d+B-U^2.
\]
By S98s (s.1), \(1<b\sqrt d\le1+.413/d\), so \(d\ge35\) (for \(k=8\) use the established higher pressure bracket there). By T133,
\(R>\sqrt d,\ U>R,\ 0<S<n-r<1\), where \(r=1+R(R-b)\); the sphere cannot realize the strict deficit. Thus
\[
 a<b\le .17,\qquad 1<B<1.03,\qquad
 1\ge da^2=1+(S-B)a^2,\qquad R/U>.9849.
\]
Indeed \(B^2\le(1+.413/d)^2(1+B/d)\) and \(R/U>\sqrt{da^2}\).

Define
\[
 e=A-a\Pi,\quad D=E|e|^2,\quad W_0=|e|^2/a^2,\quad
 \mathcal Z=\operatorname{tr}A e^2,\quad z=\frac{E u\mathcal Z}{a^2 S},
 \qquad
 l=\frac{\Lambda}{a^4 S},\quad v=\frac{E F^2}{S},\quad
 \Lambda=1-Eq-ab.
\]
Beware that \(l\) uses \(a^4 S\), not \(a^2D\), and is distinct from the random \(\ell\). As usual
\[
 D=a^2 S(1-a^2 l),\quad 0\le2v\le l,\qquad
 q=1-a^2(B+S)+2a^2 F+a^2 W_0 .                                   \tag{zh.1}
\]
Indeed \((\mathscr D+1+q)F=S-W_0\) with \(\mathscr D\) the Gaussian surface drift, and ordinary stability gives \(\mathcal Q(F)=lS-2EF^2\ge0\).

Use \(N=E\nu\nu^\top,\ M=EA,\ Z=EA^2,\ T=Ex\nu^\top=M+bN,\ \widetilde A=A+a\nu\nu^\top,\ C=E\widetilde A=M+aN,\ L=C-aI,\ D_e=E(e-L)^2\). Then
\[
 C\preceq2aI,\quad T\preceq2.03aI,\quad
 E xx^\top=I-N+bT\preceq1.06I,\quad
 N\preceq a^2(\sqrt{1.06}+\sqrt S)^2 I\preceq4.12 a^2I .
\]
Here \(|L|^2\le D\), \(T=C+(b-a)N\), and the last bound uses \(\nu=a[x-(x-U\nu)]\).

We record precise initial bounds
\[
                      l\le3.3,\qquad C\succeq .497 B a I .           \tag{zh.2}
\]
First \(1-Eq\le2.03a^2\), and R27 gives \((3-Eq)T\succeq b(I+2N)\), so
\[
                 C/a\succeq \frac{B}{3-Eq}I+.94 N\succeq.485I .
\]
As \(Z=C^2+D_e-a^2N\),
\[
 M-bZ\succeq\left(1-a^2[4.12/.485+1.03(2+1/.485)]\right)C
       \succeq.63 C.
\]
In a C eigenbasis with eigenvalues \(a t_i\), let \(J=Z-aM=CL+D_e\). Then
\[
 \operatorname{tr} JC^{-1}J
 \le a\sum_i\left[t_i L_{ii}^2+
 \left(2(t_i-1)+\frac{\operatorname{tr}D_e}{a^2t_i}\right)(D_e)_{ii}\right]
 \le 2aD .
\]
Use \(D_e^2\preceq(\operatorname{tr}D_e)D_e\), with \(\operatorname{tr}D_e/a^2\le1-(t_i-1)^2\). The inverse price (134.2) gives \(l\le2B/[.63(1-b^2a^2)]<3.3\).

Now \(3-Eq=2+a^2(B+a^2l)\le2+1.126a^2\), hence \(C/a\succeq.491 B I\). For a unit C eigenvector i, \(N_{ii}\ge T_{ii}^2/1.06\ge(.491B a)^2/1.06\). Applying the same R27 estimate once more,
\[
 t_i/B\ge .5-a^2[1.126/4-.94\cdot.491^2/1.06]>.497.
\]
This proves (zh.2).

## 2. Hinge and Cayley estimates

Let \(f=(-F)_+\), \(m=Ef\), and \(H_-=E f W_0/S\). We have
\[
 m\le\tfrac12\sqrt{vS},\qquad
 H_-\le m+\frac{2m^2}{S}\le\sqrt{lS/8}+l/4.                            \tag{zh.3}
\]
Indeed \(\mathcal Q(F,f)=E(W_0-S)f=-\mathcal Q(f)\). Ordinary centered stability on \(f-pm\), equivalently
\[
 {\cal P}(g)=E[|\nabla g|^2+(1-q)g^2]-ab(Eg)^2\ \ge\ 2E(g-pEg)^2
\]
for every even g, gives \(\mathcal Q(f)\ge-2m^2\), since \(p\le1\) on the support of f. These Lipschitz tests follow by approximation. Thus \(H_-\le .125+.54l\), by \(\sqrt{l/8}\le.125+.25l\).

Apply the S98zg Cayley map \(\Psi(T)=2a(T-aI)(T+aI)^{-1}\), \(Y=\Psi(\widetilde A)\). We claim
\[
 E|Y-\Psi(C)|^2
 \le (1+S/1.49^2)(1.10+3.21l)a^4 S.                              \tag{zh.4}
\]
Indeed (zg.3)–(zg.4) rest only on the intrinsic logdet Simons identity and \(A>0\) (justified there). They bound the intrinsic derivative cost by \(a^2 J_0\), where
\[
 J_0=d(1-Eq)-b(U-b)=abS+d\Lambda\le (B+l)a^2S.
\]
The extra ambient cost \(2E\operatorname{tr} A^2Y^2\) is at most \(2a^2 E u{\cal Z}+8a^4 S\cdot a^2 H_-\). The free odd trace \(\mathcal Q_1(x)\ge0\) gives \(2E u\mathcal Z\le J_0-2\Lambda+2a^2 E h^2\le J_0\), as in (ze.3). As in (zg.6), use \(|Y-EY|^2\le8(|e|^2+D)\) and complete the square to get
\[
 (1-q)|Y-EY|^2\le a^2(B+2S)|Y-EY|^2+8a^2h^2.
\]
Ordinary stability on the ambient centered entries therefore gives
\[
 \frac{E|Y-EY|^2}{a^4 S}\le
 \frac{2B+6l+8a^2 H_-}{2-3.03a^2}\le1.10+3.21l .
\]
Finally \((EY-\Psi(C))(C+aI)=-E[(Y-EY)(\widetilde A-C)]\) by the resolvent identity. Cauchy proves (zh.4).

## 3. Tightening the shell; a cubic price

We first improve \(S<1\) to \(S<.62\). Use the noncommuting transfer of S98zg §2 for
\(\varphi(t)=t(t-a)^2/(1+1.2t)\) and \(W=E\operatorname{tr}\varphi(\widetilde A)\). For precision, write \(a x_i,a y_j\) for eigenvalues of \(C,\widetilde A\) with squared eigenbasis overlaps \(p_{ij}\), using \(x,y\) for a representative pair. Linear terms about \(a x\) vanish after summation and averaging. Thus
\[
 W-\operatorname{tr}\varphi(C)
 =E\sum_{ij}p_{ij}\frac{(ay-ax)^2}{1.2}
 \left[1-\frac{(1+1.2a)^2}{(1+1.2ax)^2(1+1.2ay)}\right].
\]
At \(m_0=.445<.49/(1+.204\cdot.49)\), \(\operatorname{tr}\varphi(C)\ge m_0a|C-aI|^2\). For \(t=1.2a\), the positive part of \(m_0+[(1+t)^2/((1+tx)^2(1+ty))-1]/t\) is at most \([2.65-.909(2x+y)]_+\). Multiplying this by \((x+1)^2(y+1)^2/16\) costs less than .475: by AM-GM it is at most
\(.909(1+x)^2(1+2.65/.909-2x)_+^3/108\), decreasing from \(x=.49\). This multiplier is the inverse square of the divided difference of \(\Psi\). Consequently
\[
 \frac{W}{a^3 S}\ge .445(1-a^2l)-.475\cdot1.46a^2(1.10+3.21l)
 \ge .422-2.68a^2l .
\]
By (134.1), \(n-r-S>UR(U+R-b)(\Lambda+\omega W)/(b+\omega)\), \(.586<\omega<1.2\). As \(.9849\cdot1.956\cdot .586/.756>1.49,\ .9849\cdot1.956/1.37>1.40\), this gives
\[
 (n-r-S)/S>1.49(.422-2.68a^2 l)+1.40 a l>.628 .
\]
Thus \(S<.62(n-r)\), as claimed.

Now \(x\in[.497,1.79]\) since \(\|C-aI\|_{\rm op}\le a\sqrt S\). With \(m_1=.497 B\le.512\), the companion transfer (zg.9) at the present constants is
\[
        z\ge m_1(1-a^2 l)-.34\,\frac{E|Y-\Psi(C)|^2}{a^2 S}
                       -1.9a^2 H_- .                               \tag{zh.5}
\]
Indeed put \(g(y)=y(y-1)^2\), \(t=a^2f\in[0,1]\). The tangent remainder at x is \((y-x)^2(y+2x-2)\). We have
\[
 p g(y)\ge (1-t)g(y)\ge g(x)+g'(x)(y-x)
       +\min(m_1,y+2x-2)(y-x)^2-1.9t(y-1)^2.
\]
For \(y\le1.9\) use the trivial \(g(y)\le1.9(y-1)^2\); otherwise it suffices at \(t=1\) to bound the tangent plus \(.512(y-x)^2\) by \(1.9(y-1)^2\). Its x derivative is \((6x-4-1.024)(y-x)\), so check the endpoints. At \(x=.497\) the tangent is nonpositive and \(.512(y-.497)^2\le1.9(y-1)^2\); at \(x=1.79\) the difference from the target is a quadratic in y with positive leading coefficient and discriminant below \(-.17\). As above,
\[
 [2.512-2x-y]_+\,(1+x)^2(1+y)^2/16
   \le(1+x)^2(3.512-2x)_+^3/108<.34 .
\]
This proves (zh.5) by summing and averaging, since \(g(x)\ge m_1(x-1)^2\).

Now \(H_-\le.06+.62l\) by (zh.3), and \(1+S/1.49^2<1.28\). Hence
\[
               z\ge .497B-a^2(.594+3.09l)
                 \ge .497B-.0172-.0894l.                          \tag{zh.6}
\]

## 4. The pressure cannot be small relative to the shape error

Here the relevant dimensionless defect is \(l\), not \(b\). Exactly
\[
 E q\ell=2 E u{\cal Z}+(2+B)\Lambda-2a^2 E h^2\ge 2 E u{\cal Z}.
\]
Indeed \(\operatorname{div}_\gamma A^2=\nabla q/2,\ \mathscr D\ell=-2\ell+2bh\) give \(E q(\ell-bh)=2E(u\operatorname{tr}A^3-q)\), while \(Eqh=U\Lambda\) and \(E(u\operatorname{tr}A^3-q)=E u{\cal Z}+\Lambda-a^2 E h^2\).
Also
\[
 E\ell^2=2EG+b E h\ell\le2S+(b^2/8)E\ell^2\le2.01S .
\]
Cauchy for \(\mathcal P\), since \(\mathcal P(1)=\Lambda,\ \mathcal P(1,\ell)=-E q\ell\), yields
\[
  2 z\le \sqrt{6.01l},\qquad
  \mathcal P(\ell)=4EG+E(1-q)\ell^2\le6.01S .
\]
Comparing with (zh.6) at \(l=.14\) gives
\[
                             l>.14 .                                \tag{zh.7}
\]

## 5. A one-sided cubic support bound

Use Brendle's submanifold log-Sobolev inequality (Corollary 2 of arXiv:1908.10360 with \(\sqrt2\) dilation, normalization as in S98l):
\[
 \operatorname{Ent}_E(g^2)\le2E|\nabla g|^2+
 [\log(\sqrt{2\pi} P_*)+b^2/2] E g^2
 \le2E|\nabla g|^2+.362E g^2.
\]
Here \(P_*\) is the actual Gaussian perimeter. At the T133 contact \(P_*<J(w)\le1/\sqrt\pi\), and \(\frac12\log 2+.17^2/2<.362\).

Since \(-\mathscr D f\le 2 f+S\) weakly by (zh.1) (on \(F<0\), \(-\mathscr D f=2f+S-a^2(B+S)f-2a^2f^2-pW_0\)), we obtain
\[
 \frac{\|f\|_3}{\sqrt S}
        \le2.125\big[\sqrt{l/2+.02}+.077\big].                         \tag{zh.8}
\]
For details set \(Y_t=\|f\|_t,\ A_0=\sqrt{v S},\ c=Ef/A_0\le1/2\), treating \(A_0=0\) separately. Because \(E F_+=Ef\),
\(Y_2\le A_*:=A_0\sqrt{1-c^2}\). For \(2\le t\le3\), apply the entropy inequality to \(f^{t/2}\) and the weak subsolution inequality against \(f^{t-1}\). This gives
\[
 Y_t'\le\left(\frac1{t-1}+\frac{.362}{t^2}\right)Y_t
                  +\frac{S}{2(t-1)}\frac{E f^{t-1}}{Y_t^{\,t-1}} .
\]
All tests follow by Lipschitz approximation; \(Y_t>0\) if \(A_0>0\). By Hölder,
\(E f^{t-1}\le A_*^{t-1}(c/\sqrt{1-c^2})^{3-t}\).
For a scalar upper solution starting at \(A_*\) and increasing, replace the ratio on the right by \((c/\sqrt{1-c^2})^{3-t}\), since this bound is valid whenever \(Y_t\ge A_*\). Integration and convex interpolation in t of the last power give
\[
 Y_3\le 2e^{.362/6}
 \left[A_*+\frac S2\left(\log2-\tfrac12+(1-\log2)\frac c{\sqrt{1-c^2}}\right)\right]
 \le2.125\big[\sqrt{vS+.0316 S^2}+.0967 S\big].
\]
For the second step use \(1/\sqrt{1-c^2}\le2/\sqrt3\), then Cauchy on \((\sqrt{1-c^2},c)\). This proves (zh.8) since \(S<.62\).

## 6. Companion inequality and the positive spectrum

By the odd test \(x+u\nu\) as in S98zg §1, 
\[
 E|\nabla h|^2\le\mathcal Q_1(x)
       =J_0-2E u{\cal Z}-2\Lambda+2a^2 E h^2.
\]
Indeed \(\mathcal Q_1(x,u\nu)=-E|\nabla h|^2\) and \(\mathcal Q_1(u\nu)=E|\nabla h|^2\). Also \(\mathcal Q(h)=a^2l S-2E h^2\) gives
\[
 E|\nabla h|^2=a^2l S+E(q-1)h^2
 \ge a^2 S\big[l-a^2(B+S)v-2a^2 E f^3/S\big].
\]
Thus
\[
 2z\le B-(2+B-S)a^2l+(2+B+S)a^2v+2a^2 E f^3/S
      \le B-\tfrac12(2+B-3S)a^2l+2a^2 E f^3/S.
\]
By (zh.8), \(E f^3/S\le2.125^3\sqrt{.62}(\sqrt{l/2+.02}+.077)^3\le .08+6l\): the middle expression is convex on \([.14,3.3]\), with endpoint values below .405 and 19.40. Consequently
\[
                     z\le B/2+a^2(.08+5.72l).                           \tag{zh.9}
\]
Here \(5.72\) uses \((2+1-3\cdot.62)/4=.285\).

More quantitatively, writing \(e_+\) for the positive part in the spectral decomposition, one has
\[
                E|e_+|^2\le a^4 S(2.3+21.1l).                        \tag{zh.10}
\]
Indeed, repeat the transfer (zh.5) with \(m_1\) replaced by \(\gamma=B/2-.07 a^2\), a valid lower bound for \(x\) by the last estimate before §2, and \(g\) replaced by
\(g_*(y)=g(y)-.48(y-1)_+^2\). We have \(g_*(x)\ge\gamma(x-1)^2\) for \(x\ge\gamma\); the Taylor remainder at x is at least \((y+2x-2-.48)(y-x)^2\), since the derivative of the positive square is 2-Lipschitz. For \(y\le2.4\) use \(g(y)\le2.4(y-1)^2\); for \(y>2.4,\ x\le1.79\), the tangent to \(g_*\) at x is at most the tangent to g. As before, the latter plus \(.515(y-x)^2\) is at most \(1.92(y-1)^2\): checking x at .497 and 1.79 suffices by the sign of the derivative. This gives globally
\[
 p g(y)\ge .48 (y-1)_+^2 +g_*(x)+g_*'(x)(y-x)
    +\min(\gamma,y+2x-2-.48)(y-x)^2-2.4t(y-1)^2.
\]
The multiplier cost is at most
\((1+x)^2(3.995-2x)_+^3/108\le.562\).
Hence
\[
 z\ge .48\frac{E|e_+|^2}{a^2 S}
   +\gamma(1-a^2 l)-.562\cdot1.28 a^2(1.10+3.21l)-2.4a^2(.06+.62l).
\]
Combining with (zh.9) gives (zh.10).
