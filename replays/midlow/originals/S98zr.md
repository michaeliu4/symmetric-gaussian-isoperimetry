# S98zr. Bottom-rank moving-frame exclusion through pressure .16

**Scope.** At an actual positive maximizing paired-hazard contact as in T133, bottom effective rank \(n=k+1\) is impossible for \(.115\le b\le.16\). The argument also works down to .10 by adjusting one tail charge as noted at the end. It uses the spare-line odd tests on a genuine dimension-free contact, not just ordinary finite-dimensional stability. There is no assumed pointwise curvature bound or closeness to a sphere.

The main ingredients are the moving-frame square (S98zo), the improved odd spectral estimate (S98zq, corrected version), and a change of expression on large displacements. Rather than paying a moment price for the far radial tail as in S98zp, **turn off the radial integration by parts before the angular coefficient can grow**. On the low-support and high-radius regions, instead of paying for all mixed derivatives via a spectral gap, use the normal column of the moving frame exactly. This brings in \(A(X,X)\ge0\). The remaining scalar comparisons are provided for direct checking.

## 1. Notation and input bounds

Use S98zh, S98zl, S98zm. In particular \(E\) is surface Gaussian probability on the smooth compact convex essential core, \(A=d\nu,\ q=|A|^2,\ u=x\cdot\nu,\ X=x-u\nu,\ G=|X|^2\), and \(\Pi=I-\nu\nu^\top\). Put
\[
 a=1/Eu,\quad B=b/a,\quad \epsilon=a^2,\quad S=E|x-\nu/a|^2,\quad
 p=au,\quad F=(p-1)/\epsilon,\quad\ell=|x|^2-E|x|^2,\quad L=\epsilon\ell,
\]
\[
 X_*=aX,\quad t=\epsilon|x|^2=1+\epsilon S+L,\quad D=|X_*|^2=t-p^2.
\]
We have \(0<S<.62,\ 1<B<1.03,\ \epsilon\le.0256,\ \epsilon S<.016,\ p>1.7a>.189,\ B\epsilon/p=b/u<.095\). Also
\[
 EF^2\le.335S,\quad E\ell F>.34S,\quad 1.98S<E\ell^2\le2.01S,\quad
 \|F\|_4\le3.82(S/.62)^{1/4}.
\]
Indeed \(E\ell^2=2(S-\epsilon EF^2)+B\epsilon E\ell F\); the proof in S98zq §3 gives \(\|\ell\|_4<3(S/.62)^{1/4}\), \(\|F_-\|_4<2(S/.62)^{1/2}\) by retaining \(\sqrt{S/.62}\) in the respective second-moment inputs, and \(2F_+\le S+|\ell|\).

Use
\[
 \Sigma=Exx^\top,\quad K=E(\nu x^\top/p)\Sigma^{-1}/a,\quad H_0=Kx-\nu/(ap).
\]
The following estimates hold with operator norms on constant matrices:
\[
 \begin{gathered}
 \|K\|<1.70,\quad\|K^{-1}\|<2.25,\quad\|\Pi K^\top\nu\|<.68,\quad
 \|\Pi K^{-1}\nu\|<1.09,\\
                 E|\nabla H_0|^2>1.3135 E|H_0|^2                         \tag{zr.1}
 \end{gathered}
\]
(with non-strict inequality if \(H_0=0\)). For details, \(\Sigma=I-E\nu\nu^\top+bE\nu x^\top,\ E\nu\nu^\top\preceq3.24\epsilon I\), \(M=E\nu x^\top/a\) is symmetric with eigenvalues in
\([.497,1+a\sqrt{.62(2.3+21.1\cdot.67)}+.03\cdot3.24\epsilon]\)
by (zh.2),(zh.10). Thus \(.9297 I\preceq\Sigma\preceq1.01I\). The estimate from S98zp §1 (or directly by Cauchy with \(E x_e^4\le3.36,\ E x_e^8\le137,\ E\nu_i^4/p^2\le3(3.24\epsilon)^2\) as in S98zm) reads
\[
 \|K\Sigma-M\|\le
 \epsilon\sqrt{.335\cdot.62}
 \left[3(3.24)^2\big(3.36+(2/1.7^2)\sqrt{137\cdot.335\cdot.62}\big)\right]^{1/4}
 \le1.76\epsilon.
\]
Consequently \(\|K-I\|\le(\|M-I\|+1.76\epsilon+.0703)/.9297<.68\) and
\[
 \|K^{-1}-1.4I\|
 \le\|M^{-1}-1.4 I\|+.0703/.497+
       1.01\cdot1.76\epsilon/[.497(.497-1.76\epsilon)]<1.09 .
\]
Also \(\|K^{-1}\|\le1.01/(.497-1.76\epsilon)<2.25\). For the spectral estimate, as in S98zj §4 the x projection onto odd drift modes above the first n has operator norm at most \(j=1.03\epsilon\sqrt{.62}/.32\), by S98zq. Since \(EH_0x^\top=0\), the fraction of the squared norm of \(H_0\) on the first n modes is at most \(j^2/(.9297-j^2)\) by inverting the low projection of x there. Now \(1.32(1-j^2/(.9297-j^2))>1.3135\).

## 2. The form and the two ways to estimate it

Put
\[
 r=1+BL/4,\quad \theta=(2/B)(1-r^{-2})-.15,\quad
 \sigma=1-.075 B,\quad w=\theta'=r^{-3},\quad h=p^{-2}-pw ,
\]
\[
 Z=F-B\ell/4,\quad \mathcal W=a\nabla Z/p^2,\quad
 \phi=(r^{-2}-p^{-2})/(2\epsilon),\quad z=\epsilon p\phi .
\]
Here \(r>.738,\ \sigma\in[.922,.925]\). The additive shift of \(\theta\) is used only in (zo.3); the ordinary test \(p\phi\) is separately chosen with the unshifted primitive. Take \(\epsilon\) times left minus right in (zo.3), add the zero expectation of \(-B\sigma p^2\mathcal W\cdot K^{-1}\nu\) by (zo.1), and subtract
\[
           \epsilon[.60\mathcal Q(p\phi)+.17\mathcal Q(p\ell)]
\]
with the ordinary Jacobi form. By (zk.2) the result is at most
\[
 2\epsilon[.60(E p^2\phi)^2+.17(Ep^2\ell)^2]<.035\epsilon^2 S .       \tag{zr.2}
\]
Indeed \(EZ^2/S\le.335-.17+1.03^2(2.01)/16<.299\),
\[
 |E p^2\phi|=|E[Z/r+\epsilon Z^2/(2r^2)]|
 \le\epsilon S\big[.2575\sqrt{.299\cdot2.01}/.738+.299/(2\cdot.738^2)\big]
 <.546\epsilon S,
\quad
 |E p^2\ell|\le\epsilon S(2\sqrt{.335\cdot2.01}
        +.0256\cdot3.82^2\sqrt{2.01/.62})<2.315\epsilon S .
\]

As in S98zp §2, integrating \(wD_1-2\epsilon w'G=-\operatorname{div}_\gamma(wX)\) pays for the last term of (zo.3) exactly. By (zr.1) and pointwise Young the resulting H block satisfies
\[
 E[|\nabla H_0|^2-|H_0|^2+B\epsilon(|H_0|^2/p-p^2w H_0\cdot(\nabla H_0)X)]
 \ge E[\rho |\nabla H_0|^2+\tau |H_0|^2],
\]
\[
 \rho=.16-.18p^4 w^2 D,\qquad
 \tau=.103+B\epsilon/p-B^2\epsilon/.72 .
\]
These are positive since \(p^4D/r^6\le4t^3/(27r^6)<.40\), by maximizing separately on \(L\le0,\ L\ge0\) using \(t\le1.016+L\). Write \(c=B^2/(4\rho),\,d_0=B^2\epsilon/(4\tau)\).

The remaining terms of the combined form, inside E, are
\[
\begin{aligned}
 &2|\mathcal W|^2+Bp^{-2}X_*\cdot\mathcal W
   +B\theta(p^2|\mathcal W|^2+(B/2)X_*\cdot\mathcal W)
   -B\sigma p^2\mathcal W\cdot K^{-1}\nu\\
 &+B(hX_*-\theta p^2\mathcal W)\cdot(\nabla H_0)^\top\nu
       -a B p h H_0\cdot K X_*\\
 &+.60[(2-B\epsilon/p)z^2/\epsilon-|\mathcal W+(B/2)hX_*|^2]
       +\mathscr B .
\end{aligned}                                                         \tag{zr.3}
\]
Here \(\mathscr B\) is the tapered radial test. Put \(\Omega=(1-16L_+^4)_+\). Integrate the fraction \(\Omega\) of the gradient square in the ordinary test \(p\ell\), leaving the rest unchanged. The result, after dropping a term with nonnegative expectation \( .34 B\epsilon S E p L\), is
\[
\begin{split}
 \mathscr B={}&.68 p^3\Omega L X_*\cdot\mathcal W
       + .17 Bp\Omega L [L-2(p-1)]\\
       &+.17p^2(1-\Omega)
       [(2/\epsilon-B/p)L^2-(4+16\,1_{L<.5})D-2B\epsilon S L/p].
\end{split}                                                         \tag{zr.4}
\]
Indeed the unintegrated expression is \(.17[(2-B\epsilon/p)p^2 L^2/\epsilon-4p^2D]\). Use \(\mathscr D\ell=-2\ell+2B\epsilon F\) in the part with \(\Omega\), just as in corrected S98zp §2, and the extra derivative there gives \(4\Omega' L=-16(1-\Omega)\) up to \(L=.5\). At an endpoint use the left derivative, which only weakens a lower bound if needed.

We show that the expression (zr.3) plus \(\rho |\nabla H_0|^2+\tau |H_0|^2\) is at least \(.020 L^2\) everywhere. Since \(.020 E L^2>.0396\epsilon^2 S\), this contradicts (zr.2).

## 3. The bulk: \(p\ge.8,\ L\le.5\)

Thus \(p\le1.232,\ L\ge-.376\), and \(d_0<.079\). As in corrected S98zp use
\[
 p X_*=a p K^{-1}H_0+K^{-1}\nu-p^2\nu .
\]
Complete the two derivative and vector squares paying
\[
 c|hX_*-\theta p^2\mathcal W|^2+
 d_0|\sigma p^3K^{-\top}\mathcal W-ph K X_*|^2.
\]
The mixed term in the latter uses \(K^{-1}K=I\). The resulting lower bound is
\[
 \mathcal A|\mathcal W|^2+\mathcal C X_*\cdot\mathcal W+\mathcal D,
\]
\[
\begin{aligned}
 \mathcal A&=1.4+B\theta p^2-c\theta^2p^4-.343p^6,\\
 \mathcal C&=B(p^{-2}-\sigma p^3+B\theta/2)+.68\Omega p^3 L
      -.60 B h +2c h\theta p^2+2d_0\sigma p^4 h,\\
 \mathcal D&\ge46.08 z^2 -D h^2(c+.229p^2+.16)
                    +\mathscr B-.68p^3\Omega L X_*\cdot\mathcal W .
\end{aligned}                                                       \tag{zr.5}
\]
Indeed \(.079\cdot.925^2(2.25)^2<.343\), \(.079(1.7)^2<.229\). Use
\[
 z=Z_0(p-r),\quad Z_0=(1+r/p)/(2r^2),\qquad
 h=-T_0 z,\quad T_0=2/p+2p/[r(p+r)] .
\]
The mixed coefficient is \(C_0 L+C_1 z\), where
\[
 C_0=.68\Omega r^3-B^2\sigma(1+r+r^2)/4,\qquad
 C_1=-2B/p-(B\sigma-.68\Omega L)(p^2+pr+r^2)/Z_0
                         +T_0(.60 B-2c\theta p^2-2d_0\sigma p^4).
\]
The taper contribution (second line of (zr.4)) for \(0<L\le.5\) is at least
\[
       p^2 L^2 J(L)-\min(11p^4,14p^2) z^2,\qquad
 J(L)=2.72L^2[78L^2-10.05L-.32-162L^4].                             \tag{zr.6}
\]
To see this use the *exact* \(D=\epsilon S+(1-B/2)L-B^2 L^2/16-2p r^2 z\).
The mixed loss \(2.72\cdot40\,p^3 r^2 L^4 z_-\) (negative part) is bounded by the last square term in (zr.6) and \(2.72\cdot162 p^2 L^8\): when \(z<0\), \(p\le r\le1.129\), and \(400\cdot 2.72\max(1.129^4/11,1.129^6/14)<162\). The rest uses \(2/.0256-1.03/.8+20/16>78\). Take \(J=0\) for negative L and omit the z loss there.

Here are the short endpoint checks of the resulting binary quadratic form. For \(p\in[i,j],\ L\in[l,u_0]\), write
\[
 r_m(x)=1+x/4+.0075\min(x,0),\quad r_M(x)=1+x/4+.0075\max(x,0),
 \quad r_-=r_m(l),\quad r_+=r_M(u_0),
\]
\[
 d_*=1.016+u_0-i^2,\quad z_*=(1+r_+/j)/(2r_+^2),\quad
 T_*(r')=2/i+2i/[r'(i+r')].
\]
Define \(\theta_b(x)=2[1-(1+b x/4)^{-2}]/b-.15\), with b here a dummy scalar, and
\[
 U_*=[\theta_1(u_0)]_+ j^2,\quad V_*=\min(.38,[-\theta_{1.03}(l)]_+ j^2),\quad
 c_*=\frac{.26523}{.16-.18(4/27)(1.016+u_0)^3/r_m(u_0)^6}.
\]
Then \(-V_*\le\theta p^2\le U_*\), \(c\le c_*\). Indeed \(\theta\) is decreasing in B; on \([-.376,0]\), \(-\theta_{1.03}(L)(1.016+L)\) decreases from a value below .38 by differentiation, and \(t^3/r^6\) is bounded using \(t\le1.016+L\) and monotonicity of \((1.016+L)^3/r_m(L)^6\). Also \(D T_0^2\le d_* T_*(r_m(u_0))^2\), since T decreases with p and r and \(D T_0^2\) increases with L for fixed p (the absolute log derivative of \(T_0\) in L is at most \(B/(2r)\), and \(B D/r<1.03\cdot .876/.903<1\)).

Put
\[
 A(y)=1.4-.343 y^6+\min(0,-1.03V_*-c_*V_*^2,U_*-c_*U_*^2),
 \quad D_*=d_*/A(i).
\]
The endpoint \(A(\sqrt{1.016+u_0})\) is positive, so \(\mathcal A\ge A(p)>0,\ D/\mathcal A\le D_*\) by concavity in \(p^2\). Bounds for \(|C_0|, |C_1|\) are respectively
\[
\begin{aligned}
 c_0&=\max(.68\Omega(l) r_+^3-.922(1+r_-+r_-^2)/4,\
              1.03^2\cdot.925(1+r_++r_+^2)/4-.68\Omega(u_0) r_-^3),\\
 R_*&=2.06/i+(.953-.68l\Omega(u_0))(j^2+jr_++r_+^2)/z_*,\\
 c_1&=\max(R_*+T_*(r_-)[.147j^4+2c_*U_*-.60]_+,\
                    T_*(r_-)(.618+2c_*V_*)-2/j).
\end{aligned}
\]
Here the only negative-L row has \(u_0=0\). These follow by the two signs separately.

Let \(J_*\) be \(0,-.018,.057,1.095\) in the four consecutive L intervals of the table. These are lower bounds for J: on the positive interval \(J'(L)/(2.72 L)=312L^2-30.15L-.64-972L^4\) has just one root through .5 by the two-sign rule and the sign at .5. This minimum lies in \([.119,.120]\), where the absolute derivative is below .02 by direct differentiation, and \(J(.12)>-.0171\).
Set
\[
\begin{aligned}
 g_*&=\min_{y=i,j}(.0849\,y\Omega(u_0)+J_* y^2-.020),\\
 y_*&=46.08-1_{\{u_0>0\}}\min(11j^4,14j^2)
         -d_*T_*(r_m(u_0))^2(c_*+.229j^2+.16),\\
 k_*&=.176\Omega(l) j/z_* .
\end{aligned}
\]
The lower bound after subtracting \(.020L^2\) and completing in \(\mathcal W\) is
\[
 g_*L^2+y_* z^2-2 k_*|Lz|-D_*(c_0|L|+c_1|z|)^2/4 ,
\]
since \(L-2(p-1)=(1-B/2)L-2z/Z_0\). Its sufficient Schur sign is
\(M_*=4(g_* y_*-k_*^2)-D_*(y_*c_0^2+g_* c_1^2+2k_*c_0c_1)>0\).
Direct lower bounds by endpoint substitution are
\[
\begin{array}{cc|rrrr}
[l,u_0]&[i,j]& A(\sqrt{1.016+u_0})&g_*& y_*&M_*\\\hline
[-.376,0]&[.8,1.008]&.35&.047&35&4.10\\
[0,.20]&[.8,1]&.51&.034&19&1.62\\
 &[1,1.17]&.39&.044&22&3.05\\
[.20,.35]&[.8,1]&.51&.068&14&1.52\\
 &[1,1.17]&.51&.100&18&4.50\\
[.35,.50]&[.8,.9]&.20&.680&14&4.89\\
 &[.9,1]&.20&.866&17&15.4\\
 &[1,1.12]&.20&1.07&17&12.9\\
 &[1.12,1.232]&.20&1.35&19&33.2
\end{array}
\]
These intervals exhaust the bulk by \(p^2\le1.016+L\).

## 4. The normal-column change on the rest of the surface

Here we use \((\nabla H_0)^\top\nu=\Pi K^\top\nu+\mathcal V\), where
\[
 \mathcal V=a\nabla F/p^2=\mathcal W+\frac{B}{2p^2}X_*,
 \qquad X_*\cdot\mathcal V\ge0 .
\]
The last sign uses \(A\succeq0\). Write \(y=p/r,\ J=1-y^2,\ I=1-y^3,\ M=.68|\theta|+1.01\) (J now denotes this new scalar). Then \(z=-J/(2p),\ hp^2=I\). Substituting the exact normal column in (zr.3) cancels the two terms containing \(\theta p^2\mathcal V\cdot\mathcal W\). In particular the derivative terms simplify to
\[
 1.4|\mathcal V|^2+(.68p^3\Omega L-.4 B p w)\, X_*\cdot\mathcal V
    -B p^2\mathcal V\cdot(\theta K^\top+\sigma K^{-1})\nu .
\]
There remains the angular constant term \(B^2X_*\cdot(\theta K^\top+\sigma K^{-1})\nu/2\), as well as \(B h X_*\cdot K^\top\nu\). Drop \(\rho|\nabla H_0|^2\), pay for the H term via \(\tau\), use (zr.1) and complete the square in \(\mathcal V\). The result multiplied by \(p^2\), after subtracting \(.020p^2L^2\), is at least
\[
 \frac{.285}{\epsilon}J^2+\mathscr B_*-.020p^2 L^2
  -\left[
  .701|I|\sqrt D+.531p^2 M\sqrt D
  +2.89d_0 I^2D+.16p^4w^2D
  +\frac{(1.03 p^3 M+c_x\sqrt D)^2}{5.6}
  \right],                                                        \tag{zr.7}
\]
where
\[
 \begin{split}
 c_x&=.412 p^2w+.68p^4 L_-,\\
 \mathscr B_*&=.17 B p^3\Omega L[-L-2\epsilon S+2p(p-1)]\\
 &\quad+.17p^4(1-\Omega)
  [(2/\epsilon-B/p)L^2-(4+16\,1_{L<.5})D-2B\epsilon S L/p].
 \end{split}
\]
In particular the coefficient .285 comes from \(.60(2-B\epsilon/p)/4>.285\), and no factor of support is omitted in the angular constant. We prove nonnegativity in two ranges.

## 5. Small support \(p\le .8,\ L\le .5\)

Here \(d_0<.079\), \(J>0\), \(0\le I\le1.5J\); we give the elementary prices in units of \(J^2\). Their sum must be less than \(.285/\epsilon>11\).

**Negative L.** We have
\[
 J\ge.21+.39 D,\quad \sqrt D/J\le1.75,\quad\sqrt D/J^2\le5.41,
 \quad p^2|\theta|\le .40,\quad p^2w\le.89,\quad p^4 L_-\le.16 .
\]
Indeed \(r\ge1-.2575(1.016-p^2-D)\); for \(D\le.376\) the quotient \(p^2/r^2\) is bounded using this denominator at \(p=.8\), by monotonicity. The resulting lower bound on J is concave in D, so check its endpoints. For \(D\ge.376\), use \(p^2\le1.016+L-D,\ r\ge1+.2575 L\) to get \(J\ge D-.016\) by differentiating the quotient in L. The next two bounds maximize the resulting one-variable ratios. For the last three use \(p^2\le\min(.64,1.016+L)\): in particular
\((1.016+L)[.15+2((1+.2575L)^{-2}-1)/1.03]<.40\)
on \([-1.016,0]\), by clearing the denominator and checking the cubic at its endpoints and derivative roots. Similarly \(p^2 w\) is bounded at \(L=-.376\), and \(p^4 L_-\le 4(1.016)^3/27\).

The five bracketed losses in (zr.7), in their order, divided by \(J^2\), are at most
\[
                   1.85,\quad2.65,\quad .53,\quad .39,\quad3.52.
\]
For instance use \(p^2M\le .64\cdot1.01+.68\cdot.40,\ p^3 M\le .8p^2M\), so the last bound uses
\((1.03(.8)(.64\cdot1.01+.68\cdot.40)/.21+1.75(.412\cdot.89+.68\cdot.16))^2/5.6\).
Since \(L_--2p(1-p)\le .016+(1-p)^2\) and \(p^3(1-p)^2<.035\), the combined loss from \(-\mathscr B_*+.020p^2 L^2\), divided by \(J^2\), is at most
\[
 \frac{.176(.035+.016\cdot .512)1.016+.020\cdot .64(1.016)^2}{.21^2}<.48.
\]
This suffices.

**Nonnegative L.** Now \(J\ge1-p^2\ge.36,\ D\le1.516-p^2,\ |\theta|\le .28,\ w\le1\); thus \(\sqrt D/J<2.61,\ \sqrt D/J^2<7.23\). The five losses as above are respectively at most
\[
                  2.75,\quad 2.96,\quad.79,\quad.45,\quad 1.08.
\]
Use \(M\le1.01+.68\cdot.28\) and \(c_x\le.412\cdot .64\). The first line of \(\mathscr B_*\) and the target \(.020p^2L^2\) cost together at most
\((.176\cdot.512\cdot.5\cdot1.033+.020\cdot.64\cdot.25)/.36^2<.39\).
For the last line, \(2B\epsilon S/p<.12,\ 2/\epsilon-B/p>74\), so bound its loss by
\[
 \frac{2.72 L^4}{.36^2}\, p^4(20.32+20.18L-74L^2-20p^2)_+
 \le\frac{2.72 L^4(20.32+20.18L-74L^2)^3}{2700\cdot.36^2}<.97 .
\]
The first comparison maximizes in \(p^2\); for the second take the derivative (the positive critical point gives less than .959). This also suffices.

## 6. Large radius \(L\ge.5\)

Here \(\Omega=0,\ w^2<.5,\ D+p^2\le1.016+L\). We have \(M\le1.40\) on \([.5,1]\) and \(M\le2.27\) above, by \(\theta_1(1)=.57,\ \theta_1(\infty)=1.85\). In (zr.7) first
\[
 \mathscr B_*-.020p^2L^2\ge 12.04 p^4L^2-.68 p^4D
\]
by \(B\epsilon/p<.095,\ 2B\epsilon S/p<.12,\ p>.189\).
The fourth and fifth losses there and the last .68 term together cost at most
\[
 p^4\big[.806D+(1.5/5.6)(1.03 M)^2p^2\big]\le4.90 p^4 L^2 .
\]
Indeed use \((x+y)^2\le1.5x^2+3y^2\) for the fifth, and for L above 1 also use \(1.016+L\le2.016 L^2\), versus \(6.064L^2\) below 1. Thus it suffices to prove
\[
 .285 J^2+7.1\epsilon p^4 L^2\ge
   (.701 |I|+.531 p^2 M)\epsilon\sqrt D +2.89d_0\epsilon I^2 D.       \tag{zr.8}
\]

If \(p\ge.8\), then \(y\le\sqrt{1.016+L}/(1+L/4)<1.17,\ |J|\le1,\ |I|\le1.66 |J|\) and \(d_0<4.07\epsilon\). The term \(.531 p^2 M\epsilon\sqrt D\) uses at most \(4.4\epsilon p^4L^2\), by the M bounds and \(D\le .376+L\). Put \(v=\epsilon\sqrt D\). It is enough to have
\[
 .285 J^2+43\epsilon^2 L^2\ge1.30|J|v+35J^2v^2
\]
since \(2.7p^4/\epsilon>43\). For \(L\le2\), \(35v^2<.055\) and \(43L^2>1.84D\), so complete the square. For \(L\ge2\), use \(|J|\le1,\ 43L^2>36.5D\) and again complete the square.

If \(p<.8\), then \(y\le.8/1.125,\ J\ge.49,\ |I|\le1.30 J,\ d_0<2.73\epsilon\). The right side of (zr.8), divided by \(J^2\), is at most
\[
              (.912/J+1.21p^2/J^2)v+15v^2 .
\]
For \(L\le2\) substitute \(v\le .0256\sqrt{3.016}\): this is below .26. For \(L>2\) use \(D\le1.508L,\ p>1.7a\), so \(7.1\epsilon p^4 L^2\ge1000 v^4\). When \(p\le.5\), we have \(J\ge8/9\); it suffices that \(.285+1000v^4>1.5v+15v^2\). For \(p>.5\), use \(J>.71\) and \(7.1\epsilon p^4 L^2\ge11000v^4\), so it suffices that \(.285+11000v^4>3v+15v^2\). Both follow by \(1.5v\le.075+7.5v^2\). This proves (zr.8), hence the stated contradiction.

**Overlap.** For the optional extension down to .10, use \(p>1.7a\) and \(a=b/B\); then \(.17(2-B\epsilon/p)/\epsilon-.020/p^2\ge(.17\cdot1.905-.020/1.7^2)/.0256>12.38\), which actually improves the only use of \(p>.189\) in §6 after subtracting \(.17\cdot .12/L\). This does not extend the pressure range beyond the new upper endpoint .16.

