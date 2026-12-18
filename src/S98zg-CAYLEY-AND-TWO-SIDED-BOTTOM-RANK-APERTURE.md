# S98zg. Cayley clipping and a two-sided aperture for the bottom hazard rank

**Result.** Under exactly the S98ze bottom-rank hypotheses (a positive maximizing T133 exterior-hazard contact, essential dimension \(n=k+1\), pressure \(b\le.10\)), one has
\[
 .10<S<.555(n-r),\qquad n-r>.18.                                    \tag{zg.1}
\]
Here \(R\) and \(r=1+R(R-b)\in(k,k+1)\) are the T133 comparison radius and real rank. This is a restriction on possible nonround contacts, not exclusion of the whole rank. We use free-line odd stability for a genuine dimension-free winner, not a generic fixed-ambient minimizer. Neither R152's restricted small-\(a\) *bounds* nor a pointwise curvature cap is needed.

Let \(d=n-1,\ \nu\) the outer normal, \(A=\nabla\nu\) the shape operator extended by zero normally, \(\Pi=I-\nu\nu^\top,\ q=|A|^2,\ u=x\cdot\nu,\ H=\operatorname{tr}A=u-b,\ X=x-u\nu,\ G=|X|^2\); E denotes Gaussian surface probability. Write
\[
 U=Eu,\quad a=1/U,\quad B=bU,\quad h=u-U,\ V=Eh^2,\quad
 S=E|x-U\nu|^2=d+B-U^2,\quad e=A-a\Pi,\quad D=E|e|^2,
\]
\[
 \Lambda=1-Eq-ab,\quad \lambda=\Lambda/(a^2D),\quad
 {\cal Z}=\operatorname{tr}Ae^2,\qquad W=E\operatorname{tr}[A(I+A)^{-1}e^2].
\]
The basic pre-contradiction bounds of S98ze §1 are
\[
 0<a<b\le.1,\quad 1<B<1.011,\quad 0<S<n-r<1,\quad
 D+\Lambda=a^2S,\quad \Lambda\ge2a^2 V,\quad da^2\le1.
\]
A centered round ball cannot realize a strict deficit, so \(D>0\). Also
\[
 \widetilde A=A+a\nu\nu^\top,\quad C=E\widetilde A,\quad
 .494aI\preceq C\preceq 2aI,\qquad E|\widetilde A-C|^2\le D .
\]
By T134/V106 as in (ze.2),
\[
          n-r-S>\frac{2.25\Lambda+1.728W}{a^3}.                       \tag{zg.2}
\]
Indeed \(R/U>.9949,\ .702<\omega<.76\) give
\(.9949\cdot1.9848\cdot.702/.802>1.728\) in the coefficient of \(W\).

## 1. Logarithmic Simons budget and Cayley variance

For an arbitrary such smooth compact convex core, \(A>0\) on tangent spaces. Indeed the minimum principal curvature is nonnegative and a viscosity supersolution of \(-\mathscr D\rho+c\rho\ge0\), \(c\ge1\), by the intrinsic Simons equation \(\mathscr D A=(1-q)A-b A^2\), where \(\mathscr D\) is the Gaussian surface drift. A lower touching test also touches below \(A(v,v)\) for a local unit eigenvector extension with vanishing covariant first derivative at the contact. The least curvature is positive at a farthest pole, by \(\nabla^2(|x|^2/2)=\Pi-u A\); apply the strong minimum principle on the connected boundary.

In a principal frame let \(T_{ijk}=\nabla_k A_{ij}\). Integrating \(\mathscr D\log\det A\) intrinsically gives
\[
 E\sum_{ijk}\frac{T_{ijk}^2}{\kappa_i\kappa_j}
  =d(1-Eq)-b(U-b)=abS+d\Lambda=[B+(1+a^2 S)\lambda]D=:J.             \tag{zg.3}
\]
Set
\[
 F(T)=2a(T-aI)(T+aI)^{-1},\quad Y=F(\widetilde A).
\]
Thus \(Y\nu=0\) and the intrinsic tensor derivative has squared norm
\[
 \sum_{ijk}\left(\frac{4a^2}{(\kappa_i+a)(\kappa_j+a)}\right)^2T_{ijk}^2
 \ \le\ a^2\sum_{ijk}\frac{T_{ijk}^2}{\kappa_i\kappa_j}.
\]
This cancellation uses \(4a\kappa\le(\kappa+a)^2\). The additional cost for the ambient matrix derivative is \(2\operatorname{tr} A^2Y^2\); pointwise
\[
 \operatorname{tr} A^2Y^2\le\min(a{\cal Z},4a^2|e|^2)
 \le a^2u{\cal Z}+4a^3 h_- |e|^2.                                  \tag{zg.4}
\]
Here \(h_-=\max(-h,0)\); interpolate with weights \(au,1-au\) when \(au<1\).

Recall \({\cal Q}(f)=E[|\nabla f|^2-(1+q)f^2]\) on centered even tests and \({\cal Q}_1(f)=E[|\nabla f|^2-qf^2]\) on odd tests, summed on vector components. S98ze's (ze.3) gives
\[
 2E u{\cal Z}\le abS+(d-2)\Lambda+2a^2 V\le (B+\lambda)D .
\]
Moreover \(E|\nabla h|^2\le{\cal Q}_1(x)\le J\). The first follows by testing \(x+u\nu\), since
\({\cal Q}_1(x,u\nu)=-E|\nabla h|^2=-{\cal Q}_1(u\nu)\).
The second follows from (zd.4),
\[
 {\cal Q}_1(x)=J-2E(u\operatorname{tr}A^3-q),\qquad
 E(u\operatorname{tr}A^3-q)=E[H\operatorname{tr}A^3-q^2+|\nabla A|^2]\ge0,
\]
by intrinsic Simons and nonnegative curvature.

On centered even tests \(f\), \({\cal Q}(h,f)=U E|e|^2f\) and \({\cal Q}(h)=U^2\Lambda-2V\le\lambda D\), as in R152 §1. Applying Cauchy to \(h_- - E h_-\), and using \(E h_-\le\sqrt V/2,\ V\le\lambda D/2,\ D\le a^2\), yields
\[
 a E h_- |e|^2/D\le a^2\,[.354\sqrt\lambda+\sqrt{\lambda(B+1.01\lambda)}].
                                                                        \tag{zg.5}
\]
Consequently
\[
 \frac{2E\operatorname{tr} A^2Y^2}{a^2D}
 \le B+\lambda+8a^2[.354\sqrt\lambda+\sqrt{\lambda(B+1.01\lambda)}]
 \le 1.067+1.095\lambda .
\]
The last inequality uses \(2\sqrt{\lambda}\le1+\lambda\) and \(2\sqrt{\lambda(B+1.01\lambda)}\le B+2.01\lambda\).

Let \(V_Y=E|Y-EY|^2\). Ordinary even stability on ambient entries implies
\(2V_Y\le E|\nabla_{\rm amb} Y|^2+E(1-q)|Y-EY|^2\).
Now \(1-q=a^2(B+S)-2ah-|e|^2\), and \(|Y-EY|^2\le 8(|e|^2+D)\) since \(|Y|\le2|e|\). Completing the square in \(|Y-EY|^2\) gives
\[
 (1-q)|Y-EY|^2\le (B+2S)a^2|Y-EY|^2+8a^2 h^2 .
\]
Combining these bounds,
\[
 \frac{V_Y}{a^2D}\le\frac{2.078+6.105\lambda}{2-3.011a^2}
     \le 1.056+3.10\lambda .                                         \tag{zg.6}
\]

## 2. Spectral transfer without commutation

The identity \(E[(Y-F(C))(\widetilde A+aI)]=0\) gives
\[
 (EY-F(C))(C+aI)=-E[(Y-EY)(\widetilde A-C)].
\]
Hence
\[
            E|Y-F(C)|^2\le[1+D/(1.494a)^2]V_Y\le1.45 V_Y.            \tag{zg.7}
\]
Use the eigenbases of \(C\) and \(\widetilde A\) respectively, pairing eigenvalues \(c_i=ax,\ \widetilde\kappa_j=ay\) with weights \(p_{ij}\) the squared overlaps of the two unit vectors. Thus \(.494\le x\le2,\ y\ge0\). All expressions in \(x,y\) below are summed with these weights before averaging. Introduce
\[
 \varphi(t)=t(t-a)^2/(1+t)=t^2-(1+2a)t+(1+a)^2-(1+a)^2/(1+t).
\]
Linear tangent terms cancel in the mean since \(E\widetilde A=C\), giving exactly
\[
 W-\operatorname{tr}\varphi(C)=
 E\sum p_{ij}(ay-ax)^2\left[1-\frac{(1+a)^2}{(1+ax)^2(1+ay)}\right].
\]
Similarly \(D=|C-aI|^2+E\sum p_{ij}(ay-ax)^2\). Put \(m=.4707<.494/1.0494\), so \(\operatorname{tr}\varphi(C)\ge ma|C-aI|^2\).
The only possible loss satisfies
\[
 \left[m+\frac1a\left(\frac{(1+a)^2}{(1+ax)^2(1+ay)}-1\right)\right]_+
 \frac{(x+1)^2(y+1)^2}{16}
 \le [2.571-.952(2x+y)]_+\frac{(x+1)^2(y+1)^2}{16}<.40.
\]
Indeed \(1-ma>.952\). Maximizing the right side first over \(y\) gives at most
\(.952(1+x)^2(1+2.571/.952-2x)_+^3/108\) by AM-GM; it decreases for \(x\ge.494\) and starts below .393. The displayed factor is precisely the inverse square of the divided difference of \(F\). Thus
\[
 W\ge maD-.40a E|Y-F(C)|^2
 \ge aD[.4707-.58a^2(1.056+3.10\lambda)].                          \tag{zg.8}
\]
By (zg.2),
\[
 \frac{n-r-S}{S}>
 \frac{1.728[.4707-.58a^2(1.056+3.10\lambda)]+2.25a\lambda}
 {1+a^2\lambda}>.802.
\]
The constant term exceeds .80278; the net \(\lambda\)-coefficient after subtracting .802 times the denominator is positive throughout \(a\le .1\). This proves the upper assertion.

## 3. Lower shell without the third moment

Put \(\ell=|x|^2-E|x|^2,\ R_x=|x-U\nu|^2=G+h^2=S+\ell-2h/a,\ K=ER_x^2,\ W_0=|e|^2/a^2,\ P=EG=S-V\). Use the *identities* in R152 §1, now at \(a\le .1\):
\[
 E R_x W_0\le S^2+{\cal Q}(\ell)/8,\qquad |\nabla R_x|^2\le4 R_x W_0,
\]
\[
 E\ell^2=2P+bE h\ell,\quad E\ell^3=4E\ell G+bE h\ell^2,\quad
 E\ell^4=6E G\ell^2+bE h\ell^3,\qquad E\ell G\ge(2-B)P.
\]
Indeed for the first, \({\cal Q}(h/a,f)=E W_0 f\) on centered even \(f\), and \({\cal Q}(h/a-\ell/4)\ge0\). For the gradient use \(\nabla(x-U\nu)=-e/a\). The drift of \(\ell\) is \(-2\ell+2bh\), giving the moments and \(E h\ell=EA(X,X)+bV\ge0\). The last inequality is \({\cal Q}_1(ux)=E\ell G-(2-B)P\ge0\).

Cauchy gives \(E\ell^2\le2.16 S\) since \(V\le S\), and \(\|\ell\|_4^2\le6.26\sqrt K\) since \(\|h\|_4\le K^{1/4}\) and \(6+.1\sqrt{6.26}<6.26\). Therefore
\[
 V\le a^2(E\ell^2+K)/2\le.005(2.16S+K),\qquad
 E\ell^3\ge3.956(S-V)-.626\sqrt{VK}\ge3.8S-.09K ,
\]
using \(.066\sqrt{SK}\le.07S+.016K\). Since \(q=1+a^2(W_0+\ell-R_x-B)\),
\[
 {\cal Q}(\ell)=E(1-q)\ell^2-2bE h\ell
 \le a^2[B E\ell^2+E R_x\ell^2-E\ell^3]\le a^2(6.35K-1.6S).
\]
Ordinary even stability on \(R_x-S\) now gives
\[
 K\le S^2+4E R_x W_0\le5S^2+{\cal Q}(\ell)/2\le5S^2+.03175 K,
\]
so \(K\le5.17S^2\). In particular \(V\le.005(2.16+5.17\cdot.555)S<.0252S\). Finally
\[
 .989\cdot.9748 S\le E\ell G\le\sqrt{2.16S(5.17-.9748^2)S^2}.
\]
This gives \(S>.1019\), completing (zg.1).

## 4. Optional companion transfer

One can replace the resolvent price in §2 by the cubic itself, retaining a one-sided multiplier:
\[
 E u{\cal Z}\ \ge\ .494D-.33 E|Y-F(C)|^2-2.1a E h_- |e|^2.              \tag{zg.9}
\]
Indeed for \(f(y)=y(y-1)^2\) its tangent remainder at \(x\) is \((y-x)^2(y+2x-2)\). Let \(t=a h_-\in[0,1]\). Then
\[
 (1-t)f(y)\ge f(x)+f'(x)(y-x)+\min(.494,y+2x-2)(y-x)^2-2.1t(y-1)^2 .
\]
For \(y\le2.1\) use \(f(y)\le2.1(y-1)^2\). For \(y>2.1\) it suffices at \(t=1\) to bound the tangent plus \(.494(y-x)^2\) by \(2.1(y-1)^2\). The derivative in \(x\) of that expression is \((6x-4-.988)(y-x)\), so check \(.494,2\). At \(x=2\) this is \(5y-8+.494(y-2)^2\), with strictly positive difference from the target by the negative discriminant; at \(.494\) the tangent is nonpositive for \(y\ge2.1\) and \(.494(y-.494)^2\le2.1(y-1)^2\). The divided-difference loss factor is now bounded by \([2.494-2x-y]_+(x+1)^2(y+1)^2/16\le.326\) as in §2. Sum and average with \(au\ge1-t\) to obtain (zg.9).
