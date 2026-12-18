# S98zv. Bottom-rank moving-frame exclusion through pressure .20

**Scope.** In the positive maximizing T133 contact, **bottom effective rank** \(n=k+1\) is impossible for \(.17\le b\le.20\). This uses the spare-line odd tests for an actual dimension-free minimizer and is not a statement about arbitrary prescribed-ambient minimizers. Together with S98zr–zs it covers bottom contacts throughout \([.10,.20]\), not a full pressure strip across ranks.

We extend the moving frame in S98zo and S98zr. The new angular half-density gap S98zu supplies more coercivity. A signed odd moment removes the fourth-moment price of radial centering. Use a rational taper which **freezes** rather than vanishes: this decreases its derivative cost. In the small-support region, use the exact normal column and the exact inverse-matrix identity simultaneously. The latter, previously only used on the bulk, returns a favorable signed term.

## 1. Inputs and centering

Use S98zt–zu and S98zr notation, in particular
\[
 a=1/Eu,\ \epsilon=a^2<1/26,\ B=b/a\in(1,1.04),\
 p=au=1+\epsilon F,\ S=E|x-\nu/a|^2<.617,\ L=\epsilon\ell,\
 t=\epsilon |x|^2=1+\epsilon S+L,\ X_*=aX,\ D=|X_*|^2=t-p^2.
\]
Thus \(p>1.55a>.25,\ B\epsilon/p<.13,\ \epsilon S<.024,\ EF^2<.375S,\ E\ell F>.32 S,\ 1.97 S<E\ell^2<2.02S\), where for the lower bound use \(E\ell^2=2(S-\epsilon EF^2)+B\epsilon EF\ell\). In this note M denotes \(E(\nu x^\top)/a\), as in S98zr, and \(N=E\nu\nu^\top,\ \Sigma=Exx^\top,\ K=a^{-1}E[\nu x^\top/p]\Sigma^{-1},\ H_0=Kx-\nu/(ap)\). We use
\[
\begin{gathered}
 .894 I\preceq\Sigma\preceq1.011 I,\quad .497 I\preceq M\preceq1.791 I,
 \qquad\|K\Sigma-M\|\le1.73\epsilon<.067,\\
 \|K\|\le2.08,\quad\|K^{-1}\|\le2.36,\quad
 \|\Pi K^\top\nu\|\le.86,\quad
 \|K-M\|\le.30,\quad\|K^{-1}-M^{-1}\|\le.54,\\
 E|\nabla H_0|^2\ge1.395E|H_0|^2 .                                      \tag{zv.1}
\end{gathered}
\]
All matrix norms here are operator norms. Indeed \(N\preceq3.24\epsilon I\) by S98zt, \(M=C/a+(B-1)N\) with \(\|C/a-I\|\le\sqrt{.617}\), and \(\Sigma=I-N+B\epsilon M\). For unit directions, \(Ex_e^4\le3.41,\ Ex_e^8\le141\) by the S98zm §3 recursion through b=.20, \(E\nu_i^4/p^2\le3(3.24\epsilon)^2\) by (zk.3). Cauchy twice as in S98zp gives
\[
 \|K\Sigma-M\|\le \epsilon\sqrt{.19}\,[3(3.24)^2(3.41+2\sqrt{141\cdot.19}/1.55^2)]^{1/4}.
\]
Consequently \(\|K\|\le(1.791+.067)/.894,\ \|K^{-1}\|\le1.011/(.497-.067)\). The comparison errors in order are at most \((.067+1.791\cdot.106)/.894\) and \(.106/.497+1.011\cdot.067/(.497\cdot.430)\). Also \(M-1.17\Sigma=(1-1.17B\epsilon)M-1.17I+1.17N\) has norm at most .697 by the same bounds, so \(\|K-1.17 I\|<.86\).

For the spectral claim, use S98zu as in S98zr: the x projection onto the high odd modes has operator norm at most \(j=1.04\sqrt{.617}/(26\cdot.4)\), by \((1-\mathscr L)x=b\nu\) with \(\mathscr L=-\mathscr D\) and subtracting \(bax\) on both sides. In fact all odd eigenvalues are \(>.80\), and the first n are \(<1\) by testing the coordinates. Since \(EH_0x^\top=0\), the fraction of the squared norm of \(H_0\) on those first n is at most \(j^2/(.894-j^2)\). Hence (zv.1) follows from \(1.40-.60j^2/(.894-j^2)>1.395\).

Put
\[
 r=1+BL/4>.74,\quad \theta=(2/B)(1-r^{-2})-.23,\quad
 \sigma=1-.115B\in[.88,.885],\quad w=r^{-3},\quad h=p^{-2}-p w .
\]
Here \(r>.74\) because \(p^2>1.55^2\epsilon>\epsilon S\). Use \(Z,\mathcal W,\phi,z\) of S98zr §2, including \(z=(p/r^2-1/p)/2\), and in (zr.2) take coefficients **.715** and .17. Then \(EZ^2\le.353 S\), and
\[
 |Ep^2\phi|\le\epsilon S(.26\sqrt{.353\cdot2.02}/.74+.353/(2\cdot.74^2))<.62\epsilon S .
\]
For the second centering price use \(Q_1(ux)\ge0\), i.e. \(2E p X\cdot\nabla F\le B E pG\) since \((\mathscr D+q)(ux)=(2A-b\Pi)X\). As \(-\operatorname{div}_\gamma X=\ell-B\epsilon F\), we get
\[
 0\le Ep^2\ell=2\epsilon E p X\cdot\nabla F+B\epsilon E p^2 F
 \le B\epsilon S+B\epsilon^2(E F\ell-EF^2)<1.08\epsilon S .
\]
Here \(E p^2 F\ge0\) by monotonicity and \(G=S+\ell-2F-\epsilon F^2\). Thus the new upper bound in (zr.2) is \(<.023\epsilon^2 S\). It suffices to bound our integrand below by \(.013 L^2\), as \(.013\cdot1.97>.023\).

## 2. Choice of taper, bulk signs

Use (zr.3) with .60 replaced by .715, and the accompanying gradient block
\(\rho |\nabla H_0|^2+\tau|H_0|^2\), with
\[
 \rho=.148-.178p^4w^2D,\qquad
 \tau=.188+B\epsilon/p-B^2\epsilon/.712,\quad
 c=B^2/(4\rho),\quad d_0=B^2\epsilon/(4\tau).
\]
This follows by the same Young splitting since \(.852(1.395)-1>.188\). Positivity follows from \(p^4 w^2D\le4t^3/(27 r^6)<.40\); use \(t\le1.024+L\) and maximize as in S98zr. In particular
\[
 d_0<.076,\qquad d_0<.062\quad(p\le1.27)
\]
by \(B^2\epsilon\le.04\), \(\tau=.188+b^2(1/(Bp)-1/.712)\).

In (zr.4) replace the taper and the coefficient of D by
\[
 \Omega=1/(1+9\min(L_+,.58)^4),\quad
 m=4+16\Omega\,1_{\{L\le.58\}} .
\]
Indeed \(4\Omega' L=-16\Omega(1-\Omega)\) on \(0<L<.58\), zero beyond. Treat \(L=.58\) by the left derivative; any level set of positive measure has \(\nabla L=0\) a.e. there. Use \(y=p/r\). First consider the **bulk** \(L\le.58,\ y\ge.85\), so \(-.47<L\le.58,\ .74\le p\le1.27\) by \(p^2\le1.024+L\).

The two completions in S98zr §3 give (zr.5), now with
\[
 \mathcal A\ge1.285+B\theta p^2-c\theta^2p^4-.271p^6,\qquad
 \mathcal D\ge36.16 z^2-Dh^2(c+.269p^2+.194)+\mathscr B-.68p^3\Omega L X_*\cdot\mathcal W .
\]
Here \(.062\cdot.885^2\cdot2.36^2<.271,\ .062\cdot2.08^2<.269,\ .715(52-1.04/.74)>36.16\). In \(\mathcal C,C_1\) replace .60 by .715. The unintegrated term (second line of (zr.4)) for \(0<L\le.58\) is at least
\[
 p^2 L^2 J(L)-5\min(p^4,p^2 r^2)z^2,
 \qquad J(L)=1.53\Omega L^2\left[(50.58+m/16)L^2-(m/2+.07)L-.024 m
                        -.034m^2(1-\Omega)(1+.26 L)^4\right].          \tag{zv.2}
\]
Use \(D=\epsilon S+(1-B/2)L-B^2 L^2/16-2p r^2 z\) and Young on the last term when \(z<0\) (then \(p\le r\)). On \([0,.205],[.205,.32],[.32,.45],[.45,.52],[.52,.58]\) respectively lower bounds for J are
\(-.040,-.040,.05,.62,1.30\). For a short algebra check on \([l,u_0]\), the polynomial \((1+9L^4)^4(J-J_*)\) of degree at most 18, after \(L=(l+u_0 x)/(1+x)\) and multiplication by \((1+x)^{18}\), has each \(x^i\) coefficient divided by \(\binom{18}{i}\) greater respectively than .0017, .0027, .020, .200 and 1.14.

Here are precise instructions to reproduce the same elementary two-variable Schur checks as in S98zr §3. Reuse its definitions with the following substitutions:
* Replace \(1.016\) by \(1.024\), \(1.03\) by \(1.04\), .0075 by .01, and .15 in \(\theta_b\) by .23. In \(V_*\) use .45 instead of .38, or .39 if \(l\ge-.20\): indeed \((1.024+L)[.23+2((1+.26L)^{-2}-1)/1.04]\) is bounded so on the indicated intervals by clearing denominators and checking the cubic derivative roots. For \(D T_0^2\) use S98zs's log derivative \(B/(4r)\), as \(p/r<1.4\).
* Use \(c_*=.2704/[.148-.178(4/27)(1.024+u_0)^3/r_m(u_0)^6]\), \(A(p)=1.285-.271p^6+\min(0,-1.04 V_*-c_*V_*^2,U_*-c_*U_*^2)\). The upper endpoint checked for A is \(j'=\min(j,\sqrt{1.024+u_0})\); use \(D_*=\max(d_*/A(i),(1.024+u_0-j'^2)/A(j'))\), valid by concavity.
* In \(c_0\) replace .922 and .925 by .88 and .885. In \(R_*,c_1\) replace \(2.06,.953,.147,.60,.618\) by \(2.08,.921,.110,.715,.744\).
* In \(g_*,y_*,k_*\), replace .0849,.020 by .08483,.013; replace \(46.08,\min(11j^4,14j^2),.229,.16,.176\) by \(36.16, 5\min(j^4,j^2r_+^2),.269,.194,.1768\). Always omit both the taper-square subtraction and the J term on nonpositive L. 

Strict lower bounds from these substitutions are
\[
\begin{array}{cc|rrrr}
[l,u_0]&[i,j]& A(j')&g_*& y_*&M_*\\\hline
[-.47,-.20]&[.74,.91]&.23&.049&26&1.39\\
[-.20,0]&[.80,1.02]&.24&.054&24&2.40\\
[0,.205]&[.85,1.11]&.29&.028&14&.16\\
[.205,.32]&[.89,1.16]&.56&.022&12&.07\\
[.32,.45]&[.918,1]&1&.085&13&2.40\\
 &[1,1.22]&.41&.098&14&1.70\\
[.45,.52]&[.945,1.05]&.92&.58&12&9.8\\
 &[1.05,1.16]&.62&.72&16&22.6\\
 &[1.16,1.25]&.28&.88&21&50\\
[.52,.58]&[.96,1.05]&.92&1.22&11&5.4\\
 &[1.05,1.16]&.62&1.46&14&14.6\\
 &[1.16,1.27]&.13&1.78&19&47
\end{array}
\]
The listed p ranges cover the bulk by \(.85r\le p\le\sqrt{1.024+L}\). This proves the desired pointwise sign on the bulk.

## 3. Small relative support \(y=p/r\le .85,\ L\le.58\)

Here \(p<.98,\ J=1-y^2\ge.2775,\ 0<I=1-y^3\le1.392J\). Use the exact normal column as in S98zr §4:
\[
 \mathcal V=\mathcal W+\frac{B}{2p^2}X_*,\qquad
 (\nabla H_0)^\top\nu=\Pi K^\top\nu+\mathcal V,\qquad
 X_*\cdot\mathcal V\ge0 .
\]
But this time also use \(K^{-1}\nu=pX_*+p^2\nu-ap K^{-1}H_0\). Pay for the H terms by \(\tau|H_0|^2\), and drop the remaining \(\rho|\nabla H_0|^2\). Multiply the result by \(p^2\). The H cost is bounded by
\[
 .271p^6 |p\mathcal V-BX_*/(2p)|^2+.269 I^2D
       -2d_0\sigma p^3 I(p\mathcal V-BX_*/(2p))\cdot X_*.
\]
In particular the full scalar involving the inverse column still returns \(B^2\sigma p^3D/2\) from \(-B\sigma p^3\mathcal W\cdot X_*\) before the multiplication by \(p^2\). With \(\mathscr B_*\) exactly as in (zr.7), using the new \(\Omega,m\), the resulting lower bound after subtracting \(.013p^2L^2\) is
\[
\begin{split}
 &.334 J^2/\epsilon+\mathscr B_*-.013p^2 L^2
 - .90|I+(B/2)p^2\theta|\sqrt D-.269 I^2D\\
 &+[\ .44p^3-.074p^4-.058p^2-.194p^4w^2\ ]D
 -\frac{(.90p^3|\theta|+\max(c_x,0)\sqrt D)^2}{4(1.285-.271p^6)},\\
 &\hspace{12mm} c_x=.297p^2w+(.64-.68\Omega L)p^4 .
\end{split}                                                        \tag{zv.3}
\]
For clarity, the coefficient of \(X_*\cdot(p\mathcal V)\) before the final square completion is
\[
 .68p^4\Omega L-(1-.715)Bp^2w-B(\sigma-.271)p^4+2d_0\sigma p^3 I
 \ge -c_x .
\]
The other linear term is \(-Bp^3\theta(p\mathcal V)\cdot K^\top\nu\). We used \(B\|\Pi K^\top\nu\|<.90,\ .715(2-B\epsilon/p)/4>.334\). It remains to price losses in units of \(J^2\) against \(.334/\epsilon>8.68\). In particular \(.44p^3-.074p^4-.058p^2\ge0\) since \(p>.25\).

**Nonpositive L.** We have \(D\le J+.024,\ \sqrt D/J\le1.98,\ p^2w<1,\ p^2|\theta|\le .45,\ p^4 L_-\le .16\), since \(p^2\le t\) and \(p^2\le.85^2 r^2\). Also \(0<I+(B/2)p^2\theta\le I\). Thus the two losses in the first line after the target cost at most \(2.49,.54\) respectively; the negative part of the D bracket costs at most .77. The square costs less than 1.56 by inserting \(p\le.85,\ c_x\le.297+.64\cdot.85^4+.68\cdot.16\). Finally the target plus \(-\mathscr B_*\) costs at most
\[
 (.177(.035+.024\cdot.85^3)1.024+.013\cdot.85^2(1.024)^2)/.2775^2<.26
\]
as in S98zr §5. This suffices.

**Nonnegative L.** The last line of \(\mathscr B_*\) costs at most \(J^2\). In fact put \(R=1+.26L,\ m=4+16\Omega\) as before. The loss is at most
\[
 .17(1-\Omega)(.85R)^4\left[mR^2 J-U\right]_+,
\quad U=48.62L^2-.161L-m(.024+.5L-L^2/16).
\]
Here \(D=r^2 J+\epsilon S+(1-B/2)L-B^2 L^2/16,\ 2B\epsilon S/p<.161\). Up to .30, use \(1-\Omega\le9\cdot.30^4,\ R\le1.078,\ m\le20,\ U\ge-20\cdot.049\) (minimize the quadratic). These give less than \(.85J^2\). From .30 to .58 the scalar inequality
\[
                  4U\ge .17(1-\Omega)(.85R)^4 m^2 R^4
\]
gives the result by completing the square. To check the scalar inequality multiply left minus right by \((1+9L^4)^3\); after \(L=(.30+.58x)/(1+x)\) and multiplying by \((1+x)^{20}\), all coefficients divided by the corresponding binomial exceed .78.

For the remaining losses use \(0\le L\Omega<.363,\ |\theta|<.245,\ \sqrt D/J\le2.93\), the latter from \(D\le1.1508^2 J+.024+.58/2-.58^2/16\). The four columns below bound, in order, the angular loss in (zv.3) **net of the D bracket**, the \(.269 I^2D\) term, the final square, and the target plus the first line of \(-\mathscr B_*\). All bounds are in units of \(J^2\):
\[
\begin{array}{c|rrrr}
 p&\text{angular net}&\text{cubic}&\text{square}&\text{target + radial}\\\hline
 (0,.75]&3.29&.84&.21&.18\\
 [.75,.90]&4.66&.55&1.39&.66\\
 [.90,.98]&4.03&.42&1.86&.69
\end{array}
\]
Here are details for reproducing the numbers. Use \(D\le1.604-i^2\) for a row \([i,j]\), \(J\ge J_0=.2775\), except in the first row \(J_0=.4375,\ \sqrt D/J\le2.14\). With \(x=\sqrt D/J\), the first column comes from
\[
        .90(1.392+.52\cdot.245j^2/J_0)x-\delta x^2 ,
\]
where \(\delta=-.194\cdot.75^4,0,.095\) in turn. Indeed the bracket is nonnegative throughout the second row by the increasing function \(.44p^3-.074p^4-.058p^2\) and \(.194p^4w^2\le.194\cdot.9^4\). On the last row \(L>.226\) since \(p/r\le.85\), so \(w<.85,\ L\Omega>.220\) by the two endpoints. This gives the lower bound \(.44\cdot.9^3-.074\cdot.9^4-.058\cdot.9^2-.194\cdot.85^2\cdot.98^4>.095\). Substitute the indicated upper endpoints for x: the quadratic is increasing there. In the square use \(c_x\le.297j^2+.64j^4\), or \(.253j^2+.491 j^4\) in the last row. The last column uses
\[
 [ .177j^3\cdot.363(.58+.048+h_0)+.013j^2\cdot.58^2]/J_0^2
\]
with \(h_0=.5,.375,.18\) respectively. Even with the additional unit for the taper, each sum is below 8.68 as required.

## 4. Frozen taper \(L>.58\)

Use the **original** normal-column form (zr.7) here, without the inverse identity of §3. We have
\[
 \|\Pi(\theta K^\top+\sigma K^{-1})\nu\|\le
 M_*=\begin{cases}1.05&L\le2,\\1.60&L>2.\end{cases}
\]
Indeed subtract a scalar multiple of I, approximating the matrix by \(\theta M+\sigma M^{-1}\). The norm bound is
\[
 .30\theta+.54\sigma+\tfrac12\max_{x=.497,1.791}(\theta x+\sigma/x)-\sqrt{\theta\sigma}.
\]
Use convexity at endpoints \(\theta\in[.24,.90]\) or \([.24,1.77]\), and \(\sigma\in[.88,.885]\), giving \(<1.040,<1.590\).

In (zr.7) we now have \(.334/\epsilon\) as before; put \(I=1-y^3,\ J=1-y^2\). In place of its five bracketed losses use
\[
 .90|I|\sqrt D,\quad .541 p^2 M_* \sqrt D,\quad
 2.08^2d_0 I^2D,\quad .194p^4w^2D,\quad
  (1.04 p^3 M_*+.297 p^2 w\sqrt D)^2/5.14 .
\]
The mixed derivative from the first line of \(\mathscr B_*\) can be dropped because \(L>0,\ X_*\cdot\mathcal V\ge0\). Note that \(.504<1-\Omega<.505,\ m=4,\ w^2<.444\). Therefore
\[
 \mathscr B_*-.013p^2L^2
 \ge p^4L^2\left[.17\cdot.504(48.62-.161/.58)-.013/p^2
                      -.088(1+.548/.58)/p\right]-.344p^4D .
\]
The bracket is \(>3.249\) for \(p>.25\), and \(>3.922\) for \(p\ge.85\). The fourth and fifth losses together with \(.344p^4D\) cost at most
\[
 p^4[.455D+(1.5/5.14)(1.04 M_*)^2 p^2]
\]
by \((x+y)^2\le1.5x^2+3y^2\). Since \(D+p^2\le1.024+L\), this leaves at least \(\chi p^4 L^2\), with \(\chi=1.07\) up to \(L=2\) (or \(1.74\) if \(p\ge.85\)), and \(\chi=2.63\) beyond.

We have \(y\le\sqrt{1.024+L}/(1+L/4)<1.17,\ |J|\le1,\ |I|\le1.65 |J|\). Thus it remains to pay
\[
 .90|I|\sqrt D+.541p^2 M_* \sqrt D+2.08^2 d_0 I^2D
 \le .334 J^2/\epsilon+\chi p^4L^2 .                                 \tag{zv.4}
\]
Use \(2.08^2d_0\cdot1.65^2<.904\).

**Up to \(L=2\).** For \(p\ge1\), the second term is at most \(1.33p^4L^2\) since \(D\le.024+L\). The remaining \(5.94J^2+.41 p^4 L^2\) dominates \(1.49|J|\sqrt D\) by completing the square. For \(p<1\) complete instead using
\[
 1.49|J|\sqrt D\le2.5J^2+.223D,\qquad
 .569p^2\sqrt D\le\chi p^4 L^2+.569^2D/(4\chi L^2).
\]
The \(J^2\) coefficient left is at least 4.34 on \([.58,1]\) and 3.44 on \([1,2]\), since \(D\le1.024+L\). For \(.85\le p\le1\) use \(J^2\ge .09D\) on both; for \(p<.85\) use respectively \(J^2\ge.15D,\ J^2\ge.12D\). These suffice by substitution. To check the ratios, \((1-p^2/(1+L/4)^2)^2/(1.024+L-p^2)\) decreases in p here. At \(p=1\) it increases in L by \(64(L+.024)>L(8+L)(4+L)\). At \(p=.85\) lower-bound the numerator at the left endpoint and upper-bound the denominator at the right on each interval.

**Beyond \(L=2\).** Here \(D\le1.512 L\). For \(p\ge1\) use \(|J|\le1\): the three losses divided by \(p^4 L^2\) are at most
\((1.49+.866)\sqrt{1.512}/2^{3/2}+.904\cdot1.512/2<2.63\).
For \(p\le1\), multiply (zv.4) by \(\epsilon/J^2\), and put \(v=\epsilon\sqrt D\). Sufficient inequalities are
\[
\begin{array}{c|c|ccc}
p\text{ at most}&J\text{ at least}& A&C&H\\\hline
 .50&8/9&1.4&7.5&170\\
 .75&.75&2.45&12.5&1260\\
 1&5/9&4.9&15&6300
\end{array}
\quad
 \text{for}\qquad .334+Hv^4\ge Av+Cv^2
\]
on the three successive p ranges. Indeed \(|I|/J\le1.09,1.17,1.27\), \(d_0\le1.44\epsilon\) up to .50 using \(B/p\ge B^2/.52\), and \(d_0\le2.06\epsilon\) always. For H use \(2.63p^4/(1.512^2\epsilon^3)\), with \(p>1.55\sqrt\epsilon,\ p>.50,\ p>.75\) respectively. Each inequality follows by
\(Av\le \gamma+A^2v^2/(4\gamma)\) and then completing the square, with \(\gamma=.128,.122,.159\) respectively.

This proves (zv.4), exhausting the surface. The integrated contradiction from §1 follows.
