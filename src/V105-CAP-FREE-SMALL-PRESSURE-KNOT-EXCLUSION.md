# V105. Integrated cap-free exclusion of small positive paired-hazard maxima

This note joins the V102–104 support interpolation, the T144 gradient proof, and the G144/R178 scalar sectors. It supersedes **only** the pending-sign status in V102 §3, with the improved mean .510 of V103 and the exact clipping convention below. In particular it does not use pointwise small curvature at any stage.

**Claim in the T133 setting.** Let \(I=I_\infty\), \(J=\inf_i j_i\), and let \(\mathfrak h\) be a **positive-gap maximum** in the T133 exterior-hazard comparison. Write \(v>w=\tau_{k,k+1}\) for the paired masses, \(P_{\rm G}=I(v)=\mathfrak h(1-v)\) and \(J(w)=\mathfrak h(1-w)\). No corresponding winner can have
\[
                             0<b\le .065 .
\]
The proof uses all of T133's upstream assumptions and its actual smooth compact centrally symmetric convex essential winner, regularity, stationarity \(H=u-b\), even Gaussian volume stability, and T125's mixed block inequality. This is an exclusion at a maximizing **pair**, not for arbitrary stationary bodies or arbitrary fixed-ambient gaps. It gives no exclusion here for \(b>.065\).

### 1. Setup and the direction of comparison

Assume \(0<b\le.065\). In particular \(b_{k+1}(w)<b<b_k(w)\), \(b>1/\sqrt k\) (R139), \(k\ge237\), \(1/\sqrt{k-1}<.066\). Use the T131 two-node secant parameters \(C,\gamma\) and the B061 bound \(|\gamma/b-1|\le.004\), with the sharper C enclosure of R177 when using its radial polynomials. On the boundary, E denotes normalized Gaussian perimeter expectation. Put
\[
 Y=\int_{\mathbb R}(C+\tfrac12\gamma\operatorname{sgn}\xi)
       e^{-b\xi-\xi^2/2}\prod_i\big[(1+\xi\kappa_i)_+ e^{-\xi\kappa_i}\big]\,d\xi.
\]
In this formula the exponential \(e^{-\xi\kappa_i}\) is inside the product. Nearest foot and the pre-focal determinant give
\[
 P_{\rm G}EY\ge (C+\gamma/2)(1-v)+(C-\gamma/2)v
   =C-\gamma(v-\tfrac12)\ge J(w)-\gamma(v-w)>P_{\rm G}.             \tag{105.1}
\]
For the second inequality, the two pressure sphere masses \(m_i\) at b bracket w; average \(C-\gamma(m_i-\tfrac12)=j_i(m_i)\ge J(w)+b(w-m_i)\) with weights of mean w. The strict last inequality uses \(v>w,\ \mathfrak h>\gamma\). We will prove \(EY\le1\).

Let \(A=d\nu,\ s=|A|>0,\ q=s^2,\ \alpha=A/s,\ t=\max\alpha_i,\ x=\sum\alpha_i^3,\ G=s^4(\sum\alpha_i^4-x^2),\ K=|\nabla A|^2-|\nabla s|^2\), where \(\alpha_i=\kappa_i/s\) and intrinsic derivatives are used. Let
\[
 U=Eu,\quad a=1/U,\quad B=ab,\quad p=u/U,\quad z=(p-B)/s=H/(Us),\quad
 \Lambda=1-Eq-B,\quad \delta=q-1+bsx,\quad
 S^2+bx S=1,\quad S>0,\quad {\cal D}=(s+1)(s-S)^2 .
\]
By T133–135, V95–96 and T142,
\(b/2\le a\le b,\ d/U^2<1.578\) with d the hypersurface dimension, and \(\Lambda\ge0\) by ordinary stability. Use \(EG\le.62EK\) (T23/G32). These are integrated or support constraints, not a pointwise cap on t or x.

For clarity here are exactly the T141/T143 prices used. Write
\[
 \mathscr B_\theta(s)=
 \begin{cases}
 (2/(1+s^2))^{5/2}&s\le1,\\
 s^{-5}\exp[\theta(1-s^{-2})]&s\ge1 .
 \end{cases}
\]
Take \(W=w_0\mathscr B_\theta(s)\), **except** in the first row for \(s>2\) use \(W=.65s^{-5}\); \(N=c_0(x-.066)_+^2,\ T=\min\{.02(s-1)_+^4,.11s\}\). Each row starts just above the preceding endpoint and **includes** its own upper endpoint:
\[
\begin{array}{c|rrr}
 x\le&w_0&\theta&c_0\\\hline
 .10&.720&1.14&.20\\
 .15&.698&1.08&.10\\
 .20&.655&.80&.10\\
 .25&.460&0&.10\\
 .30&.420&0&.10\\
 .40&.340&0&.10\\
 .50&.260&0&.10\\
 1&0&0&.10
\end{array}
\]
For this table T141 and T143 give the single, global bound
\[
 .49^2\Lambda\le .98 E\mathscr P,\qquad
 \mathscr P=(W+.012)G+.006K+.003{\cal D}+N+T.                       \tag{105.2}
\]
There is no additional V98 expense.

### 2. The global test and its interface

Use the low trial \(h_L,f_L,P_L\) of V100 §1 with **.0065 in place of .023** (V101), with the same \(D(\min(x,.10))\min(s,1/s)\) correction in \(P_L\). The scalar D correction depends only on the x argument and global parameters; freezing it above .10 entails no jump. Use the high trial and the weight
\[
 h_H=1.28-.25\min(s,2),\quad f_H=.27+.67s,\quad P_H=.67^2s+.075\min(s,2),
 \qquad r=\min\{1,[(z-.065)_+/.865]^2\}.
\]
Set \((h,f,P)=r(h_L,f_L,P_L)+(1-r)(h_H,f_H,P_H)\).
Use \(R=-2.4s(.93-z)_+\) as in (102.1), \(f_* =.49+.22(\sqrt{1-B}-1)\), \(d_4(y)=1-b\min(y,4)\). All these scalar tests are even. For the G141 normalized spectral hinge take \(F'(y)=28(y-.47)_+^4\) through .725, then \(F'(y)=F'(.725)(y/.725)^2\). With \(\nu_*=\min(1,s),\ \Phi=\sum_i F(\alpha_i)\), use
\[
 J_F=\sum_i\alpha_i(\alpha_i-x)F'(\alpha_i),\qquad
 {\cal H}=\nu_*[s^2\operatorname{Hess}\Phi(\nabla\alpha,\nabla\alpha)
    -K\sum_i\alpha_iF'(\alpha_i)]+s^2\nabla\nu_*\cdot\nabla\Phi .
\]
Here \(\operatorname{Hess}\Phi\) denotes the Hessian as a function of the normalized matrix itself. The G141 integration by parts gives \(E{\cal H}=E[b s^3\nu_*J_F]\) with this modified F as well, by the same normalized Simons equation (V101 §1). Piecewise derivatives suffice. On a fixed compact smooth core s is bounded away from zero. Scalar tests are locally Lipschitz and the spectral first derivative of F is Lipschitz. At a hinge threshold the compression of the first matrix variation to the threshold eigenspace vanishes a.e. on its level set: the ordered eigenvalue functions are Lipschitz, differentiable a.e., have zero level-set derivatives and the compressed directional eigenvalues are their first-order splittings. Thus either one-sided value for the second derivative on that block works. One can equivalently use smooth scalar approximations of F with bounded second derivatives and the divided-difference Hessian, followed by dominated convergence. At \(z=.93\) all terms involving \(\nabla z\) vanish a.e. on the level set.

Here are the two exact signs and where the previous modules establish them. The derivative part of (102.3) reads
\[
 \mathscr A={\cal H}+(P/s+2.4z(.93-z)_+)K+
   P_s|\nabla s|^2+P_x\nabla s\cdot\nabla x+P_z\nabla s\cdot\nabla z+
   2.4{\bf1}_{z<.93}s^2|\nabla z|^2
    -|\nabla f|^2-\mathfrak c(st)|\nabla h|^2\ \ge\ .0185 K .                \tag{105.3}
\]
Here the strengthened gradient coefficient is (105.5) below. It is T144, with its principal ratio p equal to our t. The second part, with V103's sharpened .510, is
\[
\begin{split}
 \mathscr L={}&4(1-Y)-\delta(h^2/d_4(sx)+sP)
 +(q-1)(f^2-f_*^2)+2Bf_*(f-f_*)+2(f-.510p)_+^2\\
 &-2.4 b s^3(.93-z)_+(zx-a)-b s^3\nu_*J_F
       -b h^2(q-1)(sx-4)_+/.74 \\
 &\hspace{12mm}\ge WG+N+.0043{\cal D}+T .                          \tag{105.4}
\end{split}
\]
* For \(0<s\le1.70,\ x\le.38\), use V103 B with G142's pointwise scalar proof. For \(.38<x\le.50\) on the same radii use G144 (including its .40 and .50 endpoints), and for \(x>.50\) use R178 with R177 and T137. In particular **R178 is not needed at .50**, where W is positive.
* For \(s\ge1.70\) and every x use V104, including the .74 clip in (104.3). In the low-support transition \(z<.93\), V104 uses \(x\le1.492-1.2z\) and may take the adverse argument X of its fifth row also at a larger angle than the actual x. The proof uses the angular comparison at s before lowering the comparison kernel at \(\min(s,2)\); W does not move with the comparison kernel.
* When \(z\ge.93\), V102 §1 gives \(x<.38,\ t<.711\). The trials are exactly the G142 trials there, with no change to the hinge (all spectral entries below .725), and the support rebate is nonnegative. Use the **pointwise** estimates of G142, not its conclusion under a global cap. In particular no integrated identity is being asserted on a subregion. Both signs are estimates on the **same** global test, not integrals summed from different bodies.

### 3. Accounting

For completeness the piece of V94 used here needs no radial-only hypothesis on h. Put \(M=EA,\ Z=EA^2,\ D_M=M-bZ\), extending A by zero on the normal. T125 applies to the even test h, with \(Z_h=Eqh\nu\nu^\top=E[hA^2+\nu\otimes A\nabla h]\). In V94's clipped Young inequality use \(\kappa_i\le st\), giving
\[
 E[-\delta h^2/d_4(sx)-\mathfrak c(st)|\nabla h|^2-D_L]\le0,
\]
where \(D_L\) is exactly (94.1) at \(L=4\). Here and in (105.3) we have used the necessary clipping correction:
\[
 \boxed{ \quad 1/d_4(st)\ \text{in the gradient cost is replaced by}\
                  \mathfrak c(st)=1+\frac{b\,st}{d_4(st)}.\quad }     \tag{105.5}
\]
This is unchanged for \(st\le4\) but larger at \(st>4\). Indeed apply Young with the **clipped weight** \(A d_4(A)\) to \(Z_h=E[hA^2+\nu\otimes A\nabla h]\). The normal-tangent square adds \(b\,E\sum_i\kappa_i |\nabla_i h|^2/d_4(\kappa_i)\), bounded using \(st=\kappa_{\max}\). This corrects the clipped gradient phrasing of the original V94; the clipped undifferentiated terms \(D_L\) and (102.2) are unchanged. There are only two gradient interfaces:

1. At \(z\ge.93\) the right-side error bounds already used in V100, V101 and G142 are valid without numerical change, since for \(y\le\eta s\)
\[
 [\mathfrak c(y)-1.06]_+
  =\frac{[by-.06+.06b\min(y,4)]_+}{d_4(y)}
  \le [1.06\cdot.065\,\eta s-.06]_+/.74 .
\]
Use the existing choices of \(\eta\). On \(s\le1\) there was no clipping.
2. At \(z<.93\), T144 before its clipping edit only needs the last interval changed. For \(s\ge4\) take the gradient coefficient \(1+.065s/.74\), even dropping the row factor \(p_0\le1\). For its cleared matrix \(d(A,B,C)\) with \(d=.74,\ w=s^{-1/20}\), add
\[
 -.065(w^{-20}-4)\left(r(h_L')^2,\ (4/.865)\,h_s h_\Delta,\ r(2/.865)^2 h_\Delta^2\right).
\]
Here \(h_s=r h_L'\) on this interval, \(h_L'=-.75\cdot.905\,w^{35}\), \(h_\Delta=.905 w^{35}-.78w^{20}\), so there are **no negative powers** after expansion. The determinant degrees do not increase. By the same endpoint/Bernstein rule the six lower bounds for \(d^2(4AC-B^2)\) become \( .48784,.26793,.06575,.11005,.16538,.35753\), and \(dC>1.56\). This was replayed with exact arithmetic. The slightly sharper \(1+.065 p_0 s/.74\) works too. On all other intervals \(s\le4\). Hence (105.3) with (105.5) holds.

Now \(D_L\le .008G+.0013{\cal D}+b h^2(q-1)(sx-4)_+/.74\) by (102.2). Subtract the stability estimate on \(f-pEf\) as in V94, using the arbitrary constant \(f_*\):
\[
 E[(q-1)(f^2-f_*^2)+2B f_*(f-f_*)+2(f-pEf)^2-|\nabla f|^2]
 \le f_*^2\Lambda-B(Ef-f_*)^2 .
\]
This follows by expanding the mean-zero test and \(\mathscr D p=(1-q)p-B\). Here \(Ef\le.510\) by V103 A and \(p>0\). Thus the square is at least \((f-.510p)_+^2\). Add the two inequalities, plus zero in the forms (102.1) and \(E[{\cal H}-b s^3\nu_*J_F]\). Substituting (105.3)–(105.5) gives
\[
\begin{split}
 4(1-EY)&\ge E[\mathscr L+.0185K-.008G-.0013{\cal D}]-f_*^2\Lambda\\
 &\ge E\mathscr P-.49^2\Lambda\ \ge\ .02 E\mathscr P\ \ge 0 .
\end{split}
\]
Indeed \(.006+.020\cdot .62=.0184\), leaving .0001 of the K coefficient unused. This contradicts (105.1). It does not require a classification of equality among the differential or scalar tests, since the hazard comparison itself is strict.

### 4. Rank implication and checks

With the additional S98s upper pressure \(b\le k^{-1/2}+.413k^{-3/2}\), every \(k\ge238\) is excluded, since the bound at 238 is already below .065 (square the positive quantities). Any remaining maximizing knot has \(k\le237\); the strict \(b>1/\sqrt{k}\) and \(n+1\le 4/b^2\) then give \(n<4k-1\). In particular these ranks fit in ambient 948. This is **not** exclusion of the remaining finite-rank alternative.

The integration uses directional regression, normal geometry and an intrinsic compensated derivative estimate; the outstanding scalar signs from (102.3) are paid by specific polynomial inequalities, not by a sampling argument. In addition to the separate checks of V102–104, I directly checked T144's block completion and replayed its exact coefficients including the stronger final-stage correction above; independently expanded the G144 displacement and R178's endpoint polynomials (R178 left minimum .04246831 and right .07289986). This combination treats T133, T141 and the other cited input lemmas in their stated scope.