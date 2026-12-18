# T151. The pressure-.15 derivative: split off one principal direction

**Scope.** V120 trial and V118 support bounds for a T133 knot at \(.10<b\le.15\). We prove the integrated **derivative** comparison only. The scalar signs and the proof that all its inputs hold have to be supplied separately. Relative to T147, the hinge now starts earlier. A crucial change is that the derivative cost in a principal direction uses its **own curvature**, not the maximum curvature: this is exactly what V94's pointwise Young argument gives before replacing the eigenvalues by their maximum. Angular errors are kept in the orthogonal complement of the chosen principal direction.

## 1. Statement

Use T147 notation \(s=|A|,\ \alpha=A/s,\ x=\operatorname{tr}\alpha^3,\ p=\max\alpha_j,\ K=|\nabla A|^2-|\nabla s|^2\),
\[
 a=1/U\in[b/2,b],\quad \lambda^2=d a^2\le1.38,\quad
 z=a\operatorname{tr}\alpha,\quad
 \beta=\operatorname{clip}((z-.15)/.78,0,1),\qquad
 r=\beta^2(1+.18(1-\beta)).
\]
Set \(v=\min(s,2.5)\), and use
\[
 h_H=1.28-.335(v-.075v^2),\qquad f_H=.32+.67s,\qquad
 P_H=.67^2s+.335^2(v-.075v^2).
\]
Blend \(h=r h_L+(1-r)h_H\), similarly \(f,P\), with **exactly V120's trial** (\(h_L(1)=.89,\ p_0/s^2=.128+.010s+.0699s^2\) below 1, \(n=.845\), delay 1.025). We use only the following consequences for D:
\[
\begin{array}{c|c|c|c|c}
 x&D&p\le&k_0&k_1\\\hline
 (0,.152]&[-.027,0]&.50&.041&.0025\\
 (.152,.24]&[-.035,-.012]&.60&.035&0\\
 (.24,1]&[-.035,-.020]&1&.035&0 .
\end{array}
\]
The p bounds follow from \(x\ge p^3+.05(1-p^2)^{3/2}\) by Cauchy since \(d\le4/b^2\). At thresholds use a.e. derivatives as in T144 (derivatives of scalar level functions vanish a.e. on the level).

Use V102/T144's spectral hinge \(\mathcal H\) with
\[
 \nu=\min(s,.95),\quad \rho=s\nu'/\nu,\quad
 g(y)=2.4(y-.32)_+^3+10(y-.60)_+^3\quad (y\le.73),\qquad
 g(y)=g(.73)(y/.73)^2\quad (y\ge.73).
\]
Thus \(g=F'\), \(g(y)\le.352 y^2\), and the scalar price uses the **smaller** multiplier \(\min(s,.95)\), which may harmlessly be increased to \(\min(s,1)\) there. Put \(\mu=\min(1,s^{-2})\). Apply V120 §2 to replace \(P_x\) in the derivative sign by \(-.080rs\mu{\bf1}_{x\le.24}\); k in our table already covers the additional expense, with the radial expense overpaid on \(x\le.152\). Then
\[
\begin{split}
 &\mathcal H + [P/s+\omega-k_0]K+(P_s-k_1r^2\mu^2)|\nabla s|^2
 + P_z \nabla z\cdot\nabla s
 -.080rs\mu{\bf1}_{x\le.24}\nabla x\cdot\nabla s
 +2.4{\bf1}_{z<.93}s^2|\nabla z|^2\\
 &\qquad\ge |\nabla f|^2+
 \sum_i\left(1+\frac{b s\alpha_i}{1-b\min(4,s\alpha_i)}\right)(\partial_i h)^2 ,
 \qquad \omega=2.4z(.93-z)_+ .                                   \tag{151.1}
\end{split}
\]
Indeed V94 splits the ambient trace using \(hA^2+\nu_{\rm nor}\otimes A\nabla h\), where \(\nu_{\rm nor}\) is the unit normal; their cross term is zero in the inverse metric \(A^{-1}(1-b\min(A,4))^{-1}\) on tangent columns. This gives exactly the displayed derivative cost, including the 4-clip correction. Below \(z=.15\), \(xz\ge a\) forces \(x>.24\); \(P_H/s\ge.4489\), and \(P_H'\) directly pays the two derivatives since \(h_H'=-.335(1-.15s)\) through 2.5 and zero thereafter.

## 2. Geometry of a singleton block

Normalize \(\partial_i s=1\) in a Codazzi singleton block, \(t=\alpha_i,\ v_j=\nabla_i A_{jj},\ \alpha\cdot v=1\).
Then \(l=s\partial_i z=a\sum v_j-z,\quad s\partial_i x=3d\cdot v,\ d_j=\alpha_j(\alpha_j-x)\).
By T144 §1, the hinge contributes
\[
 \frac{\mathcal H_i}{\nu}=-Q K_i+\sum_j[g'_j(v_j-\alpha_j)^2+\rho g_j(v_j-\alpha_j)]
 +2\sum_{j\ne i}\frac{g(t)-g_j}{t-\alpha_j}v_j^2,
 \quad Q=\sum_j\alpha_jg_j,\quad K_i=3|v|^2-2v_i^2-1 ,
\]
where \(g_j=g(\alpha_j)\). Writing \(Q_o=Q-tg(t)\), retain \(2g(t)\sum_{j\ne i}v_j^2/t\) and all the own-index terms. The remaining terms after \(-QK_i\) pay \(JQ_o\), with
\[
 J=.4375 \quad\text{always},\qquad
 J=1.244+1.05\min(t,.32)\quad\text{if }p\le.73 .
\]
Indeed the slope is at least \(g(t)/t+\gamma g(y)/y\), \(y=\alpha_j\), with \(\gamma=1\) by monotonicity of \(g(y)/y^2\), or \(\gamma=1+\min(t,.32)/.73\) in the latter case by monotonicity of \(g(y)/y^3\) through .73 (in either order compare with the cubic through the smaller or larger nonzero point). Completing squares gives \(2\gamma-(4\gamma+1)^2/[4(2\gamma+y g'/g)]\), enough since \(yg'/g\ge2\), respectively \(\ge6.3\). For the last bound differentiate the cubic through .60, and use the direct polynomial check in the companion above .60. The claimed affine estimate follows at the endpoints in \(\min(t,.32)\) by concavity. This argument also shows \(\mathcal H_i\ge-\nu QK_i\) by T144's nonnegative own-index completion. Distinct triples cost at most \(\nu Q K_{\rm triples}\). At zero singleton gradient use homogeneity and continuity.

For the nontrivial blend write \(w=1-t^2\) and split off index i:
\[
 v_i=t+w\xi,\qquad v_{-i}=(1-t\xi)\alpha_{-i}+u,\qquad u\perp\alpha_{-i}.
\]
Here \(w>0\) since \(t=1\) is pure H. Let \(T,D_\perp\) denote the projections of \(a{\bf1}\) and \((\alpha_j^2)_{j\ne i}\) to that orthogonal space. Directly,
\[
 l=(a-zt)\xi+T\cdot u,\quad d\cdot v=t(t-x)\xi+D_\perp\cdot u,
\quad K_i=2w-4tw\xi+w(1+2t^2)\xi^2+3|u|^2.
\]
Most importantly,
\[
 |T|^2=\lambda^2-z^2-(a-zt)^2/w,\quad
 |D_\perp|^2\le(x-t^3)^{4/3}-(x-t^3)^2/w,\quad
 T\cdot D_\perp=aw-(z-at)(x-t^3)/w\le0 .                          \tag{151.2}
\]
The last sign is precisely Cauchy on the remaining spectrum. It permits **separate squared** costs for support and angle without a mixed debit. The same Cauchy gives \(a\le z(x-t^3)/(1-2t^2+tx)\) and \(a\le xz\).

## 3. The residual quadratic

Majorize the derivative coefficient by
\[
 d_0=1+\frac{.15st}{1-.15s p_0}\quad(s\le2.5),\qquad
 d_0=1+.375st\quad(s>2.5),
\]
for any \(p_0\in[p,1]\) (here a constant, not the trial polynomial). Thus \(P_H'\ge f_H'^2+d_0 h_H'^2\). Set \(Y=P_L/s,\ Y_H=P_H/s,\ h_\Delta=(h_L-h_H)/s\), similarly \(f_\Delta\), and
\[
\begin{split}
 A&=r[P_L'-f_L'^2-d_0 h_L'^2]+r(1-r)[(f_L'-f_H')^2+d_0(h_L'-h_H')^2]-k_1 r^2\mu^2,\\
 L&=r_z[Y-Y_H-2 f_s f_\Delta-2d_0 h_s h_\Delta],\\
 C&=2.4-r_z^2(f_\Delta^2+d_0 h_\Delta^2),\qquad E=.24r\mu{\bf1}_{x\le.24},\\
 H&=rY+(1-r)Y_H-k_0+\omega-\nu Q,\qquad B=H+\nu g(t)/t.
\end{split}
\]
For pure L (\(z\ge.93\)) delete l and the L,C terms. Only a nonnegative H-trial reserve has been discarded. Inserting §2 leaves the lower form
\[
 \mathcal A-\mathcal B\xi+\mathcal D\xi^2+\mathcal F|u|^2-E D_\perp\cdot u +Ll+Cl^2
\]
where
\[
\begin{split}
 \mathcal A&=A+2Bw+\nu J Q_o,\quad
 \mathcal B=4Bwt-\rho\nu wg(t)+Et(t-x),\\
 \mathcal D&=w[H+w\nu g'(t)+2t^2B],\qquad \mathcal F=H+2B .
\end{split}
\]
Hence it suffices that \(H,\mathcal D,\mathcal F,C>0\) and for some \(c\ge0\)
\[
 \boxed{\quad \mathcal A\ge
 \frac{(\mathcal B+2c(a-zt))^2}{4\mathcal D}
 +\frac{(L+2c)^2}{4C}
 +\frac{E^2|D_\perp|^2+4c^2|T|^2}{4\mathcal F}.\quad}             \tag{151.3}
\]
Indeed add \(2c(l-(a-zt)\xi-T\cdot u)=0\), complete the three squares, and use (151.2). In pure L use \(c=0\) and omit the middle square. This separates all angular and support information from the radial comparison.

## 4. Angular guards and the small-blend simplification

For \(0<\beta\le.68\), a broad tangent suffices; omit the own and off-index hinge gains. By T147's two-coordinate Cauchy estimate
\[
 K_i\ge k\beta^2+2c\beta l
\]
provided
\[
 3[1-c\beta(z+.30T_0)/3]^2+
 (1+2T_0^2)[2c\beta z-1-c^2\beta^2(1.425)/3-k\beta^2]\ge0
\]
for \(t\le T_0\). Indeed project \(\alpha\) and \(a{\bf1}\) in the inverse metric \((3I-2e_i e_i^\top)^{-1}\) and use their Gram entries \((1+2t^2,z+2at,\lambda^2+2a^2)/3\); the squared factor is positive before squaring. For \(x>.24\) take \(T_0=1-.224\beta^2\), \(k=.778,c=.65\); for \(x\le.24\) take \(T_0=.60,k=1.0625,c=.71875\). Here and below \(t\le T_0\) follows in the first case from
\[
 z\le at+\sqrt{(\lambda^2-a^2)(1-t^2)},\quad
 (z-.15 T_0)^2\ge1.3575(1-T_0^2),\quad zT_0>.15
\]
(by optimizing a for \(t\ge T_0\)). The two polynomial tests in the first case after removing \(\beta^2\) have degree-ten Bernstein coefficients on \([0,.68]\) above .00023 and .0013; the second tangent guard is above .60. In the second case use only 80 percent of the tangent: \(H>.20\) checked below, and \(|d|^2\le x^{4/3}-x^2\le.092\), \(d\perp\alpha,\ |v-\alpha|^2\le K_i\). Hence
\[
 .20 H K_i-E d\cdot v\ge
 -\frac{(.24\cdot1.18)^2(.092)\beta^4}{.8H}\ge-.052\beta^2 .
\]
So after dividing by \(\beta^2\), test positivity of \(H,C\) and
\[
 A/\beta^2+.778H-\frac{(L/\beta+1.30H)^2}{4C},\qquad
 A/\beta^2+.85H-.052-\frac{(L/\beta+1.15H)^2}{4C},
\]
respectively. Take \(t=p_0\) directly in the derivative coefficient **before** dropping the H reserve, using the p bound of §1. In H take Q between 0 and .352 or .065 respectively by \(Q\le.352x\) and the sharper bound \(Q\le xg(.6)/.6^2<.065\) on \(x\le.24\).

For larger \(\beta\) use (151.3). The following rows give the left endpoint of each beta interval and a cap m on p; the row at 1 is pure L.
\[
\begin{array}{c|rrrrrrrrrrrr}
 \beta_0&.68&.77&.85&.90&.93&.96&.969&.985&.994&.998&.999&1\\
 m&.884&.845&.805&.776&.757&.737&.730&.719&.712&.709&.708&.708
\end{array}
\]
The same support test works with \(T_0=m,z_0=.15+.78\beta_0\). In the first two x rows reduce m to the p cap there instead. In all cases \(Q\le m g(m)\). For the two reduced caps, \(v^{1/3}g(v^{1/3})\) is convex on \([0,m^3]\) by direct differentiation, so concentrate the cubic masses up to \(m^3\); the remainder is at most \(.027<.32^3\). For the other caps set
\[
 c_0=(z_0-.15m)/1.3575,\qquad e=.15 c_0 .
\]
Then \(e<.10\) and
\[
 \sum(\alpha_j-c_0a)^2\le1-2c_0z_0+1.38c_0^2\le(m-e)^2.
\]
Since \(y g(y)/(y-e)^2\) increases on \([.32,m]\) by \(yg'/g\ge2\), this proves the Q bound. In the expressions of §3 take both endpoints \(Q_o=0,m g(m)-t g(t)\) and the J appropriate to m.

Use \(p_0\) the table cap in §1 for the derivative coefficient, replacing 1 by .73 if \(\beta\ge.969\). On a t subinterval \([t_0,t_1]\) in the first two x bins, with upper endpoint \(x_1\) of the x bin, use
\[
 t(t-x)\in[t(t_0-x_1),t^2(1-t^2)],\qquad
 |D_\perp|^2\le u_0^{4/3}-u_0^2,\quad u_0=x_1-t_0^3,
\]
since \(u^{4/3}-u^2\) increases through .24. Above .24 E vanishes. In the own-index expression replace \(g(t)/t\) by the nonnegative lower polynomial \(g(t)(2t_*-t)/t_*^2\), \(t_*=(t_0+t_1)/2\), through .73; use the exact linear ratio thereafter. This is legitimate before square completion, since this coefficient multiplies \(2\sum_{j\ne i}v_j^2\). In (151.3) for the blended sector take
\[
 \begin{split}
 &Y_-:=.05-z_1t_1\le a-zt\le A_+-z_0 t_0=:Y_+,\qquad
 |T|^2\le1.38-z_0^2-\frac{(z_0t_0-.15)_+^2}{1-t_0^2},\\
 &A_+=.15,\quad\text{reduced if }x\le.24,\ t_0\ge.32\text{ by taking its minimum with }
 z_1\frac{x_1-t_0^3}{1-2t_0^2+t_0 x_1}.
 \end{split}
\]
Here \(z_1=.15+.78\beta_1\); the reduction uses (151.2) and monotonicity of the rational expression in x (increasing), in t on \([.32,.60]\) at either \(x_1\) (decreasing by the degree-five polynomial guard). Check both endpoints \(Y_\pm\) with a common c for each lifted vertex.

## 5. Reproducible finite scalar checks

The attached T151.py/.out give one exact replay. These are checks of low-dimensional polynomials, not of bodies or spectra. Here is the stencil, including the reductions of irrational powers.

* Use degree 6 in each beta interval above, including the initial one, and degree 10 on the t intervals cut from \([0,m]\) by .16,.32,.45,.50,.60,.67,.73,.80; add .08,.24,.35,.38,.42,.475,.525,.55,.575 if \(\beta_0\ge.994\) and .75,.77,.79,.82,.84,.86 if \(\beta_0<.969\). For the initial beta interval use only the prescribed t endpoint. Check both endpoints of the D bounds in §1, the two \(Q_o\) choices (or Q in the first beta interval), and the two bounds on \(t(t-x)\) where needed.
* In s, use the intervals \([0,.7],[.7,.95],[.95,1]\), degree 8 after clearing positive denominators. Above 1 use \(v=s^{-1/4}\) and respectively
\[
 [.993845,1],\quad[.911292,.993846],\quad[.795270,.911293],\quad
 [.707106,.795271],\quad[0,.707107]
\]
for pieces with s cuts \(1,1.025,1.45,2.5,4,\infty\), degrees 32,32,32,16,16. These bounds are checked by taking fourth powers. In \(P_L/s\), put \(j=f_L'\), \(M=1.06(.75\cdot.89)^2/(2.5-n)\), \(B=(j^2+.0065)/(1+n)\). Then
\[
 Y=B+(1-.89^2+M-B-(j^2-.22^2)(1.025^{1+n}-1)/(1+n))v^{7.38}-Mv^{14}+D v^8 .
\]
The coefficient of \(v^{7.38}\) is positive. Take \(1.046611<1.025^{1+n}<1.046612\) by 200th powers, and
\[
 1-.38(1-v)-.62(1-v)^2\le v^{.38}\le1-.38(1-v).
\]
The lower bound follows from the tangent upper bound for \(v^{.62}\), then \(1/(1-.62(1-v))\ge1+.62(1-v)\). Use both Y endpoints consistently with \(P_L'=1.06 h_L'^2+j^2+.0065-nY+(n-1)D v^8\).
* Check the vector of coefficients of the **quadratic form**, not its determinant, at each tensor Bernstein control. In s divide each such coefficient by the corresponding positive Bernstein control of the common clearing denominator; this is just a positive change of barycentric weights. For \(s\le1\) the denominator is \(1-.15p_0s\), multiplied by \(s^2\) if the quotient \(f_\Delta\) has an uncanceled denominator. Above 1 through 2.5 it is \(v^{12}(v^4-.15p_0)\), and above 2.5 the denominators cancel. The checks apply to the original form by linearity: geometric parameters in (151.2) and \(a-zt\) stay fixed across all vertices of a cell. Each lifted quadratic can therefore have its own c. For \(\beta\ge.68\) in the blend, use any nonnegative c passing (151.3); for example start from the minimizer of the square cost with \(a-zt=Y_+\), truncating below by 0 and above by \(\mathcal B/(-Y_+-Y_-)\) when \(Y_++Y_-<0\), then round to \(10^{-8}\) and **check**. No assumption that this prescription is optimal is required.

For speed, the script forms the three sets of univariate controls over exact rationals, then floors them on the grid \(N=10^8\). The separable product code charges **1000 grid units** in the adverse direction on each of \(\mathcal A,\mathcal B,\mathcal D,\mathcal F,H,C,L,E\) (respectively on the three coefficients after the small-blend adjustment). To make the safety margin transparent, here is direct error accounting. The input radial and t controls have modulus at most 1, the beta controls at most 6 (asserted; the angular control check is on the actual splits); initial errors are at most one grid unit. For each fixed-point product the additional floor costs one unit, with propagated error \(\le |x|e_y+|y|e_x+e_xe_y/N\) in grid units, using stored values \(x,y\) in real scale. Thus in the script variables, after including D, \(Y,P,h+vD\) have errors below 4 and moduli below 2. The five radial entries \(A,L,C,H,E\) before angular assembly have errors below \(140,120,40,20,20\) respectively by the displayed rule: for instance the two-term products \(p_0r_1+p_1r_2,\ h_0 d_r+j_0d_{r,2}\) each have modulus at most 12 and error \(\le16.1\); the factor \(dT\) has modulus at most .375 and error below 1.4. With \(|H|<20\) even by the crude input bounds, angular assembly costs below 300 additional units, including the factor 4 in \(\mathcal B\), and the small adjustment costs below 70. This is within 1000. Integer product operands are checked within \(20N\) before multiplication, so all products fit signed 64-bit arithmetic.

For support intervals \(Y_\pm,|T|^2,|D_\perp|^2\) the bounds are taken outward (including the upper rational cube root, checked by cubing). The two numerator floors involving c in the first square are covered by 3 extra units, and the omitted fractional part in the two fixed-point squares with denominator \(\mathcal F\) costs below 100 units each, as the charged \(\mathcal F>.010\), \(V\le1.38\), \(U<.1\), and the numerator uses \((V+1/N)\) or \((U+1/N)\) as well. More explicitly for \(0\le A\le1.38,\ X\ge0\), the product
\(\lfloor NX\rfloor(A+1/N)\ge NX A- A-1/N\).
For the blended sectors \(V\le1.38-(.15+.78\cdot .68)^2<.918\), so the lower bound .010 on the denominator suffices. Floating suggestions for c or a cube root enter only after integer validation.

In ascending beta order including the initial and pure L rows, strict lower checks (rounded further down) are
\[
 .00489,\ .03046,\ .03277,\ .03503,\ .03042,\ .00600,\ .00991,\ .02796,\ .01197,\ .00717,\ .00470,\ .00066,\ .00633 .
\]
The first row also checks the .20 lower bound for H where used. This completes (151.1) within the stated scope.
