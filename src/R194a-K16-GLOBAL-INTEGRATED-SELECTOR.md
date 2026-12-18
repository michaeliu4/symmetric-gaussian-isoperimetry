# R194a. Correlated selector on the 16/17 chord

**Result and limits.** Under R194's actual positive 16/17 T133 contact hypotheses with \(18\le n\le48\), at least one of
\[
 E[G/(2q+7H+31.46G/(\mathcal M-z^2))]\ \ge .2401\Lambda,\qquad
 E\mathcal B\ \ge .2401\Lambda
\]
holds. Use the first definition exactly as in R193 and the second as in R194 §3: **only** T169-1, \(A=.040,\ \phi=.120,\ w=1.61+2.38(q-1)+3.80H\), with \(1/15\) in the longitudinal reset denominator. The net signed Gauss debit is \(-.120G\), not \(-.132G\) plus an extra independent credit. The two alternatives are disjunctive and the same choice must be available on the whole core. This is an **integrated selector only**. It does not assert a scalar or derivative supply or exclude any pressure. Dimension 17 is a separate question. No assumption on a prospective field mean enters either bound: the left price is fixed as \(.2401\Lambda\).

The proof uses the coupled geometry in R192–4 and R276–7, followed by bounded scalar interval signs. R193 covers \(\ell\le .390\); below \( .390<\ell<.870\). The companion R194a.cpp implements only the scalar inequalities given here, not a search over shapes. It uses decimal fixed directed integers, not binary64 inequalities.

## 1. Normalize by the same inverse moment

Use R194 notation except for the local six coordinate names
\[
 X=Tf,\qquad p=\ell/f,\qquad f,\qquad y,\qquad
 \xi=n_1/f-.477s_1/f,\qquad r=\sqrt{1-k_{\rm ang}/T}.
\]
In this note \(X\) is a scalar, not a position and not \(1-Q\); p is not the field \(a\,{\rm(position)}\cdot\nu\). Write \(m=.477,\ M_+=.445,\ W=n_1/f,\ \omega=W-1,\ \sigma=s_1/f=(W-\xi)/m\). From R194,
\[
 .003<X<.414,\quad .317<p<.745,\quad .50<f<1.229,\quad
 .50\le y\le.98614,\quad 0\le\xi\le.92,\quad 0\le r\le1.
\]
Indeed \(r_->.373\ell,\ \eta>.929\), so \(f>(1+.373\cdot.929)\ell\); \(T<.88(.318+.0643)\); \(W\le1.228,\ \xi\le W(1-.477(.25083)/.445)\). Cover p by endpoints .317, .38, .50, .62, .70, .73, .745.

For readability in the following upper bounds write \([t,x],[j,p],[k,f],[h,y],[i,c],[r_-,r]\) for a rectangle; **hereafter** \(k\) is the lower endpoint of f, \(r_-\) that of r (not R194's inverse lower bound). Increase k to at least \(\max(.39/p,t/.353)\), decrease f to at most \(.870/j\), and y to at most \(.98614-tj/1.723\). Write \(\ell_+=\min(.87,pf),\ T_+=\min(.353,x/k)\). Use
\[
 b_\pm=.2535,.2508\quad\text{(upper, lower)},\quad
 \lambda_\pm=.0643,.0629,\quad B=\lambda_+y,\quad B_0=\lambda_- h,\quad q=1-B,\quad Q=q-\lambda_+px.
\]
In these formulas q and Q are lower bounds for the corresponding \(q_0,Q\) in R194. The upper bound D for \(d a^2\) is 1.318, improved to 1.314 at \(h\ge.785\) or 1.304 at \(h\ge.805\) by R185. Check \(D\ge q+t/(.88f)\) as necessary. For N use the minimum of .356 and (276.4) at \(\tau=.08,.105,.125,.15,.18\), using \(y,T_+,hjt\) respectively for upper y,T and lower \(yL\).

Set
\[
 \eta=q^2(1+.465\lambda_-)^2,\quad
 z=\min(47\lambda_+,D/h^2)/16+1.75\lambda_+,\quad
 v_w=\min(47\lambda_+ y^2,D)/16+1.75\lambda_+y^2,\qquad
 u=xz(1-j)/\eta .
\]
These enclose the needed lower \(\eta\), upper \(\lambda d_0,\lambda y^2d_0,\operatorname{tr}\mathcal U\), respectively. Substitute \(\sigma=(W-\xi)/m\) into (194.2). First take the **upper** bound
\[
 W=\min\left\{1.228,\ 1+
 \frac{A_0+\max_{\xi=i,c}(M_+ b_+-(1-N)u/m)\xi}{1-N-A_0}\right\},
 \qquad A_0=m\lambda_++(1-N)u/m .
\]
Indeed before clearing denominators the right side for \(\omega\) is bounded by
\((M_+ b_+\xi +m\lambda_+ W)/(1-N)+u(W-\xi)/m\) at the true W, nondecreasing in N. The denominator is positive (also checked in the script). The Cauchy half of (194.2) gives the lower bound
\[
 \omega_0=\frac{m\lambda_-}{1-i/W-m\lambda_-}
\]
using \(\omega\ge m\lambda_- W^2/(W-\xi)\) at the true W. The script's .001 floor only weakens this bound (on a feasible box the denominator already exceeds .04). By (194.1) the following bounds \(V/f\) from above:
\[
 v_v=\min\left\{\frac{D-q}t-\lambda_-j,\quad
 \frac1{.486}-\lambda_- -8.7(\omega_0-.0324)_+
       +\frac{v_w(1-j)}{\eta m^2},\quad
 \frac{1/k-(1-.486\lambda_+)(1-.73 b_+)}{.73 b_-\, .486}
       +\frac{v_w(1-j)}{\eta m^2}\right\}.
\]
Here \(h_--1<.0324,\ (p_--p_+)/(h_+-h_-)>8.7\) in R194. Use \(V_+=fv_v\ge1/.88-\lambda_+\ell_+\); the middle bound with the **true** \(\omega\) further caps W by
\(1.0324+[1/.486-\lambda_-+v_w(1-j)/(\eta m^2)-(1/.88-\lambda_+\ell_+)/f]/8.7\).
Check \(W\ge1+\omega_0\) and set \(\sigma=(W-i)/m\) for an upper bound.

## 2. The two scalar tests

The Young version of (192.2) with .13 bounds \(J\le J_0-J_z\gamma\) in (194.4), where \(a_j=2(1.13)/1.6825,\ J_z=3.2a_j\) and \(J_0\) is the maximum over \(\rho\ge r_-\) of the concave quadratic
\[
 a_j(1.915(1-\rho^2)+.222[\ell_++\rho\sqrt{\ell_+/.935}])
 +(1+1/.13)\,.38^2\rho^2/.935.
\]
Use \(H_0=\ell_++r\sqrt{\ell_+/.935},\ o=(1-B\ell_+)^2,\ D_1=V_++\lambda_+\ell_+ J_z\). The last line of (192.2) says
\(\sqrt o\le\sqrt{V_+\gamma}+\sqrt{\lambda_+\ell_+(J_0-J_z\gamma)}\).
In particular \(\delta=D_1 J_0-J_z o\ge0\) and
\[
 \gamma\ge \gamma_l=\left[(\sqrt{o V_+}-\sqrt{\lambda_+\ell_+\delta})_+/D_1\right]^2 .
\]
This is the lower root of the same two-vector support test, or zero when the zero-angle term already suffices.

For the **first** price, if it fails then as in (193.6) we have for every \(\beta>0,\ 0\le\zeta\le1\)
\[
 o\le(1+\beta)\left[
 \zeta\, .2401\ell_+(1.963V_++ .740H_0+2.033\gamma)
 +(1-\zeta)V_+\gamma+(\lambda_+\ell_+/\beta)(J_0-J_z\gamma)\right].
\]
Check its two gamma endpoints \(\gamma_l,.62\) after choosing \(\beta\) among .20, .25, .28, .31, .35, .40, and \(\zeta\) the clipped value killing the affine gamma coefficient. An upper bound strictly below o ends this box.

For the **second** price first improve (194.2) by R277, applied to **\(L^\top\)**. In (277.1), after multiplying the scalar h there by \(\sqrt{s_1/f}\), the last part of the (194.2) proof gives its square at most
\[
 h_c=\frac{N}{1-N}\min\left(W-1,\frac{M_+ b_+ c +m\lambda_+W}{1-N}\right).
\]
The inverse cost in R277 satisfies
\(\Gamma/b=(\Lambda+R)/b\le b_+x/\eta\) by R194. Therefore use
\[
 c_+=\max\left(.25,\frac{\sqrt{4N(1-N)+\lambda_+ N^2}-b_-N}{2(1-N)}\right),
 \quad J_h=1+\frac1{\lambda_+ y^2+(2b_+y+c_+)b_+x/\eta},\quad
 h_s=\min(h_c,\sigma/[J_h(1+J_h u)]) .
\]
The bound used for \(\operatorname{Var}(L:A)/(Tf)\) is
\[
 R_s=(\sqrt{h_s}+\sqrt{u(\sigma-J_h h_s)})^2 .
\]
This maximizes the relaxed concave-root sum on the permitted interval; in particular we use u only once in the residual fit.

Write \(D_m=\min(D,1-B_0+x(v_v+\lambda_+p)),\ v=x(\sqrt p+r/\sqrt{.935 k})^2/2\). The radial bound in R194 §3 gives
\[
 EH\le H_+=\lambda_+\left[x\left(p+r\sqrt{\frac p{.935 k}}\right)
      +\frac{y[B+\lambda_+(px+v)]}{1.92}\right].
\]
Indeed \(\underline m>.92\) by the global bounds on \(\ell,T,Q\). Use \(E_w=1.61-2.38(B_0+\lambda_- jt)+3.8H_+\), \(I_w=1/1.61+.77(B+\lambda_+px)/1.61^2+.17H_+\), \(a_g=\lambda_+(1-j)/q\) for upper bounds on \(Ew,E(q/w),g_0/(Tf)\).

Choose \(e=h_0\sqrt t\), \(h_0\) one of \(0,.20,.45,.65,.85,1,1.25,1.5,1.8,2,2.25,2.5,2.8,3.1\), and \(\epsilon=.25,.375,.50,.625,.75\). Let \(b_2,b_3\) bound \(a^2\operatorname{tr}(M/b-mI)=y_0(1-\lambda y_0)-m(da^2+a^2)\) from below and above, respectively, where \(y_0\) denotes the actual variable:
\[
 b_2=[h(1-\lambda_+h)-m(D_m+\lambda_+ y^2)]_+,\qquad
 b_3=[y(1-\lambda_-y)-m(q+t/(.88 f)+\lambda_-h^2)]_+.
\]
Put \(X_f=\max(0,\sqrt i-h_0\sqrt{b_3},e\sqrt{b_2/x}-\sqrt c)\). From (194.3) an upper bound on \(|U|^2/(Tf)\) is the minimum \(S_s\) of
\[
 \sigma+\frac{2e}{q}
 \left[v_v+\lambda_+p+\lambda_+y(y-m)/t
       -b_- h\lambda_-(1+.36j)/M_+\right]+h_0^2(D_m+\lambda_+y^2),
\quad
 \frac{W-2eh\lambda_-(1-p)/(1-B_0)+h_0^2 y(1-\lambda_- y)-X_f^2}{m}.
\]
Use \(r_->.36\ell\) in the first expression with R194 notation. The lower bound for \(z_U/f\) is
\(Z_s=[\omega_0-2eB(1-Bj)/q+e^2\lambda_-h^2 Q/x]_+\);
here \(B(1-Bj)/(1-B)\) is increasing in B. With all prices divided by f, take
\[
 C_s=E_w S_s-1.50 Z_s-\frac{(e q-xa_g)_+^2}{x I_w}
     +\epsilon^2[31.04(R_s+x a_g^2)+12.4 H_+\sigma],
\quad
 O_s=1+e(1/f-Bp)-[(1-\epsilon)b_+\sqrt{1.98}+\epsilon(.259)-b_-h]\,b_+(1-j)/q.
\]
These are respectively upper and lower bounds. For \(H_1/f,H_2/f\) take \(H_{1s},H_{2s}\) given by R194 §3 after replacing \(\lambda\ell\) by \(\lambda_+p\), \(R_1\) by \(R_s\), and the outer \(\sqrt{1.98}\) by 1.408. Use the capped quadratic vertex in each expression, with the obvious linear endpoint if \(e=0\).

For amplitude \(A\) use the least of .44 and \(.040/(b_+\sqrt{x S_s})\), multiplied by one of \(1,.88,.76,.64,.52,.40\). The exact lower bound tested for the second price in (194.4), divided by f, minus its target, is
\[
 2A(O_s-H_{2s})-A^2 C_s-.2401p
 -\frac{.120 J_0}{J_z k}-\frac{A^2 J_z H_{1s}}{.120}
 +\frac{.120}{J_z k}\left(\frac{A J_z\sqrt{H_{1s} k}}{.120}-
                   \sqrt{J_0-J_z\gamma_l}\right)_+^2 .
\]
Indeed first lower the denominator f to k in both remaining losses
\(2A\sqrt{H_{1s}(J_0-J_z\gamma)/f}+.120\gamma/f\).
Then complete the square in \(\sqrt{J_0-J_z\gamma}\) on \([0,\sqrt{J_0-J_z\gamma_l}]\). The positive part is the retained endpoint gain, not a second use of the Jacobi estimate.

## 3. Scalar sign replay

Compile R194a.cpp with a C++20 compiler supporting signed 128-bit integers, e.g. g++ -std=c++20 -O3, run with no arguments. Decimal literals carry the explicit suffix and are parsed digitwise. The unit is \(10^{-10}\); signs use outward integer intervals, products and quotients widened with signed 128-bit intermediates. Endpoints are checked below \(10^{17}\) units in absolute value, so all endpoint additions fit signed 64-bit and products fit 128-bit. The hardware square root serves only as a seed, corrected both ways by exact integer squaring. The resulting lower bound on a square root and its successor are used. Empty, infeasible and branch comparisons use separated endpoint inequalities. For a parameter choice made by interval formulas, e.g. the clipped weight or amplitude, all arithmetic encloses the **exact formula**, not an independently rounded switch.

If a rectangle is not discarded, proved by the first test, or proved by the second with normalized margin strictly greater than \(10^{-6}\), bisect its longest weighted side (weights \(2\sqrt{.25/(t+.005)},3,1,.85,1,.35\) respectively; split at integer midpoint). The partition rule has no sign significance. The depth and visit guards are never approached. In descending initial p intervals the outputs are
\[
\begin{array}{r|rrrrrr}
 &\text{visits}&\text{depth}&\text{discard}&\text{first}&\text{second}&10^{10}\min\text{(second)}\\\hline
4&32301&30&2424&560&13167&11155\\
3&26415&27&2046&464&10698&12111\\
2&23941&24&1665&526&9780&13163\\
1&4891&19&167&199&2080&18687\\
0&633&13&22&34&261&111935\\
-1&77&10&5&5&29&703584
\end{array}
\]
Thus all 44,132 terminal rectangles are covered. The selector is a global moment choice only, and neither occurrence of a favorable term is to be reused in another option.


Revision: the first five intervals by themselves missed the lowest p strip. The corrected script includes the sixth interval (index -1), starting at .317 since .390/1.228>.317. The other five intervals and all tests are unchanged.
