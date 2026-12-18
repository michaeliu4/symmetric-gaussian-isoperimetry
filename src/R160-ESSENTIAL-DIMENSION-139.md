# R160. Affine inverse centering in the pressure range above .15

**Conclusion.** At a T133 positive maximizing paired-hazard contact of pressure \(b\ge.15\) the actual essential rank is at most **139**. This is not an exclusion of the pressure band; it improves the ordinary cap of 176 for such contacts. Use R159, R156–158 and no extra ambient assumption. One useful general shortcut in this proof is the affine reciprocal variance estimate (160.4).

## 1. Hypothetical high-rank contact

Assume the contrary: \(n=d+1\ge140,\ N=n b^2\). R27 gives
\[
 .15\le b<\sqrt{4/141}<.169,\qquad 3.15\le N<4.
\]
Keep R159 notation, writing \(\chi=\mathrm{tr}(A/s)^3\) in place of x, \(\theta=s\chi\), and x for the reference reciprocal radius of T133 as in R155–158. Recall \(Q=Es^2,\ m=Es,\ a=1/Eu,\ y=a/b\). Then
\[
 \begin{gathered}
 .5\le y<.634,\quad a<.110,\quad L\le1.11T,\quad
 0\le k\le T<.300,\quad h<.41,\quad y(1-m)<.0125,\\
 Q>.972,\quad m>.980,\quad \mathcal Y<1.30,\quad M\succ.492 bI,\\
 j\le1.293k+.196h+.040,\qquad h\le(1.11+1.07r)T+.0125,\qquad
 r=\sqrt{1-k/T} .                                                        \tag{160.1}
 \end{gathered}
\]
As usual take \(r=0\) when \(T=0\).

Here are details to reproduce these numeric constants. By R159 and (159.4), \(T<.610,h<1.26,\ Z\prec1.28 M,\ L\le1.285T\). For each row use input \(T<t,\ h<H,\ L\le lT\). The other columns are **upper** bounds. Here \(P_0=y(1-m)\), \(j\le j_1k+j_2h+j_3\).
\[
\begin{array}{ccc|ccccc|ccc}
 t&H&l&y&X&P_0&N_\chi&\mu/b&j_1&j_2&j_3\\\hline
 .610&1.26&1.285&.638&.04060&.025&.57374&1.485&1.317&.20&.117\\
 .342&.54&1.285&.635&.03068&.015&.306&1.097&1.297&.197&.048\\
 .300&.41&1.11&.634&.02761&.0125&.26236&1.033&1.293&.196&.040
\end{array}
\]
Use the following in order **before rounding** (B here is .169):
\[
\begin{aligned}
 y_+&=(2+B^2lt)/(141\cdot .15^2),\qquad X_+=B^2(y_++lt),\quad Q_-=1-X_+,\quad
 P_+=y_+(X_++B^2 H)/2,\\
 N_+&=(4t/3+BH)/(2-1.25B),\qquad
 w=(y_++t+B\sqrt{HN_+/Q_-})/(2Q_--\sqrt{Q_-}),\\
 j&\le1.08 k+Bh+1.25B[Bw^3+(1+2Bw)(4k/3+Bh)/(2-1.25B)].
\end{aligned}
\]
The first formula is S80 as used in R155; the others are R159 §3. In particular \(\mathcal Y\le N_++Q_-w^2\), since the bound on \(\sqrt Q\,\mu/b\) decreases with Q.

After the second row's scalar estimates sharpen l before doing its output test. Here \(\mathcal Y<1.48\), \(M\succ .490 bI\) from \(X_+\) and the old \(c=1.28\). In R159 §4 replace .20 by .169, .04 by \(.169^2\), and use
\[
 (k_+,h_+,Q_-,\overline{\mathcal Y},z,n_0,\mu_0,\epsilon,c)
 =(.342,.54,.969,1.48,.162,.736,.490,.16,.58).
\]
The z test gives \(<.16058\), the directional variance coefficient is \(<.73436\), and the affine test has endpoint values \(<.648,.964\). Hence \(Z\prec.58M,\ L\le1.11T\).

For the first and second rows respectively set
\[
 (\eta,w_1,l,t',H')=(.44,.68,1.285,.342,.54),\quad(.41,.62,1.11,.300,.41).
\]
Use (159.3), bounding \(y,P_0\) and the three j coefficients by their printed values. As in R159 bound the two radicals by \(\eta(2y-1)+.155k/\eta,\ w_1 L+j/(4w_1)\) respectively. Put
\[
 \rho=\sqrt{l/.971},\quad C=.155/\eta+B j_1/(4w_1),\quad F=Bj_2/(4w_1),
 \quad H_1=\eta(2y-1)+B(j_3+j_2 P_0)/(4w_1),\quad
 g=1-C-l(F+B w_1+B^2 y).
\]
Then \(T(g+Cr^2-\rho F r)\le H_1\) and \(h\le P_0+(l+\rho r)T\). Thus \(T<t',h<H'\), since in both rows
\[
 t'(g-\rho^2F^2/(4C))-H_1>.00046,\qquad
 (H'-P_0)g-H_1l-\frac{\rho^2((H'-P_0)F+H_1)^2}{4(H'-P_0)C}>.0021 .
\]
This verifies all rows. The third row gives \(\mathcal Y<1.299,\ m>.980\), and \(M\succ.492 bI\) by the R159 §2 floor with \(c=.58\). This proves (160.1).

## 2. Reverse exterior inequality

We claim
\[
                          T>.375(1-y)>.137.                         \tag{160.2}
\]
By R155 and S98s §1 the knot index is at least 36, whence \(x/b>.974\). Put \(\delta=x/b-y\in(.92(1-y),.5]\). Use R156 §§1–2 and R157 §2's common derivative \(f_1=G_\kappa(a,1)\). Then
\[
\begin{aligned}
 f_1&>.120,\qquad
 [D(x)-D(a)]/b\ \ge\ \delta[(1-b^2)f_1+b(.153-.137\delta)],\\
 [D(x)-D(a)]/b&\le f_1 T+b[.222 L+.35h+N_0/8],\qquad
 N_0=Eq(\chi-a)^2/b^2.
\end{aligned}
\]
Indeed the three Jensen lower bounds of R158 §2 at \((b,a)=(.169,.110)\) exceed \(.12018,.05965,.15376\) respectively (using also \(a\le .169\) for the second bound as in R158). Thus \(G_{\kappa\kappa}(z,1)\ge .05965-3\sqrt\pi/16>-.274\). For the reverse upper bound, the R158 tail at \(s\ge3\) still works since
\(G(s,s)\le2/s-b/s^2,\ G(0,s)\ge1.188/s-b/s^2\)
and \(.812/3+.110\cdot2/27<.288\).

Suppose \(T\le t=.375(1-y)\), so \(.137<t\le.1875\). Then \(h/t\le1.202+1.07r\), and
\[
 \frac{N_0}t\le.746(1-r^2)+.095(1.202+1.07r)+.420 .
\]
Use \(N_0=N_\chi+Q(\mu/b-y)^2\), \(N_\chi\le(4k/3+bh)/(2-1.25b)\). If \(\mu\ge a\) use R156's
\[
 Q(\mu/b-y)^2/t\le
  (\sqrt{.1875}+.169\sqrt{2.28\cdot1.30/2})^2/.972<.420 ;
\]
otherwise use \(y-\mu/b\le3y(1-m)\). Now divide by \(1-y\); the resulting upper bound increases with r on \([0,1]\). At \(f_1=.120\) it is \(<.11625\) while the lower bound is at least
\(.92[.971\cdot .120+.15(.153-.137/2)]>.1188\); the discrepancy increases with \(f_1\). This proves (160.2).

## 3. Completion and affine inverse centering

Use R158 §§3–5 with the following constants:
\[
 \begin{gathered}
 B=A+\theta\nu\nu^\top,\quad C=EB\succeq gb I,\quad g=.492,\quad
 P=b\operatorname{tr}C,\quad q_*=E|B|^2<1.023,\quad
 W=E|B-sC/m|^2,\\
 j\le1.83 T,\quad W\le2.365 b^2 T,\qquad E\theta<.172,\quad
 1/y-.015<P<1/y+.0004 .                                                \tag{160.3}
 \end{gathered}
\]
Indeed \(q_*=Q+E\theta^2<1+.80\cdot .169^2\). Use \(h/T\le1.202+1.07r\). For j this gives \(1.293(1-r^2)+.196(1.202+1.07r)+.040/.137\) after division by T; for \(W/(b^2T)\) use \([3.574(1-r^2)+3.11\cdot.169(1.202+1.07r)]/(2-1.25\cdot.169)\). Both quadratics are below the stated bounds. The latter is V118's full-tensor test since \(|C/m|^2\le1+b^2(\mathcal Y+\sqrt{h\mathcal Y})/m<1.11\). For P use \(P=1/y+b^2(E\theta/b-1)\), \(E\theta\ge am^2\) and
\[
 E\theta/b\le\frac{\zeta/b+b\sqrt{jL}}{1-ab}
 \le y+\frac{T(1+b\sqrt{1.83\cdot1.11})}{1-ab}<1.0132
\]
by \(J(\theta,1)=(1-ab)E\theta-\zeta\).

Put \(D=bC^{-1},\ I_j=b^2\operatorname{tr}D^j,\ \tau=N/P,\ D_0=D-\tau I\). A useful general improvement to (158.6) is
\[
                  H_1=b^2|D_0|^2\le(P-gN)/(4g^3)<.49.               \tag{160.4}
\]
Indeed for \(v\ge g\)
\[
 (1/v-\tau)^2\le(1/g-\tau)^2+(v-g)(2\tau-1/g)^2/(4g)
\]
since the divided difference equals \((2\tau-1/g-1/v)/(gv)\). Sum over eigenvalues \(v\) of \(C/b\); use \(N=\tau P\) to simplify. Also \(Ny^2\ge1-.169^2/4>.9928\) by the nonnegative exact norm in (158.5)'s proof. Thus \(P-gN\le\sqrt{N/.9928}+.0004-gN\), decreasing for \(N\ge3.15\). The other bound, using exactly the R158 §4 tangent at 1.7, is
\[
             H_2=I_2-N^2/q_*\le 7.561N-8.08P+2.257\cdot1.023-N^2/1.023 .
\]

## 4. Mixed test and contradiction

With \(c=N/(1-ab)\), the exact R158 §4 inverse test and §5 mixed covariance comparison now give
\[
 c\zeta/b-P\le \sqrt{.62 k H_2}+6.23 b^2 T+b\,\Phi(N)T ,
 \quad
 \Phi(N)=\sqrt{1.83[(1.019N)^2\cdot1.11+2.365\cdot.49/(2(1-.52^2))]}
    +.172\sqrt{2.365\cdot .49\cdot 1.11/2}.
\]
Specifically, \(|1-\tau/(2cy)|\le.52\) by (160.3), so the two Jacobi covariance terms are bounded by \(b\Phi(N)T\). For (158.7), the upper bound on \(V_D/(b^2T)\) is
\[
 \frac{2.365}{.492}
  +\frac{[\sqrt{1.11/2}/y+.169(\sqrt{1.83}+.172\sqrt{1.11})/\sqrt 2]^2}{1/y-.015}
 <6.23;
\]
the second term is increasing in \(1/y\), so take \(y=.5\).

Set \(z=N-3.15\in[0,.85]\). Use \(c\zeta/b=N[y+(T-2b^2yL)/(1-ab)]\ge N(y+.977T)\), and Young's inequality
\(\sqrt{.62 k H_2}\le .62 T/.352+.088 H_2\).
Since \(b\le\sqrt{N/140}\le.15+.024z\), \(\Phi(N)<4.87+1.46z\) by differentiation,
\[
 .977N-.62/.352-6.23 N/140-(.15+.024 z)(4.87+1.46z)>.38+.55z
\]
by checking both endpoints. Thus
\[
 0\ge Ny-(1-.088\cdot8.08)(1/y+.0004)
 -.088(7.561N+2.257\cdot1.023-N^2/1.023)+(.38+.55z)T.               \tag{160.5}
\]

Finally the second line of (159.3) before replacing the exact trace defect by \(2y-1\) gives
\[
 (1-b\sqrt{1.83\cdot1.11}-b^2\cdot.634\cdot1.11)T
  \le\sqrt{.62 T[Ny^2-1+b^2 y(1-y)-b^2 L]} .
\]
Squaring yields \(Ny^2\ge.9928+(.955-.102z)T\); at \(b=\sqrt{N/140}\) the squared factor divided by .62 is \(>.957\) at \(z=0\), with derivative \(>-.10\) throughout. Thus \(y>y_0=.60-.093z\) by (160.2), since
\[
 .9928+(.955-.102z)\cdot.375(1-y_0)-Ny_0^2
 =.00205+.009545625 z+.0807984 z^2-.008649 z^3>0.
\]
In (160.5) substitute \(T=.375(1-y)\); the resulting right side increases with y. At \(y_0\) its product with \(y_0\) exceeds
\[
 .0118+.1209z-.0187z^2-.0012z^3>0.
\]
This contradiction proves the asserted rank bound.
