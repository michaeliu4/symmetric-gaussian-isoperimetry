# B189. The common 16/17 trial satisfies the global mean cap

**Statement.** On an actual positive T133 \(16/17\) contact under the R184/R192/R193 moment hypotheses, keep the T175 scalar arm
\(f=r f_L+(1-r)f_H\) with its unchanged broken-line \(f_L,f_H,r\), support origin at most \(.25\), and every shoulder \(z_0\le.96\) (including the T189 continuation). Then \(\boxed{Ef<.515}\). In particular the cap in G215 through G225 is available without assuming a spatial, derivative or integrated-selector theorem. The result is unchanged by V176 or T176/T198 adjustments to \(h,P,c\) that fix f. A different choice of f is not automatically covered. No contact exclusion is inferred.

Use \(s=|A|,\ q=s^2,\ a=1/Eu,\ p=au,\ B=ab,\ Q=Eq,\ y=a/b,\ L=(1-B-Q)/b^2,\ V_A=E|A-a\Pi|^2\). Write \(m_s=Es\) (not the mean of f),
\[
 h_c=E(s-m_s p)^2/b^2,\quad U=E[(s-m_s p)(p-1)]/b^2,\quad
 w=\operatorname{Var}(p)/b^2,\quad \mu=Eqx/Q.
\]
The only numerical aperture inputs needed are
\[
 b\in[.25083,.25342],\quad .5\le y\le1,\quad
 0\le L<.32,\quad V_A<.39,\quad E[(sx)^2]/b^2<1.98.
\]
Indeed \(d a^2\le1.318\), \(B\le.254^2\), hence \(V_A+\Lambda=d a^2-1+B<.383\). With \(T<.88(d a^2-1+B)\), \(L/T<.870\), we have \(L<.294<.32\). The last estimate is S98zzt and R192; it gives \(\mu<.40\), since \(Q\ge1-.254^2(1+.32)>.9148\).

## 1. The geometric covariance bound persists above .25

The algebra of V145–146 uses an **arbitrary pressure cap** \(P\) in the ground-state bound; set \(P=.254\). No numerical value from V146's table is transplanted. Here are the steps isolating the pressure dependence. Set \(k=EK/b^2,\ z_G=EG/b^2,\ D_G=.62k-z_G\ge0,\ t=\sqrt{1-B}\), \(H_*=E(s-t)^2(s+t)/b^2\),
\[
 v_s=\operatorname{Var}s/b^2,\quad r_J=T-k+B(v_s-L),\quad
 r'=r_J-2h_c\ge0,\quad Z=\sqrt{r'(L-2w)}.
\]
The V117 form splits as \(J=Q_c+2E[(g-pEg)(h-pEh)]\), with \(Q_c\succeq0\) by ordinary stability. As in (145.3),
\[
 H_*\le L+Z+2U,\qquad E[s(q-p+B)]/b^2\le Z+U-m_s w.
\]
To see the two identities before bounding, \(H_*=tL-J(s,1)/b^2\) and
\(E[s(q-p+B)]=-J(s,1)-\operatorname{Cov}(s,p)\).
Also \(w\le L/2\) from \(Q_c(1,1)\ge0\).

**Angular ground test.** G173 weight 7 is geometric (no quarter-pressure assumption) and gives \(E q|\nabla x|^2/b^2\le .14k+7D_G\). On the even function \(s(x-\hat\mu)\) with \(\hat\mu=E(sx)/Es\), use the exact ground potential \(b s^3x-2q-K\) of the ordinary Jacobi form. Drop \(-K\), use \(s^3\le1.25q+(s-t)^2(s+t)\), \(0\le x,\hat\mu\le1\), and replace by the best q-center for the variance term. This gives \(E q(x-\mu)^2/b^2\le(.14k+7D_G+PH_*)/(2-1.25P)\). The analogous ground calculation for \(J(s(x-\mu),s(x-\mu))\) has potential \(b s^3x-K\) and a nonpositive rank-one term. Thus for \(j_c=J(s(x-\mu),s(x-\mu))/b^2\),
\[
 j_c\le \frac{2}{2-1.25P}(.14k+7D_G+PH_*).
\]
No dimension, curvature or local-field restriction was added here.

**Keep the covariance.** Decompose \(bT=E\Gamma:(A-a\Pi)+E(sx-a)(q-p+B)\) as in V117, \(\Gamma=A^2-sxA\). Split \(sx=s(x-\mu)+\mu s\). Cauchy on \(Q_c\) and on the \(p\)-covariance, with the same \(w\), gives \(E[g(q-p+B)]\le\sqrt{J(g,g)\Lambda}-b^2w\,Eg\). For example use \(J(1,1)=\Lambda\) and \(J(g,1)=Q_c(g,1)-2\operatorname{Cov}(g,p)+2b^2 w\,Eg\). Together with the exact s term above this yields
\[
 T\le\sqrt{V_A z_G}+BL+b\sqrt{Lj_c}+b\mu(Z+U)-bw E(sx).
\]
Set \(\omega=P/4.48,\ q_0=2(1.12)P^2/(2-1.25P)\). Young's inequality prices the two radicals by
\(.16V_A+(.62k-D_G)/.64+q_0 L+(.14k+7D_G+PH_*)/4.48\).
The k coefficient is exactly 1 and the \(D_G\) coefficient is zero. Use \(v_s=h_c+2m_sU+m_s^2w\), \(Bm_s^2\le b E(sx)\) (from \(Hx\ge s\) and Cauchy), and \((\omega+b\mu)Z-r'\le(\omega+b\mu)^2(L-2w)/4\). Discard the last favorable w term to get
\[
 2h_c \le(\mathcal C+(2Bm_s+\gamma)U)/(1-B/2),\quad
 \mathcal C=.16 V_A+[q_0+\omega+(\omega+b\mu)^2/4]L,\quad
 \gamma=2\omega+b\mu.
\]
This is exactly the signed input in B136/B155, now with a valid \(P=.254\).

For completeness, putting \(\theta=(2Bm_s+\gamma)/(1-B/2)\), the simple \(U^2\le h_c L/2\) Young bound gives \(h_c<.077\) using \(\theta<.356,\ \mathcal C<.11004,\ (1-B/2)>.9677\) (or the displayed constants directly). Thus \(v_s\le(\sqrt{.077}+\sqrt{.16})^2\) and \(m_s=\sqrt{Q-b^2v_s}>.93\). Since \(q x\ge s^3/H\), Hölder gives \(\mu\ge a m_s^3/Q\). In particular \(\mu>.09\) everywhere and \(\mu>.17\) for \(y\ge.90\).

## 2. One global mean, without selecting a Gauss bill

The three quadratic coverings of [B155](B155-QUARTER-SUPPORT-MEAN.md) for f depend only on its broken-line scalar arms and its maximal support origin .25 / shoulder .96, not on pressure. They therefore apply unchanged. Indeed \(f_H\ge f_L\); increasing either support endpoint decreases the clipped support fraction, hence increases this trial f since r is increasing. The V176 lift and neutral collar do not alter f.

Use the B136 averaging identity with \(M=1.03,\ \operatorname{Var}(p)/b^2\in[0,L/2]\); its inequality is
\[
 Ef\le C_*-\alpha\gamma/4-\sqrt{-\alpha K_*}.
\]
The B136/B155 formulas for \(C_*,\alpha,K_*\) are unchanged except for the valid \(P=.254\), and \(\alpha<0\) as there since \(B<.065\). For endpoint reduction, do **not** just take arbitrary extrema of the final radical: before AM–GM, the initial \(h_c\) division has form \(a_1\gamma+a_0+a_{-1}/(4m_s+\gamma)\) with \(a_1=m_sL/2\ge0\); it is convex if \(a_{-1}\ge0\) and increasing otherwise. The original upper estimate is affine in \(\operatorname{Var}(p)/b^2\) before AM–GM and increasing in \(V_A\). Thus it suffices to check the two endpoints in each of these variables and in \(\mu\).

Use just the three y bands \([.50,.84],[.84,.90],[.90,1]\), the uniform relaxed \(V_A=.39,\ L\in[0,.32]\), and the constant \(\mu\) endpoints \(.09,.40\) in the first two, \(.17,.40\) in the last. The twelve rational polynomials
\(-\alpha K_*-(C_*-\alpha\gamma/4-.515)^2\) have strictly positive tensor Bernstein coefficients on their original boxes; minimum \(>.0124458\). See [companion](B189-mean.py) and [readback](B189-mean.out). Precision beyond that is unnecessary. This verifies a fixed scalar inequality following the geometric covariance proof; no candidate sets or spectra are enumerated.
