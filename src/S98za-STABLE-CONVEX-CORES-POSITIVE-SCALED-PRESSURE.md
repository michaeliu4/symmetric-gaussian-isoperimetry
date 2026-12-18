<!-- Higher-pressure/structural continuation, separate from V105. Verify the scope and standalone audit before using in a profile conclusion. -->

# S98za. Ordinary stable convex rigidity at every positive limiting scaled pressure

**Corollary (qualitative).** For every \(\varepsilon>0\), there is \(d_0(\varepsilon)\) such that every smooth compact centrally symmetric convex stationary body with ordinary Gaussian volume stability among even tests in dimension \(d+1,\ d\ge d_0(\varepsilon)\), satisfying \(H=u-b,\ b\sqrt d\ge\varepsilon\), is a centered ball. No profile or perimeter hypothesis, no free Gaussian direction and no positivity of a contact curvature are needed. This includes the limiting case \(b\sqrt d\to2\). It does not assume that an arbitrary prescribed minimizer has this geometry.

Indeed take a countersequence. R27 gives \(b\sqrt d\le2\), so pass to a subsequence with \(b\sqrt d\to\beta\in[\varepsilon,2]\). Use S98x and R147 notation; \(O(\cdot)\) may depend on \(\varepsilon\). We first derive the necessary curvature budgets directly; this is also an alternative to the compactness bootstraps in R28 and T45.

Set \(\mathcal P(f)=E[|\nabla f|^2+(1-q)f^2]-b(Ef)^2/U\), which is nonnegative and at least \(2E[f-(Ef)u/U]^2\) on even functions as in R144. In particular \(Q\le1-b/U\), where \(q=s^2=|A|^2,\ Q=Eq,\ m=Es\). By R27, \(U\ge bd/(3-Q)\gtrsim\sqrt d\), and \(U\le R\) by \(U^2\le E|x|^2=d+bU\); in particular \(m\ge(U-b)/\sqrt d\gtrsim1\).
By Simons and T23, \(\mathcal P(s)=\Delta-EK\), \(0\le E|A^2-\theta A|^2\le EK\), where \(\theta=\operatorname{tr}A^3/q,\ \Delta=b(\zeta-m^2/U)\) and \(\zeta=E\operatorname{tr}A^3\).
Thus
\[
 Es^3=m(1-b/U)-\mathcal P(s,1)\le1+\sqrt{\Delta}
                 \le1+\sqrt{b Es^3}.
\]
This gives \(\Delta=O(b)\). From S98x §1 with \(U\gtrsim\sqrt d\) in place of \(U>.49\sqrt d\) one has
\[
 \operatorname{sd}u=O(\sqrt{d\Delta}),\quad
 \operatorname{sd}s=O(\sqrt\Delta),\quad
 \Lambda:=1-Q-b/U=O(\Delta),\quad Es^3-m^3=O(\Delta).
\]
For completeness the first two follow by solving
\(\operatorname{sd}u\le\sqrt{5d\Delta}+\operatorname{sd}s,\ 
\operatorname{sd}s\le\sqrt{\Delta/2}+\operatorname{sd}u/U\).
Writing \(Y_s=Es^3-m^3\), the other two follow from
\(\Lambda\le C\Delta+Y_s/U,\ Y_s\le\Lambda+C\Delta+\sqrt{\Lambda\Delta}\)
there. Thus \(m\to1\) and \(E[s^3;s>2]\le4Y_s\).

Apply the R147 §2 ground-state estimate to \(\theta\) and \(A_*=A+\theta\nu\nu^\top\) with \(v=E\theta,\ C=EA_*\). Without yet assuming \(v\) small the same normalized tests give
\[
 \operatorname{Var}\theta+\operatorname{Var}_F A_*=O(\Delta),\qquad
 |C^2-vC|=O(\sqrt\Delta).
\]
Indeed the centering errors in norm are \(v\operatorname{sd}(s)/m,\ |C|\operatorname{sd}(s)/m=O(\sqrt\Delta)\); the second estimate follows by averaging \(A_*^2-\theta A_*=A^2-\theta A\). Taking the trace gives \(v\,\operatorname{tr} C\le |C|^2+O(\sqrt{d\Delta})\) with \(\operatorname{tr}C=U-b+v\gtrsim\sqrt d\). Consequently
\[
 \Delta\le b\zeta\le b(4v+4Y_s)=O(b^2+b\sqrt\Delta),
\]
so \(\Delta=O(b^2),\ v=O(b),\ \|C\|_{\rm op}=O(\sqrt b)\).

Use the R147 §3 projection with \(\eta\) a fixed sufficiently large multiple of \(\sqrt b\). The cubic residual and weighted Cauchy proof of (147.3) use only \(\operatorname{Var}_F A_*=O(\Delta),\ E[s^3;s>2]=O(\Delta),\ \Lambda+\operatorname{Var}s=O(\Delta)\) and give
\[
 \Delta\le bD_C+O(b\Delta).
\]
As in (147.4), the S98w commutator plus the \(O(\Delta)\) projection error gives
\[
 (.5-O(b^2))b(1+\ell)D_C
 \le |C^2-\theta_C C|^2\le(.5+O(b))\Delta .
\]
Here the floor \(C\succeq b(.5-O(b^2))I\) uses \(1-Q=O(b^2)\), as in S98x §3. It follows that \(\ell=O(b)\) and \(D_C=O(b^2)\), including the case of zero defect. As there, \((d+1)|C|^2/(\operatorname{tr} C)^2-1=O(\ell)\), so \(U/\sqrt d\to1\).
In particular
\[
 \Delta=O(b^3),\qquad
 \zeta=(1+o(1))/\sqrt d,\quad
 1-Q=(1+o(1))b/\sqrt d,\quad
 E(s-1)^2(s+1)=o(b^2).
\]
The last estimate follows from \(Y_s=E(s-m)^2(s+2m)=O(\Delta)\) and \(1-m=O(b^2)\). If \(\beta=2\), these are (x.1) and S98z gives the contradiction.

For \(\beta<2\) the averaged-square exclusion in R147 (compare T43–44) works unchanged with \(o(1)\) losses. Here are the dependencies to make explicit that no perimeter condition remains. Put \(\mu=|C|^2/\operatorname{tr}C,\ \theta_C=\mu(1+\ell)\); both divided by b tend to \(1/\beta\). Since zero defect gives roundness, \(\Delta,D_C>0\). Subtract the floor contribution in the preceding angular comparison; all but \(o(D_C)\) of \(\sum_i c_i(c_i-\theta_C)^2\) lies at \(c_i/b=1/2+o(1)\) (take tolerance \(\sqrt b\)). Each summand there is \(O(b^3)\); the number of indices is \(\gtrsim\Delta/b^4\).

Use (147.8) with \(\|h\|_2=o(1)\) for \(h=u-U\), \(\|X\|_4=o(1/b)\), from the same radial drift and \(U/\sqrt d\to1\). For the odd regression it suffices that \(\|N\|_{\rm op}=o(1)\), which follows from \(E|\nu-x/R|^2=(2R-b)(R-U)/R^2=o(1)\) and the directional moments; no T129 input is necessary. Thus for \(Y=\nu-Cx,\ w=|A-\mu\Pi|\),
\[
 E|Y|^2+\operatorname{Var} w +\sum_i E x_i^2 Y_i^2+
 \sum_i|E(w-Ew)(x_i^2-Ex_i^2)^2|^2 = O(\Delta),\qquad Ew=o(1).
\]
Indeed \(|v-\theta_C|=O(\sqrt\Delta),\ \theta_C-\mu=O(\Delta/b)=O(\sqrt\Delta)\) and \(|C-\mu I|^2=O(\ell)\); the two sums use the same Poincaré and directional drift as R147. Hence every error in (147.9) is \(O(b^2)\) for some index with \(c_i/b\to1/2\). In (147.10) the errors are \(O(b),o(b)\) respectively. The Hermite argument then yields \(E h f^2=4c_i(1-Uc_i)+o(b)\), where \(f=x_i^2-Ex_i^2\). In the two final stability estimates in R147 §5 the combined lower bound divided by \(b^2\) tends to
\[
 (8r-2)/\beta+4r-12r^2=2/\beta-1>0,\qquad r=1/2 ,
\]
contradicting even stability. This finishes the corollary.
