<!-- New author checkpoint before Hour 12. Full independent audit of the strengthened constants and their S98y interfaces remains pending. Use R148/B081 for the verified central-window claim. -->

# R149. Pressure matching after the mixed angular comparison

This is a **replacement proof of R148** with
\[
                       \delta_0=10^{-12},\qquad N_0=10^{24}.
\]
The three value and equality assertions, and their scope, are exactly as in R148. The actual pressure cutoff in the rigidity argument is \(b\le10^{-9}\). In particular this does not assert the unrestricted profile on intermediate masses.

The entire scheme of Ky Fan smoothing, logarithmic multipliers and polynomial verification in R146 §§1–3 is **unnecessary** for this result. The reason is that Stability's S98y mixed commutator gives absolute shell control *before* pressure matching. We detect the right rank by comparing to one cylindrical pressure intercept. Only the elementary signed scalar expansion (146.8) is used from R146; in particular no coarse S98q preliminary signed theorem enters.

Use the G133/R148 dimension-free inputs: at mass \(1/2+\delta,\ 0<\delta\le\delta_0\), we have an actual smooth compact convex essential factor in dimension \(d+1\), ordinarily even volume stable, pressure \(H=u-b,\ 3\delta\le b\le820\delta<10^{-9}\). This applies to every attainer on removing free coordinates. By B038 and the chi median inequality **in the effective ambient dimension** (as in G128 §2), and R27,
\[
                        .33<b\sqrt d\le2 .
\]
Indeed \(b>1/(3\sqrt{d+1/3})\). Use R147 notation throughout. We have
\[
 \zeta=E\operatorname{tr}A^3\le8b,\quad 0\le1-Q\le10b^2,\quad
 E(s-1)^2(s+1)\le18 b^2,\quad N\prec3T
\]
by T129 §4. The convex factor is nonflat, \(H>0\) as in S98x §1.

## 1. The starting ratio in S98x and the coarse angular comparison

We first establish that the lower pressure hypothesis \(.99\le b\sqrt d\) of S98y can be relaxed here. No assumption that \(b\) occurs at a knot is made. Recalling
\[
 \mathcal R=\mathcal P(s),\quad
 0\le 2E(s-mu/U)^2\le \mathcal R=\Delta-EK,\quad
 \Delta=b(\zeta-m^2/U)\le 8b^2 ,
\]
we have \(U\ge m^2/\zeta>.124/b\). Combining with \(U\ge bd/(3-Q)\) gives \(U>.245\sqrt d\). Here \(m=Es,\ U=Eu,\ s^2=q,\ Q=Eq\). The S98x §1 relative estimates for this ratio are
\[
 \operatorname{sd}u\le2.4\sqrt{d\Delta},\quad
 \operatorname{sd}s\le10\sqrt\Delta,\quad
 \Lambda=1-Q-b/U\le131\Delta,\quad Y_s=Es^3-m^3\le250\Delta.
\]
Indeed the two standard deviations obey
\(\operatorname{sd}u\le\sqrt{5d\Delta}+\operatorname{sd}s,\ 
 \operatorname{sd}s\le\sqrt{\Delta/2}+\operatorname{sd}u/U\);
solve these together (first sharpen 2.4 to 2.24).
Then \(\Lambda\le130\Delta+Y_s/U,\ 
 Y_s\le\Lambda+100\Delta+\sqrt{\Lambda\Delta}\) as there.
In particular \(E[s^3;s>2]\le1000\Delta\).

Use R147 §§2–3 with just the following preliminary relaxed constants:
* In (147.2), \(v\le33b,\ \operatorname{Var}\theta\le\Delta,\ V\le132\Delta\). The tail cost \(4000b\Delta\) preserves the two estimates \(.67,2.17\) there, and \((\sqrt{2.17}+10.001)^2<132\). We have \(|\rho-1|\le2200 b^2\).
* In (147.3), \(\Delta\le bD_C+9000 b\Delta\), using \(5V+8000\Delta\) for the expected cubic error and \(1-b/U-m^2\le231\Delta\). The operator bound \(1.8\sqrt b\) is unchanged, since \(132+\sqrt{132}<145,\ \sqrt\Delta\le3b\).
* The S98w clip \(\eta=8\sqrt b<.01\) gives \(G_C=|C^2-\theta_C C|\le\sqrt{(.5+10880b)\Delta}+1500\Delta\), using \(11V+\sqrt{V\Delta}\). Thus \(G_C^2\le(.5+18000b)\Delta\le(.5+23000b)bD_C\). The eigenvalue floor \(c_i\ge(.5-10b^2)b\) yields \(\ell\le50000b\) by the same subtraction, with \(D_C\le9b\ell\) by \(H_C=U-b+v>.123/b\).

If \(\Delta=0\), R147 gives the conclusion immediately. Otherwise
\[
 (d+1)\rho/H_C^2-1\le D_C/(.49b\rho)\le19\ell .
\]
This gives \(U>.99\sqrt d\). Consequently all the original bounds of (x.3), (147.2)–(147.4) now hold with no changes: in (x.3) one needs only \(U>.49\sqrt d\), and the tail and projection errors in (147.2)–(147.4) still fit since \(2400b<.000003,\ \sqrt\Delta\le3b,\ 8\sqrt b<.01\). In particular
\[
 V\le75\Delta,\quad G_C^2\le\Delta,\quad
 \ell\le40000b,\quad \Delta\le1.001 bD_C,\quad bD_C\le1.001\Delta,\quad
 .4b\ell\le D_C\le3.2 b\ell .                                     \tag{149.1}
\]
For the last inequalities use \(.33<b\sqrt d\le2,\ H_C>.989\sqrt d,\ U\le R,\ R-d/R=b\). Thus also
\[
 U\ge(1-5\ell-10^4 b^2)\sqrt d,\qquad
 |\mu U-1|\le3000b^2,\qquad \mu=\rho/H_C,                             \tag{149.2}
\]
as in the first part of (147.6), since \(3.2/.49<7,\ |\rho-1|\le1800b^2\).

## 2. Absolute shell before matching pressure

The mixed clipping estimate of S98y now gives
\[
                  \ell\le10^8 b^2,\qquad \Delta\le3.21\cdot10^8 b^4.     \tag{149.3}
\]
Here are the parameter checks so that no prior lower pressure \(.99/\sqrt d\), nor smaller absolute pressure cutoff of S98y, is used implicitly. Keep the same \(\eta=100b+5\|C\|_{\rm op}<.01\). Equation (y.2) is unconditional and (y.3) holds since
\(1700\sqrt{.5+12\eta^2}+850^2\sqrt\Delta<1300\). In (y.4) the moment proof of the radial tail only needs \(d\ge .108/b^2\) here: at \(j=\lfloor d/5\rfloor\), \(100E[|x|^3;|x|>2\sqrt d]\le 800d^{3/2}2^{-j}<b^{12}\). In (y.5) the large-coordinate trace is at most \(1/\eta\le .031\sqrt d\), while \(U/(4m\sqrt d)>.24\), so the same lower block of squared mass \(>.01\) works. In the estimate just before (y.6) replace \(250b\Delta\) by \(370b\Delta\), using \(110/U+3/H_C<370b\). This does not change (y.6) because \(\eta\ge100b\).

In S98y §4 use \(\sqrt\Delta\le1.8 b\sqrt\ell,\ \theta_C<4b\), so still \(\eta\le120b+7.1\sqrt b\,\ell^{1/4}\). The parenthesis there is bounded by
\(4.7\cdot10^6 b^2+3700b\sqrt\ell\), hence \(\le.417\ell\) if \(\ell\ge10^8 b^2\), impossible by (149.1). This proves (149.3).

## 3. The pressure intercept detects the ambient rank

Let \(c=1/\sqrt\pi,\ P=I_\infty(1/2+\delta)\). In R146 §4 use the favorable sign, namely weights \(c+(b/2)\operatorname{sgn}(t)\) and tilt \(e^{-bt}\). Write \(\alpha_i=\kappa_i/s\) and \(Y=\sum_i\alpha_i^2Y_{\alpha_i}(s,-b)\) for the upper bound on the weighted two-sided normal integral. By the normal sweep and (148.1), with \(\lambda=3\sqrt\pi\delta\),
\[
 EY\ge(c-b\delta)/P\ge 1+\lambda^2/6-b\lambda/3-10^{-6} b^2
                      \ge 1-b^2/6-10^{-6} b^2.                         \tag{149.4}
\]
The integer competitor proof of (148.1) only needs \(b\le10^{-9},\ \lambda\le\sqrt\pi b\): the error in that proof is at most \(4\lambda^4\) by the same continuation and exponential estimates.

We will show
\[
 EY\le1-b^2/6-(1/U-b)^2/12+.000018 b^2.                               \tag{149.5}
\]
The key is to charge the fourth spectral moment in the correct direction by the **trace**, not by an asymptotic normality hypothesis. Put
\[
 Z=E q\sum_i\alpha_i^4,\qquad A_0=E q\sum_i\alpha_i^3=Es\theta .
\]
Then
\[
 Z\ge E\theta^2\ge m^4/(U-b)^2,\qquad
 A_0\ge m^3/(U-b).
\]
Indeed \(\theta=\operatorname{tr}A^3/q\ge q/H\); apply Cauchy, or joint convexity of \(s^3/H\), and \(EH=U-b\). Also
\[
 \begin{gathered}
 E(s-1)^2\le 2\cdot10^{10} b^4,\quad
 \|C\|_{\rm op}\le140b,\quad v=E\theta\le3.1b,\quad
 Z\le(3.2b)^2 .
 \end{gathered}
\]
For the first use (x.3), (149.3) and \(1-m\le28b^2\). The operator bound follows from \(G_C\le\sqrt\Delta\), so
\(\|C\|_{\rm op}\le\theta_C+\Delta^{1/4}\);
also \(\theta_C=(1+\ell)\rho/H_C<3.08b\) by \(H_C>.989\sqrt d\). As in R147, \(|v-\theta_C|\le1.002\sqrt\Delta\). For Z use on \(s\ge1/2\) the bound
\(q\sum_i\alpha_i^4\le\theta^2+4|A^2-\theta A|^2\), with \(E|A^2-\theta A|^2\le\Delta\); on the remaining set use \(q\le(s-1)^2\).

To check (149.5) use only the integral estimate (146.8), including its derivative bounds, at pressure \(-b\). For \(L(s)=\sqrt{2/(1+s^2)}\),
\(EL\le 1+(1-Q)/4+2E(s-1)^2\) by \(L'(1)=-1/2,\ L''\le3\).
Replace \((1-Q)/4\) by \(b/(4U)+61\Delta/4\). When \(\kappa_i>280b\), spectral distance to C gives \(E\sum_{\kappa_i>280b}\kappa_i^2\le4V\). Thus after averaging with \(\alpha_i^2\), the remainder r and errors in replacing \(A(s),B_1(s),C(s)\) by \(-1/12,s/12,-1/4\), respectively, cost in total at most
\[
 \begin{split}
 &180(280b)^2 Z+80V+1000(b+b^2)Z+100b^3\\
 &\quad+.35(280b\sqrt Z\|s-1\|_2+4V)
                 +10(b\sqrt Z+b^2)\|s-1\|_2 .
 \end{split}
\]
This and \(61\Delta/4+2E(s-1)^2\) total less than \(.000016b^2\). Consequently
\[
 EY\le 1+\frac b{4U}-\frac Z{12}-\frac{b A_0}{12}
                     -\frac{b^2}{4}+.000016b^2 .
\]
Use the two trace lower bounds above and \(1/U<3.1b\) to get (149.5). Comparing with (149.4) proves
\[
 .98<\beta=bU<1.02,\qquad .97<b\sqrt d<1.03,\qquad
                  .97<\mu/b,\theta_C/b<1.03                         \tag{149.6}
\]
by (149.2)–(149.3). No attempt at identifying the winning integer from the pressure approximation is necessary.

## 4. Rigidity

The final averaged-square argument of R147 works with this small absolute shell. Here are the constants at \(b\le10^{-9}\); as in R147 assume \(\Delta>0\). The sum over \(c_i>.55b\) after (147.6) is at most \(.001 D_C\), since \(19000 b/.05<.0004\). Each remaining summand is at most \(.55(1.03-.499)^2 b^3<.16 b^3\), so (147.7) holds unchanged with \(6\Delta/b^4\).

In (147.8) replace the two first estimates by
\[
                 \|h\|_2\le45000b,\qquad \|X\|_4\le34000 ,
\]
where \(h=u-U,\ X=x-u\nu\). Indeed (x.3), (149.3) and (149.6) give the first; \(Et-U^2\le(10\ell+21000b^2)d\le1.07\cdot10^9\), \(t=|x|^2\), and
\(\operatorname{Var}t=2E|X|^2+b\operatorname{Cov}(t,u)\) give \(\operatorname{sd}t<50000\). Hence \(\|X\|_4^2\le Et-U^2+\operatorname{sd}t+2U\|h\|_2\).
The remaining estimates hold with \(Ew<3\cdot10^{-5}\) replacing \(6\cdot10^{-6}\), by \(|C-\mu I|^2\le7\rho\ell\), \(\sqrt\Delta/b\le .000018\) and \(\|N\|_{\rm op}\le423b\). Thus (147.9) holds with the same constant 110; the directional moment proof in R144 works directly with \(b\le10^{-9}\) in the one-coordinate drift recursion.

For the selected index the two errors in (147.10) are at most \(130b,.0055b\), using \(U<1.02/b\) and \(110b^2\|X\|_4\|z\|_4<.00524 b\). Keep the estimates through \(\|L_4\|_2\le400b\) and use
\(|E X_i\mathsf H_3|\le.00014\), since \(3(\|h\|_2+110b^2 U)\le.000136\). Thus
\[
 |E h\mathsf H_4|\le .061 b,\qquad |E h f^2-4c_i(1-Uc_i)|\le .084 b .
\]
For the first use \(.55\cdot.00014+110 b\cdot34000\cdot15+45000 b\cdot100<.061\). In the final two inequalities of R147 §5, set \(r=c_i/b\) and use respectively the lower bounds
\[
 \left[\frac{8r-2}{\beta}-8r^2-.19\right]b^2,\qquad
                         [4r(1-r)-.01]b^2 .
\]
In fact \(1-Q=b^2/\beta+\Lambda,\ \Lambda\le61\Delta,\ |\mu U-1|\le3000b^2\); the updated Hermite and mean errors cost at most
\((2\cdot1.03\cdot.084+2\cdot110\cdot.00003)b^2\), with the same \(1.999\le Ef^2\le2.001\) as before. The sum of the lower bounds is positive at both endpoints of the interval \(.499\le r\le.55\) even for \(\beta=1.02\), hence throughout by concavity. This contradicts ordinary stability, proving roundness.

Finally use the last transfer of R148 verbatim, with the present thresholds. This gives exact **values** in the central fixed-rank region, dimension-free round equality on the punctured interval, and equality of fixed and dimension-free profiles beyond the window whenever \(N\ge10^{24}\). It does not settle intermediate unrestricted masses or all prescribed dimensions.