# S98zzzl. Retaining the radial second moment and tilted Schur column, n=27

**Scope.** Exclude effective n=27 at the positive T133 maximizing 16/17 contact, with the same smooth compact convex core and ordinary plus spare-line stability hypotheses as S98zzzk. This does not in itself exclude other effective ranks or prove a full pressure interval. Use S98zzzb §§1–2, S98zzzg, S98zzzj and S98zzzk. All geometry and differentiation use **one global frame**. The choices local to the scalar comparisons below are algebraic only.

## 1. Joint centering without decoupling the two occurrences of the radial second moment

Here \(d=26,\ S=26+B-a^{-2},\ D_*=\epsilon S,\ D=1+D_*+L-p^2\). R287–289 give
\[
 .25083<b<.25342,\quad .19948<a<.2174,\quad .03979<\epsilon=a^2<.04727,\quad
 1.1537<B=b/a<1.271,\quad D_*<.284,\quad p>.264 .
\]
In particular \(\epsilon B>.0500,\ \epsilon B^2/4<.01606,\ \Lambda<.01072,\ E(p-1)^2\le\Lambda/2,\ \max(E(1/p-1)^2,E|\nabla(1/p)|^2)<.01550\). With the matrix bounds in R287–289, V208 gives
\[
 \|K\|\le3,\quad\|K^{-1}\|\le2.33,\quad \|K-1.673I\|\le1.505,\quad
 |\Pi K^\top\nu|\le1.490,\quad |\Pi K^{-1}\nu|\le1.165 .
\]
Do not use the last two numbers as full radii. Fix
\[
 (\alpha,\beta,\sigma)=(.85,.17,.90),\quad r=1+BL/4,\quad
 \theta=2(\sigma-r^{-2})/B,\quad h_5=(5/6)^4,\quad \eta=\min(h_5L_+^5,L_+).
\]

Write \(u_2=E\ell^2/S\). Since \(2v\le l=\Lambda/(\epsilon D_*)\) and (287.1) gives \(\Lambda<.04514D_*\), we have \(v<.36B^2\). Thus as in S98zzzc §3,
\[
 1.93<2(1-\epsilon v)\le u_2\le 2/(1-b^2/8)<2.017,\qquad \xi\ge0.
\]
For \(\phi=(r^{-2}-p^{-2})/(2\epsilon)\), \(c_i=E(p^i\phi)/(\epsilon S)\), we have \(p^2/r^2<1.377\) on \(L\ge0\) by \(1/[1.1537(1-1.1537\cdot1.284/4)]<1.377\), and \(p^2/r^2\le1.284\) otherwise. Also \(L_->0\) implies \(r\ge1-1.271(1.284-.264^2)/4>.614\). Hence \((p-1)/(2pr^2)<.102\) and \((p/r-1)(1.5+.5/r)<.347\). Keeping the second moment in S98zzzc §3 gives
\[
 c_2>-.102,\qquad
 (c_1+c_2)/2\le B^2J_0(u_2)-.375\xi,\qquad
 J_0(u)=.051(.36+u/16)+(1.5+.347)u/16 .
\]
With the radial credit \(2\beta B\epsilon S EpL\) taken only once, the combined normalized charge is at most
\[
 .85\max\{.102^2,(\,B^2J_0(u_2)-.375\xi\,)_+^2/.75\}
 +.17(1.332\xi-\xi^2)
 \le \tfrac43(.85)(B^2J_0(u_2))^2 .
\]
Indeed \(B(1+1.01\epsilon)<1.332\); on the positive-part branch both nonconstant coefficients are negative, and the constant alternative with optimized radial term gives less than .085. The function \(J_0(u)^2/u\) is increasing for \(u\ge1.93\). Also \(D_*B^4\le.284(1.166)^4\): for \(B>1.166\) use the decreasing \((26+B)(.25342)^2B^2-B^4\) evaluated at 1.166. Consequently the total cost divided by \(EL^2\) is bounded by
\[
 \frac83(.85)\frac{J_0(2.017)^2}{2.017}\ .284(1.166)^4
 < .039154 < .040.
\]

## 2. One spectral split with the derivative weight retained

R288 gives \(\lambda=1.54,\ \beta_0=.848,\ (\lambda-\beta_0)q_0<.00695\). In S98zzzh §2 use \(x=L_-<1.215,\ G_0=.35x^2,\ m=\sqrt{.83}(1-G_0)\), Young coefficients 3 and 1.5. Then \(\lambda-3(.00695)>1.518\). Keep \(1-G_0\) in the derivative term; \(4-\lambda+1.5(\lambda-\beta_0)=3.498\). This gives lower coefficients as in V209:
\[
\begin{aligned}
 R&=.17+.581x^2-.10168x^4-jp^4D/r^6,\\
 \tau&=.2599+.05/p-.01606/j+.2905x^2(.92-1.2243x^2)\\
 &\qquad -1.162\epsilon(1-.35x^2)[2D+Bx(1-p)_+]\mathbf1_{L<0}.
\end{aligned}
\]
In particular \(.83(.35)^2=.101675\); the nonconstant part of R before the j debit is increasing up to \(x=1.215\).

## 3. Polar central sign with a tilted-column alternative

Use S98zzzg §4 and S98zzzj §3 with \(U=V=0\), debit .040 and polar endpoints \(\gamma=2.33^{-2},3^2\) in \((\gamma,1/\gamma)\). At every point keep the **same** j and tangential-square choice at both endpoints. On each rectangle write \(B\in[B_0,B_1]\) and \(1+D_*\le t_*\), using monotonicity of \((26+B)b^2/B^2\):
\[
\begin{array}{c|rrrrrrrrrrr}
 B_0&1.1537&1.16&1.165&1.17&1.18&1.19&1.20&1.21&1.22&1.24&1.26\\
 t_*&1.284&1.284&1.284&1.275&1.254&1.234&1.214&1.194&1.175&1.138&1.103
\end{array}
\]
The last upper endpoint is 1.271. Take \(B(1-B/2)\ge B_1(1-B_1/2)\), \(2/\epsilon\ge a_0=\max(42.31,2B_0^2/.25342^2)\), and bound the bracket in G below by
\[
 (a_0+1.25B_0^2-B_1/p_{\min})L_+^4-
 [20-10B_0+2B_1(t_*-1)/p_{\min}]L_+^3-20(t_*-1)L_+^2 .
\]
Use its five Bernstein coefficients on the \(L_+\) interval. Use endpoints in the signed terms of §2 separately to bound \(\tau\), taking the larger \(x^4\), smaller \(x^2\), and maximal derivative loss. The j choices are given in the companion script; each accepted choice requires \(R,\tau>0\).

Write the quadratic coefficients as in S98zzzg §4: before completing the gradient column the remainder is \(G L^2+HLz+Y z^2\) with gradient norm coefficient A and mixed coefficient \(C=C_0L+C_1z\), where \(z=z_1(p-r)\). Unless the tilted-column alternative below is used, \(A>0\) and \(X_0=D/(4A)\); write \(g_1=G-X_0 C_0^2,\ y_1=Y-X_0 C_1^2,\ H_* = |H|+2X_0|C_0 C_1|\), using the indicated lower and upper bounds, respectively. We use the four signs
\(A,g_1,y_1,4g_1y_1-H_*^2\), with these sufficient alternatives:

* If \(L\ge0,\ p\le r,\ C_0,C_1,H\le0\), the mixed term after the square is nonnegative since \(Lz\le0\); use \(4g_1y_1\) in the fourth slot.
* On either sign of L, if the p and r intervals are disjoint, then \(|z|\ge d_z|L|\) with \(d_z=z_{1,\min}\operatorname{dist}(p,r)/|L|_{\max}\). One may record \(A,f_r,y_1,f_r\) with \(f_r=y_1-H_*/d_z+\min(g_1,0)/d_z^2\).
* If \(L_{\min}>0\), then \(|z|\le d^z L\) with \(d^z=z_{1,\max}|p-r|_{\max}/L_{\min}\). One may record \(A,g_1,f_s,f_s\) with \(f_s=g_1-H_*d^z+\min(y_1,0)(d^z)^2\).

**Tilted-column alternative.** For \(L\le0,\ p_{\min}>r_{\max},\ D_+<.13\), take \(\chi=.16,.31\) or .06 with \(R_*>\chi D_+\), where \(R_*\) denotes the rectangle lower bound on R and \(D_+\) the upper bound on D. In V204 take \(g=1.673-B/(2p)\in[g_-,g_+]\subset(0,1.505)\). Apply the tangential square **before** the polar diagonalization: add \(\chi p^2\) to A, subtract \(2\chi p g\) from C and add at least
\[
 E'=\chi D_+\left[g_-^2-\frac{R_*}{R_*-\chi D_+}(1.505)^2\right]
\]
to the remainder. These corrections are independent of the polar parameter; use the full radius. Put \(A'=A+\chi p_{\min}^2,\ z_m=z_{1,\min}(p_{\min}-r_{\max}),\ k=|L|_{\max}/z_m\). Since \(E'\le0,\ |z|\ge z_m>0\), it suffices to record the four signs \(A',f,f,f\), where
\[
 f=Y+\min(G,0)k^2-|H|k+E'/z_m^2
 -\frac{D_+}{4A'}(|C_1|+|C_0|k+2\chi p_{\max}g_+/z_m)^2.
\]

The nonempty rectangle counts in ascending ratio order are
\[
\begin{array}{c|cc|rrrrrrrrrrr}
 L&p_{\min}&p_{\max}&&&&&&&&&&&\\\hline
 [-.24,0]&.83&-&108&125&142&156&115&90&73&53&56&36&27\\
 [0,.29]&.83&-&66&67&74&71&53&42&38&31&33&24&20\\
 [.29,.38]&1.015&-&276&407&978&271&63&36&25&19&18&11&9\\
 [.38,.50]&1.015&1.15&108&137&224&258&92&51&42&29&31&21&13
\end{array}
\]
A dash means \(p\le1.336\), automatic for \(L\le.50\). The four reported minima exceed \(.007219,\ 7.08\cdot10^{-6},\ 1.14\cdot10^{-6},\ 1.14\cdot10^{-6}\), respectively. We never divide by z or L at a potential common zero.

## 4. Tail

For \(L\ge6/5\) use S98zzzk §4 with \(U=V=1,\ \eta=L,\ I=1-(p/r)^3,\ J=1-(p/r)^2\). Take \(j=.4,.53\) according as \(p\ge1,\ p\le1\), since \(p^4D/r^6<(4/27)(1.377)^3<.387\), and \((L+.284)/(1+.288425L)^6<.250\) on this range for the second case. Then \(\tau\ge\tau_0+.05/p,\ \tau_0=.2197,.2295\), respectively. The transverse column uses
\[
 2(1.490)(.90-r^{-2})+1.165 B(.90)
 \le m_*=4.015-2.980/(1+.31775L)^2.
\]
For the \(X_*\) column take the full radius \(m_1=1.505\) around \(\kappa=1.673\). For \(p\le1,\ L\le25\) we have \(c/b_0\le .01606\sqrt{26.284}/[1.1537(.2295+.0500)]\), so \(.01606(\kappa^2+m_1^2+2m_1\kappa^2c/b_0)<.116\). Take \(\delta=.116\) there, .145 elsewhere by \(.01606(3)^2<.145\). The lower bound after multiplication by \(p^2\) is
\[
\begin{aligned}
 &(8.990-.271/p)J^2+p^4[(7.192-.319/p)L^2-.68D]-.040p^2L^2\\
 &\quad-1.913|I|\sqrt D-\delta I^2D/(\tau_0+.0500/p)\\
 &\quad-[1.616p^4D/(1+.288425L)^6+2.924m_*p^2\sqrt D+p^6m_*^2]/4.6 .
\end{aligned}
\]
Here \(.17(1.271)+.34(1.271)(.284)/(6/5)<.319\). For \(p\ge1\), \(|I|\le1,\ |I|\le.68L\), and \((L+1.284)m_*^2/L^2<10.39\) by the endpoint at \(6/5\) and \(2Lm_*'\le11.92(4/27)<m_*(6/5)\). As before the total loss after division by \(p^4L^2\) is bounded by
\[
 .68(1.284)+.040+1.913(.68)(1.134)+.661(1.284)(.68)+(.43+10.39+2.924^2/4)/4.6<5.79<7.192-.319 .
\]
For \(.264\le p\le1\) use \(s=1/L,\ d'=L+1.284-p^2,\ \sqrt D\le(d'+C_*^2)/(2C_*)\) with the same s-intervals and \(C_*\) as S98zzzk §4. Multiply by \(ps^2(.2295p+.05)(s+.288425)^6(s+.31775)^4\). The degree-\((14,10)\) Bernstein minima exceed \(4.20\cdot10^{-9},3.62\cdot10^{-9},5.47\cdot10^{-8},1.59\cdot10^{-6},.000947\).

## 5. Seams

V209 uses the same §2 coefficients and .040 charge and covers \(p\le.83,\ L\le1.20\); \(p\le1.023,\ L\le-.24\) (all such physical points as \(1.023^2>1.044\)); \(p\le1.015,\ .29\le L\le1.20\); \(p\ge1.15,\ .38\le L\le.50\); and all \(.50\le L\le1.20\). Thus §§3–4 and V209 exhaust the physical domain. This conclusion uses the exact V209 signs as an input. By S98zzzb §5 the resulting integrated sign contradicts stability, since \(EL^2>0\) at the nonround contact and the centering cost has strict slack.

