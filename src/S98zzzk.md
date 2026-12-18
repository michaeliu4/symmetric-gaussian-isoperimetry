# S98zzzk. Heavy-direction reciprocal frame at n=26

**Scope.** At the positive T133 maximizing 16/17 contact, rule out **effective n=26**, with the smooth compact convex core, ordinary and spare-line stability hypotheses of S98zzzg. Use the same geometric comparison S98zzzb §§1–2, S98zzzg, S98zzzj; the new aperture and spectral estimates R287–289, and reciprocal normal coupling V206–207. This is not a claim for all effective ranks or pressures. One global choice of fields is used. Only the algebraic completions are local.

## 1. Joint centering

Use S98zzzj notation, now \(d=25,\ S=25+B-a^{-2},\ D_*=\epsilon S,\ D=1+D_*+L-p^2\). R287–289 give
\[
\begin{gathered}
 .25083<b<.25342,\quad .20276<a<.2201,\quad .04111<\epsilon=a^2<.04845,\quad
 1.1396<B=b/a<1.250,\quad D_*<.267,\quad p>.271 .
\end{gathered}
\]
In particular \(\epsilon B>.0508,\ \epsilon B^2/4<.01606\), \(\Lambda<.00994,\ E(p-1)^2\le\Lambda/2,\ \max(E(1/p-1)^2,E|\nabla(1/p)|^2)<.01420\). These with the matrix bounds of R287 verify the first row inputs of V206. Thus
\[
 \|K\|\le 2.94,\quad \|K^{-1}\|\le2.33,\quad
 \|K-1.623I\|\le1.468,\quad |\Pi K^\top\nu|\le1.455,\quad
 |\Pi K^{-1}\nu|\le1.165.
\]
The last two bounds are for the two transverse columns only. Use
\[
 (\alpha,\beta,\sigma)=(.85,.17,.90),\quad r=1+BL/4,\quad
 \theta=2(\sigma-r^{-2})/B,\quad h_5=(5/6)^4,\quad \eta=\min(h_5L_+^5,L_+).
\]
As in S98zzzi §1, \(2v\le l<.792 B^2,\ 1.93<E\ell^2/S<2.02,\ \xi\ge0\); in particular \(2(1-\epsilon v)>1.93\).

For \(\phi=(r^{-2}-p^{-2})/(2\epsilon)\), \(c_i=E(p^i\phi)/(\epsilon S)\), one has \(p^2/r^2<1.376\) on \(L\ge0\) by \(1/[1.1396(1-1.1396\cdot1.267/4)]<1.376\), and \(p^2/r^2\le1.267\) otherwise. Thus \((p-1)/(2pr^2)<.102\) and \((p/r-1)(1.5+.5/r)<.346\), using \(r>.626\) for negative L. The signed centering calculation of S98zzzc–d gives
\[
 c_2>-.099,\qquad \tfrac12(c_1+c_2)
 <B^2\left[\tfrac{.102}2(.396+2.02/16)
    +(1.5+.346)2.02/16\right]-.375\xi
 <.260 B^2-.375\xi .
\]
Use the radial credit \(2\beta B\epsilon S EpL\) only once, so the combined normalized charge is at most
\[
 .85\max\{.099^2,(\,.26 B^2-.375\xi\,)_+^2/.75\}+.17(1.312\xi-\xi^2)
 \le \tfrac43(.85)(.26 B^2)^2 .
\]
Indeed \(B(1+1.01\epsilon)<1.312\); on the positive-part branch both nonconstant coefficients are negative, and the constant alternative with maximized second term gives less than .082. For \(B\le1.152\) use \(D_*B^4<.267(1.152)^4\); above this use the decreasing \((25+B)(.25342)^2 B^2-B^4\) at 1.152 to obtain the same bound. Thus the total cost is less than
\[
 [8(.85)(.26)^2/(3\cdot1.93)]\ .267(1.152)^4 EL^2<.038 EL^2 .
\]

## 2. One variable split

By R288 take \(\lambda=1.55,\ \beta_0=.851\), \((\lambda-\beta_0)q_0<.00628\). In S98zzzh §2 put \(x=L_-<1.194,\ G_0=.30x^2,\ m=\sqrt{.83}(1-G_0)\), Young coefficients 3 and 1.5. We have \(\lambda-3(.00628)>1.52\), and
\[
 .83[(4-2\lambda)G_0-(4-\lambda+1.5(\lambda-\beta_0))G_0^2]
 \ge .224x^2-.264x^4 .
\]
On \(L<0\), use \(D\le1.267-p^2-x,\ 2.4(.83)(.04845)<.097\) and \(.83(.04111)[2.4-1.20(1.250)(.729)]>.044\). This gives the integrated lower coefficients
\[
 R=.17+.498x^2-.0747x^4-jp^4D/r^6,\qquad
 \tau=.2616+.0508/p-.01606/j
 -.097(1.267-p^2)\mathbf1_{L<0}
 +.044x+.224x^2-.264x^4 .
\]

## 3. Polar central sign

Use S98zzzg §4 with \(U=V=0\), debit .038, and S98zzzj §3's polar comparison in the eigenbasis of \(K^\top K\): test the quadratic forms with \((\|K\|^2,\|K^{-1}\|^2)\) replaced by \((\gamma,1/\gamma)\), \(\gamma\in\{2.33^{-2},2.94^2\}\), taking the same j at both endpoints. Take \(B(1-B/2)>.468,\ 2/\epsilon>41.279\) and replace the bracket in G by
\[
 (42.903-B_1/p_{\min})L_+^4
 -[8.605+2B_1(t_*-1)/p_{\min}]L_+^3
 -20(t_*-1)L_+^2,
\]
since \(2/.04845+20(1.1396)^2/16>42.903\). In consecutive \(B\in[B_0,B_1]\) use \(1+D_*\le t_*\) from the monotonicity of \((25+B)b^2/B^2\), as follows:
\[
\begin{array}{c|rrrrrrrrrrr}
 B_0&1.1396&1.145&1.15&1.155&1.16&1.17&1.18&1.19&1.20&1.21&1.23\\
 t_*&1.267&1.267&1.267&1.260&1.249&1.228&1.208&1.188&1.169&1.150&1.114
\end{array}
\]
The last upper endpoint is \(1.250\). Choose j as in S98zzzj §3. The nonempty rectangle counts for the consecutive pressure intervals are
\[
\begin{array}{c|cc|rrrrrrrrrrr}
 L&p_{\min}&p_{\max}&&&&&&&&&&&\\\hline
 [-.24,0]&.83&-&380&496&796&419&314&180&133&108&90&111&90\\
 [0,.32]&.83&-&68&73&86&69&67&53&41&38&33&36&29\\
 [.32,.38]&1.015&-&69&76&92&70&50&26&23&18&13&14&10\\
 [.38,.50]&1.015&1.15&75&96&128&112&120&71&54&45&39&48&33
\end{array}
\]
A dash means \(p\le1.33\), automatic for \(L\le.50\). The four signs of S98zzzg §4 exceed .001658, .001649, .7433, .000105 respectively. The first and last constants are intentionally rounded down.

## 4. Tail and full versus projected columns

Use S98zzzj §4 on \(L\ge6/5\) with \(U=V=1,\ \eta=L,\ I=1-(p/r)^3,\ J=1-(p/r)^2\). For \(p\ge1\) take \(j=.4\), for \(p\le1\) take \(j=.53\). Indeed \(p^4D/r^6<(4/27)(1.376)^3<.387\), with the further bound \((L+.267)/(1+.2849L)^6<.252\) on \(p\le1\). Therefore \(\tau\ge\tau_0+.0508/p,\ \tau_0=.221,.231\) respectively. On the column multiplying the gradient \(\mathcal W\) we may use
\[
 2(1.455)(.90-r^{-2})+1.165 B(.90)
 \ \le\ m_*=3.930-2.910/(1+.3125L)^2,
\]
since \(r^{-2}<.90\). On the column multiplying \(X_*\), however, use the full radius \(m_1=1.468\) about \(\kappa=1.623\), not 1.455. In the S98zzzj §4 bound, \(c/b_0\le .01606\sqrt{26.267}/[1.1396(.231+.0508)]\) for \(p\le1,\ L\le25\), so
\[
 .01606(\kappa^2+m_1^2+2m_1\kappa^2 c/b_0)<.109.
\]
Set \(\delta=.109\) there, .139 elsewhere by \(.01606(2.94)^2<.139\). This keeps the linear normal cost at \(Bm_1\le1.835\). Thus the lower bound after multiplication by \(p^2\) is
\[
\begin{aligned}
 &(8.771-.266/p)J^2+p^4[(7.017-.308/p)L^2-.68D]-.038p^2L^2\\
 &\quad-1.835|I|\sqrt D-\delta I^2D/(\tau_0+.0508/p)\\
 &\quad-[1.563p^4D/(1+.2849L)^6+2.875m_*p^2\sqrt D+p^6m_*^2]/4.6 .
\end{aligned}
\]
Here \(.17(1.250)+.34(1.250)(.267)/(6/5)<.308\). For \(p\ge1\), \(|I|\le1,\ |I|\le.68L\), and \((L+1.267)m_*^2/L^2<9.80\) by the endpoint at \(6/5\) and \(2Lm_*'\le11.64(4/27)<m_*(6/5)\). The loss after division by \(p^4L^2\) and the usual completion is at most
\[
 .68(1.267)+.038+1.835(.68)(1.126)+.630(1.267)(.68)+(.43+9.80+2.875^2/4)/4.6<5.53<7.017-.308 .
\]
For \(.271\le p\le1\) put \(s=1/L,\ d'=L+1.267-p^2\). Bound \(\sqrt D\le(d'+C_*^2)/(2C_*)\) on consecutive intervals with s-cuts \(0,.04,.125,.20,.45,5/6\) and \(C_*=6,3.3,2.8,2,1.5\). Multiply by \(ps^2(.231p+.0508)(s+.2849)^6(s+.3125)^4\). The degree-\((14,10)\) Bernstein minima exceed \(4.53\cdot10^{-9},6.80\cdot10^{-9},8.41\cdot10^{-8},1.76\cdot10^{-6},.000956\).

## 5. Joins

V207 uses the same global coefficients and .038 charge and covers \(p\le.83,\ L\le1.20\); \(p\le1.014,\ L\le-.24\) (all such physical points since \(1.014^2>1.027\)); \(p\le1.015,\ .32\le L\le1.20\); \(p\ge1.15,\ .38\le L\le.50\); and all \(.50\le L\le1.20\). With §§3–4 this covers everything. The local polar, longitudinal and normal-column comparisons give one integrated sign; they are not new fields. By S98zzzb §5 this contradicts ordinary plus spare-line stability, since \(EL^2>0\) at the nonround contact and the centering bound is strict.