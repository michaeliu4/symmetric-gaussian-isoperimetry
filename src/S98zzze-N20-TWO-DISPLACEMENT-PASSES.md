# S98zzze. Two displacement passes and the dimension-twenty aperture

**Scope.** Positive paired T133 contact on the 16/17 tie, effective \(n=20\) only; use its smooth compact convex core and ordinary plus spare-line stability. This is an exclusion subject to the indicated independent scalar interface V195. No assertion for higher ranks or other chords. Use S98zzzd notation, especially \(d=19,\ \epsilon=a^2,\ B=b/a,\ F=(p-1)/\epsilon,\ p=au,\ l=\Lambda/(\epsilon^2S),\ v=EF^2/S,\ \xi=EF\ell/S\); \(M=Ex\nu^\top/a,\ N=E\nu\nu^\top,\ \Sigma=Exx^\top\). This proof does not use the stronger putative weighted normal cap at rank twenty.

## 1. A second pass through the dimension-aware Cayley inequality

As in B185, \(R_*>4,\ 16<r_*<17,\ a R_*<1,\ .25083<b<.25342,\ d a^2+ba\ge1\). Thus
\[
 0<S<4,\quad a>.22284,\quad .04965<\epsilon<.0625,\quad 1<B<1.138.
\]
By R192 §1 and R266, \(T<.88\epsilon S,\ 2v\le l\le.792B^2<1.026\).
With \(C=EA+aN\), the lower bound from R27 and covariance is
\[
 C/b\succeq\left[\frac1g+
 \left(\frac2g-1+\frac1{1.138}\right)(.25083/g)^2/1.017\right]I,
 \qquad g\ge 2+ab+\epsilon^2 lS.
\]
If \(S\le s_*,\ \epsilon\le e_*,\ C/a\succeq c I\), the S98zzzc/B185 argument, now with \(J_0/(\epsilon S)=B+19\epsilon l\) and \(\sqrt{lS/8}\le .125+s_*l/4\), gives for the same Cayley matrix and resolvent W
\[
 \frac{E|Y_C-EY_C|^2}{\epsilon^2 S}\le
 \frac{2(1.138)+e_*+[38e_*+4+2e_*(1+s_*)]l}{2-(1.138+2s_*)e_*}
 \le u_0+v_0l,
\quad \frac W{a^3 S}\ge
 \frac{c(1-e_*l)-.445e_*(u_0+v_0l)}{1+c a_{\max}}.
\]
The last numerator is positive. By \(aR_*(1+aR_*-ab)>1.629\), T134 and B119 give
\[
 (20-r_*-S)/S>\frac{1.629}{b+\omega}
       [a l+\omega W/(a^3S)]>h+j l
\]
using \(\omega=.597,.76\) for the intercept and slope respectively. Here are the two successive substitutions with outward weakening:
\[
\begin{array}{rrrr|rrr|rr|rr}
 s_*&e_*&a_{\max}&g&c&u_0&v_0&\multicolumn{2}{c|}{W/(a^3S)>w-zl}&h&j\\\hline
 4&.0625&.25&2.080&.494&1.637&4.900&.3991&.1489&.456&.176\\
 2.75&.05797&.241&2.070&.515&1.446&4.110&.4249&.1209&.485&.210
\end{array}
\]
Indeed first \(C/b>.4927I,\ B>4(.25083)\). The first pass gives \(S<4/1.456<2.75,\ lS<2.51,\ \epsilon=1/(19+B-S)<.05797,\ B>1.041\). Thus \(2+ab+\epsilon^2 lS<2.070\) and \(C/b>.495I\), so \(C/a\succ.515I\) on the second pass.

Consequently \(S<4/1.485<2.694,\ \epsilon<.0577,\ \epsilon S<.156,\ T<.137,\ y=a/b<.958,\ B>1.043\). Also \(vS<1.10\): for \(S\le2.1\) use \(l<1.026\); otherwise
\(l\le .792 b^2(19+B-S)<.919\), giving \(v S<2(.919)/(1.485+.210(.919))\).

## 2. Normal projection, reciprocal moment and spectral gap

If \(\|N\|\ge.241\), (276.3) at \((.241,.958)\) gives \(T>.13709\), impossible. Hence \(N\prec.241I\). Now \(M\prec2.067I\) by \(F_*(.241)/.22284<2.062\) in R276, and \(M\succeq .503(I+2N)\) by \(B>1.043,\ g=2.070\). Apply the R275 support test at \(N_*=.241,\ m_*=.0298,\ D_*=.496,\ c=1.27\): \(t_4>.997,\ e^{c^2/2}<2.24\), lower bound \(>1.539\), upper \(<1.501\). Thus \(p\ge .28\).

Again \(N\preceq.73a M,\ EA^2\preceq.73EA\) from S98zzt, \(.841I\prec\Sigma\preceq1.017I\). Here \(ab<.061,\ E(p-1)^2<.004\). The same reciprocal argument as S98zzzd yields
\[
 \Gamma\le\frac{b^2T}{(1-.73b)(1-ab)^2}<.01225,\quad
 \max\{E(1/p-1)^2,E|\nabla(1/p)|^2\}
 \le\frac{2\Gamma}{4\cdot.996(1-\sqrt{.73b/(2\cdot.996)})^2}<.0128
\]
since \(J(1/p)\ge4E|\nabla(1/p)|^2\). With (zk.3)'s normal fourth moments, V194 gives the required bounds
\[
 \|K\|\le2.74,\quad\|K^{-1}\|\le2.33,\quad
 |\Pi K^\top\nu|\le1.401,\quad|\Pi K^{-1}\nu|\le1.29.
\]
Apply R278's second row, with \(\lambda_1>.81\) from R275 and \(u>1.27\); hence \(\lambda_{21}>1.54\). Just as in S98zzza §3 the high position projection norm is at most \(ab\sqrt S/(.54+ab)<.167\), so for \(H_0=Kx-\nu/(ap)\)
\[
 E|\nabla H_0|^2\ge[1.54-(1.54-.81)(.167)^2/.841]E|H_0|^2\ge1.51 E|H_0|^2.
\]

## 3. The same signed means, a different centering price

Here \(1.94<E\ell^2/S<2.02\) since \(2(1-\epsilon v)>1.94\); \(\xi\ge0\). With \(r=1+BL/4\), \(p^2\le1.156+L\) gives \(r>.69,\ (p/r)^2\le4/2.844<1.407\) and
\[
 (p-1)/(2pr^2)<.105,\qquad
 (p-r)[1/r+(1+r)/(2r^2)]<.43 .
\]
The signed formula in S98zzzd §2 then gives, for \(f=\phi\),
\[
 c_2>-.082,\qquad
 (c_1+c_2)/2\le
 \frac{.105}2(.513+1.138^2\cdot2.02/16)
 +\frac{1.138^2}{16}(2.02)(1.93)-.375\xi<.352-.375\xi .
\]
After the same single radial credit, the combined normalized price is bounded by
\[
 .85\max\{.082^2,(\,.352-.375\xi\,)_+^2/.75\}
       +.17(1.205\xi-\xi^2)<.141
\]
by the opposing linear coefficients, since \(B(1+1.01\epsilon)<1.205\). The total cost is strictly below \(.024 E L^2\) as \(2(.156)(.141)/1.94<.024\).

## 4. The quintic test

Keep the global S98zzzb fields with exactly the same \((\alpha,\beta,\sigma,\rho)=(.85,.17,.88,.17)\) and \( \eta=\min(L_+^5,L_+)\) as in S98zzzd. Use the §2 norm and gap bounds and the §3 centering price. The exceptional support region required from V195 is \(L\le.5,\ p\le.82\), also \(-1.156\le L\le-.28,\ p\le.91\), also \(.38\le L\le.5,\ p\le1.015\), and all \(.5\le L\le1\); these are intersections with \(D=1+\epsilon S+L-p^2\ge0,\ p\ge.28\). A fixed field applies across all seams.

On the complementary central region use S98zzzd §3 with precisely the same formulas for the quintic G,H. Retain an upper pair \((B_*,t_*)\) for \(B,1+\epsilon S\), according to the three successive B bands cut by \(1.043,1.066,1.089,1.138\):
\[
 (1.066,1.156),\quad(1.089,1.135),\quad(1.138,1.089).
\]
Indeed \(1+\epsilon S=(19+B)b^2/B^2\) decreases with B at fixed b. For each pair the bracket in G is at least
\[
 (36.01-B_*/p_{\min})\lambda^4-
 [9.57+2B_*(t_*-1)/p_{\min}]\lambda^3-
 20(t_*-1)\lambda^2,\qquad\lambda=L_+,
\]
by \(2/\epsilon>34.66,\ B\ge1.043\). In the same rectangle proof keep \(B^2\le B_*^2,\ B(1-B/2)\ge .49047,\ \epsilon B>.0558,\ \epsilon B^2/4<.01606,\ \|K^{-1}\|\le2.331\). Set
\(j=.25\) for \(p_{\min}\ge1.156\) or on nonpositive L with \(D_{\max}<.05\), otherwise \(j=.17\); override with .45 on nonpositive L with \(D_{\max}<.015\), .12 on positive L with \(p_{\max}<1.05\), .42 with \(p_{\min}>1.24\). As before the comparison is local in j only, and the partition has no geometric significance.

Use the four pairs \( (L\text{ range},p_{\min})\) below with \(p_{\max}=1.287\). This suffices by the bound on \(D\). Numbers of nonempty rectangles, in B-band order, are
\[
\begin{array}{c|c|rrr}
 L&p_{\min}&&&\\\hline
 [-.33,-.28]&.91&7&3&0\\
 [-.28,0]&.82&26&23&20\\
 [0,.38]&.82&63&41&36\\
 [.38,.50]&1.015&78&47&34
\end{array}
\]
All signs \(A,g_1,y_1,\operatorname{det}\) as defined in S98zzzb §3 exceed \(.0015,.00231,1.009,.00355\) respectively by the rational replay.

## 5. Radius tail: retain a support denominator and a square

For \(L\ge1,\ U=V=1\), use \(j=.4\) at \(p\ge1,\ j=.54\) at \(p\le1\).
The first choice has \(R>0\) since \(t/r^2<1.407\); in the second,
\[
 p^4 D/r^6\le (L+.156)/(1+L/4)^6\le1.156/1.25^6,
\]
by maximizing \(p^4(L+1.156-p^2)\) up to \(p=1\) and then decreasing in L. Thus \(R>0\) again. Write \(I=1-(p/r)^3,\ J=1-(p/r)^2,\ m=3.758-2.802/(1+.2845 L)^2\), and let \(\tau_0=.2131,.2235\) for \(p\ge1,p\le1\), respectively. The same cancellation as in S98zzzd §4 gives the lower bound
\[
\begin{aligned}
 &(7.364-.242/p) J^2 +p^4[(5.892-.254/p)L^2-.68D]-.024p^2 L^2\\
 &\qquad -1.595|I|\sqrt D-.1206 I^2 D/(\tau_0+.0558/p)\\
 &\qquad -[1.296p^4D/(1+L/4)^6+2.618m p^2\sqrt D+p^6m^2]/4.6
\end{aligned}
\]
for \(p^2(E_0-(P+C\sqrt D)^2/4.6)\).

For \(p\ge1\), keep the dependence of D on p:
\[
 p^2m^2+2.618m\sqrt D/p^2\le (L+1.156)m^2+2.618^2/4
\]
by a square. Now \(|I|\le.669 L,\ |I|\le1\), and \((L+1.156)m^2/L^2<9.16\) by \(2Lm'<m(1)\). Dividing by \(p^4L^2\), all losses sum to at most
\[
 .68(1.156)+.024+1.595(.669)(1.076)+.566(1.156)(.669)
 +(.393+9.16+2.618^2/4)/4.6<4.85<5.638.
\]
For \(.28\le p\le1\), use S98zzzd §4's three \(s=1/L\) intervals and the corresponding radical majorants with \(d=L+1.156-p^2\), now multiplying by \(p s^2(.2235p+.0558)(s+.25)^6(s+.2845)^4\). The degree-\((14,10)\) Bernstein coefficients have respective lower bounds \(8.54\cdot10^{-10},\,2.84\cdot10^{-8},\,.000481\) by rational interpolation.

This finishes the central and tail signs. Together with V195 on its required regions, the strict inequality in §3 and \(E L^2>0\) contradict stability, excluding exactly \(n=20\) on this tie.
