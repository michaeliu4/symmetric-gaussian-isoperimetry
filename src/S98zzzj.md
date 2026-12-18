# S98zzzj. A pressure-coupled mean and a normal-column rebate at n=25

**Scope.** The positive T133 maximizing 16/17 contact in effective dimension \(n=25\) only, under the same ordinary and spare-line stability and smooth compact convex core hypotheses as S98zzzg. The inputs are R283, R285–286 and V202, V204–205. The proof uses one global choice of fields; local square completions do not change that choice.

## 1. Couple the centering cost to the size of the defect

Use S98zzzi notation, except \(d=24,\ S=24+B-a^{-2},\ D_*=\epsilon S,\ D=1+D_*+L-p^2\). We have simultaneously
\[
\begin{gathered}
 .25083<b<.25342,\quad .20620<a<.2229,\quad .04251<\epsilon=a^2<.04969,
 \quad 1.125<B=b/a<1.230,\quad D_*<.249,\quad p>.270,\\
 \|K\|\le3.04,\quad \|K^{-1}\|\le2.40,\quad
 \|K-1.554I\|\le1.54,\quad |\Pi K^{-1}\nu|\le1.20.
\end{gathered}
\]
Thus \(\epsilon B=ab>.0517,\ \epsilon B^2/4<.01606\). Take
\[
 (\alpha,\beta,\sigma)=(.85,.17,.90),\quad r=1+BL/4,\quad
 \theta=2(\sigma-r^{-2})/B,\quad
 h_5=(5/6)^4,\quad \eta=\min(h_5 L_+^5,L_+).
\]
As in S98zzzi §1, \(2v\le l<.792B^2,\ 1.93<E\ell^2/S<2.02,\ \xi\ge0\).

For \(\phi=(r^{-2}-p^{-2})/(2\epsilon)\), take \(c_i=E(p^i\phi)/(\epsilon S)\). On \(L\ge0\),
\(p^2/r^2\le[1.125(1-1.125\cdot1.249/4)]^{-1}<1.371\);
on the other side the ratio is at most 1.249. Hence \((p-1)/(2pr^2)\le(2/27)1.371<.102\) and \((p/r-1)(1.5+.5/r)<.345\), using \(r>.638\) if L is negative and \(r\ge1\) otherwise. Retain B in the S98zzzc–d estimate:
\[
 c_2>-.096,\qquad \tfrac12(c_1+c_2)
 <B^2\left[\tfrac{.102}2(.396+2.02/16)
    +(1.5+.345)2.02/16\right]-.375\xi
 <.260 B^2-.375\xi .
\]
Using the \(2\beta B\epsilon S EpL\) radial credit just once gives a normalized combined cost at most
\[
 .85\max\{.096^2,(\,.26B^2-.375\xi\,)_+^2/.75\}+.17(1.292\xi-\xi^2)
 \le \tfrac43(.85)(.26 B^2)^2.
\]
Indeed \(B(1+1.01\epsilon)<1.292\); on the positive-part branch the nonconstant coefficients are negative since \(B>1.125\), and the constant alternative with the maximized second term gives \(<.079\).

The important point is that \(D_* B^4\le .249(1.14)^4\). This is immediate up to \(B=1.14\); afterwards use \(D_*B^4\le(24+B)(.25342)^2 B^2-B^4\), decreasing, and check at 1.14. The total cost is thus strictly below
\[
 \frac{8(.85)(.26)^2}{3(1.93)}.249(1.14)^4\, EL^2 <.034\, EL^2 .
\]
Estimating \(D_*\) and \(B^4\) by their separate worst cases would lose this saving.

## 2. Split and derivative

Use S98zzzh §2 and R283 at \(d=24,\ \lambda=1.56,\ \beta_0=.845\), so \((\lambda-\beta_0)q_0<.00751\). Take \(x=L_-<1.177,\ G_0=.30x^2,\ m=\sqrt{.83}(1-G_0)\). With the same Young coefficients \(3,1.5\), we have \(\lambda-3(.00751)>1.537\), and
\[
 .83[(4-2\lambda)G_0-(4-\lambda+1.5(\lambda-\beta_0))G_0^2]
 \ge .219 x^2-.263 x^4 .
\]
The remaining derivative cost on \(L<0\) is bounded below by
\(-.099(1.249-p^2)+.046x\)
using \(D\le1.249-p^2-x,\ 2.4(.83)(.04969)<.099\) and \(.83(.04251)[2.4-1.20(1.230)(.73)]>.046\). Use, inside the integrated comparison,
\[
 R=.17+.498x^2-.0747x^4-jp^4D/r^6,\qquad
 \tau=.2757+.0517/p-.01606/j
 -.099(1.249-p^2)\mathbf1_{L<0}
 +.046x+.219x^2-.263x^4 .
\]

## 3. Central signs in the polar basis

Use S98zzzg §4 with \(U=V=0\) and .034 centering debit. Instead of paying both extreme matrix constants at once, diagonalize \(K^\top K\) in the ambient space as in V197 §1. Write \(X_*=\sqrt D\,n\), with n unit, arbitrary at \(D=0\). In the cost with coefficient \(d_0\), the two squares of \(\mathcal W_i\) and \(X_{*,i}\) cost the reciprocal eigenvalue and the eigenvalue itself; the mixed product does not change. Thus the two versions of the S98zzzg §4 sign with
\[
  (\|K\|^2,\|K^{-1}\|^2)\ \rightsquigarrow\ (\gamma,1/\gamma),
 \qquad \gamma=2.40^{-2},\ 3.04^2
\]
suffice. Indeed distribute all scalar terms against \(n_i^2\), including the quadratic in \(L,z\), and test each component before summing. The form is concave in \(\gamma\) for every fixed component. Use a single j for both endpoints. This argument also permits a different choice of the direct or \(p_{\max}<r_{\min}\) quadratic criterion in the two endpoint checks.

Use \(B(1-B/2)>.47355,\ 2/\epsilon>40.249\), and bound the bracket in G by
\[
 (41.831-B_1/p_{\min})\lambda_+^4
 -[8.75+2B_1(t_*-1)/p_{\min}]\lambda_+^3
 -20(t_*-1)\lambda_+^2,\qquad \lambda_+=L_+ ,
\]
since \(2/.04969+20(1.125)^2/16>41.831\). Use \(B_0\le B\le B_1,\ 1+D_*\le t_*\) in the consecutive intervals
\[
 (1.125,1.132,1.139,1.146,1.155,1.17,1.19,1.21,1.23)
\]
with bounds
\[
 (1.249,1.249,1.245,1.230,1.211,1.181,1.143,1.106),
\]
by monotonicity of \((24+B)b^2/B^2\). Take j as in S98zzzi, allowing also the local choices \(.155,.135,.18,.115,.205,.25,.4,.55\) from depth 13. Both denominators are positive on the accepted rectangles; the smallest possible \(\tau\) is bounded away from zero already by dropping the positive x terms on \([0,.28]\) and using \(p\ge.82\).

The nonempty rectangle counts are
\[
\begin{array}{c|cc|rrrrrrrr}
 L &p_{\min}&p_{\max}&&&&&&&&\\\hline
 [-.28,0]&.82&-&179&225&226&140&102&77&52&41\\
 [0,.34]&.82&-&50&54&55&52&50&41&33&28\\
 [.34,.38]&1.015&-&12&14&14&14&12&9&6&6\\
 [.38,.50]&1.015&1.15&37&40&45&41&41&34&26&22
\end{array}
\]
A dash means \(p\le1.323\), automatic since \(L\le.5\). For \(L\le-.28\) we have \(p\le\sqrt{.969}<.985\), covered in §5. The four recorded signs of S98zzzg exceed \(.000348,.002499,.5710,.000870\), respectively.

## 4. A shared normal-column estimate on the far tail

Take \(L\ge6/5,\ U=V=1,\ \eta=L,\ I=1-(p/r)^3,\ J=1-(p/r)^2\).
Use \(j=.4\) for \(p\ge1\), .53 for \(p\le1\). The bound \(p^4D/r^6<.382\) follows from \((4/27)(1.371)^3\); \(p\le1\) gives at most \((L+.249)/(1+.28125L)^6<.254\). Hence \(\tau\ge\tau_0+.0517/p\), with \(\tau_0=.235,.245\), respectively. Use
\[
 0\le2(1.54)(.90-r^{-2})+1.20 B(.90)\le m_*=4.101-3.08/(1+.3075 L)^2 .
\]

The linear normal column and the full quadratic cost in \(KX_*\) are not independent. For n the unit tangent above, \(\kappa=1.554,\ m_1=1.54,\ b_0=B|h|,\ c=d_0p^2h^2\sqrt D\),
\[
 b_0|\nu\cdot Kn|+c|Kn|^2
 \le c(\kappa^2+m_1^2)+m_1\sqrt{b_0^2+4\kappa^2c^2}
 \le m_1 b_0+c(\kappa^2+m_1^2+2m_1\kappa^2c/b_0).
\]
This follows by expanding \(Kn=\kappa n+(K-\kappa I)n\) and using \(n\perp\nu\). At \(h=0\) the cost is zero. Multiplication by \(\sqrt D\) bounds the two costs in S98zzzb §2, retaining the angular cancellation there. If \(p\le1,\ L\le25\), then
\(c/b_0=d_0|I|\sqrt D/B\le.01606\sqrt{26.249}/[1.125(.245+.0517)]\).
The parenthesis in the last bound is \(<6.621\), so after multiplying by .01606 the usual .149 loss from \(3.04^2\) can be replaced by .107. Write \(\delta=.107\) in this region, .149 elsewhere.

After multiplying by \(p^2\) the S98zzzg §5 lower bound now reads
\[
\begin{aligned}
 &(8.553-.262/p)J^2+p^4[(6.842-.296/p)L^2-.68D]-.034p^2L^2\\
 &\quad-1.895|I|\sqrt D-\delta I^2D/(\tau_0+.0517/p)\\
 &\quad-[1.513p^4D/(1+.28125L)^6+2.830m_*p^2\sqrt D+p^6m_*^2]/4.6 .
\end{aligned}
\]
Here \(.17(1.230)+.34(1.230)(.249)/(6/5)<.296\). For \(p\ge1\), \(|I|\le1,\ |I|\le.68L\) and \((L+1.249)m_*^2/L^2<10.28\) by its value at \(6/5\) and \(2Lm_*'\le12.32(4/27)<m_*(6/5)\). The same completion yields losses at most
\[
 .68(1.249)+.034+1.895(.68)(1.118)+.635(1.249)(.68)+(.43+10.28+2.830^2/4)/4.6<5.63<6.842-.296 .
\]
On \(.270\le p\le1,\ s=1/L\), use \(d=L+1.249-p^2,\ \sqrt D\le(d+C_*^2)/(2C_*)\) with the consecutive s cuts \(0,.04,.125,.20,.45,5/6\) and \(C_*=6,3.3,2.8,2,1.5\) respectively; \(\delta=.149\) on the first interval, .107 afterwards. Multiply by \(ps^2(.245p+.0517)(s+.28125)^6(s+.3075)^4\); the degree-\((14,10)\) Bernstein minima exceed \(3.95\cdot10^{-9},5.64\cdot10^{-9},5.53\cdot10^{-8},1.38\cdot10^{-6},.000856\).

## 5. Seams

V205 using V204 covers \(p\le.82,\ L\le1.20\); \(p\le.985,\ L\le-.28\); \(p\le1.015,\ .34\le L\le1.20\); \(p\ge1.15,\ .38\le L\le.50\); and all \(.50\le L\le1.20\). Its charge .036 only strengthens the common .034 test. The fields, shift, split, and taper are the same everywhere; local completions are never differentiated. The S98zzzb §5 contradiction follows since \(EL^2>0\) at the nonround positive contact and the global centering margin is strict.
