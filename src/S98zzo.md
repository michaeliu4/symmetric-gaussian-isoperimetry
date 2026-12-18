# S98zzo. A positive operator start on every remaining pressure, and the next knot

Consider a positive T133 maximizing paired contact. Retain V117 notation: \(A=d\nu,\ q=s^2=\operatorname{tr}A^2,\ M=EA,\ Z=EA^2,\ S=E\nu\nu^\top,\ F=M+bS,\ Q=Eq,\ X=1-Q\). Let
\[
 a=1/Eu,\quad y=a/b,\quad B=ab,\quad L=(X-B)/b^2,\quad
 T=b^{-1}E\operatorname{tr}A(A-a\Pi)^2,\quad k=b^{-2}E(|\nabla A|^2-|\nabla s|^2).
\]
Thus \(1/2\le y<1,\ L\ge0,\ 0\le k\le T\). For **all** \(.25\le b\le .38\),
\[
 T<1.36,\qquad Z\prec 2.48 M,\qquad M-bZ\succ .017 b I.
\]
At \(.25\le b\le .26\), including the first knot above .25, one has more usefully
\[
 T<.58,\quad L\le1.574T,\quad Q>.896,\quad M\succ.462 bI,\quad
 Z\prec1.39M,\quad M-bZ\succ .294bI,\qquad
 \mu<.511,\quad \mathcal Y<4.063.
\]
Here \(\chi=\operatorname{tr}(A/s)^3,\ \mu=Eq\chi/Q,\ \mathcal Y=Eq\chi^2/b^2\). The estimates are necessary conditions, not an integrated comparison. The algebraic identities of V117,V119,T134, S80, G173, R159–R162 are used only before their pressure-specific numerical hypotheses.

## 1. Starting without an inverse hypothesis

The ordinary trace in S80 gives \(b(d+3)\le(3-Q)Eu\), so in the support dimension \(d=n-1\) we have
\[
 V_A=E|A-a\Pi|^2=da^2-1+B-b^2 L
 \le (2y-1)(1-B)-b^2(1-y)L.
\]
S98zzn and T134 yield
\[
 b^2L<b(b+.756)(1-y),\qquad X<b^2+.378 b .
\]
In the signed projection of V117 use \(j=J(s\chi,s\chi)/b^2\le1.08 k+\zeta/b\), where \(\zeta/b=E\operatorname{tr}A^3/b=T+y-B(y+2L)\le T+.9375\). This follows from (117.2) by bounding \(\chi^3\le\chi\) before using any cubic comparison. Put \(A_b=b(b+.756)\). If \(y\ge.75\) or \(L\ge.25\), then \((.75-y)(2y-1)\le(1-y)L\), so \(V_A\le(1-.75 b^2)(2y-1)\). In the other case use
\(T\le\sqrt{.31T}+P\sqrt{.25(2.08T+.9375)}+.25P^2\)
which immediately implies the same caps \(1.105,1.36\) below (endpoint slacks \(>.268,>.305\) respectively).
By Cauchy in the first case against \((\sqrt{2y-1},\sqrt{2(1-y)})\),
\[
\begin{split}
 T&\le\sqrt{.62V_A k}+b\sqrt{Lj}+BL\\
  &\le\sqrt{.62(1-.75b^2)T+A_b(2.08 T+.9375)/2}+ A_b/4.
\end{split}
\]
The inside increases in b. At \(b=P=.26,.38\), respectively, the squared test at \(T=1.105,1.36\) has left-minus-right margins \(>.00167,.00290\), increasing in T above those endpoints. Thus T lies strictly below the claimed thresholds. Since \(M\succeq b Q I/(2+X)\) by S80, its floors divided by b are \(>.3851,.3111\). By (134.2) at zero this gives
\(Z\prec cM,\ c=1.96,2.48\) respectively: any eigenvalue of \(M^{-1/2} Z M^{-1/2}\) exceeding a pays at least \(\lambda_{\min}(M)(c_i-a)^2\) in \(bT\). Note \(.3111(1-.38\cdot2.48)>.017\). This establishes the broad operator start without presupposing \(M-bZ\succ0\).

**Correction.** This version uses the exact S80 trace, replacing the earlier stronger but unjustified trace. The conclusions do not change. S98zzp §2's low-y trace needs the companion R184a.

## 2. A short transfer for \(P=.26\)

With \(c P<1\), (159.4), S80 and T134 give
\[
 l=[(1-P^4)(1-Pc)]^{-1},\quad m_0=(1+c)/(1-P^4),\quad
 L\le\min(lT,m_0(1-y)),\quad
 M\succeq b[2+X/(1-Pc)]^{-1}I.
\]
Write \(R=T-k,\ r=1-P^2,\ A_0=2.09(1+P/.586)\). From (162.2) and S98zzn we have \(A_0(1-y)\ge T+.441 L-P\sqrt{LR/r}\) since \(.25(2.09/.756-1)>.441\). The high-s comparison (159.5) uses \(s>1.09\) only; replacing \((s-1)^2(s+1)\) there by \((s-\sqrt{1-B})^2(s+\sqrt{1-B})\) only increases the right side. The estimate \(\operatorname{tr}A(A-a\Pi)^2\le s^3\) in that comparison uses \(H\le2s/b\) from R27 and \(s\ge1\).

Use the G173 pair \((w,c_0)=(3.2,2.198)\) in R165 §1 with row-dependent Young coefficient x. Argue by contradiction at \(T\ge T_+\) in each consecutive row. In the preceding estimate complete in \(\sqrt L\) with \(R\le T\) to obtain
\[
 1-y\ge [1-P^2/(4(.441)r)]T/A_0>.317T\ge U ,
\]
where U is the listed lower bound. From §1 and the tangent at \(y=.78\) to \((2y-1)(1-y/16)\) get
\[
 V_A\le .94355-d_0(1-y)-b^2(1-y)L,\qquad d_0=1.8675 .
\]
Pay \(xV_A\) and retain the signed mean term \(BL\); their combined L term is \(\le P^2[1-(1+x)U]L\). Use weights \(\alpha,1-\alpha\) on the two lower bounds \(L/m_0,(T+.441L-P\sqrt{LR/r})/A_0\) for \(1-y\). With input \(\mu\le\mu_+\), put h for the bound on \(\chi(\chi-c')^2\) at both angular centers as in R176; use 1 in the first two rows and .90 on the last. Indeed after row two the \(Q_-,v\) below give \(m^2=(Es)^2\ge Q_--P^2v>.782\); as in R171, \(c'\ge am^3>.08\) from \(H_{\rm mean}\chi\ge s\) and Cauchy, so \(\chi(\chi-c')^2\le\max(.92^2,4/27)\).
Set
\[
 C=\frac{c_0}{4xw},\quad F_0=\frac {Ph}{4xw},\quad
 D=F_0+P\mu_++\frac{d_0Px(1-\alpha)}{A_0},
\quad J_0=P^2\left(1-(1+x)U+\frac{2xw}{2-1.25P}\right)+F_0-d_0x\left(\frac\alpha{m_0}+\frac{.441(1-\alpha)}{A_0}\right).
\]
The resulting inequality is
\[
 (1-C+d_0x(1-\alpha)/A_0)T\le .94355x+J_0 L+D\sqrt{LR/r}-CR.
\]
Indeed the Young cost for the second root in (165.1) is \(2xwP^2L/(2-1.25P)\) and its derivative contribution cancels the first root's \(\Gamma\)-variance exactly. Complete the square and put
\(g=1-C+d_0x(1-\alpha)/A_0-l\max(0,J_0+D^2/(4Cr))\). Thus \(gT\le .94355x\), a contradiction in each row:
\[
\begin{array}{ccc|cc|ccc|rr}
 c&\mu_+&\alpha&x&U&g>&T_+&gT_+-.94355x>& c_{\rm next}<&\mu_{\rm next}<\\\hline
 1.96&1&.995&.43&.21&.60148&.684&.00569&1.505&.587\\
 1.51&.59&.746&.40&.186&.63358&.600&.00273&1.404&.524\\
 1.41&.525&.684&.39&.179&.63590&.580&.00084&1.381&.511
\end{array}
\]
The strict margins use unrounded g. For the last columns repeat the short moments of R162 §3 with that row's c and \(T_+\):
\[
 Q_-=1-P^2[1+(1-1/m_0)lT_+],\quad
 g_0=[2+(1-Q_-)/(1-Pc)]^{-1},\quad c_{\rm next}=P+\sqrt{T_+/g_0},
\]
\[
 N=\frac{[4/3+Pl+3P^2l/(16r)]T_+}{2-1.25P},
\quad v=(\sqrt l+1/\sqrt r)^2T_+/2,\quad
 Y=1+[1-(1-P/(7r))/A_0]T_+,\qquad
 w_+=(Y+P\sqrt{N v/Q_-})/(2Q_--\sqrt{Q_-}).
\]
Then \(M\succeq bg_0I,\ \mu\le Pw_+,\ \mathcal Y\le N+Q_- w_+^2\), as there: \(2.09/.756-1>1.75\) suffices for \(T+y\le Y\), and \(Q\ge Q_-\). Finally with \(c=1.39,\ T_+=.58\), these give \(Q_->.8964,\ g_0>.4624,\ \mu<.5102,\ \mathcal Y<4.063,\ l<1.574\) and \(.4624(1-.26(1.39))>.294\). This proves the claimed transfer.
