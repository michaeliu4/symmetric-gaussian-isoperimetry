# S98zzp. Tangent and two-field compression at the 16/17 crossing

**Correction after the trace audit.** This version incorporates R184a's corrected low-y trace and replay. Use the corrected S98zzo with T133 positive paired contact, \( .25\le b\le P=.254,\ x_{\rm ref}/b<.987\). In particular B158 and R240 supply these hypotheses at the 16/17 pressure interval: 
\(3-b/2+(.24988991-3(.25341390)+.25341390^2/2)/b\) increases up to .25342 and there is \(<.98614\). Then
\[
 \begin{gathered}
 da^2<1.420,\qquad T<.500,\qquad T+y<1.257,\qquad \zeta/b<1.20,\\
 \mathcal Y<2.76,\quad Z\prec .350 I,\qquad
 Z\prec .96 M,\qquad S\preceq .96 F,\\
 L\le1.329 T,\qquad L<1.969(.987-y).
 \end{gathered}
\]
These are **necessary bounds**, not a pressure exclusion. All pressure-specific inputs here are B158, R240, B119, S98zzn–o; use only the range-independent identities of R161, R164, R165, R176, R179, S98zzj–k and their cited geometric inputs.

## 1. One angular budget

Use R179 notation: \(X=1-Q,\ m=Es,\ v=\operatorname{Var}(s)/b^2,\ r=J(s,s)/b^2,\ z=E|A^2-\theta A|^2/b^2,\ \theta=s\chi,\ \mathcal B=A+\theta\nu\nu^\top,\ C=E\mathcal B,\ V=E|\mathcal B-C|^2/b^2,\ V_A=da^2-1+B-b^2L\). Put \(d_*=da^2-1+B\). With \(E_0=.987-y\), B119 and S98zzn give
\[
 .597<\omega<.756,\qquad W(1)/b<(1+b/\omega)E_0-(b/\omega)L .
\]
By S98zzo and (159.4) first use \(L\le1.574T,\ L\le 2.213 E_0,\ Q>.896\). For the middle bound use R184a/B147's \(W(1)/b\ge (1-bc)L/(1+c)\), \(c=1.39\), giving \(L/E_0<(.25+.756)/[.25+.756(1-.254(1.39))/2.39]<2.213\). As in R164 §1, \(M\succeq g b(I-S),\ g=.480\): indeed \(S_e\ge b^2/4.58\) first, \(1+1.29S_e+4.58 S_e^2\le(1+2S_e)^2\), then \(S_e\ge b^2/(2+X)^2\). Thus \(M_e/(1-S_e)\ge b(1+.20 b^2)/(2+.104)\). 

By S98zzo \(v\le(\sqrt{1.574}+1/\sqrt{1-P^2})^2(.58)/2<1.522\), so \(m^2>.793\). As in R179,
\[
 1-B+a^2\le na^2\le 2+P^2,\quad
 |C|^2\le 1+P^2(4.063-.5)<1.230,\quad
 .9796<1-P^2/(4m^2)\le a\operatorname{tr} C\le1+4.063 P^2/4 .
\]
The upper rank follows from S80 and \(V_A\) in S98zzo §1; the trace lower bound uses \(E\theta\ge a m^2\). In particular \(|C^\circ|^2<.767,\ \operatorname{tr} C/n<.277\). At either angular center \(c'=\mu,E\theta/m\) we have \(1\ge c'\ge m^3 a>.70a\) (R171 or Cauchy using \(\chi\ge s/H\)). Thus \(\chi(\chi-c')^2\le(1-.70a)^2<.84\).

Use (176.1–2) and \((w_0,c_0)=(3.2,2.198)\) of G173; \(H_*=E(s-\sqrt{1-B})^2(s+\sqrt{1-B})/b^2\le L+\sqrt{Lr}\). For \(j=J(\theta,\theta)/b^2\) this gives
\[
\begin{split}
 k&\le T-(1-B/2)r+B\sqrt{Lr}-BL/2,\\
 j&\le \frac{2(1.12)}{1.6825}[2.198 k-3.2 z+.84P H_*]+(1+1/.12)(.511)^2r.
\end{split}
\]
In (161.2) pay \(.38 j_B+.23j\) on the mixed terms. With \(U=1.38,\ \delta=2-UP^2\), obtain
\[
 \delta V\le U(2z+T)+(U+.23)j+
 [1.230+.767/.38+2P(.277)+.277^2/.23-.03125U]L.
\]
Here \(B\ge.03125\) was used on \(-UB L\). Add 8.66 times \(T\le.278 V_A+z/(4\cdot.278)+(.16+P^2)L+P^2j/(4\cdot.16)\), by V117. Substitute for j and use the first line to eliminate \(-(8.66-U)T\). The resulting coefficients of \(k,z,r,\sqrt{Lr}\) are below \(-.0140,-.0305,-.9938,1.175\), with \(B\le P^2\) for the mixed and r terms, \(B\ge.03125\) on the negative L term. Completing the square gives
\[
 V_*/b^2\le V\le1.26 V_A+3.45L,
\]
since \(8.66(.278)/\delta<1.26\); the L coefficient before rounding is below \(3.435\). Here \(V_*\) is T157's tangent variance minimized over symmetric matrices; take C and drop the normal column.

## 2. Retain the price before dropping the radial square

With \(C_*=2.198/5.12,\ h=P(1-.70P y)^2/5.12,\ x=\sqrt r\), apply R176 §2 to \(A_0=.40\), now using \(4 w_0 A_0=5.12\) in place of \(16 A_0\), and \(p_0=P\). Exactly as in S98zzk §2,
\[
 (1-C_*)T\le .4 d_*+J_+ L-C_*(1-B/2)(x-x_*)^2,\quad
 x_*=\frac{(h+.511P+C_* B)\sqrt L}{2C_*(1-B/2)},\quad J_+=.1398+.039y.
\]
Indeed \(b(1-.70 b y)^2\le P(1-.70P y)^2\). The completed coefficient
\[
 h+b^2[y+2.56/1.6825-.4]-C_*B/2+
  (h+.511P+C_*B)^2/[4C_*(1-B/2)]
\]
increases in b and at \(P\) is convex in y, with endpoint values below .15910 and .17853, yielding the stated chord.

We claim \(d_*<.420+B\) and
\[
 \frac{.4 d_*+J_+L}{1-C_*}<\min(.5,\ 1.257-y,\ 1.20-y+y^2/16+y L/8).
 \tag{P.1}
\]
Below \(y=.720\), use the corrected S80 inequality \(da^2\le 2y-B(2y-L)\), so \(d_*\le (2y-1)(1-y/16)+P^2 yL\). Put \(L=2.213E_0\) throughout as the tests worsen in L even with \(yL/8\) retained. Use \(B\ge y/16\) in the rank test. By R184a the four right-minus-left Bernstein bounds on \([.5,.720]\) at degree four exceed \(.017353,.007097,.028213,.044523\), the latter three after multiplying by \(1-C_*\).

Above .720 apply T157 §§1–2 as in R179 §2. Put \(w=1.33-1.08y\) up to .80 and \(w=2.375(1-y)\) above .80. Set
\[
\begin{split}
 e&=(1/g+b)(1-w)^2,\quad \epsilon=(1+by)(y/g-1)w^2,\quad
 D=1+2w(y/g-1)+w^2[1-(2+by)y/g],\\
 C_1&=(1+gb)^2,\quad J_1=C_1 D+e(y-g)[2+b(g+y)],\\
 K_1&=C_1-1.26 b^2J_1,\quad F_1=C_1[\epsilon(1-B)+e(1+b/\omega)E_0],\\
 Q_1&=C_1(Db^2-be/\omega)+J_1 b^2(3.45-1.26 b^2).
\end{split}
\]
Then \(K_1 d_*\le F_1+Q_1 L\). Substitute this upper bound in the four tests, clearing \(K_1\) and also \(1-C_*\) in the last three. For exact elementary sign checks take endpoints \(L=0,2.213E_0\), \(\omega=.597,.756\) by separate affinity in L and \(1/\omega\). At degrees (10,10) in \((b,y)\), \(b\in[.25,.254]\), y intervals cut at \(.720,.77,.78,.80,.84,.89,.95,.987\), the lower bounds for \(J_1,K_1\), then the four tests, exceed
\[
 1.33647,\qquad .935402,\qquad .008326,\qquad .004823,\qquad .011656,\qquad .027096 .
\]
For all Bernstein checks here substitute \(t=l+(u-l)\tau\), then \(\tau^j\mapsto\binom ij/\binom nj\) at degree n, tensoring in two variables. This proves (P.1), and \(\zeta/b=T+y-B(y+2L)<1.20\). Since \(L<.787\), \(y+L<.987+(1-1/2.213)(.787)\), we have \(Q>.906,\ M\succ .465 bI\) by (159.4) with c=1.39. Also \(x_*\le.205\), using \(\sqrt L<.888\) and maximizing \(h+C_*P^2 y\) at 1.

## 3. Directional gains

By \(x^2\le(T-k)/(1-B)\), \(0\le x<.732\). Use
\[
 k\le k_0=.5-.935x^2,\quad v\le v_0=(.888+x)^2/2,\qquad H_*\le H_0=.787+.888x.
\]
R165 §§3–4 and R179 §3 now give
\[
 N_\chi\le n_0=[4k_0/3+P H_0]/1.6825,\qquad
 \mathcal Y\le n_0+\frac{1.11(1.20)^2+(1+1/.11)P^2 n_0v_0/.906}{.903^2}<2.76 .
\]
At \(t=.350\) the R165 test is bounded above by
\[
 P[.5568(1-.935x^2)(.54773+P(.59161)(.888+x))+.983]<.350,
\]
using \(2.76(1-2t)>.62(.5)t\), \(.983^2>2.76t\). This proves \(Z\prec .350 I\).

Suppose \(Ze=c_*Me,\ |e|=1,\ c_*\ge c=.96\); write \(t=e^\top Ze,\ R=|Me|^2/t\). By R166 §1 and (P.1),
\[
 R\le\frac{P\,T}{c(c-P y)^2}
 \le .2245-.326(x-.205)_+^2 .
\]
Indeed \(\min(.5,1.257-y)/(c-Py)^2\) peaks at \(y=.757\); subtracting the same \(.415(x-.205)_+^2/(1-C_*)\) from both numerators does not change the maximizing point. Now apply (K.1) at \(\lambda=.15\), with \(N=(2.374 k_0+P H_0)/1.6825\) as in S98zzk. By \(S\preceq1.39F\preceq1.39M/(1-1.39P)\), \(S\preceq I\) and \(\Phi=x_e\nu-Fe\),
\[
 f=|Fe|/\sqrt t\le\sqrt{.2245}+P\sqrt{1.39/[(1-1.39P)c]}<.854,\qquad
 \mathcal Q(\Phi,\Phi)/t\le2\sqrt{.2245}\,f+.094 f^2-.25/1.39 .
\]
The total Jacobi and cross cost apart from \(.026 b^2 N/t\) is bounded by \(1.10\lambda^2\), since
\[
 \tfrac12[2\sqrt{.2245}(.854)+.094(.854)^2-.25/1.39]
 +\frac{P^2(1.39)}{4(1-1.39P)c}
 +\frac{(.854)^2P^2(.787)}{.052}<1.10.
\]
As in S98zzj, \(M\preceq I/(2+b)\prec.445 I\); the M chord and Cauchy with \(\eta=.30\) therefore give
\[
 1.30\le 1.10(.15)^2+
 \frac{1.026P N}{.465(.445)}
 \left[\frac{.445+.465P}c-R\right]
 +1.15^2\frac{(.906-P^2v_0)R/.70+P^2 v_0(1-R)/.30}{.556}.
\]
At the two affine R endpoints, degree-eight Bernstein lower bounds on left minus right on the pieces cut at \(x=0,.205,.35,.50,.732\) exceed .237 and .00300, respectively; for the earlier two scalar tests in this section the minima exceed .00648 and .00262. This contradiction proves the Z and S conclusions as in S98zzj. Finally use (159.4) once more to obtain the L bounds. No clipping choice was made in this argument.