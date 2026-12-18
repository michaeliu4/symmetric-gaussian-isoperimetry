# S-OPTION-28. Couple the angular displacement with both radial variance losses

**Uniform entry only.** At a positive T133/T240 contact as in T250 §1, now \(0<b\le B=.25\), \(k\ge17\) by R139 and the scalar part of S98s. Use T250 §1's ordinary-stability transfer and S-OPTION-15,22 notation:
\[
 y=a/b,\quad D=da^2+ab-1>0,\quad L=\Lambda/b^2=\lambda D,\quad
 T=E\operatorname{tr}A(A-aI)^2/b=tD,\quad m=Es,\quad r=E\theta/m .
\]
Then
\[
 \boxed{\,D\le1,\quad T<.89,\quad L<1.27,\quad\lambda\le1.71t,\quad
  m>.916,\quad r<.56,\quad Z\prec1.65M,\quad N\prec1.65F.\,}
\]
Also \(Q>.884,\ F\succ.472b I,\ M\succ.454b I,\ \|N\|<.65,\ \|\Sigma\|<1.016\).
If \(b\ge.22\), \(d\le83\). No spectral lift beyond ordinary stability, dimension chart, or numerical bootstrap is used to get this aperture.

### 1. A common angle estimate

Put \(z=B^2,\ h=1-z,\ P=au-1,\ v=EP^2/b^2,\ k_0=EK_{\rm ang}/b^2,\ u=T-k_0\) (here u is the angular deficit, not the support), and \(f=s-m(1+P),\ w_0=\theta-rs\).
Use the derivations of T248 §§1–2, including V93/V180's .62 estimate. Before bounding the angular displacement by T alone, use
\[
\begin{aligned}
 2Ef^2\le {\cal J}(s)&\le b^2u/h,\qquad
 H:=\operatorname{Cov}(q,s)/b^2\le L+\sqrt{Lu/h},\\
 (1-.625B){\cal J}(w_0)/b^2
 &\le (4/3)k_0+B H
 \le (4/3)T+(B+3z/(16h))L .
\end{aligned}
\]
Indeed \(9(x^{4/3}-x^2)\le4/3\) on \([0,1]\), where \(x=\theta/s\), and the last inequality pays the square root by \(4u/3\); it is the same deficit that occurs in the norm of s. Hence with \(j_0=128/81,\ j_1=14/45,\ D'=D-b^2L\), for any \(r_*\ge r\),
\[
 T\le\sqrt{.62\,k_0D'}+
 B\sqrt{L-1.5v}\left[\sqrt{j_0 T+j_1 L}+r_*\sqrt{u/h}\right]+zL. \tag{28.1}
\]
Here use T248's last projection before dropping v, and the triangle inequality on \({\cal J}(\theta)^{1/2}\). In particular we can take \(r_*=1\). Also
\[
 \operatorname{Var}(s)/b^2\le (\sqrt v+\sqrt{u/(2h)})^2 .           \tag{28.2}
\]

### 2. Trap the top eigenvalue by one barrier

By T134 §2 the upper moment \(1.5/\sqrt{2-5p(\sqrt6)/6}<P_*:=1.157\). As in S15 the initial lower bound on \(M/b\) is \((1-z-BP_*/2)/(2+z+BP_*/2)>.359\). Thus \(Z\prec3.2M\) by T134's lower Schur test:
\[
 .359(3.2-By)^2/(1+3.2P_*)>(1+B/.586)(1-y)
\]
at \(1/2\) and thereafter by differentiation. This makes \(M-bZ\succ0\).
For \(Z\preceq wM\), \(w\le3.2\), put
\[
 l=1/[(1-z^2)(1-Bw)],\qquad K=(1+P_*w)/(1-z^2),\quad J=j_0+l j_1.
\]
By S15 §1 and R27,
\[
 L\le lT,\quad y\le1-L/K,\quad L\le K/2,\quad
 D'\le1-2L/K,\quad 1-Q\le z[1+(1-1/K)L]\le z(1+K)/2.
\]
In the fourth estimate retain the actual \(b^2L\) in the trace \(1+D\le y(2+b^2L)\). The mean lower bound (S15 (1)) now gives
\(M/b\succeq [(1-Bw)/(2-2Bw+z(1+K)/2)]I\).

For any A satisfying
\[
 c_*=2/K-zr_*^2/(.62h)-2z/A>0,\qquad .62+zJ/c_*<A,          \tag{28.3}
\]
we have \(T<A\). Otherwise divide (28.1) by \(\sqrt T\) and combine the \(k_0/T,u/T\) terms by Cauchy:
\[
 \sqrt T\le\sqrt{.62D'+zr_*^2 L/h}+B\sqrt{JL}+zL/\sqrt A
 \le\sqrt{(.62+zJ/c_*)(1-2zL/A)}+zL/\sqrt A<\sqrt A .
\]
The last inequality is the square-root tangent.

Take \(1.70\le w\le3.2,\ r_*=1,\ A=.94+.45(w-1.70)\).
Then \(K/A<3.2\) by endpoints; (28.3) follows from
\[
 (A-.62)[2-zK/(.62h)-.40]-zKJ>0 .
\]
This is concave in w, with endpoints above .0142 and .1598. But if w is the largest generalized eigenvalue of \((Z,M)\), the \(\Theta\) comparison used in S22 gives \(T\ge(w-B)^2(1-Bw)/(2-2Bw+z(1+K)/2)>A\): after clearing denominators the cubic difference has negative leading coefficient, positive initial derivative, and endpoints above .011 and .805. Thus \(Z\prec1.70M\); (28.3) at this barrier gives \(T<.94\). Use \(K=2.98,\ l=1.746\) henceforth as upper bounds.

### 3. One joint radial price

For positive \(\phi,\beta,\eta\) with \(\eta>\beta,\ \phi+\eta<1\), define
\[
 U=\tfrac z4(j_0/\phi+r_*^2/(h\beta)),\qquad
 R=.62/(4\eta),\quad A_1=U+z+\phi j_1/j_0-(1-\phi-\eta)/l.
\]
Young on (28.1), using \(\eta k_0,\ \phi(T+j_1 L/j_0),\ \beta u\), and then \(T\ge L/l\), yields
\[
 (\eta-\beta)u+1.5Uv\le R D'+A_1 L .
\]
Thus with \(C=1/(1.5U)+1/[2h(\eta-\beta)]\), (28.2) gives
\[
 m^2\ge 1-z[1+\max(CR,\ (K/2)(CA_1+1-1/K))].             \tag{28.4}
\]
For \(r_*=1\) take \((\phi,\beta,\eta)=(.14,.18,.42)\); the two entries are below 1.735 and 1.740, so \(m>.91\).

As in S22 §3, \(Q E\theta=a(Q-\Lambda)+bT-b^2 r H-{\cal J}(P,w_0)\). If \(r\ge.55\) then
\(\sqrt{L(j_0T+BH/(1-.625B))}-rH\) decreases in H by \(L\le lT\); hence we can drop H. For \(T\le A,\ Q\ge Q_0\) use
\(1/Q\le1/h+z(1-1/K)L/(hQ_0)\) and \(y\Lambda/Q\ge b^2L/2\). Completing in \(\sqrt L\) gives
\[
 r\le\frac Bm\left[1+\frac Ah+
 \frac{(B/Q_0)^2j_0 A}{4[1/K-z(A(1-1/K)/(hQ_0)-1/2)]}\right].
\]
Here the bracket multiplying z is positive in both uses. At \(A=.94,\ Q_0=.875,\ m\ge.91\) this is below .577.

Use \(r_*=.58\) in (28.3), giving \(T<.89\) (right side .88838 or less). Moreover (28.1) by the same Cauchy gives
\[
 T\le\tau D',\qquad \tau=.62/[(1-B\sqrt{lJ}-zl)^2-zr_*^2l/h]<4.824,
\]
where the first parenthesis is positive. Thus \(L\le l\tau/(1+2l\tau/K)<1.27\).
In (28.4) with this \(r_*\), take \((.13,.09,.43)\); the entries are below 1.519 and 1.545, so \(m>.916\).
At \(A=.89,\ Q_0=.884,\ m\ge.916\) the r bound is now below .557. Finally \(1-Q<.11524,\ M/b\succ.45445I,\ \|M^{-1/2}ZM^{-1/2}\|\le B+\sqrt{.89/.45445}<1.65\), whence \(\lambda/t\le l(1.65)<1.71\). Repeat S22 §2 at \(n=.65\): the right side divided by B exceeds .916, impossible; \(N\prec1.65F\) and the other conclusions are S15 and R27, with \(d\le(2+z(1.27))/(.22^2/2)-2<84\) in the last assertion.