# T158. Pressure .20: geometric reduction for a moving support shoulder

This is a **conditional reduction**, not a certificate of the remaining scalar inequalities in §4. Use T151 notation under V130 and T157b, at a T133 hypothetical maximizing pressure knot, with \(.15\le b\le.20\). The derivative problem has two new features: the angular cutoff moves with the ratio \(x=\operatorname{tr}\alpha^3\), and the speed of the support variation is now essential even when z is comparatively large.

### 1. General angular support flow

Let \(v=aH=sz,\ d_z=z_0(x)-z,\ \delta=(d_z)_+\), and \(F=F(z,x)\) be any locally Lipschitz function. Use multiplier \(P-zsF\) on s and \(sF\) on v in V102. The two derivative terms not already in T151 are exactly
\[
 s^2 F_z|\nabla z|^2+s^2 F_x \nabla x\cdot\nabla z;
\]
the change to the K coefficient is \(-zF\), and the change in the accompanying scalar comparison is
\(bs^3 F(zx-a)\). Indeed \(\nabla v=z\nabla s+s\nabla z\), so
\[
 \nabla (P-zsF)\cdot\nabla s+\nabla(sF)\cdot\nabla v
 =\nabla P\cdot\nabla s+s^2\nabla F\cdot\nabla z .
\]
This derivation applies without any sign requirement on the mixed derivative. The chain rules are a.e.; use the usual smooth approximation or the fact that gradients vanish a.e. on a level.

For the tentative fields let \(\tau=u(1+.35(1-u)),\ u=\operatorname{clip}_{[0,1]}((x-.22)/.16)\), \(z_0=.93+.03\tau\), and
\[
 \beta=\operatorname{clip}_{[0,1]}((z-.20)/(z_0-.20)),\qquad
 r=\beta^2[1+(.18+.40\beta+.30\beta^4)(1-\beta)],\qquad
 F=-\delta[2.4\tau+(1-\tau)\min(2.4,1.75+3\delta)] .
\]
Take
\[
 f=r f_L+(1-r)f_H,\quad h=r h_L+(1-r)h_H,\quad
 P=rP_L+(1-r)P_H-\eta(r)\min(s,1),\quad
 \eta=.20r(1-r)(1-.4r^5).
\]
Here \(f_H=.345+.735s,\ v_H=\min(s,2.5),\ E_H=v_H-.10v_H^2,\ h_H=1.28-.32E_H,\ P_H=.735^2s+.32^2E_H\). The low fields are
\[
 f_L=.27+.22s+.35(s-1.015)_++ .08(s-1.18)_++ .075(1-s/.7)_+,
\quad h_L=\begin{cases}1.28-.155s-.235s^2,&s\le1,\\ .89s^{-.70},&s\ge1,\end{cases}
\]
and \(P_L=P_0+D(x)\min(s,1/s)\) with
\(P_0=s[.128+.010s+.0699s^2+.034s(s-1)]\) below one and \(P_0'+.82P_0/s=f_L'^2+1.06h_L'^2+.0065\) above one, matched continuously. The effective derivative of D is \(-.08{\bf1}_{x<.30}\) after V120's compensating primitive, subject to the requisite derivative estimate on the active knot. At width \(\le.003884\), \(x\le.201\), and \(-.25\le D_*'\le0\), use \(U'=1.1(\chi-u_*)\) in V120 §2. Since \(x\ge p^3+.075(1-p^2)^{3/2}\), \(p=\max\alpha_i\le.537\) there; keeping the \(3x\) gain gives \(6p-3x\le2.63\) by monotonicity of \(6p-3p^3-.225(1-p^2)^{3/2}\) to .537. Hence the extra charges are at most \(.012K+.0066r^2\min(1,s^{-4})|\nabla s|^2\) there, taking zero above .201. The identity on the active interval does not differentiate r.

### 2. The off-axis hinge has a first moment, not just a zeroth moment

Take \(\nu=\min(s,.95),\ \rho=s\nu'/\nu\) and the nonnegative angular derivative
\[
 g(t)=
 \begin{cases}
 .33(.73)^2 ((t-.24)_+/.49)^3,& t\le.73,\\
 t^2\min(.36,.33+.30(t-.73)),&t>.73 .
 \end{cases}
\]
As in T151 the scalar cost \(J_F=\sum g(t_j)t_j(t_j-x)\le.36x(p-x)\) by dropping negative summands. For **two distinct indices** \(t=\alpha_i,y=\alpha_j\), one has \(g(\max(t,y))/\max(t,y)^3\ge g(\min(t,y))/\min(t,y)^3\). To see this take \(t\ge y\). Through .73 the ratio increases. If \(t>.73\) then \(y\le\sqrt{1-t^2}\). The ratio of \(g(y)/y^3\) to \(.33/t\) is bounded above by its value with \(y=\sqrt{1-t^2}\). On \(.73<t<\sqrt{1-.24^2}\) the sign of the derivative of \(t(1-.24/\sqrt{1-t^2})^3\) is the sign of \(y^2(y-.24)-.72 t^2\), strictly negative. At .73 monotonicity gives the desired result since \(\sqrt{1-.73^2}<.73\). Consequently
\[
 \frac{g(t)-g(y)}{t-y}\ge
 \frac{g(t)}t+\frac{g(y)}y+\max\left\{\frac{g(t)y}{t^2},\frac{g(y)t}{y^2}\right\}
\]
by comparison with the cubic through either point. At zero use limits and at nonzero ties use derivatives (no tie above .73 is possible).

In a singleton block normalized by \(\partial_i s=1\), retain T151's notation \(w=1-t^2,\ v_i=t+w\xi,\ v_{-i}=(1-t\xi)\alpha_{-i}+\epsilon\), \(\alpha_{-i}\cdot\epsilon=0\), \(Q_g=\sum\alpha_jg(\alpha_j)\), \(Q_o=Q_g-tg(t)\). Using the first term of this maximum gives
\[
 2\nu\,\frac{g(t)}{t^2}\sum_{j\ne i}\alpha_j v_j^2
 \ \ge\ G_0(1-t\xi)^2,\qquad
 G_0=\frac{2\nu g(t)a w^2}{t^2(z-at)}
\]
by Cauchy. This improvement applies even though the support trace is unweighted. Use \(G_0=0\) if taking the second alternative instead. In that case the off-axis coefficient \(\gamma\) on \(g(y)/y\) increases from 1 to \(1+t/y\).

For any upper bound \(m\) on the other \(\alpha_j\), set \(k=3m/(m-.24)\) if \(.24<m\le.73\), otherwise \(k=2\); these are lower bounds on \(yg'(y)/g(y)\) in the active region. Completing the remaining off-axis squares leaves at least \(\nu J Q_o\), with
\[
 J=2\gamma_0-\frac{(4\gamma_0+1)^2}{4(k+2\gamma_0)},\qquad
 \gamma_0=1\ \text{or}\ 1+t/m ,
\]
respectively. Indeed the corresponding one-variable infimum is that of \(k(v/y-1)^2+\rho(v/y-1)+2\gamma_0(v/y)^2\) and is nondecreasing in \(k,\gamma_0\). A common \(m\) can also be a bound on all indices. As in T151 §4, from \(z\ge z_-\), \(\lambda^2\le m_2,\ a\le a_+\), and \(m\ge p\), the guard
\[
 1-2c z_-+c^2m_2\le(m-ca_+)^2,\qquad 0\le c a_+\le .08
\]
implies \(Q_g\le m g(m)\) by comparing \(\sum(\alpha_j-ca)^2\). Indeed \(y g(y)/(y-ca)^2\) is nondecreasing, using \(y g'/g\ge2\) and \(y\ge.24\). Independent alternatives are \(Q_g\le xg(m)/m^2\) by monotonicity, and \(Q_g\le .36x\).

### 3. Mixed angular derivative

Set \(d_0\ge1+b s t/(1-b\min(st,L_{\rm clip}))\); take
\(J_0=(x<.30)\) as indicator and \(\mu=\min(1,s^{-2})\). The budget uses \(k_0=.035,\ k_1=0\) plus \(.012,.0066\) respectively on \(x\le.201\), as above. Put
\[
 \begin{split}
 A_0&=P_s-f_s^2-d_0 h_s^2-k_1 r^2\mu^2,\qquad
 H=P/s-zF-k_0-\nu Q_g,\qquad B=H+\nu g(t)/t,\\
 L&=P_z/s-2r_z(f_s f_\Delta+d_0h_s h_\Delta),\quad
 C=F_z-N,\qquad N=r_z^2(f_\Delta^2+d_0h_\Delta^2),\\
 f_\Delta&=(f_L-f_H)/s,\qquad h_\Delta=(h_L-h_H)/s,\qquad
 X=3\beta z_0',\\
 E&=.24r\mu J_0+XL,\qquad R=2XN+3F_x,\qquad D_x=-X^2N .
 \end{split}
\]
The three \(x\)-motion coefficients use \(r_x=-\beta z_0' r_z\). In particular, if \(z<z_0\) then \(F_x=-z_0'F_z-\tau'\delta[2.4-\min(2.4,1.75+3\delta)]\). For \(z\ge z_0\) take \(r_z=0,F_z=F_x=0\). Direct expansion in the singleton block gives the lower form
\[
 \mathcal A-\mathcal B\xi+\mathcal D\xi^2+\mathcal F|\epsilon|^2
 + L l + C l^2-E d+Rld+D_xd^2,\tag{158.1}
\]
\[
 \begin{split}
 \mathcal A&=A_0+2wB+\nu JQ_o+G_0,\qquad
 \mathcal B=4Bwt-\rho\nu w g(t)+2tG_0,\qquad
 \mathcal D=w(H+w\nu g'(t)+2t^2B)+t^2G_0,\qquad
 \mathcal F=H+2B,\\
 l&=s\partial_i z=(a-zt)\xi+T\cdot\epsilon,\qquad
 d=s\partial_i x/3=t(t-x)\xi+D_\perp\cdot\epsilon.
 \end{split}
\]
The last vectors satisfy (151.2), including \(T\cdot D_\perp\le0\). All-distinct triples only need \(H\ge0\).

### 4. One-dimensional support dual, even with a moving cutoff

For a fixed cell in \(s,\beta,t,x\), it suffices to check feasible lifted coefficients of (158.1), not determinants of the full high-degree polynomials. Here is an elementary scalar test. Suppose \(C>0,H>0\), let \(\omega=-D_x+R^2/(4C)\ge0,\ v=t(t-x)\), and choose any \(P_\perp\ge |D_\perp|\). Then
\[
 d^2\le (|v|+P_\perp)(|v|\xi^2+P_\perp|\epsilon|^2).
\]
Set \(\widehat D=\mathcal D-\omega(|v|+P_\perp)|v|\), \(\widehat F=\mathcal F-\omega(|v|+P_\perp)P_\perp\). If both are positive, a sufficient condition is the existence of a real c with \(E_c=E+(2c+L)R/(2C)\) satisfying
\[
 \mathcal A\ge
 \frac{[\mathcal B+2c(a-zt)+E_c v]^2}{4\widehat D}+
 \frac{(2c+L)^2}{4C}+
 \frac{4c^2 |T|^2+E_c^2 |D_\perp|^2+4cE_c T\cdot D_\perp}{4\widehat F}.
 \tag{158.2}
\]
Indeed complete \(C(l+Rd/(2C))^2\), then minorize it by its tangent of slope \(-(2c+L)\); complete the remaining squares in \(\xi,\epsilon\). If \(cE_c\ge0\) the cross term in the last numerator may be dropped. For \(z\ge z_0\) use \(c=0,E_c=E,\omega=0\) and omit the \(C\) denominator entirely. An alternate sufficient test uses \(d^2\le V(w\xi^2+|\epsilon|^2)\), \(V=\operatorname{tr}\alpha^4-x^2\), in place of the separated estimate.

The preceding formulas reduce a geometric obstruction to scalar signs. No global sign of (158.1) or (158.2), or end-to-end .20 assertion, is part of this note.