# R194. Two linked resolvents and a one-row angular test at 16/17

**Analytic reduction, not yet uniform selector signs.** Use a T133 positive effective contact on 16/17, notation and standing inputs of R192–193. Use \(17\le d=n-1\le47\) here, leaving \(d=16\) to the separate moving-frame argument. Let
\[
 \lambda=b^2,\quad a=by,\quad B=ab,\quad q_0=1-B,\quad q=s^2=\operatorname{tr}A^2,\quad Q=Eq=q_0-\Lambda,\quad
 \Lambda=\lambda\ell T,\quad V=(da^2-Q-2\Lambda)/T.
\]
Thus \(VT=V_A=E|A-a\Pi|^2\). The remaining sector has
\[
 .390<\ell<.870,\quad .25083<b<.25342,\quad .50\le y\le .98614-\ell T/1.723,
 \quad .006325<T<.353,\quad
 1/.88-\lambda\ell<V,\qquad VT+\Lambda<\min(3.62T,1.318-q_0).
\]
These are R184 (with corrected R184a), R185, R192 and R193. The choice of the *same* local T169 row 1 on the whole surface, or instead G196a as in R193, is the target; this note assumes no local supply.

## 1. Linked pressure law

Write \(M=EA,\ Z=EA^2=Eq\nu\nu^\top,\ S=E\nu\nu^\top,\ P=I-S,\ N=\|S\|_{\rm op},\ g=.477b,\ G_0=.445\).
As in R193 \(g I\preceq M\preceq G_0 I,\ M\succeq .486bP,\ Z\preceq.73M\), and \(N\le.356\) and (276.4). Set
\[
 C=M^{-1/2} ZM^{-1/2},\quad D=M-bZ,\quad L=(Z-aM)D^{-1}.
\]
Use \(C\) eigenvalues \(c_i=bv_i\), masses \(bM_{ii}\) in that basis and unnormalized sum I. Write
\[
 h=(1-\lambda v)^{-1},\ h_-=(1-.486\lambda)^{-1},\
 h_+=(1-.73 b)^{-1},\
 f=I((v-y)^2 h)/T,\quad n_1=I((v-y)^2 h^2)/T,\quad w_1=n_1-f,\quad s_1=|L|^2/T .
\]
No normalization of L and **no trace constraint on LD** is required. By similarity, exactly
\[
 \begin{aligned}
 \operatorname{tr}(LML^\top)/(bT)&=n_1,\quad
 \operatorname{tr}(LZL^\top)/T=w_1,\quad n_1\in[h_-f,h_+f],\\
 g_0=L:M&=\lambda(f-\ell)T/q_0,\quad
 c_0=L:Z/T=b(f-B\ell)/q_0.
 \end{aligned}
\]
Indeed \(L=M^{1/2}(C-aI)(I-bC)^{-1}M^{-1/2}\); use \(I(v-y)=-\Lambda\) and \(q_0h=1+\lambda(v-y)h\).

Let \(\mathcal U=Z-MP^{-1}M,\ R=\operatorname{tr}[Z-S+bS(M+bS)^{-1}S]\), and put
\[
 \eta=q_0^2(1+.465\lambda)^2,\quad
 d_0=1.75+d/16,\quad r_-=\min(.386\ell,.3993\ell-.0101),\quad
 u=\lambda T d_0(f-\ell)/\eta .
\]
We have
\[
 R>\lambda T r_-,\qquad \ell+\eta r_-< f\le h_+,\quad
 0\le \operatorname{tr}\mathcal U\le d_0R\le u.
\]
Indeed if \(R/\Lambda\le.386\), repeat R193 §2 with tail at most \(.01134(3.78)/(.0625\cdot68\ell)<.0101/\ell\), using the same four intervals and the .73 rather than .717 bound even on the last. This gives \(R/\Lambda>.52956-.13024-.0101/\ell\). Apply (193.3) and the R275 improvement of (193.2) (via S98zzv (V.2)).

The two simultaneous upper bounds on V are
\[
 \boxed{\quad \frac{\lambda f^2}{w_1}\le V
 \le (y/.477)^2\,u/T+
 \min\left\{\frac{1-(1-.486\lambda)(1-.73b) f}{.486(.73)b},
           p_- f-\frac{p_- - p_+}{h_+-h_-}(n_1-h_-f)\right\},\quad
 p_\pm=\frac{\lambda}{h_\pm-1}.\quad}                              \tag{194.1}
\]
In (193.4) the second term is bounded by the one U trace already displayed. For the first, use both the chord of R193 and the following *new measure*. Normalize the weights \(I((v-y)^2 h)/(Tf)\) to probability. Then \(I((v-y)^2/v)/T\) is f times the mean of \(\lambda/(h-1)\), whereas the first moment of h is \(n_1/f\). Use the secant and Jensen; this gives the other two inequalities. No additivity of the two upper bounds is used.

## 2. A width/variance budget, with no common eigenbasis

Define \(C_2=(G_0+g)b n_1-G_0 g s_1\). The companion to (194.1) is
\[
 \boxed{
 \begin{split}
 &\frac{b n_1}{G_0}\le s_1\le\frac{b n_1}g,\qquad
 \frac{(b n_1)^2}{s_1}\le w_1\le\frac{C_2}{1-N}+s_1 u ,\\
 &\operatorname{Var}(L:A)/T\le R_1=
 \left(\sqrt{s_1 u}+
 \sqrt{\frac{N}{1-N}\min\{w_1,C_2/(1-N)\}}\right)^2 .
 \end{split}}                                                        \tag{194.2}
\]
Indeed \(E|A-MP^{-1}\Pi|^2=\operatorname{tr}\mathcal U\). Also
\[
 (b n_1)^2/s_1\le |LM|^2/T\le C_2
\]
by Cauchy and the chord on \(M^2\). Now \(w_1=|LMP^{-1/2}|^2/T+\operatorname{tr}(L\mathcal U L^\top)/T\), giving the claimed bounds. For the last line write \(L:A=\operatorname{tr}(LA)\), fit A by \(MP^{-1}\Pi\), and apply the triangle inequality to centered scalars. The residual trace is bounded in \(L^2\) by \(\sqrt{Ts_1\operatorname{tr}\mathcal U}\). The fitted term costs at most \(\|\nu^\top LMP^{-1}\nu\|_2\le |LMP^{-1}S^{1/2}|\le |LMP^{-1/2}|\sqrt{N/(1-N)}\). This order of factors is intentional.

For any constant \(e\ge0\), put \(U=L-ea I\) and \(m_d=da^2\). We have
\[
 z_U=\operatorname{tr}(UZU^\top)/T=w_1-2eac_0+e^2a^2Q/T,
\]
\[
 |U|^2/T\le s_U=
 \min\left\{
 s_1+\frac{2e}{q_0}\left[V+\lambda\ell+
 \frac{a^2-ag}{T}-\frac{a\lambda}{G_0}(f+r_-)\right]
 +\frac{e^2(m_d+a^2)}T,\quad
 \frac{n_1-2eyg_0/T+e^2y q_0/T-
 (\sqrt{n_1-.477s_1}-ea\sqrt{\operatorname{tr}(M/b-.477I)/T})^2}{.477}
 \right\}.                                                          \tag{194.3}
\]
For the second bound use the reverse triangle inequality in the seminorm of \(M/b-.477 I\). For the first,
\[
 q_0\operatorname{tr}L=\operatorname{tr} C-na+
 b\operatorname{tr}[(C-aI)^2(I-bC)^{-1}]
 \ \ge\ \operatorname{tr}M+g+\operatorname{tr}\mathcal U/G_0-na+\lambda f T/G_0.
\]
Here \(\operatorname{tr} C=\operatorname{tr}(MP^{-1})+\operatorname{tr}(M^{-1}\mathcal U)\), and \(\operatorname{tr}(MP^{-1}S)\ge g\). Finally \(\operatorname{tr}\mathcal U\ge R\) since the positional Schur inequality gives \(MS^{-1}M+bM\preceq P\), hence \(MP^{-1}M\preceq(S^{-1}+bM^{-1})^{-1}=S-bS(M+bS)^{-1}S\). Multiplying by \(-a\) and expanding proves the claim.

## 3. One integrated row; the two free scalar multipliers

Here \(x=\operatorname{tr}\alpha^3,\ \theta=sx,\ \Gamma=A^2-\theta A,\ G=|\Gamma|^2,\ \gamma=EG/(\lambda T),\ H=(s-1)^2(s+1)\). Let \(\chi=\operatorname{clip}(x,[.25,1/\sqrt{15}]),\ S_0^2+bx S_0=1,\ \mathcal D=(1+s)(s-S_0)^2\). Use the bill
\[
 \mathcal B=\sup_{0\le v\le.040}\{2v\sqrt G-wv^2\}-.120G+
 \frac{q(x-\chi)^2}{28+8.8(s-4)_+-(1/15)/[.00288(1+s)]}+.006K+.003\mathcal D ,
\quad w=1.61+2.38(q-1)+3.80H.
\]
Thus this is the T169-1 **net** bill, after the single \(+.012G\), adjusted for the new endpoint. It does not assume the corresponding gradient or spatial supply.

For the reset in B138/B154: \(1/\sqrt{15}-.25<.0082,\ |(\chi S_0)'|<.0328\) off the active interval and at most one on it. The oscillation is \(<.032\) by the same three extrema comparison as in B154. For \(x<1/\sqrt{15}\), \(2x^{1/3}-x<1.017\), so the signed primitive gives
\(E q|\nabla(\chi S_0)|^2\le[3(.0082)(1.017)+(4/3)(.0328)^2]EK<.0266 EK\).
For \(\tau=E(s\chi S_0)/Es\), B138's ground bound with \(s^3\le1.25q+\mathcal D\) yields
\[
 E q(\chi S_0-\tau)^2\le (.0266EK+.254(.032)^2 E\mathcal D)/1.6825
 \le 2.65 E[.006K+.00012\mathcal D].
\]
Use \(1\le1.14q+4.65H\) below one and \(q(s-4)_+\le H\) above four. Thus \([28+8.8(s-4)_+]q+2.65\le31.04 q+12.4 H\).

For given \(e\ge0,\ 0\le\epsilon\le1\) put
\[
 \bar H\ge EH,\quad W=1.61-2.38(1-Q)+3.80\bar H,\qquad
 I_w=1/1.61+.77(1-Q)/1.61^2+.17\bar H,
\]
\[
 \mathfrak C=W s_U-1.50z_U-\frac{(g_0-e q_0)^2}{T I_w}
      +\epsilon^2\{31.04(R_1+g_0^2/T)+12.4\bar Hs_1\}.
\]
In fact use \(\bar H=\lambda[(\ell+r\sqrt{\ell/.935})T+y(1-\underline m)]\), \(r=\sqrt{1-k/T}\), \(\underline m=\sqrt{Q-\lambda T(\sqrt{\ell}+r/\sqrt{.935})^2/2}\), by the V117–119 identity \(EH=b^2 L-J(s,1)+B(1-Es)\), variance bound and (192.2). Define
\[
 D_1=(1-\epsilon)\sqrt{R_1},\quad z_*=\sqrt{\lambda\ell/2},\quad
 H_1=e^2\lambda\ell+D_1^2/2+\max_{0\le z\le z_*}(eD_1z-1.5e^2z^2),\quad
 H_2=\sqrt{1.98}\max_{0\le z\le z_*}(D_1z-e z^2),
\]
\[
 O=f+e(1-B\ell)-[(1-\epsilon)b\sqrt{1.98}+\epsilon(.259)-a]\ b(f-\ell)/q_0 .
\]
Then for any \(t\ge0,\ t b\sqrt{T s_U}\le.040\), the following is a sufficient **scalar** condition for \(E\mathcal B\ge.2401\Lambda\):
\[
 2t\left[O-H_2-\sqrt{J H_1}\right]
   -t^2\mathfrak C-.120\gamma\ge.2401\ell,                            \tag{194.4}
\]
where \(J\ge J(\theta,\theta)/(\lambda T)\), for example
\[
 J=\left(\sqrt{\tfrac{2}{1.6825}[1.915(1-r^2)-3.2\gamma+.222(\ell+r\sqrt{\ell/.935})]}+.38r/\sqrt{.935}\right)^2
\]
or its Young bound with any positive parameter. As before \(0\le\gamma\le.62\), and \(1-B\ell\le\sqrt{V\gamma}+b\sqrt{\ell J}\) by (192.2).

To see this put \(Y=L:A,\ \mu=E\theta,\ p=a\,{\rm(position)}\cdot\nu\). Exactly,
\[
 E\Gamma:U+\epsilon E[(\theta-\tau)Y]=Tc_0+e b(T-B\ell T)-[(1-\epsilon)\mu+\epsilon\tau]g_0
 -(1-\epsilon)\operatorname{Cov}(\theta,Y)-e E[\theta(q-p+B)] .
\]
The first three terms divided by \(bT\) are at least O by \(E\theta^2\le1.98\lambda\) (S98zzt) and \(\tau\le .259\). Apply the direct sum of G171 to the last two terms centered, with \(z=\sqrt{\operatorname{Var}p/T}\le z_*\) and \((1-\epsilon)|\operatorname{Cov}(p,Y)|/T\le D_1 z\). The derivation there uses only \(EY\) after exact centering, so requires **no** \(L:D=0\). The cost divided by \(bT\) is at most \(\sqrt{JH_1}+H_2\).

Finally apply the Legendre test at amplitude \(bt\) to the projection of U (symmetric, tangential and orthogonal to \(\alpha\)) and longitudinal scalar \(\epsilon L:\alpha\). By T169-1 and T170 §2, \(w\ge1.50q,\ E(q/w)\le I_w\), so the angular cost divided by T is at most \(W s_U-1.50 z_U-(g_0-e q_0)^2/(T I_w)\) since \(E(q\nu\nu^\top)=Z\) and \(E(U:A)=g_0-e q_0\). The longitudinal and reset costs divided by T are at most the last term of \(\mathfrak C\), by the reset calculation. This proves the criterion.

**Remaining numerical question.** No full-domain sign is claimed. For a uniform proof one may remove \(d,V\) using the upper bounds above, \(N\) by R276 and \(\gamma\) by the single quadratic-root maximization after Young in J. The continuous variables are then \((T,\ell,y,f,n_1,s_1,r)\), with b enclosed by its narrow interval. Diagnostic samples suggest positive signs, but a geometric proof or interval inequalities are still needed. The alternatives (193.1) and (194.4) are used disjunctively, not added.
