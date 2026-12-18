# T140. All-radii real-angle rebate up to x=.20

Use the hypotheses and notation of Reflections R162 and Variations V97. In particular \(0\le b\le.065,\ C\ge.56,\ 0\le\gamma\le1.06 b,\ s>0,\ \alpha_i\ge0,\ \sum\alpha_i^2=1,\ x=\sum\alpha_i^3,\ V=\sum\alpha_i^4-x^2,\ G=s^4 V\). For \(\psi(z)=(1+z)_+e^{-z}\), compare
\[
 Y_\alpha=\int_{\mathbb R}(C+\gamma\,\operatorname{sgn}(t)/2)
 e^{-bt-t^2/2}\prod_i\psi(s\alpha_i t)\,dt
\]
to \(Y_x\) with product replaced by \(\psi(sxt)^{1/x^2}\). This comparison uses the **real angle x**, without subtracting a discrete interpolation price. Then
\[
 4(Y_x-Y_\alpha)\ge c\,\mathcal B_\theta(s)G,\qquad
 \mathcal B_\theta(s)=
 \begin{cases}
 (2/(1+s^2))^{5/2}&s\le1,\\
 s^{-5}\exp(\theta(1-s^{-2}))&s\ge1 ,
 \end{cases}
\]
for \((c,\theta)=(.655,.80)\) if \(x\le.20\), and \((.698,1.08)\) if \(x\le.15\). One can use this directly on \(.10<x\le.20\) when the stationary reference is a real-angle comparison, with T139's secant reserve there. This does not give a spatial sign or prove an angular cap.

## 1. Modified entropy test

For \(V=0\) the lists coincide after removing zeroes. Otherwise let r be the mean angle under weights \(\alpha_i^2(\alpha_i-x)^2/V\); then \(V\le xr,\ r\le x^{1/3}<.585\), by Cauchy and the largest entry. Put
\[
 u=1/s,\quad \tau=2/(1+u^2),\quad Z=2.84,\quad p=.8xz,\quad y=.8rz,
 \quad B_\pm=(1\pm p)^2(1\pm y)_+,\quad \ell=Vz^4/4 .
\]
In R162 §1 restrict \(z=s|t|\) to \([0,Z]\). Comparing the log products under the new weights and then under \(4v^3\,dv\) gives a log loss at least \(\ell/B_\pm\), with infinite loss at a cutoff. Hence the relative loss in the products is at least \(\ell/(B_\pm+\omega\ell)\), with
\[
 \omega=1-.33\,{\bf1}_{z\le1.75}.
\]
Indeed \(v/(1-e^{-v})\le1+v\) on the whole positive line, while below the indicated cutoff
\[
 v=\ell/B_\pm\le\frac{.077\cdot1.75^4}{4\cdot.72^2(1-.819)}<1.93
\]
since \(V\le x^{4/3}-x^2<.077\). Use \(v/(1-e^{-v})\le1+v/2+v^2/12\). Outside \([0,Z]\) the comparison is nonnegative by log Jensen. Taking \(h=\gamma/(2C),\ \xi=-\frac12\log(1-h^2)\le.46 b^2,\ \eta=\operatorname{atanh}(h)/b\in[0,.95]\) (zero for \(b=0\)), we obtain
\[
 \frac{4(Y_x-Y_\alpha)}{G}\ge C\Gamma(5/2)s^{-5}
 \int_0^Z e^{z^2(1-u^2)/2}\mathcal H(z)\,d\mu(z),\qquad
 d\mu=2z^4e^{-z^2}dz/\Gamma(5/2),
\]
\[
 \mathcal H=\tfrac12\sum_\pm\frac{e^{-D-\xi\pm T}}{B_\pm+\omega\ell},
\quad D=\frac{-\log(1-x^2z^2)-x^2z^2}{2x^2},\quad
 T=\frac{\operatorname{atanh}(xz)-xz}{x^2}+b(\eta-uz).
\]

Take \(k=1.65,\ a=.15,\ l=kxz,\ A=axz^3,\ v=(D+\xi)/2\). We have \(l<1,\ A<.69,\ xz\le.568\). Apply the square lower bound and entropy dual of R162 §2:
\[
 \mathcal H\ge 2-2v+(A-l)T+2lAv-A^2-\tfrac14 A^4-\tfrac12 l A^3
        -\tfrac12\sum_\pm (1\mp l)^2(B_\pm+\omega\ell).
\]
Here the exponents are tested at slopes \(1\pm A\), not assuming \(2A=xz^3/3\). In the two Taylor remainders use
\[
 0\le D-x^2z^4/4\le.227 x^4z^6,\qquad
 .2x^3z^5\le T-b(\eta-uz)-xz^3/3\le.269 x^3z^5
\]
by keeping the first term beyond the displayed power and bounding subsequent terms by the geometric series with ratio \(.568^2\). To replace \((1-y)_+\) by \(1-y\), subtract at most \(2.61xr(z-2.13)_+\): the ratio \((.8rz-1)_+/r^4\) increases for \(r\le.585,\ z\le Z\) since \(2.4\cdot.585 Z<4\), \(x\ge r^3\), and \((1+l)(1-p)\le1+(k-.8)^2/(3.2k)\).

Write \(X=.20^2\) or \(X=.15^2\) according to the claimed range. Expansion as in R162 gives
\[
 \mathcal H\ge1-.46 b^2+xbL_1+x^2L_2+x^4L_4+xr Q,
\]
\[
 \begin{split}
 L_1&=(a z^3-kz)(\eta-uz),\\
 L_2&=(3.2k-.64-k^2)z^2-(.25+k/3)z^4+(a/3-a^2)z^6,\\
 L_4&=-.64k^2z^4-(.227+.269k)z^6+(a/5+ka/4)z^8-ka^3z^{10}/2-a^4z^{12}/4,\\
 Q&=(1.6k-1.28)z^2+(1.024k-1.28k^2)X z^4
        -\omega(1+k^2 X z^2)z^4/4-2.61(z-2.13)_+ .
 \end{split}
\]
Only negative coefficients of Q were replaced by the corresponding x ceiling.

## 2. Moment proof

Use brackets \([g]=\int_0^Z g(z)d\mu(z)\). Rounded elementary bounds for all \(u\ge0\) are
\[
\begin{array}{c|rrrrrr}
 &1&L_1&L_2&L_4&Q(.20^2)&Q(.15^2)\\\hline
 [\cdot]\ \ge&.9935&-1.712&-.938&-25.12&-.061&0\\
 [z^2\cdot]\ \ge&2.44&-4.465&-7&-106.6&-4.11&-1.13
\end{array}
\]
For independent checks the \(L_1\) coefficients of u before minimization exceed 2.79 and 8.40 respectively. The two \(Q(.20^2)\) entries before rounding are \(-.057725,-4.09952\), and \(Q(.15^2)\) gives \(.58366,-1.1261\). All entries need only the moments \(m_j(h)=\int_0^h z^j d\mu\) at \(h=1.75,2.13,2.84\), \(0\le j\le14\); use
\[
 m_j(h)=\frac2{\Gamma(5/2)}\sum_{i=0}^\infty\frac{(-1)^i h^{j+5+2i}}{i!(j+5+2i)}.
\]
Adjacent truncations at 54 and 55, \(1.7724538509<\sqrt\pi<1.7724538510\), suffice. The \(L_4\) and Q signs do not require any assumption on the sign of the untruncated test polynomial.

If \(u\ge1\), scale \(z\) by \(\sqrt{\tau}\), restrict to \(z\le Z\sqrt\tau\) and remove the prefactor \(\tau^{5/2}\). The first row remains a lower bound for \([\mathcal H(\sqrt\tau\,z)]\) after inserting the coefficients. Indeed \([L_1(\sqrt\tau\,z)]\ge0\) by \(u\sqrt\tau\ge1\), since the bracket divided by \(\sqrt\tau\) is at least
\(.95(.649\tau-2.451)+4.026-1.229\tau\). For \(L_2\) the scaled cubic in \(\tau\) is concave by its coefficients \(4.6789\ldots,-6.5506\ldots,.9351\ldots\); for \(L_4\) it decreases since the positive coefficient of \(\tau^4\) is below 15.08 and that of \(\tau^3\) is less than \(-22.81\). In Q replace the scaled hinge and \(\omega\) by the unscaled ones. The non-hinge part is then concave in \(\tau\), so its minimum is at an endpoint. For \(X=.04\) even the endpoint zero in this argument gives \(-.06003\) or better; for \(X=.0225\) one needs to keep a factor \(\tau\) on the hinge. This holds since for \(z\le Z<4.26\), \((\sqrt\tau z-2.13)_+\le\tau(z-2.13)_+\). The same reasoning works for either X. Thus the integral after scaling and restriction is at least .884 or .940, respectively.

If \(0\le u\le1\), write \(v=1-u^2\). The unscaled rows give
\[
 [\mathcal H]\ge.884,\quad [z^2\mathcal H]\ge1.445
 \quad\text{or}\quad
 [\mathcal H]\ge.940,\quad [z^2\mathcal H]\ge2.089 ,
\]
respectively. Jensen on the positive function \(\mathcal H\) yields at least \(m\exp(cv/m)\) for \(m=[\mathcal H]\), with \(c=.7225\) or \(1.0445\). This expression is increasing in \(m\ge cv\), so in the first case use \(m=.884\), and in the second case use \(m=.940\) for \(v\le.89\). For \(v\ge.89\) in the second case the universal lower bound \(1.0445ve\) is \(>.940\exp(1.08v)\), by concavity of \(\log v-1.08v\) and the endpoint checks. Finally \(.56\Gamma(5/2)>.744\); this proves both claims, including their overlap at \(s=1\).