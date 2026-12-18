# R146. Effective exclusion of the adverse orientation at every late prescribed knot

This uses T114, S98q, and the S98r signed-trace observation, with a different smooth radial multiplier. There is **no positive lower bound on the chamber pressure** in the analytic estimate. Put \(c=\pi^{-1/2}\).

**Statement.** Use the drift, ordinary even stability, regularity/cutoff, and normal sweep and planar inputs of S98q and T114. In ambient dimension \(d+1\), let
\[
 \begin{gathered}
 0<\lambda\le10^{-16},\qquad 1\le\sqrt d\,\lambda<2.64,\qquad
 0<b\le1.01\lambda,\qquad H=u+b,\quad Eu\ge0,\\
 \gamma(\Omega)=1/2+\delta,\qquad
 |\sqrt\pi\,\delta+\lambda/3|\le10^{-6}\lambda,\qquad
 \sqrt\pi P\le1-\lambda^2/6+10^{-6}\lambda^2 .
 \end{gathered}                                                        \tag{146.1}
\]
Then no such chamber exists.

In particular, at any prescribed-dimensional B058 maximizing knot
\(m=\tau_{k,k+1},\ k\ge10^{32},\ N\ge k+1\), the minimizing smaller chamber cannot have \(H=u+b,\ b>0,\ Eu>0\). Indeed \(d=N-1,\lambda=k^{-1/2}\), and R145 gives \(d<6.93 k\). By B058, \(b\le b_k(m)\le\lambda+.413\lambda^3\); no pressure lower estimate or use of the next arc is needed. By S98s §1, in its notation
\(B(\lambda)\le \sqrt\pi(m-.5)\le B(\lambda)+.2\lambda^3\);
\(B'=A\beta\) there implies \(|B'(\lambda)-1/3|\le .1\lambda^2\).
Also \(\sqrt\pi P\le D(\lambda,\sqrt\pi(m-.5))\le A(\lambda)\le e^{-\lambda^2/6+\lambda^6/45}\) by \(L\ge1/3-2\lambda^4/15\).
This verifies all of (146.1), equally for a zero maximum with the same contact inequalities. No claim on a surviving convex core follows here.

Write E for Gaussian perimeter probability. Use T114's notation \(s=|A|,\ q=s^2,\ \alpha_i=\kappa_i/s,\ p_3=\sum\kappa_i^3,\ a=\sum\alpha_i^3,\ K=|\nabla A|^2-|\nabla s|^2\), and put
\[
 m=Es,\quad Q_0=Eq,\quad X=1-Q_0,\quad V=\operatorname{Var}s,\quad
 G=E(s-1)^2(s+1),\quad J=Es^3,\quad Z=E q\sum\alpha_i^4,
 \quad B=|X|+V+Z+\lambda^2 .
\]
At \(s=0\) assign any unit vector of \(\alpha_i\); all weighted formulae are unchanged there. The letter m now denotes the norm mean, not the mass.

## 1. A quadratic warm start

First use S98q §§1–3, specifically (q.3), \(|X|\le2\cdot10^{11}\lambda,\ G\le3\cdot10^{11}\lambda,\ EK\le30\lambda,\ J\le2\). We will prove
\[
 B\le10^{-16},\qquad G\le1600B,\qquad EK\le2000B .                    \tag{146.2}
\]
The latter two are S98q §1. Here are the quantitative improvements for the first.

Write \(Y_\alpha(s,b)\) and \(Y=\sum\alpha_i^2Y_{\alpha_i}\) as in T114 §3 (signed pressure), \(L(s)=\sqrt{2/(1+s^2)}\). Then
\[
 Y_\alpha(s,0)\le L(s)-.011\alpha^2+15(s-1)^2.
\]
Indeed in the S98q §4 Hellinger representation with signed \(z=\alpha/\sqrt2\), let \(U=\sqrt{G_z}-\sqrt{G_0}\), \(R_s(w)=s^{-1}e^{-w^2/(4s^2)}\) and use \(dw/\sqrt{2\pi}\). Then
\[
 Y_\alpha(s,0)-L(s)=\tfrac12(J_z-1)-\tfrac12\|U\|_2^2+
                   \langle U,R_s-R_1\rangle.
\]
S98q gives \(\|U\|_2^2\ge\alpha^2/12,\ J_z-1\le.0435\alpha^2\), while \(\|R_s'\|_2^2=3/(4s^3)\le6\) for \(s\ge1/2\); spend \(.1\|U\|_2^2\) on the cross term. Below \(1/2\) the trivial bound \(\sqrt2\) suffices. As \(EY\ge(c+b\delta)/P\ge1-4\lambda^2,\ EL\le1+X/4+3G\) and \(|Y_\alpha(s,b)-Y_\alpha(s,0)|\le4b\), this gives \(E\sum\alpha_i^4\le5\cdot10^{14}\lambda\), whence \(Z\le4 E\sum\alpha_i^4+4G\le.201\).

Use \(N_0=(q-\sqrt{\operatorname{tr} A^4})^{1/2},\ m_0=EN_0,\ w=N_0-m_0\) from S98q §3. Then \(m_0^2\ge Q_0-\sqrt{Q_0 Z}-7EK>.5\). Introduce
\[
 D=\lambda(\sqrt Z+\sqrt G+10\lambda).
\]
Since \(G\le3\cdot10^{-5},\ E|p_3|\le4\sqrt Z+4G\), S98q's (q.3) and its refinements give
\[
 \begin{split}
 Q_2+EK&\le bE|p_3|+23\lambda\sqrt G+227\lambda^2\le25D,\\
 G=X+J-m&\le X+13\lambda\sqrt G+317\lambda^2+
                     \sqrt{25D(X+50\lambda^2)}\le 1.5X+50D .
 \end{split}
\]
Here \(\sqrt{25Dt}\le t/2+12.5D\). Next \(E(1+q)w^2\le7 EK\le175D\), and the scalar drift calculation of S98q §3 gives \(E(1-q)N_0^2\le2EK+b E|p_3|\). Hence
\[
 m_0^2 X\le240D+2m_0\sqrt{350GD}
\]
by Cauchy and \((1-q)^2/(1+q)\le2(s-1)^2\).
Thus \(G\le770D+\sqrt{6300GD}\), so \(G\le8000D,\ |X|\le6000D\) (use \(X\ge-50\lambda^2\) also).

Now the tilt in the Hellinger calculation costs at most \(100D\) in mean. In detail the linear term is \(b\kappa B_1(s)\) up to \(100 b\kappa^2\), where \(\kappa=\alpha s,\ |B_1|\le3\); see §4. The quadratic remainder is at most \(10b^2\) by the unit bound on the spectral factor and Gaussian second moments. Since \(E\sum\alpha_i^2\kappa_i^2=Z\le .201\) this implies the stated bound. Thus \(E\sum\alpha_i^4\le1.33\cdot10^7D\) (use \(X/4+18G+100D+4\lambda^2\) divided by .011), whence \(Z\le5.4\cdot10^7D\). Consequently \(D\le6\cdot10^7\lambda^2,\ B\le3.3\cdot10^{15}\lambda^2\). This proves (146.2).

## 2. Improving the cost of removing the largest curvatures

Use T114 §4 in absolute magnitude order, \(w_i=(1-(i-1)/120)_+\),
\[
 M^2=\sum w_i\kappa_i^2,\quad N^2=q-M^2,\quad
 J_M=EM^3,\quad c_0=EM,\quad \omega=\operatorname{Var}M .
\]
Write \(\mathcal E\ge0\) for the convex norm defect in \(\mathscr D(M^2/2)\) there. The two estimates needed are
\[
 c_0\le3.34B^{1/4}\le.000334,\qquad
 \omega\le10^{-6}B,\qquad \int\mathcal E\le2\cdot10^{-6}B.                  \tag{146.3}
\]
Also \(D_0=|\nabla A|^2-|\nabla M|^2\ge2.90|\nabla N|^2\), with only 120 rather than \(10^7\) ranks used. Indeed in T114's dual norm bound write
\[
 3-|p|^2-2p_j^2=(1-|p|^2)+2(1-p_j^2).
\]
Split the square by Cauchy with these denominators. The result is at most
\((1+2l_j^2/(1-p_j^2))/3\), using \((p\cdot l)^2\le(1-|p|^2)(1-|l|^2)\). For \(j>1,\ p_j^2\le1/j,\ l_j^2\le 2(j-1)/(120j)\) by retaining the first j terms for \(j\le121\), or the first 121 terms and the fully weighted remainder to j for \(j>121\). For \(j=1,\ l_1=0\), and the quotient is taken to be zero. Thus the bound is \((1+4/120)/3\), as claimed. For this derivative estimate use ordered weights at ties, since tied ordered magnitudes have equal derivatives almost everywhere on the tie set. The drift defect uses the block-averaged weights as in T114.

By \(M^4\le120\operatorname{tr} A^4,\ EM^2\le\sqrt{120Q_0 Z}\), giving the \(c_0\) bound. Splitting at \(s=2\) gives \(J_M\le(480 Z)^{3/4}+4G\le104 B^{3/4}\). Also \(E|p_3|\le5\sqrt B\). The S98r §1 centered test \(M-(c_0/m)s\) yields
\[
 \begin{split}
 2E(M-c_0s/m)^2+\int\mathcal E
 &\le 2(c_0/m)EK+b[J_M+(2c_0/m+c_0^2/m^2)E|p_3|]\\
 &\le14000 B^{5/4}.
 \end{split}
\]
Hence initially \(\omega\le15000B^{5/4}\).

We refine by the angular frame \(\Psi=xx^\top/t\) of S98q, energy \(e\). Its moment estimate also gives \(\|e-2\|_6\le20\lambda\): in the same radial identity use \(F(z)=(z-1)^5\); for \(L_6=\|z-1\|_6,\ \ell=1/\sqrt d\) this gives
\(L_6^2\le b\ell\sqrt{1+L_6}L_6+2\ell^2(1+L_6)L_6+10\ell^2(1+L_6)^2\), so \(L_6\le5\lambda\).
Use \(|E(e-2)|\le17\lambda^2,\ \|e-2\|_2\le13\lambda,\ E|M-c_0|^3\le145B^{3/4}\). Thus
\[
 E(e-2)M^2\le17c_0^2\lambda^2+26c_0\lambda\sqrt\omega+
       20\lambda\sqrt\omega(145B^{3/4})^{1/3}
      \le 30000\lambda B^{7/8}.
\]
For the last term use Hölder on \((e-2)(M-c_0)^2\). Write \(Q_M=Q((M\Psi)^\circ)\) for the ordinary stability form with centered test. Exactly as in (q.3), or T114 (6),
\[
 0\le Q_M,\qquad Q_M+\int\mathcal E
 \le bJ_M+E(e-2)M^2+16\ell^2\sqrt{EM^2}\,(c_0+J^{2/3}J_M^{1/3}).
\]
The final term is the centering cost by S98q. Since \(B\ge\lambda^2,\ \lambda\le10^{-16}\), the entire RHS is \(\le 2\cdot10^{-6} B\). For the mixed test, retain the powers of B:
\[
 Q_M+\int\mathcal E\le106\lambda B^{3/4}
                       +30000\lambda B^{7/8}+1000\lambda^2 B^{1/2}.
\]
Here and below cutoffs, limiting index forms, and the same tie-averaged subgradient for both norms are as in T114 §§2,4 and S98r. No fourth curvature moment is used.

The mixed angular test gives
\[
 |E(q-1)M|\le17c_0\lambda^2+13\lambda\sqrt\omega+
                  110\lambda^2 B^{1/4}+\sqrt{51B Q_M}.
\]
Indeed the mixed centering bound of (q.3) here is
\[
 2\ell^2(c_0+J^{2/3}J_M^{1/3})+
 8\ell^2\sqrt{EM^2}(1+Q_0)+2\ell^2 c_0(1+Q_0)
 \le110\lambda^2 B^{1/4}.
\]
The last term uses \(|E\Psi:E(M\Psi)|\le c_0\|E\Psi\|_{\rm op}\). Thus \(2c_0|E(q-1)M|\le 3\cdot10^{-7}B\), by retaining the powers of B above; e.g. the last term after multiplication is bounded by
\(48B[11\lambda^{1/2}B^{1/8}+174\lambda^{1/2}B^{3/16}+32\lambda]\).
Finally the centered scalar test from T114 (6) yields
\[
 2\omega+\int\mathcal E\le b J_M+2c_0 E(q-1)M+c_0^2X.
\]
As \(bJ_M\le106\sqrt\lambda B\), this proves (146.3).

## 3. A logarithmic radial multiplier with no singular cutoff

Define \(F(s)=2s^2/(1+s^2)\), and define G's companion \(f\) by \(f(1)=0\) and
\[
 f'(s)=\frac{2.9+.9s}{\sqrt{1.9}(1+s^2)}\quad(1/5<s<4),
 \qquad f'=0\quad\text{elsewhere}.
\]
From the drift of \(N^2/2\) in T114, integrate \(\mathscr D\log(1+N^2)\) and apply stability on \(f(N)-E f(N)\). The differentiating terms are at least \(|\nabla f(N)|^2\), since
\[
 \frac{2D_0}{1+N^2}-\frac{4N^2|\nabla N|^2}{(1+N^2)^2}
 \ge\frac{2(2.9+.9N^2)}{(1+N^2)^2}|\nabla N|^2
 \ge|\nabla f(N)|^2 .
\]
The last inequality is Cauchy. This use of the logarithm needs no \(s\)-tail moment beyond S98q: its gradient has finite energy by \(|\nabla N|^2\le C K\), the reaction terms are integrable, and the positive derivative measure is retained by Fatou on exhaustion. Thus
\[
 E[(1-q)F(N)+(1+q)(f(N)-Ef(N))^2]+b A_0\le10^{-5}B,\qquad A_0=Eqa.      \tag{146.4}
\]
Indeed \(\int 2\,d\mathcal E/(1+N^2)\le 4\cdot10^{-6} B\); and
\[
 \left|\frac{2\sum(1-w_i)\kappa_i^3}{1+N^2}-qa\right|
 \le 4M^3+(s-1)^2 .
\]
Use \(\sum(1-w_i)|\kappa_i|^3\le MN^2\) when changing denominator to \(1+s^2\), restore the omitted terms at cost \(2M^3\), and use \(2/(1+s^2)-1/s=-(s-1)^2/[s(1+s^2)]\).

Here is a scalar inequality with slack:
\[
 (1-q)F(s)+(1+q)f(s)^2\ge4[L(s)-1]+.10(s-1)^2 .                   \tag{146.5}
\]
At \(s=1/5\), \(f<-1.44\), and at \(s=4,\ f>1.8\), giving the outer ranges immediately. On the active interval put \(z=(s-1)/(s+1)\). Then
\[
 \sqrt{1.9} f=2.9\arctan z+.9(\operatorname{arctanh}z+\operatorname{arctanh}z^2).
\]
For \(z\ne0\), \(\sqrt{1.9} f/z\) is at least
\(3.8-\tfrac23 z^2+.9z[1+{\bf1}_{z<0}\,z^4/(3(1-z^4))]\), a positive number, by the series. Also \(L\le(1-z)(1-z^2/2+3z^4/8)\). The resulting two polynomial signs are small: substitute these bounds into left minus right, multiply by \((1-z)^2(1+z^2)/z^2\), also by \((1-z^4)^2\) when negative. In \(|z|\in[0,2/3]\) the degrees are 8 and 16 with Bernstein minima respectively \(.8\) and \(>.409\). To reproduce, for coefficients \(a_j\) in \(|z|\) the coefficient at i is \(\sum_{j=0}^i a_j(2/3)^j\binom i j/\binom n j\) at the indicated degree n. All inputs are rational.

We detail the replacement of N by s. For \(g=F,f\), set \(g_*=g(\sqrt{1-c_0^2})-g(1)\),
\(e_g=g(N)-g(s)-g_*\). Then \(|g_*|\le2c_0^2\), and
\[
 (1+q)|e_g|\le12|M^2-c_0^2|+
 \begin{cases}
 100 c_0^2 |s-1|,&.5\le s\le1.5,\\
 8 c_0^2(1+q),&\text{otherwise}.
 \end{cases}                                                        \tag{146.6}
\]
In fact \(y\mapsto \tilde g(y)=g(\sqrt{y_+})\) has derivative bounded by \(6/(1+y_+)\), with second derivative at most 10 in absolute value on \([.249,2.25]\), by the displayed forms. So changing \(q-M^2\) to \(q-c_0^2\) costs the first term for \(M^2\le(1+q)/2\), and otherwise use the total oscillation \(<4\). Compare \(\tilde g(q-c_0^2)-\tilde g(q)\) with its value at 1 by the second derivative in the central range; outside use the first derivative.

For completeness \(|f|\le2,\ |f(s)|\le2.2|s-1|\), \(E(s-1)^2\le1.001 B\). Thus each of
\[
 E|1-q|\, |e_F|,\qquad E(1+q)|f(s)|\, |e_f|
\]
is less than \(.00010B\). For the first terms of (146.6) use \(|M^2-c_0^2|\le(M-c_0)^2+2c_0|M-c_0|\) and \(|1-q|/(1+q)\le2|s-1|\); the costs are at most \(24\omega+54c_0\sqrt{\omega B}\). For the second terms the costs are at most \(225c_0^2B\) by \(1+q\le13(s-1)^2\) off the central range. Also \(E(1+q)|e_f|\le .00003\sqrt B\) by (146.6). Both \(|Ef(s)|\) and \(|E(1+q)f(s)|\) are at most \(100B\) by linear expansion at 1 with \(|m-1|\le B\) and quadratic remainder (differentiate on \([.5,1.5]\), use the uniform bound outside). Consequently centering \(f(N)-g_*\) with \(g=f\) costs at most \(2(.00003\sqrt B+100 B)^2\) in the lower bound; no quadratic error from \(e_f^2\) is needed. The constant \(F_*\) costs \(2c_0^2 |X|\). Combining (146.4)–(146.6) gives
\[
 4E[L(s)-1]+.10 V+b A_0\le .0004 B.                                \tag{146.7}
\]

## 4. Uniform signed scalar comparison without a tiny rectangle

For \(\kappa=s\alpha\), direct expansion gives
\[
 \begin{split}
 Y_\alpha(s,b)&=L(s)+\kappa^2 A(s)+ b\kappa B_1(s)+b^2 C(s)+r,\\
 A(s)&=\frac{\sqrt2 s^2(s^2-9)}{12(1+s^2)^{7/2}},\quad
 B_1(s)=\frac{\sqrt2 s^2}{(1+s^2)^{5/2}}-\frac{2s^2}{3(1+s^2)^2},
 \quad C(s)=\frac1{\sqrt2(1+s^2)^{3/2}}-\frac1{1+s^2},\\
 |r|&\le\min(180\kappa^4,20\kappa^2)+
                   1000(b+b^2)\kappa^2+100 b^3 .                      \tag{146.8}
 \end{split}
\]
For the coefficient of b alone, its error relative to \(\kappa B_1\) is at most \(100\kappa^2\).

Here are explicit derivative checks. Let \(t\) be the normal integration variable, \(w=st,\ y=\kappa t\). The spectral factor \(g=\psi(y)^{1/\alpha^2}\) is
\(\exp[-w^2 I(y)]\), \(I(y)=\int_0^1 r/(1+ry)\,dr\) when \(y>-1\); zero past the cut. Work at fixed w and split into even and odd parts in y. Then
\[
 \begin{split}
 g_e &=e^{-w^2/2}(1+[-w^2/4+w^4/18]y^2)+r_e,\quad
 |r_e|\le\min(42y^4,\,1+.31 y^2),\\
 g_o &=e^{-w^2/2} w^2 y/3+r_o,\qquad
 |r_o|\le8y^2,\qquad |g_e-e^{-w^2/2}|\le 7y^2 .
 \end{split}
\]
For \(|y|\le.4\) take \(d_i=(.6)^{-i-1}/(i+2)\) bounding \(|I^{(i)}|/i!\), and \(m_i=(2.8i/e)^i\) bounding \(w^{2i}e^{-w^2 I}\). The fourth derivative of g divided by \(4!\) is bounded by
\[
 d_4 m_1+(d_1d_3+d_2^2/2)m_2+d_1^2d_2m_3/2+d_1^4m_4/24<35.
\]
The second derivative divided by two is bounded by \(d_2 m_1+d_1^2m_2/2<4\). Outside use the unit bound, with quadratic coefficient at most .31 and linear coefficient at most .25 in absolute value. Multiply by \(e^{-t^2/2}(c-\tfrac b2\operatorname{sgn}t)e^{bt}\), retaining through quadratic order in b. Its integrated absolute cubic remainder is at most \(100 b^3\) by elementary Gaussian moments with \(b\le.01\); the other errors follow by the same moments at zero tilt. In particular the untilted remainder is at most \(\min(42\cdot3\sqrt2\kappa^4,\sqrt2(1+.31\kappa^2))\), which yields (146.8).

At \(s=1,\ (A,B_1,C)=(-1/12,1/12,-1/4)\).
The elementary bounds \(|B_1(s)-s/12|,\ |C(s)+1/4|\le10|s-1|\) follow by differentiation. Moreover
\[
 A(s)+1/12\le.35\min\{|s-1|,1\}.
\]
Indeed \(A'=-\sqrt2 s(3s^4-49s^2+18)/(12(1+s^2)^{9/2})\) is at most .34 by the middle monomial, and at least \(-.2\) for \(.5\le s\le1\). Below .5 use \(A\le0\); for \(s\ge2\) the coefficient itself is less than .12.

Average (146.8) with weights \(\alpha_i^2\) and E. On \(M\le2c_0\), all \(|\kappa_i|\le M\), so the first error costs \(720c_0^2 Z\); otherwise it costs at most \(80\omega\) since \(E[M^2;M>2c_0]\le4\omega\). The A error costs \(.35(2.01c_0\sqrt{ZB}+4\omega)\) by Cauchy and the same split. The other errors cost \(<10^{-9}B\) by \(E\sum\alpha_i^2\kappa_i^2=Z\). In particular
\[
 EY\le E L(s)-Z/12+b A_0/12-b^2/4+.0005 B.                          \tag{146.9}
\]

## 5. Closure using the signed trace

T114's normal sweep and (146.1) give
\[
 EY\ge(c+b\delta)/P\ge1+\lambda^2/6-b\lambda/3-.00001\lambda^2.
\]
Combine with (146.7),(146.9), absorb \(b^2|X|/3\), and put
\[
 D_*=E q\sum\alpha_i^2(\alpha_i+b)^2,\qquad
 \mathcal H=.10 V+\tfrac23(\lambda-b)^2+\tfrac13 D_*\le .0025 B .
\]
But \(D_*\ge E(s+bH)^2/d\ge m^2/d>.14\lambda^2\), by Cauchy on the **signed** trace and \(EH=Eu+b\ge0\). Hence \(\lambda^2\le22\mathcal H,\ V\le10\mathcal H\) and \(Z\le(\sqrt{D_*}+b\sqrt{Q_0})^2\le43\mathcal H\). Finally
\[
 X\le4E[L-1]\le X+1.8[V+(m-1)^2]
\]
by convexity in q and the V43 scalar parabola. The upper estimate (146.7) and the lower one from (146.9) and the sweep yield \(|X|\le40\mathcal H+.003 B\): use \(b|A_0|\le b\sqrt{Q_0 Z}\le32\mathcal H\) and \(2\lambda^2/3-4b\lambda/3+b^2\ge0\). Thus \(B\le115\mathcal H+.003 B\), a contradiction.

This is an adverse-orientation exclusion, not an unrestricted prescribed profile theorem. The rank-ratio input (R145 for actual positive-U adverse minimizers) is used only at the final trace step.
