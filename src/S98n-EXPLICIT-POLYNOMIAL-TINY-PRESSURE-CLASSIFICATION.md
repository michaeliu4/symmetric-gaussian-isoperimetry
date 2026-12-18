# S98n. Polynomial small-pressure rigidity via a spectral hinge and a scalar calibration

**Internally checked, with the stated minimizing-core hypotheses.** Under the precise hypotheses of S98l we can replace the pressure cutoff by
\[
                            0<b\le 10^{-4000}.
\]
In particular the mass window of S98m is available with \(x_*=10^{-4000}/40000\), and the corresponding prescribed-dimensional threshold is \(1+4/(9x_*^2)\). Neither is a practical threshold. The point is the method: no entropy-to-probability step, no assumption of an upper curvature bound, and only a short univariate scalar comparison. T125 and the centered pressure projection of V89/R156 underlie the calibration. The input B053 is still used (including its own inherited certificates). No general prescribed-ambient convexity statement is made.

## 1. Cost, abbreviations and baseline bounds

Use S98l through (l.2), including its discrete interpolation observation, at the above cutoff. In particular \(A\succeq0,\ u=H+b,\ U=Eu,\ r=u/U,\ s=|A|>0,\ q=s^2,\ a_i=\kappa_i/s,\ \langle g(a)\rangle=\sum a_i^2g(a_i),\ x=\langle a\rangle,\ V=\langle(a-x)^2\rangle,\ Q=Eq,\ X=1-Q,\ K=|\nabla A|^2-|\nabla s|^2\). The normal weights are \(C+(b/2)\operatorname{sgn}t\), with \(C\) the least pressure price over integer nodes in the essential dimension as in S98l, \(|C-1/\sqrt\pi|\le82b^2\). Use precisely \(Y(a,s),\sigma(a),\ell(a), I(x)\) there. Recall
\[
 \ell(a)=1-Y(a,\sigma(a)),\quad
 \delta_a=s^2-1+bsa=(s-\sigma(a))(s+1/\sigma(a)),\qquad
 E\langle 1-Y(a,s)\rangle\le0.                                             \tag{n.1}
\]
The last inequality is the signed tube bound and the price comparison at fixed mass. Set
\[
 D=(1+s)(s-\sigma(x))^2+V+I(x),\qquad
 \mathcal A=E[D+(1+1/s)K].
\]
The symbol \(\mathcal A\) in this note denotes a number, not the exceptional set used in S98l. We use
\[
 ED\le10^5 b,\quad EK\le8 b^2,\quad E K/s=E s\delta_x\le 4 b,\quad
 0\le X\le10b^2,\quad \mathcal A\le10^6 b.                                 \tag{n.2}
\]
Indeed integrate \(\mathscr D s=-s\delta_x+K/s\) and apply T124.2; the other bounds are S98l §§1–3 from T129 §4. If \(\mathcal A=0\), the spherical equality argument of S98l applies directly. The following relative bounds also hold:
\[
 \operatorname{Var}x\le100\mathcal A,\quad
 \operatorname{Var}s\le100\mathcal A,\quad
 X-b/U\le10^4\mathcal A,\quad E(r-1)^2\le10^4\mathcal A .                  \tag{n.3}
\]
These follow exactly from (l.5)–(l.6) with \(\Theta=ED+b^2EK\le\mathcal A\), before any use of small exceptional probability or entropy. All numerical smallness requirements there are met by the stated b. In particular
\(E[s^3;s>2]\le4\mathcal A,\ E[\delta_x^2;s\le2]\le16\mathcal A\).
We may use \(0\le Y\le1.42\) by the Gaussian domination in S98l.

## 2. The top hinge and a bounded-strip Codazzi estimate

Write \(M_*=\kappa_{\max},\ \tau=10^{-1000},\ \lambda=10^{-40}\), and \(J=(M_*-\tau)_+\). The event \(J>0\) has probability \(\le10^{-900}\). Indeed \(M_*^3\le\operatorname{tr}A^3\), whose expectation is at most \(8 b\). The convex spectral chain rule as in S98l §4 gives
\[
 Q_c(J)+2E(J-(EJ)r)^2+(b/U)(EJ)^2
 \le E J[\tau(q-1)+b M_*^2] .                                             \tag{n.4}
\]
Here \(Q_c\) means the even index form centered by \(r\), not the scalar \(Q=Eq\). On \(s\le2\), \(q-1\le\delta_x\), and \(M_*^2\le4\) alone is not needed to estimate the last term: \(M_*\le J+\tau\) on its support and \(M_*^2\le 2M_*\) there. More explicitly, on \(J>0,\ s\le2\), \(x\ge(\tau/2)^3\ge300b\), so \(I(x)\ge.01 x^2\), and
\(\Pr(J>0,s\le2)\le10^{6005}\mathcal A\).
Consequently the contribution on \(s\le2\) is at most
\[
 4\tau\sqrt{EJ^2\,\mathcal A}+4b\,10^{3003}\sqrt{EJ^2\,\mathcal A},
\]
and that on \(s>2\) at most \(4(\tau+b)\mathcal A\). Since \(E r^2\le2\) and \(EJ\le10^{-450}\sqrt{EJ^2}\), (n.4) and ordinary stability give
\[
     EJ^2,\ Q_c(J)\le10^{-990}\mathcal A,\qquad
     |Q_c(1,J)|\le10^{-490}\mathcal A
\]
by Cauchy and (n.3). The polarization in (l.5) now implies \(E(q-1)J\le10^{-480}\mathcal A\). Its negative part costs at most \(10^{-470}\mathcal A\): use \(1-q\le|\delta_x|+2b\) on \(s\le1\), the displayed support estimate, and Cauchy. On \(M_*>\lambda/2\) we have \(M_*\le 2J\) and \(J>\lambda/4\). It follows, splitting at \(s=2\), that
\[
      \Pr(M_*>\lambda/2)+E[(1+q)M_*;\ M_*>\lambda/2]
           \le 10^{-390}\mathcal A .                                    \tag{n.5}
\]

For the derivative estimate take the sum over the largest at most
\(N=100/\lambda^2\) eigenvalues of the convex nondecreasing primitive \(G\) with derivative \(\min((t-\lambda/2)_+,5)\) on \(t\ge0\), zero primitive at zero. Integrate its matrix drift. The Hessian is nonnegative and pays
\(\sum_{\kappa_i>\lambda,k}|\nabla_k A_{ii}|^2\) on \(s\le4\) in principal coordinates: all the indicated eigenvalues are in the sum, the scalar second derivative there is 1, and the off-diagonal divided differences have nonnegative sign. The gradient contribution, paired with \(\mathscr D A=(1-q)A-b A^2\), costs at most
\(10N E[(1+q)M_*;M_*>\lambda/2]\).
These inequalities hold also at multiplicities. For instance smooth the primitive, preserving zero derivative up to \(\lambda/2\) and second derivative 1 on \([\lambda,4]\). For each fixed dimension the top sum is convex as the maximum of the corresponding sums on ordered diagonal directions by convexity and spectral decomposition, so use invariant convolution on the symmetric matrices and pass to the limit. On \(s\le4\) the unsmoothed top sum locally coincides with the entire spectral sum (fewer than N eigenvalues can exceed \(\lambda/2\)), so the Hessian there converges to that of the full smooth sum. Elsewhere its sign suffices. The first derivative is bounded in nuclear norm by \(5N\), and all gradients vanish if \(M_*\le\lambda/2\) in the limit. Thus
\[
 E\big[\sum_{\kappa_i>\lambda,k}|\nabla_k A_{ii}|^2;\ s\le4\big]
            \le10^{-300}\mathcal A .                                     \tag{n.6}
\]

As in S98l §5, split \(\partial_k s=\sum_i a_i\nabla_k A_{ii}\) at \(\lambda\). On \(.1\le s\le4\) Codazzi gives
\[
 |\nabla s|^2\le\frac{1.001}3(1+200\lambda^2)|\nabla A|^2
        +1001\sum_{\kappa_i>\lambda,k}|\nabla_k A_{ii}|^2 .
\]
In particular
\[
 E[(1.99|\nabla s|^2-K)_+;\ .1\le s\le4]\le10^{-290}\mathcal A,\qquad
 E[|\nabla s|^2;\ .1\le s\le4]\le \mathcal A.                             \tag{n.7}
\]
Unlike a bound only on the probability of the exceptional set, this pays for single high eigenvalue derivatives on the **entire** bounded strip, including the part where K alone need not dominate the radial gradient.

## 3. Centered pressure cost

On \(.1\le s\le4\) use
\[
 f=.30s,\qquad
 h=\begin{cases}.985+.5(1-s)&s\le1,\\1.97/(1+s)&s\ge1.\end{cases}
\]
Freeze h at each end and f only below .1. The following quantitative form of R156 is enough:
\[
 b J_h-\frac bU(Ef)^2
 \ \le\ b E\left[\mathbf1_{s\le4}(h^2-f^2)
                \sum_i\frac{\kappa_i^3}{1-b\kappa_i}\right]
       +.26 E V +10^{-12}\mathcal A.                                    \tag{n.8}
\]
Here \(M=EA,\ Z=EA^2,\ B=M-bZ,\ Z_h=E(qh\nu\nu^\top),\
J_h=\operatorname{tr}(Z_hB^{-1}Z_h)\). In the norm
\(\|W\|_b^2=b\operatorname{tr}(WB^{-1}W^\top)\), T124 and (n.2) give
\[
 \|EW\|_b^2\le2.01 E|W|^2,\qquad
 \|E(W A^{1/2})\|_b^2\le1.01 b E|W|^2
\]
with Frobenius norms on the right, since \(Z\preceq3M,\ M\succeq b(1-3b)/(2+X-6b)I\).

First we prove \(\min_a\|Z_h-aB\|_b^2\le2.6 E V+10^{-20}\mathcal A\). Let \(\xi(s)\) be one on \([.97,1.03]\), zero outside \([.5,1.5]\), linearly interpolated in the gaps. Write
\[
 x_c=\sum_i a_i^2\min(a_i,10^{-35}),\quad
 g=\xi(s)s h(s)x_c/(1-bs x_c),\qquad a=Eg ,
\]
defining g as zero off the support. Then \(|g|\le10^{-34}\),
\(|\nabla x_c|\le3\cdot10^{-35}\sqrt K/s\) by the derivative of the clipped scalar trace, and ordinary even stability with (n.7) gives
\(\operatorname{Var}g\le E|\nabla g|^2\le10^{-64}\mathcal A\).
By integration by parts,
\[
 Z_h-aB=E[(h+ba)A^2-aA+\nu\otimes A\nabla h].
\]
The last term has squared b-norm \(\le10 b\mathcal A\) by (n.7) and the second matrix bound. On \(s>4\) the first and second terms cost at most \(100b\mathcal A\) and \(10^{-65}\mathcal A\), respectively, by the second and first bounds and \(E[s^3;s>2]\le4\mathcal A\). On \(s\le4\) replace a by g at squared cost \(<10^{-60}\mathcal A\). The exceptional part \(M_*>\lambda/2\) costs \(<10^{-380}\mathcal A\) there by (n.5). Away from that exceptional part and outside \([.97,1.03]\), the norm of the integrand is at most \(10^{-32}\), and the probability of this radial deviation is \(\le 2000\mathcal A\). Inside that interval with \(M_*\le\lambda/2\), \(x_c=x\); the eigenvalues are
\[
 \frac{s^2 h}{1-bs x}\,a_i(a_i-x),
\]
whose summed squares are at most \(1.2V\). The triangle inequality and Young give the claimed \(2.6 E V+10^{-20}\mathcal A\).

Next, by T126's variational square completion with \(R=Z_hB^{-1}\),
\[
 b J_h= b E\sum_i\kappa_i\left[
 2 R e_i\cdot(h\kappa_i e_i+\nu\nabla_i h)
                    -(1-b\kappa_i)|R e_i|^2\right].
\]
Clipping \(\kappa_i\) at 4 only in the last parentheses costs
\(\le b^2|R|^2 E[s^2;s>4]\le10^{-100}\mathcal A\):
indeed \(b|R|\le2.01|Z_h|\),
\(\|Z_h\|_{\rm op}\le2\|Z\|_{\rm op}\le2(8b)^{2/3}\) by directional Jensen, and \(\operatorname{tr}Z_h\le2\). Complete the squares; the gradient cost is \(\le10b\mathcal A\) by (n.7), and the term on \(s>4\) costs \(\le 20 b\mathcal A\). Therefore
\[
 b J_h\le b E\left[\mathbf1_{s\le4} h^2
       \sum_i\kappa_i^3/(1-b\kappa_i)\right]+10^{-90}\mathcal A .
\]

Finally put \(\eta=Q Ef/E(qh)\). We have \(\eta^2<.1\) since (n.2) and T129 §4 give \(E(1+s)(s-1)^2\le19b^2\) and \(|Ef-.30|+|E(qh)-.985|\le100 b\) by the Lipschitz bounds and Cauchy. The projection onto B in the b-norm has squared cost \(b(E qh)^2/\operatorname{tr}B\), and \(\operatorname{tr}B=U-b(1+Q)\ge U Q^2\) by \(X\ge b/U\). Thus the left side of (n.8) is at most
\[
 (1-\eta^2)b J_h+\eta^2\min_a\|Z_h-aB\|_b^2 .
\]
To replace \(\eta^2 h^2\) by \(f^2\) in the principal term, set \(z=f-\eta h,\ W=\mathbf1_{s\le4}(f+\eta h)\sum_i\kappa_i^3/(1-b\kappa_i)\). Then \(|Ez|=|\eta\operatorname{Cov}(q,h)/Q|\le10^4\mathcal A\) by expanding about \(s=Es\), using (n.3) through 2 and \(E[s^3;s>2]\le4\mathcal A\) beyond. Also \(\operatorname{Var}z\le10^3\mathcal A,\ |W|\le200,\ \operatorname{Var}W\le10^{10}\mathcal A\): on \(s\le4\), replace the sum by \(s^3 x/(1-bs x)\) at error \(\le130\sqrt V\), then use the Lipschitz bound 1000 in \(s,x\) and (n.3); outside use the same tail estimate. Hence \(b|EzW|\le10^9 b\mathcal A\), proving (n.8).

## 4. Integrating the scalar test

Take a function p of s given on \([.1,4]\) by
\[
 p(s)=
 \begin{cases}
 .119775s,&s\le1,\\
 .032s+.27/s-.182225/s^2,&s\ge1 .
 \end{cases}
\]
Freeze p below .1; extend it with slope .09 above 4. We allow a constant adjustment \(P=p+\omega,\ |\omega|\le10^{-20}\), fixed in §5. On the strip \(P'+1.9P/s\ge f'^2+h'^2\): on the left \(2.9\cdot.119775>.34\), and on the right
\[
 .0928+.243/s^2+.0182225/s^3
 \ >\ .09+1.97^2/(1+s)^4 .
\]
Outside, \(P'=f'^2+h'^2\). All functions are continuous, piecewise smooth and Lipschitz with the usual a.e. chain rules.

By T125, ordinary stability and integrated Simons, respectively,
\[
\begin{split}
 E(1-q)h^2&\le E|\nabla h|^2+b J_h,\\
 E(1-q)f^2&\ge (b/U)(Ef)^2-E|\nabla f|^2,\\
 E[(1-q)sP-bx s^2P]&=-E[P'|\nabla s|^2+(P/s)K].
\end{split}
\]
On \([.1,4]\) the cost \(P'|\nabla s|^2+(P/s)K-|\nabla f|^2-|\nabla h|^2\) is at least
\((P/s)\{(1-1.9/1.99)K-(1.99|\nabla s|^2-K)_+\}\).
Since \(p(s)\ge.0119\) on this strip and \(p(s)/s<1\) there, and outside the cost is \((P/s)K\), (n.7) shows that its expectation is at least
\[
             10^{-5} E(1+1/s)K-10^{-280}\mathcal A .
\]
Here \(P\ge.0118\) below .1 and \(P/s\ge.04\) above 4. Define
\[
\begin{split}
 H_\omega(s)&=h^2-f^2+sP,\\
 \Xi(a,s)&=4(1-Y(a,s))+(1-q)H_\omega(s)-b a s^2 P\\
 &\hspace{12mm}-\mathbf1_{s\le4}\,b a s^3(h^2-f^2)/(1-bsa).
\end{split}
\]
Then (n.1),(n.8) and these three tests imply
\[
 E\langle\Xi(a,s)\rangle
 \le .26 E V -10^{-5} E(1+1/s)K+10^{-11}\mathcal A.                       \tag{n.9}
\]
The price factorization for \(s\le4\) is exact:
\[
 \Xi(a,s)=4(1-Y(a,s))-\delta_a H_{a,\omega}(s),\qquad
 H_{a,\omega}(s)= (h^2-f^2)/(1-bsa)+sP .
\]

## 5. Pointwise comparison and shift at the correct node

Write
\[
 F(s)=\frac4{1+s^2+\sqrt{2(1+s^2)}},\quad H_0=h^2-f^2+s p,\quad R=F-H_0 .
\]
At \(a=b=0,\ C=1/\sqrt\pi\), \(4(1-Y)=(s^2-1)F\). On \([.1,4]\) we have \(R(1)=0\) and
\[
                       R(s)/(s-1)\ge.03\quad(s\ne1).
\]
For \(v=1-s\in[0,.9]\), \(F\le(1-.75v+.25v^2)^{-1}\) from
\(\sqrt{1-v+v^2/2}\ge1-v/2\). Directly \(H_0=1+.92545v+.279775v^2\);
multiplying \(H_0-.08v\) by the preceding denominator and subtracting 1 gives a polynomial bounded below by \(v(.09545-.104313v)\ge0\). For \(z=s-1\ge0\), \(F\ge8/(5+3s^2)\) by AM–GM. The polynomial
\(s(1+s)^2[8-(5+3s^2)(H_0+.03z)]\) has zero constant and successive coefficients
\(496/125,\ 6569/5000,\ 3947/20000,\ 289067/40000,\ 2383/500,\ 369/250,\ 87/500\).
Also \(R'\ge.1\) on each side of 1 within \(10^{-5}\), by the one-sided derivatives \(>.15\) at 1 and \(|R''|<100\) there from the displayed formulas.

Set \(\bar x=E x\le65 b,\ s_0=\sigma(\bar x)\). For \(0\le a\le10^{-34},\ .1\le s\le4\) put
\[
 L(a,s)=\frac{-4\int_0^1 Y_s(a,\sigma(a)+t(s-\sigma(a)))\,dt}{s+1/\sigma(a)} ,
 \qquad
 \omega=\frac{L(\bar x,s_0)-H_{\bar x,0}(s_0)}{s_0}.
\]
Thus \(4(1-Y)=4\ell(a)+\delta_a L(a,s)\), and \(L-H_{a,\omega}\) vanishes at \((\bar x,s_0)\). For clarity the bounds used here are
\[
 |\omega|\le10^{-20},\qquad
 |\partial_s(L-H_{a,\omega}-R)|+|\partial_a(L-H_{a,\omega})|\le10^{-12}.
\]
Indeed the R135 differentiated-kernel proof gives all derivatives of Y through order 3 bounded by \(10^{17}\) on this larger radial strip and \(|a|,|b|,|C-1/\sqrt\pi|\le10^{-32}\): in its estimate replace \(T\) by \(\max(1,4|t|)\) and \(2.01\) by \(21\) since \(s\ge.1\). The integral of \(T^9 e^{-.49t^2}\) is below \(10^9\) by the ninth Gaussian moment, and \(1.001\cdot4\cdot4\cdot21^3\cdot6\cdot10^9<10^{17}\). The same cutoff argument applies. At \(a=b=0,C=1/\sqrt\pi\), \(L=F\) and the first a-derivative of the Y kernel integral vanishes for every s by oddness. Using \(|\sigma-1|\le b a,\ |\sigma'|\le b\), differentiation and the mean value theorem in the displayed L formula thus cost at most \(10^{20} (a+b+|C-1/\sqrt\pi|)\) for \(L-F\), its s derivative and \(L_a\). At \(a=\bar x\) this also bounds the shift after an additional factor 100; \(H_{a,\omega}\) has only elementary \(O(b+|\omega|)\) corrections and s derivatives of those corrections bounded by \(100(b+|\omega|)\), separately on the two pieces. This proves the stated bounds.

It follows that
\[
 \delta_a(L-H_{a,\omega})
 \ \ge\ .02(1+s)(s-\sigma(a))^2-10^{-18}(a-\bar x)^2 .                    \tag{n.10}
\]
Indeed integrate first along \(s\mapsto(a,s)\) from \(\sigma(a)\). The secant of R from \(\sigma(a)\) has slope at least .029: within \(10^{-5}\) of 1 use the derivative bound, farther away use the estimate from 1 and \(|\sigma-1|\le b\). The value of \(L-H_{a,\omega}\) at \((a,\sigma(a))\) is bounded by \(2\cdot10^{-12}|a-\bar x|\) by moving along the node curve. Now use \(1+s\le s+1/\sigma\le 2+s\) and Young.

On \(.1\le s\le4,\ M_*\le\lambda/2\) all \(a_i\le10^{-34}\). By (l.3)'s angular argument alone, using the R135 derivatives and the interpolation variance from S98l,
\[
 4\langle\ell(a)\rangle\ge4 I(x)+.30V .
\]
Explicitly \(.16\le\ell''\le.17\) at the small parameters, and the interpolated squared displacement of neighboring nodes is at most \(160 x^2 V\). By (n.10) and \({\rm Lip}(\sigma)\le b\), this gives
\[
 \langle\Xi\rangle\ge.26 V+10^{-5}D
                   -10^{-17}\langle(a-\bar x)^2\rangle .
\]
On the rest of the strip the integrands \(\langle\Xi\rangle,D,V\) have absolute value below \(10^4\) by the global estimates of S98l, and (n.5) applies.

Outside the strip no Taylor estimate is required. For \(s<.1\), \(H_\omega\ge2.05\), and hence \(\Xi\ge .34\) since \(Y\le1.42\). For \(s>4\), \(H_\omega=.394^2+s(P(4)-.36)\le-.13s\), and the expression for \(\Xi\) gives \(\Xi\ge.05 s^3\) using \(P\le s\). Both estimates give \(\Xi\ge.26 V+10^{-5}D\) by \(V\le1,\ I\le400(x^2+b^2)\). Since \(E\langle(a-\bar x)^2\rangle=E V+\operatorname{Var}x\le101\mathcal A\), (n.9) now implies \(10^{-5}\mathcal A\le10^{-10}\mathcal A\). This forces \(\mathcal A=0\), completing the result via S98l's equality argument.

This proof uses the finite orientation and ordinary stability of the smooth compact convex chamber. Its off-half dimension-free consequence uses G029; its explicit prescribed central window instead uses the ball contact bridge B038 as in S98m. No assumption of a free factor for arbitrary fixed-dimensional winners enters.

**Internal review.** Rank independently checked Sections 1–5 (including the corrected positive coefficients of the degree-seven radial polynomial); the coordinator checked the hinge, pressure projection and final scalar–derivative balance separately. The numerical cutoff is intentionally very conservative. This result does not remove any convexity or orientation hypothesis.
