# S98zt. Two directional matrix improvements and the bottom aperture through .20

**Scope.** At a positive maximizing paired-hazard contact in T133 with bottom effective rank \(n=k+1,\ .17\le b\le.20\), the following are necessary estimates, not an exclusion:
\[
 S<.617(n-r),\qquad S(1+1.32l)<n-r,\qquad
 l<.75,\qquad lS<.38,\qquad \xi=E\ell F/S>.32,\qquad u>1.55.
\]
These extend and sharpen earlier input bounds S98zh/zl/zm. They use T133, T134, R159 §1 and the free-line tests, not an arbitrary ordinary minimizer. There is no curvature cap assumption.

## 1. Project the displacement before inverting

Use the notation of S98zh exactly; in particular \(d=n-1=k,\ a=1/Eu,\ B=b/a,\ \epsilon=a^2,\ p=au,\ F=(p-1)/\epsilon,\ \ell=|x|^2-E|x|^2,\ v=EF^2/S,\ S=E|x-\nu/a|^2,\ l=\Lambda/(a^4 S)\), \(N=E\nu\nu^\top,\ M=EA,\ Z=EA^2,\ T=Ex\nu^\top=M+bN,\ \Sigma=Exx^\top=I-N+bT\). The comparison radius is \(R\); reserve \(\mathcal R=|x-\nu/a|^2=S+\ell-2F\) for the pointwise displacement square. We have by T133, S98s and the drift as in S98zh §1
\[
 1<b\sqrt d\le1+.413/d,\quad d\ge26,\quad 1<B<1.04,\quad
 \sqrt d<R<U,\quad 0<S<n-r<1,\quad R/U>.979,
 \quad \Sigma\preceq1.011I .
\]
Here \(B^2\le(1+.413/d)^2(1+B/d)\), \(da^2=1+\epsilon(S-B)>.96\), and \(\|\Sigma\|\le1/(1-b^2/4)\). Use (zh.1) unchanged; \(Q=Eq,\ C=M+aN,\ J=Z-aM,\ D_e=E(A+a\nu\nu^\top-C)^2\).

A useful operator inequality comes by simply keeping the support-normal displacement centered at its **actual scalar fit**, not at a directional fit:
\[
 [1-(2B-1)\epsilon+B(B-1)\epsilon^2] N
 \preceq\epsilon[(S-1)I+(2-B\epsilon) C/a].                          \tag{zt.1}
\]
This is \(E(x-\nu/a)(x-\nu/a)^\top\preceq S I\) after substituting the exact \(\Sigma,T\). Consequently \(N\preceq2.05\epsilon C/a\), since \((2-\epsilon)/(1-1.08\epsilon)\le 2.05\). Also \(Z+a^2 N=C^2+D_e\preceq2aC\) by \(|C/a-I|^2+\operatorname{tr}(D_e)/a^2\le S\). Therefore \(M-bZ\succeq.83 C\). The calculation of \(\operatorname{tr}(J C^{-1}J)\le2aE|A-a\Pi|^2\) in S98zh §1 and T134 (134.2) give \(l\le2B/[.83(1-b^2a^2)]<2.52\). Here and below C is invertible as the mean of the positive-definite augmented shapes.

Now \(3-Q\le2+1.141\epsilon\), so R27 gives
\[
 C/b\succeq I/(3-Q)+[2/(3-Q)-1+1/B]N\succeq .488 I+.939N.
\]
Use \(N\succeq T^\top\Sigma^{-1}T\succeq .488^2\epsilon I/1.011\), and reinsert into the first bound to get \(C/b\succeq .497 I\).

## 2. A paired spectral comparison without noncommutative tangent loss

Set \(Y=2a(\widetilde A-aI)(\widetilde A+aI)^{-1}\), where \(\widetilde A=A+a\nu\nu^\top\). By (zh.3), \(H_-:=E F_- |A-a\Pi|^2/(a^2S)\le\sqrt{lS/8}+l/4\le .125+.54l\) (negative part taken nonnegative). The same logdet and ordinary stability argument as S98zh §2 gives
\[
 E|Y-EY|^2/(a^4 S)
 \le\frac{2B+6l+8a^2 H_-}{2-(B+2S)a^2}\le 1.13+3.30l .              \tag{zt.2}
\]

Use the idea of paired spectral laws suggested by Rank. Write \(\psi(y)=(y-1)^2/(1+a y)\), \(\eta(y)=2(y-1)/(y+1)\). In an eigenbasis of \(EY\), take for each direction its spectral probability law of \(\widetilde A/a\), averaged over the surface. Thus the mean of y in each law is \(\ge.497\), and the sum of the variances of \(\eta(y)\) is exactly \(E|Y-EY|^2/a^2\). For independent samples \(y,z\) in one law, the negative part of
\((y-z)(\psi(y)-\psi(z))\) divided by \((\eta(y)-\eta(z))^2\) is at most
\[
 \frac{(1+y)^2(1+z)^2}{16}
 \frac{(2+a-y-z-ayz)_+}{(1+ay)(1+az)}
 \le (4+a)^5/3125 <.42 ,
\]
by AM-GM at fixed \(y+z\) and maximizing the resulting one-variable polynomial. Thus the covariance in each law costs at most .42 times that variance. With \(W=W(1)\) in T134 this gives
\[
 W/a^3\ge .497[S(1-a^2l)-aW/a^3]-.42\,a^2S(1.13+3.30l).
\]
Indeed the two raw summed expectations of \(y\psi(y)\) and \(\psi(y)\) are respectively \(W/a^3\) and the bracket exactly. In particular
\[
 W/(a^3 S)\ge .452(1-a^2 l)-.42 a^2(1.13+3.30l).
\]
Use R159 (159.1) and T134: \(.657<\omega<.76\), and
\[
 (n-r-S)/S>\frac{(R/U)(1+R/U-ab)}{b+\omega}
 \big[a l+\omega W/(a^3 S)\big]>1.97 a l+1.45 W/(a^3 S).
\]
For the first inequality use \(n-r-S=(U-R)(U+R-b)\) and \(1/R-1/U>(\Lambda+\omega W)/(b+\omega)\). The coefficient of l after substitution is positive, and \(1/[1+1.45(.452-.42\cdot.04\cdot1.13)]<.617\), proving the first conclusion.

## 3. Joint pressure bound

Now \(M\succeq .47 a I\) from (zt.1) and \(C/b\succeq.497 I\), using \(.497(1-2.05\epsilon)+.383\epsilon>.47\). Also \(C^2+D_e\preceq(1+\sqrt S)a C\) as in S98zl, so
\[
 Z\preceq a(M+\sqrt S C)\preceq 1.86 a M .
\]
The ratio between the two sums of (134.2) thus yields \(W/(a^3 S)\ge l(1-b^2a^2)(1-1.86ab)/[B(1+1.86a)]>.644l\) if \(l>0\) (non-strict at zero). Return to the first bound for \(n-r-S\) above. Since
\[
 1.89\frac{b/1.04+.644\omega}{b+\omega}
 \ge1.89\left[.644+(1/1.04-.644)\frac{.17}{.17+.76}\right]>1.32 ,
\]
this proves \(S(1+1.32l)<n-r\).

Next \(N\preceq 3.24a^2 I\) by \((\sqrt{1.011}+\sqrt{.617})^2<3.24\). The support-weighted Gram bound of (zl.2) gives
\[
 l\le\beta(l) z,\qquad
 z=\frac{E u\operatorname{tr}A(A-a\Pi)^2}{a^2 S},\qquad
 \beta(l)=\frac{1.04\{1+.04[\sqrt{l\cdot .617/2}(\sqrt{.617}+.36)+l\cdot .617/2]/.47\}}
 {(1-.2^4)(1-.04\cdot1.86)} .
\]
Use Brendle entropy with defect \(\log\sqrt2+b^2/2\le .367\) in place of .362. The proof of (zh.8) thus has factor \(2e^{.367/6}<2.13\); (zh.9) becomes
\[
 z\le .52+.04\max\left(0,\ 2.13^3\sqrt{.617}
 \left[\sqrt{l/2+.0316\cdot.617}+.097\sqrt{.617}\right]^3-.285l\right).
\]
The bracketed cubic minus linear term is increasing (differentiate at zero and use convexity). Starting with \(l\le2.52\), substitution gives successively
\(l<1.34,\ .91,\ .79,\ .755,\ .75\); the right sides before rounding are below \(1.330,.904,.782,.752,.743\), respectively. In particular \(\beta(l)<1.201\) and \(lS<.38\).

## 4. Radial covariance and width

By the same comparison as (zh.5) with \(m_1=.497\) (no B needed), \(x\in[.497,1.79],\ H_-\le .06+.62l\), and \(\,1+S/1.49^2<1.28\), we obtain
\[
 z\ge .497(1-\epsilon l)-.34(1.28)\epsilon(1.13+3.30l)-1.9\epsilon(.06+.62l).
\]
Consequently
\[
 \frac{E q\ell}{2a^2S}=z+\epsilon[(1+B/2)l-v]
 \ge z+\epsilon l\ge\max(.472-.085l,\,l/1.201).
\]
The signed transfer used here is exactly the pointwise tangent argument of S98zh §3, with the same endpoint \(1.79\); (zt.2) is converted to \(E|Y-\Psi(C)|^2\) by the last identity of S98zh §2.

The radial identity in S98zm §1, using \(E\ell^2\le2S/(1-b^2/8)\le2.02S\) and \(\xi\ge0\), gives
\[
 EF\ell^2/S\ge3.86\xi-8v-1.01S-\epsilon(2S+.0016)v,
\qquad
 \mathcal Q(\ell)/(\epsilon S)\le4.65+16.10v-9.72\xi .
\]
Here \(8/(2+.04(1.04+.617))>3.86\). Hence Cauchy for \(\mathcal Q(F,\ell)\) and AM-GM imply
\[
 \xi\ge\max(.472-.085l,\,l/1.201)
                    -.2(8.05l+4.65-9.72\xi)/11.34 .
\]
The smallest lower bound occurs at the two-line intersection, giving \(\xi>.329\), more than claimed.

Finally the support argument of S98zj §3 still works with \((\alpha,h_0)=(.20,1.55)\), using \(1.011\) in place of \(1.01\). If \(|x\cdot e|\le 1.55\), the fourth moment lower bound is \(>1.561\), the Taylor lower bound on \(E\exp((x\cdot e)^2/2)\) is \(>1.70\), and the drift upper bound is \(<1.57\), a contradiction. This proves the width assertion.
