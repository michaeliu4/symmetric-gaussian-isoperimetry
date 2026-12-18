# S98zzi. The small-defect normal-square contraction

Under T133, \(.20\le b\le.22\), use S98zzh on the T170/G171 angular price. Its replacement factor \(\sigma=.895\) improves to
\[
\boxed{\quad
\sigma=.50,\ .68,\ .79\quad\text{on}\quad T\le.001,\ .005,\ .01
\quad\text{respectively.}\quad}
\]
These are covariance estimates, not exclusions. They require only the threshold-free \(L_0=\Lambda/b^2\le T\) from R242 and the already available operator bounds. They do not charge a second variance budget.

## Tangent cancellation

For an arbitrary constant matrix B and \(h=\nu^\top B\nu\), let \(v=\min_c E q(h-c)^2\), \(Y=E q|B\nu|^2\). Keep S98zzh's unnormalized variance. Use \(W=A/s+x\nu\nu^\top\), \(x=\operatorname{tr}(A/s)^3,\ C=E(sW)/m,\ m=Es,\ N=Eq|W-C|^2\). Suppose
\[
 Z\succeq (t_0 b)^2 I,\quad \|S\|_{\rm op}\le s_+,\qquad
 \|C\|_{\rm op}\le\gamma,\quad V\ge\operatorname{Var}(s)/b^2,\qquad
 c=\sqrt{(1+s_+)V}/t_0.
\]
If \(Y>0\), put \(u=\sqrt{v/Y}\). By the skew orthogonality and retained norm of S98zzh,
\[
 \frac12\sqrt{u^2+(u-c)_+^2}
 \le \frac{\|AB\nu\|_2}{\sqrt Y}
 \le \gamma\sqrt{1-u^2}+\frac{\sqrt N}{bt_0}.                       \tag{I.1}
\]
For the last inequality use **both** slots: \(AB\nu=sW\Pi B\nu\). The constant part \(C\) pays just \(\|C\|_{\rm op}\sqrt{Y-Eqh^2}\) and the fluctuating part at most \(\sqrt N|B|\), where \(|B|\) denotes the Frobenius norm. Thus N in this proof is the **full** tensor variance, not its one-direction bound. The cancellation by \(E qh^2\) is useful already near \(T=.01\). For \(Y=0\) there is nothing to prove.

## Three elementary endpoint comparisons

Set \(\tau=.001,.005,.01\) in turn, \(P=.22\). By R177 take \(t_0=.4875\) (Jensen \(Z\succeq M^2\)), \(s_+=z/.846\), with
\[
 (z,M_+)=(.064,.246),\ (.076,.267),\ (.085,.282),\qquad
 \|Z\|_{\rm op}\le z,\quad\|M\|_{\rm op}\le M_+.
\]
For \(r=\sqrt{(T-k)/T}\in[0,1]\), using zero if T vanishes, the estimates of R165 and G170 (same full tensor as T170 §4) yield
\[
 V=\tfrac{\tau}2(1+r/\sqrt{.9516})^2,\quad
 H_* \le \tau(1+r/\sqrt{.9516}),\quad
 N/b^2\le\frac{\tau}{1.725}\left[2.611(1-r^2)+.88(1+r/\sqrt{.9516})\right].
\]
Here \(k=EK/b^2\); for clarity the \(2.611\) uses the full angular gradient budget and \(.88=4P\) uses \(|W-C|^2\le4\).

Bound \(\gamma\) uniformly by R177's scalar scheme, with \(L_0\le\tau,\ T-k\le\tau\):
\[
 V_+=\tfrac{\tau}2(1+1/\sqrt{.9516})^2,\quad
 n_x=\tau[(4/3)+P(1+1/\sqrt{.9516})]/1.725,\quad
 Q_-=1-P^2(1+\tau),\quad m_-=\sqrt{Q_- -P^2V_+},
\]
\[
 \mathcal Y=n_x+
 \left(\frac{1+\tau+P\sqrt{n_x V_+/Q_-}}{2\sqrt{Q_-}-1}\right)^2,\quad
 F=P(\sqrt{n_x}+P\sqrt{\mathcal Y V_+}/m_-),\quad
 \gamma=\frac{M_+ +P\sqrt{\mathcal Y}\,s_+ +F\sqrt{s_+}}{m_-}.
\]
Indeed \(E(sx)^2\le b^2\mathcal Y\); with \(\bar x=Esx/m\), \(\operatorname{sd}(sx)\le\|s(x-\bar x)\|_2+\bar x\operatorname{sd}s\le F\). Use \(mC=M+E(sx\nu\nu^\top)\), splitting off the mean of \(sx\) before Cauchy. The three \(\gamma\) are less than \(.27284,.30182,.32334\), respectively.

Finally put \(c=d+er\) from the above V and write the upper bound for \(N/(bt_0)^2\) as \(A+Br-Dr^2\) in scalar notation. For the proposed \(\sigma\), take
\[
 w=\sigma-d-.35e,\qquad f=\sqrt{\sigma^2+w^2},\qquad j=ew/(2f).
\]
Since \(w>0\), the tangent lower bound for the left side of (I.1) at \(u=\sigma\) is \(f/2+.35j-jr\). The supremum of \(\sqrt{A+Br-Dr^2}+jr\) on its real domain is \(jB/(2D)+\sqrt{(A+B^2/(4D))(1+j^2/D)}\). Hence it suffices that
\[
 f/2+.35j>\gamma\sqrt{1-\sigma^2}+jB/(2D)
                  +\sqrt{(A+B^2/(4D))(1+j^2/D)}.
\]
By direct substitution the two sides satisfy respectively \(>.33709,.44433,.50720\) and \(<.33421,.43953,.50623\), using the indicated formulas rather than rounded intermediates. Monotonicity in u now proves \(u<\sigma\). Use this in S98zzh §2 on the entire actual parameter box; no further factors are multiplied.
