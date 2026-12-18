# S98zy. A tilted Laplace tangent coupling exterior growth to the signed Gauss price

**Scope.** Take a T133 positive maximizing paired-hazard contact, compact smooth convex essential core with the V117 stability hypotheses. In this note assume \(.15\le b\le .185,\ a=1/Eu\le .115\). These hypotheses hold for a putative rank \(n\ge120\): use R27 and \((n+1)b^2 y\le2+b^2L,\ y=a/b,\ L\le.451\) from V130 and S80. This is a comparison estimate, not yet a rank bound.

Use the notation of R156–158, V117 and R161. Thus \(s=|A|,\ q=s^2,\ \theta=\operatorname{tr}(A^3)/q,\ p=au,\ B=ab,\ \Lambda=1-B-Eq=b^2L,\ h=E(s-1)^2(s+1)/b^2,\ G=|A^2-\theta A|^2,\ V_A=E|A-a\Pi|^2,\ bT=E\operatorname{tr}A(A-a\Pi)^2,\ j=J(\theta,\theta)/b^2\). E denotes boundary probability. Write \(x\) for the T133 reference inverse radius. To avoid reusing G call R156's kernel \(\mathscr G(z,s)\), with scalar \(D(z)=\mathscr G(z,\sqrt{1-bz})\).

## 1. A global tangent at unit squared norm

Let
\[
 p_a(t)=t/(1+at),\quad u=I(t)=\int_0^t p_a,\quad A_t=\int_0^t p_a^2,\qquad
 H(q)=\partial_a\mathscr G(a,\sqrt q)=q\int_0^\infty A_t e^{-bt-t^2/2-q I(t)}\,dt .
\]
Here u is only an integration variable. Put \(f_1=H(1)\). Then
\[
 0\le\nu:=H'(1)/f_1<.19,\qquad
 0\le f_1[1+\nu(q-1)]-H(q)
                  \le .403(\sqrt q-1)^2(\sqrt q+1)                    \tag{zy.1}
\]
for **all** \(q\ge0\).

Write \(H(q)=q\int_0^\infty u e^{-(1+q)u}w(u)\,du\), where
\[
 w(u)=e^{-bt-t^2/2+I(t)}\frac{A_t}{p_a(t) I(t)} .
\]
The ratio after the exponential is increasing from \(2/3\): changing variables \(p_a(r)=z p_a(t)\) in its two integrals identifies it with the mean of z in \([0,1]\) under the density proportional to \(z/(1-vz)^2,\ v=a p_a(t)\). Its derivative in v is the covariance of z with \(2z/(1-vz)\), hence nonnegative and at most \(2(1-E_v z)/(1-v)\). Dividing by \(E_vz\ge2/3\) and multiplying by \(v'=a/(1+at)^2\) bounds its logarithmic t derivative by \(a/(1+at)\). Thus \(w\) is decreasing, \(0<w\le 2/3\). Also
\[
 0\le\gamma=-u w'/w\le u(b/p_a(t)+at)
        \le b(\sqrt{u/2}+au)+a(\sqrt2 u^{3/2}+a u^2).
\]
Indeed \(\sqrt{2u}\le t\le\sqrt{2u}+a u\) by \(dt/d\sqrt{2u}=\sqrt{2u}/t+a\sqrt{2u}\).

For probability proportional to \(u^m e^{-(1+q)u}w(u)\), denote expectation by \(E_m\). Increasing moments are bounded by those of the same density without w. Integration by parts gives
\((1+q)E_m u=m+1-E_m\gamma\).
Thus \(H''(q)\) has the sign of \(q E_2 u-2\), nonpositive for \(q\le2\). For \(q\ge 2\), \(H'(q)\) has the sign of \(1-q E_1 u\), negative as \(E_1\gamma<.24<1-1/q\). For \(q=1\) we have \(0\le\nu=E_1\gamma/2<.19\). For these two numerical bounds use \(E_1u\le2/(1+q), E_1u^2\le6/(1+q)^2\), Cauchy and the displayed bound for \(\gamma\) at \((a,b)=(.115,.185)\). This proves the first sign in (zy.1).

Finally \(-H''(q)\le8/[3(1+q)^3]\) by \(w\le2/3\). Hence the tangent deficit is at most that of the convex function \(4/[3(1+q)]\) above its own tangent, namely \((q-1)^2/[3(1+q)]\). Since \((\sqrt q+1)/[3(q+1)]\le(1+\sqrt2)/6<.403\), (zy.1) follows.

## 2. Exact cancellation with the signed Gauss pairing

Set \(\delta=x/b-y\). We claim
\[
 \begin{split}
 \delta[(1-b^2)f_1+b(.148-.140\delta)]
 &\le [D(x)-D(a)]/b\\
 &\le f_1\left[\nu T+
 \frac{1-\nu}{1-B}\left(\sqrt{\frac{EG}{b^2}V_A}+\frac b2\sqrt{Lj}\right)\right]
    + b[.222L+.272 h],\qquad f_1>.117 .                                \tag{zy.2}
 \end{split}
\]
For the first line and \(f_1\) use R157 §2/R158 §2. At \(b=.185,\ a=.115\) the lower Jensen bounds there for \(f_1\), the second derivative's positive term, and the contribution from \(-\partial_q\mathscr G\) are respectively above \(.11709,.05404,.14876\). In the second and third use the uniform endpoint .185 for z. Also \((3\sqrt\pi/16-.05404)/2<.140\).

For the upper bound reuse R156 §2:
\[
 D(x)-D(a)\le .222\Lambda+.225b^2h+E[(\theta-a)H(q)] .
\]
The same R158 tail charge \(.018\) works since for \(s\ge3\), \(\mathscr G(s,s)\le 2/s-b/s^2,\ \mathscr G(0,s)\ge1.188/s-b/s^2\) and \(.812/3+.115\cdot2/27<.288\). These estimates do not assume a pointwise curvature bound.

Write \(j_1=J(\theta,1)=(1-B)E\theta-Eq\theta\), where \(Eq\theta\) denotes expectation of the product. Since \(Eq\theta=a(1-B)+bT-2a\Lambda\), (zy.1) and \(\theta\ge0\) yield
\[
 E[(\theta-a)H(q)]
 \le f_1\left[\frac{(1-\nu B)bT+(1-\nu)j_1-(2-\nu-\nu B)a\Lambda}{1-B}\right]
 +.403a b^2h.
\]
In V117's **signed** decomposition of \(bT\), the same \(j_1\) appears with the opposite sign:
\[
 j_1=E[(A^2-\theta A):(A-a\Pi)]-bT+E[\theta(1-p)]+a\Lambda .
\]
Since \(E[\theta(1-p)]\le E[(\theta-p E\theta)(1-p)]\le b^2\sqrt{Lj}/2\) by twice the centered squared norm in J, substituting this identity and dropping the residual nonpositive \(a\Lambda\) term gives exactly (zy.2), using \(.225+.403\cdot.115<.272\). The angular loss involving \(Eq(\chi-a)^2\) from (156.4) has disappeared, and only the small fraction \(\nu T\) of the raw third moment remains outside the projected price.
