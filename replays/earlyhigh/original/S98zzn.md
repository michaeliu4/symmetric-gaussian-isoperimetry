# S98zzn. A simultaneous scaling bound for the exterior clocks

For T134's exterior moments one can dispense with pressure-specific upper-ratio estimates. In fact, for all \(0<a\le b\le.38\), set
\[
 \Psi(z)=z^2/2+bz+(1-ba)\int_0^z\frac{r}{1+ar}\,dr,\qquad
 I_j=\int_0^\infty e^{-\Psi(z)}\int_0^z\frac{t^j}{(1+at)^2}\,dt\,dz .
\]
Then
\[
 \boxed{\displaystyle\quad I_j/I_{j-1}<\frac{j}{\sqrt{2j+3}},\qquad j=2,3.\quad} \tag{N.1}
\]
Thus \(I_2/I_1<2/\sqrt7<.756\), \(I_3/I_2<1\). In particular on the entire T133 paired-contact range T134 can use
\[
 .586<\omega<.756,\qquad \Lambda+\omega W(1)<(b+\omega)(x_{\rm ref}-a).
\]
Here \(\omega=I_2/I_1\); reuse T134's lower comparison, and in its upper comparison apply Jensen to \(W(t)\) for the tilt with mean \(I_3/I_2<1\). No truncation, rank restriction, or numerical quadrature is required for (N.1).

## 1. The conditional beta law

Use probability proportional to \(t^{j-1}(1+at)^{-2}e^{-\Psi(z)}\) on \(0<t<z\); the desired ratio is \(Et\). Put \(n=j+1\), \(p(t)=at/(1+at)\), \(\alpha=t/z\). Conditional integration by parts with velocity \(t(1-\alpha)\) gives
\[
 n E[\alpha\mid z]=j-2\delta,\qquad
 \delta=E[(1-\alpha)p(t)\mid z].
\]
Consequently \(E[p(t)\mid z]/p(z)=E[\alpha\mid z]+\delta\ge j/n\), by the pointwise identity \(p(t)/p(z)=\alpha+(1-\alpha)p(t)\). Moreover
\[
 \delta\ \ge\ \frac{j p(z)}{n(n+1)}.
\]
Indeed \(u=p(t)/p(z)\) has conditional density proportional to \(u^{j-1}(1-p(z)u)^{1-j}\) on \((0,1)\), and the integrand in \(\delta/p(z)\) is \(u(1-u)/(1-p(z)u)\). Expand the positive binomial series in \(p(z)\) in numerator and denominator and integrate monomials. At index k the ratio of coefficients is
\[
 \frac{(j+k-1)(j+k)}{(j-1)(j+k+1)(j+k+2)}
 \ \ge\ \frac{j}{(j+1)(j+2)}.
\]
In particular \(E[t\mid z]\le (j/n)z(1-p(z)/10)\) for both j.

## 2. Fisher information of simultaneous scaling

Let \(D=t\partial_t+z\partial_z\), \(U=z\Psi'(z)+2p(t)\). Dilation preserves the integration cone, giving \(E D f=E[(U-n)f]\); all applications below have Gaussian tails and are bounded near zero. Since
\[
 U=(2-p(z))z^2+(b/a)p(z)+2p(t),\qquad DU\le2U,
\]
we have \(EU=n,\ \operatorname{Var}U=E DU\le2n,\ \operatorname{Cov}(z,U)=Ez\). Write \(m=Ez,\ v=Ez^2\). Thus \(v\ge(1+1/(2n))m^2\).

Also \(E(z^k U)=(n+k)Ez^k\). Since \(U\ge z^2\), \(Ez^6\le8Ez^4\). Jensen for the increasing concave p under the \(z^4\) weight gives
\[
 \frac{Ez^4}{Ez^2}\le\frac{n+2}{2-p(\sqrt8)}
 \le\frac6{2-p(3)}<2.05^2.
\]
Apply Jensen again with the \(z^2\) weight and Cauchy to \(E p(z)\) to get, with \(d=1+2j/n\),
\[
                 n=EU\ge(2-p(2.05))v+\frac{d a m^2}{m+av}.          \tag{N.2}
\]
Here we used the conditional lower bound on \(E[p(t)\mid z]\), and \(b\ge a\).

## 3. Finishing

If \(Et\ge j/\sqrt{2n+1}\), put \(r=n/\sqrt{2n+1}>1\). By §1 and convexity of \(z p(z)\),
\[
 m\ge r+m p(m)/10\ge r(1+p(1)/10),\qquad
 v\ge v_0=(n/2)(1+p(1)/5).
\]
The right side of (N.2) increases in both arguments: the negative derivative contribution in v is bounded in magnitude by \(da^2\le2.5(.38)^2<1\). Use \(m\ge r,\ v\ge v_0,\ 2 d r/n\ge5/3,\ v_0/r\le1.8\). After normalization by \(n/2\) this forces
\[
 2\ \ge\ (2-p(2.05))(1+p(1)/5)+\frac{5a/3}{1+1.8a}.
\]
But the right minus left, multiplied by \((1+2.05a)(1+a)(1+1.8a)\), is \(a/60+71a^2/150+697a^3/1500>0\). This proves (N.1).

The coordinator independently checked the analytic proof of (N.1), including the cone Fisher identity and both conditional and unconditional moment comparisons. The W conclusion is a T134 interface, rather than a new pressure exclusion.

