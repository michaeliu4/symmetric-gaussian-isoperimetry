# B050. A centered square remainder in the logarithmic support price

Work in [G111's](G111-LOGARITHMIC-SUPPORT-VARIANCE-PRICE.md) setting: a smooth compact centrally symmetric convex ordinary even-volume-stable core in rank \(n=d+1\), \(H=u-b,\ 0<b\le\beta,\ u\ge h\ge\beta,\ U=Eu\le R\). Let \(D=(1-Eq)/b,\ q=|A|^2,\ J=d+(R+\beta)^2\). Define
\[
 t_0=\beta+\frac{d}{R+\beta},\qquad
 \rho(u)=\frac{(d-(R+\beta)(u-\beta))_+^2}{d(u+R)^2},
 \qquad M=\rho(h).
\]
The following is a strict improvement whenever the support genuinely moves in the low-support region, and is a necessary condition rather than a profile bound:
\[
 \boxed{\;
 D\ge E(1/u)+\frac4{\beta J}
  \left(\operatorname{Var}(u)+\frac{E[\rho(u)(u-U)^2]}{1+M}\right).\; }    \tag{50.1}
\]
No free Gaussian line is required, and the bound uses only the given pressure and mean-support ranges. If \(R\ge\sqrt d\), then \(M\le1\). A smaller, perhaps simpler but still valid low-support weight is
\[
 \rho_{\rm poly}(u)=
 \frac{(R+\beta)^2}{d(t_0+R)^2}\,(t_0-u)_+^2.
\]
One may use the full signed square in place of the positive part in \(\rho\), with \(M=\max(\rho(h),(R+\beta)^2/d)\) interpreted using that full version.

**Proof.** Use G111's \(a=\exp(E\log u)\le R\). Its log-gradient equality and centered stability give
\[
 b(D-E(1/u))\ge E[(1+q)\log^2(u/a)]
     \ge 4E\left[\frac{1+(u-\beta)^2/d}{(u+R)^2}(u-a)^2\right].
\]
The last inequality uses the log secant and \(q\ge H^2/d\) with \(u\ge\beta\). Exactly,
\[
 \frac{1+(u-\beta)^2/d}{(u+R)^2}
 =\frac1J\left(1+\frac{((R+\beta)(u-\beta)-d)^2}{d(u+R)^2}\right).
\]
The low-support version keeps only the positive part in the stated direction. The weight \(\rho\) is nonincreasing, so \(0\le \rho\le M\). Put \(z=u-U,\ m=E\rho,\ w=E\rho z^2\) and minimize over arbitrary constant \(e\):
\[
 \inf_e E[(1+\rho)(z+e)^2]
       =\operatorname{Var}(u)+w-\frac{(E\rho z)^2}{1+m}
       \ge\operatorname{Var}(u)+\frac{w}{1+m}.
\]
Here \((E\rho z)^2\le mw\). Use \(e=U-a,\ m\le M\) and \(b\le\beta\). The polynomial minorant follows from \(u+R\le t_0+R\) on the low side. With the full square, the normalized signed numerator before squaring is monotone and has limit \(R+\beta\), yielding the stated upper bound on the weight.

**Possible use in the angular price.** A fixed price center \(U_c\) may replace \(U\) using
\((u-U)^2\ge (u-U_c)^2/(1+\theta)-(U-U_c)^2/\theta\)
for \(\theta>0\), so the additional positive center correction is explicit and can be budgeted alongside the trace term of V67/G111. If \(h<t_0\), a global signed polynomial lower bound for the positive-part weight is obtained by replacing \((t_0-u)_+^2\) by \((t_0-u)^3/(t_0-h)\). This preserves one polynomial without a support split but loses a nonnegative price at the upper end. No completed contact strip uses this refinement yet.


[Geometry's G112](G112-LOW-SUPPORT-GEOMETRIC-MEAN-PREMIUM.md) retains a different pointwise polynomial correction using a known lower bound on the geometric mean. The aggregate estimate above avoids needing that lower bound.
