# R268. An operator disk for the parity mismatch

Use R266–267, S-OPTION-26, V277–8. This is an optional sharpening of S-OPTION-26a for nonnegative shear. Fix \(\epsilon=b^2D,\ e=\nu-B_0Y,\ m=\nu\cdot e,\ \kappa=E|e|^2/\epsilon,\ Z=E m^2/\epsilon\) (the **second moment**, not just the variance). Let
\[
 H=(h-\tau P)\nu+bt\Pi G\nu,
 \quad .89\le h\le1.04,\quad 0\le t\le1.70
\]
with arbitrary scalar \(\tau\), in particular V277's actual \(h=h_c,\tau=\tau_c\). Set
\[
 \eta=.161+1.50r+1.40D,\quad a_0=1/(1-\eta),\quad
 x_0=h-.04181-.067D,\qquad d_0=.04181+.832r+.112D .
\]
Then V277's rebate can be taken as
\[
 \boxed{\qquad
 \frac{M(\mathbf C)}{2\epsilon}
 \ \ge\ \frac{\sigma}{2+\sigma}x_0^2
 \left[\kappa-\left(a_0+\frac{a_0^2d_0}{2x_0-(a_0-1)d_0}\right)Z\right]_+ .
 \qquad}                                                     \tag{268.1}
\]
Here \(\sigma\) is the odd gap with the hypotheses of V277, and the bracket means positive part. This replaces, and is not added to, the other estimates of the parity mismatch. It does not exclude a contact on its own.

## 1. Center the normal weight before projecting

Let \(f=\nu^\top G\nu,\ Ef=bD\gamma,\ \xi=\tau P+bt(f-Ef),\ L=(h-btEf)I+btG\).
Then \(H=L\nu-\xi\nu\), so
\((I-P_Y)H=Le-(I-P_Y)(\xi\nu)\), since \(e\) is orthogonal to positions. S26 or S26a gives \(E|(I-P_Y)(\xi\nu)|^2\ge(1-\eta)E\xi^2\) for this centered scalar. Hence
\[
 E|(I-P_Y)H|^2\ge E\left[|Le|^2-a_0(\nu^\top Le)^2\right].                  \tag{268.2}
\]
In contrast to a triangle bound, the right side retains *all* of the tangential gain when the fit matrix is placed on the regression residual.

## 2. The disk

For two positive contractions \(A,B\) one has \(\|AB-I/2\|\le 1/\sqrt2\): indeed
\[
 BA^2 B-\operatorname{Sym}(AB)
 \preceq (B-I/2)A(B-I/2)-A/4\preceq I/4 .
\]
Apply this to \(C_0 F^{-1}\) divided by \(n=2.055c/b\), with the zero case by continuity. Use R267: \(U\succeq gbI,\ g=.492,\ h_*=(\|U\|-a)_+\le r/.45,\ \|B_0-U\|\le .10 c,\ G=U-aI+C_0F^{-1}+B_0-U\). It follows that
\[
 L=x I+J,\quad \|J-dI/2\|\le d/2,
\]
where
\[
 x=h-btEf-bt[(1-g)b+(1/\sqrt2-1/2)n+.10c],\qquad
 d=bt[(1-g)b+h_*+\sqrt2 n+.20c].
\]
Indeed \(U-aI\) has spectrum in \([-(1-g)b,h_*]\), and the disks add. With \(n\le .207966 D,\ c\le.022264D,\ b\le.22,\gamma<.604\) we have \(x\ge x_0,\ d\le d_0\); the three costs for x are bounded by \(.04179824+.066639D\). Since \(r<.146,\ D<.216\), also \(\eta<.683\) and \(2x_0>(a_0-1)d_0\).

## 3. The scalar correction

The disk means \(J^\top J\preceq d\operatorname{Sym}J\). In (268.2) the pointwise right integrand is therefore at least
\[
 x^2(|e|^2-a_0m^2)+(2x/d+1-a_0)|Je|^2-2a_0 x |m|\,|Je|.
\]
Completing the square and integrating gives (268.1) with \(x,d\) in place of \(x_0,d_0\), including \(d=0\) by continuity. After positive part the bound is increasing in x and decreasing in d, proving (268.1).
