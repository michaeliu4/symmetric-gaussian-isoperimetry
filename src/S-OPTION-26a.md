# S-OPTION-26a. The regression rebate ignores an arbitrary normal weight

Use G304, V276–8, S26. Keep \(\epsilon=b^2D,\ \kappa=c/\epsilon,\ e=\nu-B_0Y,\ m=\nu\cdot e,\ Z=\operatorname{Var}m/\epsilon,\ \sigma>0\), and let
\(\delta<1\) satisfy \(K\operatorname{Var}(\nu^\top XY)\le\delta\) for every \(X\) of Hilbert–Schmidt norm one (S26). Then **every** centered scalar \(q\), not only a support fluctuation, satisfies
\[
 \|(I-P_Y)(q\nu)\|_2^2\ge(1-\delta)E q^2.
\]
Indeed apply S26's covariance proof to q in place of P. Since \(e\perp Y\), for any constant u,
\[
 \frac{\|(I-P_Y)((u-q)\nu)\|_2^2}{\epsilon}
 \ge u^2\kappa-\frac{2|u|\sqrt Z}{\sqrt\epsilon}\|q\|_2+
              \frac{1-\delta}{\epsilon}\|q\|_2^2
 \ge u^2\Big(\kappa-\frac Z{1-\delta}\Big).                      \tag{26a.1}
\]
In particular this does not cost the parity norm of the pressure test.

For V277's matched-parity distance with the corrected
\(h_c=1-p_0-b^2/4+bdEf,\ \tau_c=1+p_0+b^2/4-bdEf,\ f=\nu^\top G\nu,\ d=t-o\),
the odd mismatch is
\[
 H=(u-q)\nu+bt G\nu,\quad
   q=\tau_cP+bt(f-Ef),\qquad u=1-p_0-b^2/4-boEf .
\]
Thus (26a.1) and \((I-P_Y)G\nu=Ge\) give directly
\[
 \boxed{\quad \frac{M(\mathbf C)}{2\epsilon}\ge
 \frac{\sigma}{2+\sigma}\!
 \left[|u|\sqrt{(\kappa-Z/(1-\delta))_+}
                     -b|t|\|G\|\sqrt\kappa\right]_+^2 .\quad}      \tag{26a.2}
\]
For an affine form, the bracket squared can be replaced for any \(0<\theta<1\) by
\((1-\theta)[u^2(\kappa-Z/(1-\delta))-b^2t^2\|G\|^2\kappa/\theta]\).
Here \(Ef=\Gamma/b\) and V278 prices Z. This is an **alternative** to the raw Cauchy rebate of V277–8, not additive. It avoids separately controlling \(EPm\), and cancels all occurrences of \(E(q f)\) and \(E q^2\) before any estimate on the pressure. No exclusion is asserted.